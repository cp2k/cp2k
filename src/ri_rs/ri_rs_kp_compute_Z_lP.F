!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief AO sampling, D_llp(R), and the periodic RI-RS fit Z_lP(q).
!> \author Jan Wilhelm (with help of ChatGPT, GPT-6 Sol and GPT-6 Astra)
! **************************************************************************************************
MODULE ri_rs_kp_compute_Z_lP
   USE input_constants,                 ONLY: do_potential_short,&
                                              rskp_backend_gemm
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_transform,                ONLY: cell_to_k_transform
   USE local_gemm_api,                  ONLY: local_dmatrix,&
                                              local_gemm_pool_type,&
                                              prepare_matrices
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: pi,&
                                              z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_print_mem_per_rank
   USE ri_rs_kp_compute_d_lP,           ONLY: compute_d_lP_R
   USE ri_rs_kp_compute_d_lP_numeric,   ONLY: map_cells_under_lattice_translations,&
                                              write_ri_rs_progress
   USE ri_rs_kp_orbitals_on_grid,       ONLY: ao_image_values_on_grid
   USE ri_rs_kp_types,                  ONLY: ri_rs_kp_type,&
                                              ri_rs_translation_map_type
   USE ri_rs_types,                     ONLY: periodic_area_2d,&
                                              rows_of_rank

!$ USE omp_lib, ONLY: omp_get_max_threads, &
!$                    omp_get_thread_num
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_compute_Z_lP'

   ! Base transform budget and limit for concurrent solve workspaces, in complex elements.
   INTEGER(KIND=int_8), PARAMETER :: q_batch_elements = 64_int_8*1024_int_8**2/16_int_8

   TYPE :: ao_cell_type
      INTEGER :: index = 0
      REAL(dp), ALLOCATABLE :: phi_local(:, :)
   END TYPE ao_cell_type

   PUBLIC :: Z_lP_charge_column_prefactor, compute_Z_lP_q, solve_adjoint_Z_lP_q

CONTAINS

! **************************************************************************************************
!> \brief Build explicit-cell AO values and periodic RI-RS coefficients Z_lP(q).
!> \param ri_rs_kp RI-RS k-point data.
!> \param grid_points Reference-cell RI-RS points r_l.
!> \param local_index_of_q Compact owner-local index of each retained q, zero for omitted points.
!> \param Z_lP_q Gaussian RI-RS coefficients at the retained q points.
!> \param Z_lP_zero ...
!> \param correction Optional contribution to the Gaussian fit, excluding the separate charge head
! **************************************************************************************************
   SUBROUTINE compute_Z_lP_q(ri_rs_kp, grid_points, local_index_of_q, &
                             Z_lP_q, Z_lP_zero, correction)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: grid_points
      INTEGER, INTENT(IN)                                :: local_index_of_q(:)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: Z_lP_q(:, :, :), Z_lP_zero(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: correction(:, :, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_Z_lP_q'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: charge_lq(:, :)
      INTEGER                                            :: d_timer, first_l, handle, head_count, &
                                                            head_first, last_l, n_grid, n_regular
      INTEGER, ALLOCATABLE                               :: cells_R_D_llp(:, :), cells_R_d_lP(:, :)
      REAL(KIND=dp)                                      :: d_build_time, elapsed, start_time
      REAL(KIND=dp), ALLOCATABLE                         :: D_gamma(:, :, :), D_llp_R(:, :, :), &
                                                            d_lP_R(:, :, :), qpoints_head(:, :), &
                                                            qpoints_scf(:, :)

      CALL timeset(routineN, handle)

      start_time = m_walltime()
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A)') &
            "RI-RS: Compute Z_lP(k); required: D_ll'^R and d_lP^R"
      END IF

      n_grid = ri_rs_kp%ri_rs%n_grid_points
      CPASSERT(n_grid > 0)
      CPASSERT(SIZE(grid_points, 2) == n_grid)
      CPASSERT(ri_rs_kp%nkp > 0)

      ! Each rank owns the same (l,l') rectangle for all retained translations.
      CALL rows_of_rank(n_grid, ri_rs_kp%ri_rs%para_env%mepos, ri_rs_kp%ri_rs%para_env%num_pe, &
                        first_l, &
                        last_l)
      d_build_time = m_walltime()
      CALL timeset('build_D_llp_R_full', d_timer)
      CALL build_D_llp_R(ri_rs_kp, grid_points, first_l, last_l, cells_R_D_llp, D_llp_R, D_gamma)
      d_build_time = m_walltime() - d_build_time
      CALL ri_rs_kp%ri_rs%para_env%max(d_build_time)
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F10.2,A)') "RI-RS D construction, Exec. time:", &
            d_build_time, " s"
         FLUSH (ri_rs_kp%ri_rs%unit_nr)
      END IF
      CALL timestop(d_timer)
      CALL mp_print_mem_per_rank(ri_rs_kp%ri_rs%para_env, ri_rs_kp%ri_rs%unit_nr, &
                                 "After distribution of D_ll'^R:")
      ALLOCATE (qpoints_scf(3, ri_rs_kp%nkp))
      qpoints_scf(:, :) = ri_rs_kp%qpoints%xkp(:, 1:ri_rs_kp%nkp)
      ALLOCATE (qpoints_head(3, 1), SOURCE=0.0_dp)
      CALL compute_d_lP_R(ri_rs_kp, grid_points, cells_R_d_lP, d_lP_R, qpoints_head, charge_lq, qpoints_scf)
      ! On a shifted q mesh, q = 0 is not a mesh point: d_lP(q=0), needed for the head at the
      ! Γ-point, is then the last block of d_lP_R.
      n_regular = SIZE(cells_R_d_lP, 2)
      head_first = 1
      IF (SIZE(d_lP_R, 3) > n_regular) head_first = SIZE(d_lP_R, 3)
      head_count = SIZE(d_lP_R, 3) - head_first + 1

     CALL solve_for_Z_lP_q(ri_rs_kp, cells_R_D_llp, cells_R_d_lP, D_llp_R, d_lP_R(:, :, :n_regular), first_l, last_l, qpoints_scf, &
                            local_index_of_q, Z_lP_q, distributed=.TRUE., correction=correction)
      IF (ALLOCATED(D_gamma)) THEN
         CALL solve_for_Z_lP_q(ri_rs_kp, RESHAPE([0, 0, 0], [3, 1]), cells_R_d_lP(:, :head_count), D_gamma, &
                               d_lP_R(:, :, head_first:), first_l, last_l, &
                               qpoints_head, [1], Z_lP_zero, distributed=.FALSE., charge_lq=charge_lq)
      ELSE
         CALL solve_for_Z_lP_q(ri_rs_kp, cells_R_D_llp, cells_R_d_lP(:, :head_count), D_llp_R, &
                               d_lP_R(:, :, head_first:), first_l, last_l, &
                               qpoints_head, [1], Z_lP_zero, distributed=.FALSE., charge_lq=charge_lq)
      END IF

      DEALLOCATE (cells_R_d_lP, cells_R_D_llp, D_llp_R, qpoints_scf, d_lP_R)
      DEALLOCATE (qpoints_head)

      elapsed = m_walltime() - start_time
      CALL ri_rs_kp%ri_rs%para_env%max(elapsed)
      IF (ri_rs_kp%ri_rs%unit_nr > 0) WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T69,F10.1,A)') &
         'Completed computing Z_lP(q), Exec. time:', elapsed, ' s'
      IF (ri_rs_kp%ri_rs%unit_nr > 0) FLUSH (ri_rs_kp%ri_rs%unit_nr)

      CALL timestop(handle)

   END SUBROUTINE compute_Z_lP_q

! **************************************************************************************************
!> \brief Solve the periodic RI-RS equations at the supplied momentum-transfer points.
!> At zero Tikhonov parameter the Hermitian D matrix is solved in the
!> Moore-Penrose sense, yielding the minimum-norm unregularized fit.
!> \param ri_rs_kp RI-RS k-point data
!> \param cells_R_D_llp cells R of D_llp_R, indexed (3, R)
!> \param cells_R_d_lP cells of d_lP_R, absent with rhs_q
!> \param D_llp_R D_ll'(R) of the rows l = first_l, ..., last_l of this rank
!> \param d_lP_R right-hand side in the lattice representation, absent with rhs_q
!> \param first_l first RI-RS point l of this rank
!> \param last_l last RI-RS point l of this rank
!> \param qpoints q points in reciprocal fractional coordinates, indexed (direction, q)
!> \param local_index_of_q compact local indices; zero omits a q point
!> \param Z_lP_q solution Z_lP(q), indexed (l, P, local_index_of_q)
!> \param distributed q points distributed over the ranks; otherwise every rank holds all q
!> \param charge_lq Q_l(q) of the additional charge column (first column of Z_lP_q)
!> \param rhs_q right-hand sides in place of d_lP, in the layout of Z_lP_q; then Z_lP_q holds
!>        the solution of the same regularized equations, e.g. B_lP(q) of manuscript Eq. (59)
!> \param correction Additional right-hand sides in the owner-local layout of Z_lP_q
! **************************************************************************************************
   SUBROUTINE solve_for_Z_lP_q(ri_rs_kp, cells_R_D_llp, cells_R_d_lP, D_llp_R, d_lP_R, first_l, last_l, qpoints, &
                               local_index_of_q, Z_lP_q, distributed, charge_lq, rhs_q, correction)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: cells_R_D_llp
      INTEGER, DIMENSION(:, :), INTENT(IN), OPTIONAL     :: cells_R_d_lP
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: D_llp_R(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN), OPTIONAL    :: d_lP_R(:, :, :)
      INTEGER, INTENT(IN)                                :: first_l, last_l
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: qpoints
      INTEGER, INTENT(IN)                                :: local_index_of_q(:)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: Z_lP_q(:, :, :)
      LOGICAL, INTENT(IN)                                :: distributed
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: charge_lq(:, :), rhs_q(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: correction(:, :, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'solve_for_Z_lP_q'

      COMPLEX(KIND=dp), ALLOCATABLE :: D_received(:, :, :), D_llp_batch(:, :, :), d_lP_batch(:, :, :), d_Pl_q(:, :), &
                                       send_D(:, :), send_d_lP(:, :)
      INTEGER :: backend, first, first_owner, first_slot, handle, i_buf, iq, j, last_owner, last_slot, me, n, n_batch, &
                 n_d, n_grid, n_owners, n_q, n_q_local, n_rank, n_recv, n_RI, n_RI_solve, n_rounds, n_rows, n_slots, &
                 n_threads, n_workers, next_progress, owner, rhs_first, send_rows, slot, start
      INTEGER(KIND=int_8)                                :: block_size, budget, n_local, &
                                                            solve_size
      INTEGER, ALLOCATABLE                               :: by_owner(:, :), q_batch(:), receive_counts(:), row_counts(:), &
                                                            row_offsets(:), send_counts(:), send_offsets(:)
      REAL(KIND=dp)                                      :: progress_start

      CALL timeset(routineN, handle)

      n_grid = ri_rs_kp%ri_rs%n_grid_points
      n_RI = ri_rs_kp%n_RI
      n_RI_solve = n_RI
      IF (PRESENT(charge_lq)) THEN
         IF (ri_rs_kp%ri_rs%ri_metric%potential_type /= do_potential_short) THEN
            CPABORT('Unsupported RI metric')
         END IF
         n_RI_solve = n_RI + 1
      END IF
      IF (PRESENT(rhs_q)) n_RI_solve = SIZE(rhs_q, 2)
      n_q = SIZE(qpoints, 2)
      n_rank = ri_rs_kp%ri_rs%para_env%num_pe
      CPASSERT(SIZE(local_index_of_q) == n_q)
      backend = MERGE(ri_rs_kp%kpoints%rskp_transform, rskp_backend_gemm, distributed)

      ! Group q points by their compact local index. Each column is one parallel solve
      ! round, with at most one q per owner. The separate Gamma head belongs to rank zero.
      me = ri_rs_kp%ri_rs%para_env%mepos + 1
      n_rows = last_l - first_l + 1
      n_slots = MAX(0, MAXVAL(local_index_of_q))
      ALLOCATE (by_owner(n_rank, n_slots), SOURCE=0)
      DO iq = 1, n_q
         IF (local_index_of_q(iq) == 0) CYCLE
         owner = MODULO(iq - 1 + MERGE(1, 0, distributed), n_rank) + 1
         by_owner(owner, local_index_of_q(iq)) = iq
      END DO
      n_q_local = COUNT(by_owner(me, :) > 0)
      ALLOCATE (Z_lP_q(n_grid, n_RI_solve, MERGE(n_q_local, n_q, distributed)))
      IF (.NOT. distributed) Z_lP_q = z_zero

      ! Agree on the batch size before any exchanges. Allow 16 MiB per extra thread,
      ! up to 192 MiB per rank. A single q may exceed this budget.
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      IF (n_rank > 1) CALL ri_rs_kp%ri_rs%para_env%min(n_threads)
      budget = q_batch_elements + MIN(n_threads - 1, 8)*(q_batch_elements/4)

      ! A single rank transforms d directly into Z and solves D in place.
      n_d = MERGE(0, n_RI, PRESENT(rhs_q) .OR. n_rank == 1)
      IF (INT(n_grid, int_8)*MAX(n_grid, n_d) > HUGE(0)) THEN
         CPABORT('RI-RS q matrix exceeds the MPI integer range')
      END IF
      block_size = INT((n_grid - 1)/n_rank + 1, int_8)*(INT(n_grid, int_8) + n_d)
      n_batch = MAX(1, INT(budget/MAX(1_int_8, block_size)))
      n_owners = MIN(n_rank, n_batch)
      n_rounds = MAX(1, n_batch/n_rank)
      IF (n_rounds > n_threads) n_rounds = (n_rounds/n_threads)*n_threads
      n_batch = MIN(COUNT(local_index_of_q > 0), n_owners*n_rounds)
      ALLOCATE (D_llp_batch(n_rows, n_grid, n_batch), q_batch(n_batch))

      ! Bound the number of assembled matrices and projected right-hand sides.
      n_recv = MERGE(n_grid, 0, n_rank > 1 .AND. n_q_local > 0)
      solve_size = INT(n_grid, int_8)*n_recv
      IF (ri_rs_kp%ri_rs%tikhonov <= 0.0_dp) solve_size = solve_size + INT(n_grid, int_8)*n_RI_solve
      n_workers = MAX(1, MIN(n_threads, n_rounds, n_q_local, INT(q_batch_elements/MAX(1_int_8, solve_size))))
      ALLOCATE (D_received(n_grid, n_recv, n_workers))
      rhs_first = 1 + MERGE(1, 0, PRESENT(charge_lq))
      send_rows = MERGE(n_rows*MIN(n_owners, n_batch), 0, n_rank > 1)
      ALLOCATE (d_lP_batch(n_rows, n_d, n_batch), d_Pl_q(n_d, n_recv), &
                send_D(n_grid, send_rows), send_d_lP(n_d, send_rows), send_counts(n_rank), send_offsets(n_rank), &
                receive_counts(n_rank), row_counts(n_rank), row_offsets(n_rank))
      DO owner = 1, n_rank
         CALL rows_of_rank(n_grid, owner - 1, n_rank, first, n_rows=row_counts(owner))
         row_offsets(owner) = first - 1
      END DO

      progress_start = m_walltime()
      next_progress = 1
      n_local = INT(n_q_local, int_8)
      DO first_slot = 1, n_slots, n_rounds
         last_slot = MIN(first_slot + n_rounds - 1, n_slots)
         DO first_owner = 1, n_rank, n_owners
            last_owner = MIN(first_owner + n_owners - 1, n_rank)
            ASSOCIATE (indices => by_owner(first_owner:last_owner, first_slot:last_slot))
               n = COUNT(indices > 0)
               q_batch(:n) = PACK(indices, indices > 0)
            END ASSOCIATE
            IF (n_rank == 1) THEN
               CALL transform_batch(q_batch(:n), Z_lP_q(:, rhs_first:, first_slot:last_slot))
               CALL solve_batch(D_llp_batch, first_slot, last_slot)
               CYCLE
            ELSE IF (n > 0) THEN
               CALL transform_batch(q_batch(:n), d_lP_batch(:, :, :n))
            END IF

            ! Walk the packed q points in the same order to recover the send displacements.
            j = 0
            DO slot = first_slot, last_slot
               i_buf = MOD(slot - first_slot, n_workers) + 1
               IF (n > 0) THEN
                  start = j + 1
                  send_counts(:) = 0
                  send_offsets(:) = 0
                  DO owner = first_owner, last_owner
                     IF (by_owner(owner, slot) == 0) CYCLE
                     j = j + 1
                     send_counts(owner) = n_rows
                     send_offsets(owner) = (j - start)*n_rows
                  END DO
                  receive_counts(:) = 0
                  IF (me >= first_owner .AND. me <= last_owner .AND. by_owner(me, slot) > 0) receive_counts(:) = row_counts
                  CALL gather_rows(D_llp_batch(:, :, start:j), send_D, D_received(:, :, i_buf))
                  IF (.NOT. PRESENT(rhs_q)) CALL gather_rows(d_lP_batch(:, :, start:j), send_d_lP, d_Pl_q)
               END IF
               ! Solve only complete matrices. Flush the last partial group on each owner.
               IF (last_owner < n_rank .OR. by_owner(me, slot) == 0) CYCLE
               IF (.NOT. PRESENT(rhs_q)) Z_lP_q(:, rhs_first:, slot) = TRANSPOSE(d_Pl_q)
               IF (i_buf == n_workers .OR. slot == MIN(last_slot, n_q_local)) THEN
                  CALL solve_batch(D_received, slot - i_buf + 1, slot)
               END IF
            END DO
         END DO
      END DO
      IF (.NOT. distributed) CALL ri_rs_kp%ri_rs%para_env%sum(Z_lP_q)
      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Transform local rows of D and, unless supplied, the right-hand sides.
!> \param indices Global q indices in solve order
!> \param rhs Transformed d, stored directly in Z for a single rank
! **************************************************************************************************
      SUBROUTINE transform_batch(indices, rhs)
         INTEGER, INTENT(IN)                                :: indices(:)
         COMPLEX(KIND=dp), INTENT(OUT)                      :: rhs(:, :, :)

         INTEGER                                            :: d_timer

         CALL timeset('ri_rs_D_R_to_q', d_timer)
         CALL cell_to_k_transform(D_llp_R, cells_R_D_llp, -qpoints(:, indices), &
                                  ri_rs_kp%kpoints%nkp_grid, D_llp_batch(:, :, :SIZE(indices)), backend)
         CALL timestop(d_timer)
         IF (PRESENT(rhs_q)) RETURN
         CALL timeset('ri_rs_d_lP_R_to_q', d_timer)
         CALL cell_to_k_transform(d_lP_R, cells_R_d_lP, qpoints(:, indices), &
                                  ri_rs_kp%kpoints%nkp_grid, rhs, backend)
         CALL timestop(d_timer)
      END SUBROUTINE transform_batch

! **************************************************************************************************
!> \brief Transpose local row blocks so each owner receives contiguous columns in grid order.
!> \param batch Local rows of the q points in this round
!> \param sent Send buffer
!> \param matrix Matrix on its owner
! **************************************************************************************************
      SUBROUTINE gather_rows(batch, sent, matrix)
         COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: batch(:, :, :)
         COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT)          :: sent(:, :)
         COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: matrix(:, :)

         INTEGER                                            :: k, width

         width = SIZE(batch, 2)
         DO k = 1, SIZE(batch, 3)
            sent(:, (k - 1)*n_rows + 1:k*n_rows) = TRANSPOSE(batch(:, :, k))
         END DO
         CALL ri_rs_kp%ri_rs%para_env%alltoall(sent, send_counts*width, send_offsets*width, &
                                               matrix, receive_counts*width, row_offsets*width)
      END SUBROUTINE gather_rows

! **************************************************************************************************
!> \brief Solve independent systems in place after all required MPI exchanges.
!> \param matrices Complete D matrices starting at the first local slot
!> \param first_q First local slot
!> \param last_q Last local slot
! **************************************************************************************************
      SUBROUTINE solve_batch(matrices, first_q, last_q)
         COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: matrices(:, :, :)
         INTEGER, INTENT(IN)                                :: first_q, last_q

         INTEGER                                            :: i, workers

         workers = MIN(n_workers, last_q - first_q + 1)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) IF(workers > 1) NUM_THREADS(workers) &
         !$OMP SHARED(first_q, last_q, matrices, by_owner, me, Z_lP_q) PRIVATE(i)
         DO i = first_q, last_q
            CALL solve_q(by_owner(me, i), matrices(:, :, i - first_q + 1), Z_lP_q(:, :, i))
         END DO
         !$OMP END PARALLEL DO
         IF (me == 1 .AND. n_local > 1) THEN
            CALL write_ri_rs_progress(ri_rs_kp%ri_rs%unit_nr, 'Z_lP(q) q-point', &
                                      INT(last_q, int_8), n_local, next_progress, progress_start)
         END IF
      END SUBROUTINE solve_batch

! **************************************************************************************************
!> \brief Solve the regularized or unregularized fit on the owner of one q point.
!> \param iq Global q index
!> \param D_llp_q Local transform or transposed assembled matrix, overwritten by the solve
!> \param d_lP_q Right-hand side, overwritten by the solution
! **************************************************************************************************
      SUBROUTINE solve_q(iq, D_llp_q, d_lP_q)
         INTEGER, INTENT(IN)                                :: iq
         COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: D_llp_q(:, :), d_lP_q(:, :)

         COMPLEX(KIND=dp)                                   :: phase
         INTEGER                                            :: info, l, lp
         LOGICAL, ALLOCATABLE                               :: active_grid_point(:)
         REAL(KIND=dp)                                      :: cut_factor
         REAL(KIND=dp), ALLOCATABLE                         :: scale(:)

         ALLOCATE (SCALE(n_grid), active_grid_point(n_grid))
         IF (PRESENT(rhs_q)) d_lP_q(:, :) = rhs_q(:, :, local_index_of_q(iq))
         IF (PRESENT(correction)) d_lP_q(:, :) = d_lP_q + correction(:, :, local_index_of_q(iq))
         IF (PRESENT(charge_lq)) THEN
            ! The scalar head of the Γ-point correction is separate. Keep all Gaussian RI functions.
            d_lP_q(:, 1) = Z_lP_charge_column_prefactor(ri_rs_kp)*charge_lq(:, iq)
         END IF

         ! Each nonzero representative carries weight two; its adjoint supplies the omitted -R.
         ! Only the MPI gather transposes D. For local rows use Hermitian(D^T) = conjg(Hermitian(D)).
         DO lp = 1, n_grid
            DO l = 1, lp
               phase = 0.5_dp*(D_llp_q(l, lp) + CONJG(D_llp_q(lp, l)))
               IF (n_rank == 1) phase = CONJG(phase)
               D_llp_q(l, lp) = phase
               D_llp_q(lp, l) = CONJG(phase)
            END DO
         END DO

         DO l = 1, n_grid
            SCALE(l) = SQRT(MAX(REAL(D_llp_q(l, l), KIND=dp), TINY(1.0_dp)))
         END DO
         ! d_lP by quadrature is accurate to EPS_FILTER, the analytic d_lP to machine precision.
         cut_factor = SQRT(EPSILON(1.0_dp))
         IF (ri_rs_kp%ri_rs%d_lP_by_quadrature) cut_factor = SQRT(MAX(ri_rs_kp%eps_filter, EPSILON(1.0_dp)))
         active_grid_point(:) = scale > cut_factor*MAXVAL(scale)
         IF (.NOT. ANY(active_grid_point)) THEN
            CPABORT("Periodic RI-RS D(q) has no active grid points")
         END IF

         ! Form D'_ll'(q) = D_ll'(q)/(s_l s_l') + η δ_ll'.
         DO lp = 1, n_grid
            DO l = 1, n_grid
               IF (active_grid_point(l) .AND. active_grid_point(lp)) THEN
                  D_llp_q(l, lp) = D_llp_q(l, lp)/(SCALE(l)*SCALE(lp))
               ELSE
                  D_llp_q(l, lp) = z_zero
               END IF
            END DO
         END DO
         DO l = 1, n_grid
            D_llp_q(l, l) = D_llp_q(l, l) + ri_rs_kp%ri_rs%tikhonov*z_one
            IF (active_grid_point(l)) THEN
               d_lP_q(l, :) = d_lP_q(l, :)/SCALE(l)
            ELSE
               d_lP_q(l, :) = z_zero
               SCALE(l) = 1.0_dp
            END IF
         END DO

         IF (ri_rs_kp%ri_rs%tikhonov <= 0.0_dp) THEN
            CALL solve_unregularized_D_llp(D_llp_q, d_lP_q)
         ELSE
            CALL zpotrf('L', n_grid, D_llp_q, n_grid, info)
            IF (info == 0) CALL zpotrs('L', n_grid, n_RI_solve, D_llp_q, n_grid, d_lP_q, n_grid, info)
            IF (info /= 0) CPABORT("Periodic RI-RS regularized solve failed")
         END IF

         DO l = 1, n_grid
            d_lP_q(l, :) = d_lP_q(l, :)/SCALE(l)
         END DO
      END SUBROUTINE solve_q

   END SUBROUTINE solve_for_Z_lP_q

! **************************************************************************************************
!> \brief Prefactor π/(ω_RI² √Ω) of the first column of Z_lP(q=0), with the q = 0 component π/ω_RI²
!>        of the RI metric erfc(ω_RI r)/r. Divided by it, this column of the solution Z_lP holds the
!>        charges Q_l of the grid points,
!>
!>          Σ_l Q_l ϕ_μ(k,r_l)* ϕ_ν(k,r_l) ≈ S_μν(k).
!>
!>        Ω is the cell volume, for a slab the layer area, independent of the vacuum.
!> \param ri_rs_kp RI metric and cell
!> \return prefactor
! **************************************************************************************************
   FUNCTION Z_lP_charge_column_prefactor(ri_rs_kp) RESULT(prefactor)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      REAL(KIND=dp)                                      :: prefactor

      REAL(KIND=dp)                                      :: volume

      ASSOCIATE (cell => ri_rs_kp%ri_rs%cell)
         volume = cell%deth
         IF (COUNT(cell%perd == 1) == 2) volume = periodic_area_2d(cell)
      END ASSOCIATE
      CPASSERT(volume > 0.0_dp)
      prefactor = pi/ri_rs_kp%ri_rs%ri_metric%omega**2/SQRT(volume)

   END FUNCTION Z_lP_charge_column_prefactor

! **************************************************************************************************
!> \brief Solve a possibly rank-deficient Hermitian D matrix without Tikhonov regularization.
!> Only eigenvalues indistinguishable from zero at matrix-roundoff precision
!> are excluded from the Moore-Penrose inverse.
!> \param D_llp_q ...
!> \param rhs ...
! **************************************************************************************************
   SUBROUTINE solve_unregularized_D_llp(D_llp_q, rhs)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: D_llp_q, rhs

      COMPLEX(KIND=dp), ALLOCATABLE                      :: projected_rhs(:, :), work(:)
      INTEGER                                            :: ieigenvalue, info, ngrid
      REAL(KIND=dp)                                      :: rank_tolerance
      REAL(KIND=dp), ALLOCATABLE                         :: eigenvalues(:), rwork(:)

      ngrid = SIZE(D_llp_q, 1)
      CPASSERT(ngrid > 0)
      CPASSERT(SIZE(D_llp_q, 2) == ngrid)
      CPASSERT(SIZE(rhs, 1) == ngrid)
      ALLOCATE (eigenvalues(ngrid), rwork(MAX(1, 3*ngrid - 2)), &
                work(MAX(1, 2*ngrid - 1)), projected_rhs(ngrid, SIZE(rhs, 2)))
      CALL zheev('V', 'L', ngrid, D_llp_q, ngrid, eigenvalues, work, SIZE(work), rwork, info)
      IF (info /= 0) CPABORT('Unregularized periodic RI-RS eigensolver failed')
      rank_tolerance = EPSILON(1.0_dp)*REAL(ngrid, dp)*MAXVAL(ABS(eigenvalues))
      IF (.NOT. ANY(eigenvalues > rank_tolerance)) THEN
         CPABORT('Unregularized RI-RS D matrix has zero numerical rank')
      END IF

      CALL zgemm('C', 'N', ngrid, SIZE(rhs, 2), ngrid, z_one, D_llp_q, ngrid, &
                 rhs, ngrid, z_zero, projected_rhs, ngrid)
      DO ieigenvalue = 1, ngrid
         IF (eigenvalues(ieigenvalue) > rank_tolerance) THEN
            projected_rhs(ieigenvalue, :) = &
               projected_rhs(ieigenvalue, :)/eigenvalues(ieigenvalue)
         ELSE
            projected_rhs(ieigenvalue, :) = z_zero
         END IF
      END DO
      CALL zgemm('N', 'N', ngrid, SIZE(rhs, 2), ngrid, z_one, D_llp_q, ngrid, &
                 projected_rhs, ngrid, z_zero, rhs, ngrid)

   END SUBROUTINE solve_unregularized_D_llp

! **************************************************************************************************
!> \brief Build D on one representative of each pair of translations A and -A.
!> The active translations are differences of AO images with nonzero values on the grid.
!> They are independent of the d_lP cutoff. On a coarse q mesh, fold the completed blocks further.
!> \param ri_rs_kp RI-RS k-point data.
!> \param grid_points Reference-cell RI-RS points.
!> \param first_l First grid point owned by this rank.
!> \param last_l Last grid point owned by this rank.
!> \param cells_R_D_llp Translation representatives used by the Fourier transform.
!> \param D_llp_R Local grid rows of the weighted D blocks.
!> \param D_gamma Unsigned sum for the Γ-point solve when using mesh blocks.
! **************************************************************************************************
   SUBROUTINE build_D_llp_R(ri_rs_kp, grid_points, first_l, last_l, cells_R_D_llp, D_llp_R, D_gamma)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), INTENT(IN)                               :: grid_points(:, :)
      INTEGER, INTENT(IN)                                :: first_l, last_l
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: cells_R_D_llp(:, :)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: D_llp_R(:, :, :), D_gamma(:, :, :)

      INTEGER                                            :: cell_index(3), extent(3), i_R, &
                                                            i_R_prime, n_active, n_half, n_rows
      INTEGER, ALLOCATABLE                               :: cell_to_index(:, :, :), cells_work(:, :)
      REAL(dp)                                           :: block_mib
      REAL(dp), ALLOCATABLE                              :: phi(:, :)
      TYPE(ao_cell_type), ALLOCATABLE                    :: active_cells(:)
      TYPE(ri_rs_translation_map_type)                   :: map

      ALLOCATE (active_cells(SIZE(ri_rs_kp%ao_image_cells, 2)))
      ALLOCATE (phi(ri_rs_kp%ri_rs%n_grid_points, ri_rs_kp%n_ao))
      n_active = 0
      ! Keep the owned rows from the full-grid activity test for the contractions below.
      DO i_R = 1, SIZE(ri_rs_kp%ao_image_cells, 2)
         CALL ao_image_values_on_grid(ri_rs_kp, grid_points, i_R, phi)
         IF (.NOT. ANY(ABS(phi) > 0.0_dp)) CYCLE
         n_active = n_active + 1
         active_cells(n_active)%index = i_R
         ALLOCATE (active_cells(n_active)%phi_local, SOURCE=phi(first_l:last_l, :))
      END DO
      DEALLOCATE (phi)
      CPASSERT(n_active > 0)

      extent = MAXVAL(ri_rs_kp%ao_image_cells(:, active_cells(:n_active)%index), DIM=2) - &
               MINVAL(ri_rs_kp%ao_image_cells(:, active_cells(:n_active)%index), DIM=2)
      ALLOCATE (cell_to_index(-extent(1):extent(1), -extent(2):extent(2), -extent(3):extent(3)), SOURCE=0)
      ALLOCATE (cells_work(3, MIN(SIZE(cell_to_index, KIND=int_8), INT(n_active, int_8)**2)))
      n_half = 0
      DO i_R = 1, n_active
         DO i_R_prime = 1, n_active
            cell_index = ri_rs_kp%ao_image_cells(:, active_cells(i_R)%index) - &
                         ri_rs_kp%ao_image_cells(:, active_cells(i_R_prime)%index)
            IF (cell_to_index(cell_index(1), cell_index(2), cell_index(3)) /= 0) CYCLE
            n_half = n_half + 1
            ! Keep this orientation for all image pairs with the same difference.
            cell_to_index(-cell_index(1), -cell_index(2), -cell_index(3)) = -n_half
            cell_to_index(cell_index(1), cell_index(2), cell_index(3)) = n_half
            cells_work(:, n_half) = cell_index
         END DO
      END DO

      CALL map_cells_under_lattice_translations(cells_work(:, :n_half), map, ri_rs_kp%kpoints%nkp_grid, &
                                                ri_rs_kp%qpoints%xkp(:, :ri_rs_kp%nkp))
      n_rows = last_l - first_l + 1
      IF (ALLOCATED(map%cells)) THEN
         CALL MOVE_ALLOC(map%cells, cells_R_D_llp)
         ALLOCATE (D_gamma(n_rows, SIZE(grid_points, 2), 1), SOURCE=0.0_dp)
      ELSE
         ALLOCATE (cells_R_D_llp, SOURCE=cells_work(:, :n_half))
      END IF
      DEALLOCATE (cells_work)
      ALLOCATE (D_llp_R(n_rows, SIZE(grid_points, 2), SIZE(cells_R_D_llp, 2)))
      IF (ri_rs_kp%ri_rs%unit_nr > 0) THEN
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,I9)') "RI-RS D_ll'^R cells R:", &
            2_int_8*n_half - 1
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T72,I9)') "RI-RS D transpose-unique translations:", &
            n_half
         IF (ALLOCATED(D_gamma)) WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,I0,A,I0,A)') &
            "RI-RS D translations: ", n_half, " folded into ", SIZE(cells_R_D_llp, 2), " mesh blocks and one Gamma block"
         block_mib = REAL(STORAGE_SIZE(0.0_dp)/8, dp)*n_rows*SIZE(grid_points, 2)/1024.0_dp**2
         WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,F10.2,A,F10.2)') &
            "D storage on rank 0 [MiB], explicit / folded: ", &
            block_mib*(2_int_8*n_half - 1), " / ", block_mib*(SIZE(cells_R_D_llp, 2) + MERGE(1, 0, ALLOCATED(D_gamma)))
         FLUSH (ri_rs_kp%ri_rs%unit_nr)
      END IF
      CALL compute_D_llp(ri_rs_kp, grid_points, cell_to_index, active_cells(:n_active), map%slot, D_llp_R, D_gamma)
   END SUBROUTINE build_D_llp_R

! **************************************************************************************************
!> \brief Accumulate the AO image pairs of each retained translation, then square elementwise.
!> \param ri_rs_kp RI-RS k-point data.
!> \param grid_points Reference-cell RI-RS points.
!> \param cell_to_index Positive for the retained orientation, negative for its transpose.
!> \param active_cells Active image cells and their local AO rows.
!> \param slot Signed mesh slot of each representative, or its explicit index.
!> \param D_llp_R Local rows of D, with weight two for nonzero translations before mesh folding.
!> \param D_gamma Unsigned sum for the Γ-point solve when using mesh blocks.
! **************************************************************************************************
   SUBROUTINE compute_D_llp(ri_rs_kp, grid_points, cell_to_index, active_cells, slot, D_llp_R, D_gamma)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), INTENT(IN)                               :: grid_points(:, :)
      INTEGER, ALLOCATABLE, INTENT(IN)                   :: cell_to_index(:, :, :)
      TYPE(ao_cell_type), INTENT(IN), TARGET             :: active_cells(:)
      INTEGER, INTENT(IN)                                :: slot(:)
      REAL(dp), CONTIGUOUS, INTENT(OUT), TARGET          :: D_llp_R(:, :, :)
      REAL(dp), ALLOCATABLE, INTENT(INOUT)               :: D_gamma(:, :, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_D_llp'
      INTEGER(int_8), PARAMETER :: work_elements = 64_int_8*1024**2/8
      INTEGER, PARAMETER                                 :: max_images = 32, &
                                                            panel_elements = 1024**2/8

      INTEGER :: batch_size, bin, block_first, block_last, cell_A(3), col, col_tile, first, first_ao, first_image, &
                 handle, height, i, i_A, i_R, image_offset, j, j_R, last, last_ao, n_active, n_cols, n_grid, n_images, n_panels, &
            n_rows, n_tiles, next_progress, nr, resident_width, rhs, row, row_end, row_tile, tile, width, worker_count, worker_index
      INTEGER(int_8)                                     :: block_elements, n_done, n_total
      INTEGER, ALLOCATABLE                               :: partner(:, :), span(:, :, :)
      LOGICAL                                            :: local_grid
      REAL(dp)                                           :: progress_start, weight
      REAL(dp), ALLOCATABLE, TARGET                      :: phi(:, :, :), work(:, :, :)
      REAL(dp), CONTIGUOUS, POINTER                      :: blocks(:, :, :)
      TYPE(local_dmatrix)                                :: translations(SIZE(slot))
      TYPE(local_dmatrix), ALLOCATABLE                   :: images(:)
      TYPE(local_gemm_pool_type)                         :: image_pool

      CALL timeset(routineN, handle)
      n_rows = SIZE(D_llp_R, 1)
      IF (n_rows == 0) THEN
         CALL timestop(handle)
         RETURN
      END IF
      n_grid = SIZE(grid_points, 2)
      n_active = SIZE(active_cells)
      local_grid = n_rows == n_grid
      height = n_rows
      width = n_grid
      IF (ALLOCATED(D_gamma)) THEN
         ! Limit host BLAS scratch to 64 MiB and at most the size of the active AO images.
         ! Square tiles let a rank owning the whole grid reuse each AO panel on both sides.
         block_elements = MIN(work_elements, INT(n_grid, int_8)*ri_rs_kp%n_ao*n_active)/SIZE(slot)
         IF (local_grid) THEN
            height = MIN(n_rows, MAX(1, INT(SQRT(REAL(block_elements, dp)))))
            ! Use multiples of 32 for large BLAS tiles and leave small grids intact.
            IF (height >= 64 .AND. height < n_rows) height = (height/32)*32
            width = height
         ELSE
            width = MIN(n_grid, MAX(1, INT(block_elements/n_rows)))
         END IF
      END IF
      progress_start = m_walltime()
      next_progress = 1
      n_done = 0_int_8
      worker_count = 1
!$    worker_count = omp_get_max_threads()
      ! Budget 1 MiB per batch for partner indices and any nonlocal AO panels.
      block_elements = SIZE(slot)
      IF (.NOT. local_grid) block_elements = block_elements + INT(width, int_8)*ri_rs_kp%n_ao
      batch_size = MIN(n_active, MAX(1, INT(panel_elements/block_elements)))
      resident_width = width
      IF (.NOT. local_grid) THEN
         batch_size = MIN(batch_size, max_images)
         ! Amortize device transfers and GEMM launches over as many columns as fit
         ! in the same panel budget. Local grids need matching row and column tiles.
         resident_width = MIN(n_grid, MAX(width, (panel_elements/batch_size - SIZE(slot))/ri_rs_kp%n_ao))
      END IF
      resident_width = INT(MAX(1_int_8, MIN(INT(resident_width, int_8), work_elements/(INT(height, int_8)*SIZE(slot)))))
      n_panels = MERGE(0, batch_size, local_grid)
      CALL prepare_matrices(image_pool, worker_count, ri_rs_kp%ri_rs%para_env%num_pe, &
                            [INT(n_rows, int_8)*ri_rs_kp%n_ao, INT(resident_width, int_8)*ri_rs_kp%n_ao, &
                             INT(height, int_8)*resident_width], [n_active, n_panels, SIZE(slot)], &
                            width=width, resident_width=resident_width)
      n_cols = (n_grid - 1)/width + 1
      n_tiles = (n_rows - 1)/height + 1
      n_total = INT(n_active, int_8)*(n_active + 1_int_8)/2*n_cols*n_tiles
      ALLOCATE (partner(batch_size, SIZE(slot)), images(n_active + n_panels), span(2, n_tiles, n_active + n_panels))
      DO i = 1, n_active
         DO row_tile = 1, n_tiles
            row = 1 + (row_tile - 1)*height
            span(:, row_tile, i) = ao_span(active_cells(i)%phi_local(row:MIN(row + height - 1, n_rows), :))
         END DO
         CALL images(i)%create(image_pool, active_cells(i)%phi_local)
         IF (ANY(span(2, :, i) > 0)) CALL images(i)%upload(active_cells(i)%phi_local)
      END DO
      blocks => D_llp_R
      IF (ALLOCATED(D_gamma)) THEN
         ALLOCATE (work(height, width, SIZE(slot)))
         blocks => work
      END IF
      DO tile = 0, n_cols*n_tiles - 1
         row_tile = tile/n_cols + 1
         row = 1 + (row_tile - 1)*height
         row_end = MIN(row + height - 1, n_rows)
         nr = row_end - row + 1
         first = 1 + MOD(tile, n_cols)*width
         col = MERGE(first, 1, local_grid)
         col_tile = (col - 1)/height + 1
         last = MIN(first + width - 1, n_grid)
         block_first = MERGE(1, first, ALLOCATED(D_gamma))
         block_last = block_first + (last - first)
         !$OMP PARALLEL DO DEFAULT(NONE) SHARED(blocks, block_first, block_last) SCHEDULE(STATIC)
         DO i_A = 1, SIZE(blocks, 3)
            blocks(:, block_first:block_last, i_A) = 0.0_dp
         END DO
         !$OMP END PARALLEL DO
         ALLOCATE (phi(last - first + 1, ri_rs_kp%n_ao, n_panels))
         DO j = 1, n_panels
            CALL images(n_active + j)%create(image_pool, phi(:, :, j))
         END DO
         DO i_A = 1, SIZE(slot)
            CALL translations(i_A)%create(image_pool, blocks(:, block_first:block_last, i_A))
            CALL translations(i_A)%upload(blocks(:, block_first:block_last, i_A))
         END DO
         ! At fixed j only one image i contributes to a translation. Group these pairs by
         ! translation so a single worker can accumulate a batch in the original j order.
         DO first_image = 1, n_active, batch_size
            n_images = MIN(batch_size, n_active - first_image + 1)
            ! The right operand is a local image or a panel appended after the local images.
            image_offset = MERGE(first_image - 1, n_active, local_grid)
            partner(:, :) = 0
            DO j = 1, n_images
               j_R = active_cells(first_image + j - 1)%index
               IF (.NOT. local_grid) THEN
                  CALL ao_image_values_on_grid(ri_rs_kp, grid_points(:, first:last), j_R, phi(:, :, j))
                  span(:, 1, n_active + j) = ao_span(phi(:, :, j))
                  IF (span(2, 1, n_active + j) > 0) CALL images(n_active + j)%upload(phi(:, :, j))
               END IF
               DO i = 1, n_active
                  i_R = active_cells(i)%index
                  cell_A = ri_rs_kp%ao_image_cells(:, i_R) - ri_rs_kp%ao_image_cells(:, j_R)
                  i_A = cell_to_index(cell_A(1), cell_A(2), cell_A(3))
                  IF (i_A < 0) CYCLE
                  n_done = n_done + 1
                  partner(j, i_A) = i
               END DO
            END DO
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC, 4) &
            !$OMP SHARED(row, nr, row_tile, col, col_tile, first, last, span, n_images, partner, image_offset, &
            !$OMP        image_pool, images, translations) &
            !$OMP PRIVATE(i, j, rhs, worker_index, first_ao, last_ao)
            DO i_A = 1, SIZE(translations)
               worker_index = 1
!$             worker_index = omp_get_thread_num() + 1
               DO j = 1, n_images
                  i = partner(j, i_A)
                  IF (i == 0) CYCLE
                  rhs = image_offset + j
                  first_ao = MAX(1, span(1, row_tile, i), span(1, col_tile, rhs))
                  last_ao = MIN(span(2, row_tile, i), span(2, col_tile, rhs))
                  IF (first_ao > last_ao) CYCLE
                  CALL image_pool%worker(worker_index)%gemm('N', 'T', nr, last - first + 1, last_ao - first_ao + 1, &
                                                            1.0_dp, images(i), images(rhs), 1.0_dp, translations(i_A), &
                                                            factor_row=row, multiplier_row=col, &
                                                            factor_col=first_ao, multiplier_col=first_ao)
               END DO
            END DO
            !$OMP END PARALLEL DO
            CALL write_ri_rs_progress(ri_rs_kp%ri_rs%unit_nr, "D_ll'^R Cell-image pairs", &
                                      n_done, n_total, next_progress, progress_start)
         END DO
         DO j = 1, n_panels
            CALL images(n_active + j)%free()
         END DO
         DEALLOCATE (phi)
         DO i_A = 1, SIZE(slot)
            CALL translations(i_A)%download(blocks(:, block_first:block_last, i_A))
            CALL translations(i_A)%free()
         END DO
         ! A column has a single writer for both the signed mesh sum and the unsigned Gamma sum.
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) PRIVATE(i_A, i, bin, weight) &
         !$OMP SHARED(first, last, row, row_end, nr, block_first, blocks, work, slot, cell_to_index, D_llp_R, D_gamma)
         DO j = first, last
            i = block_first + (j - first)
            IF (ALLOCATED(D_gamma)) D_llp_R(row:row_end, j, :) = 0.0_dp
            DO i_A = 1, SIZE(slot)
               weight = MERGE(1.0_dp, 2.0_dp, i_A == cell_to_index(0, 0, 0))
               blocks(:, i, i_A) = weight*(blocks(:, i, i_A)**2)
               IF (.NOT. ALLOCATED(D_gamma)) CYCLE
               bin = ABS(slot(i_A))
               D_llp_R(row:row_end, j, bin) = D_llp_R(row:row_end, j, bin) + &
                                              REAL(SIGN(1, slot(i_A)), dp)*work(:nr, i, i_A)
               D_gamma(row:row_end, j, 1) = D_gamma(row:row_end, j, 1) + work(:nr, i, i_A)
            END DO
         END DO
         !$OMP END PARALLEL DO
      END DO
      DO i = 1, n_active
         CALL images(i)%free()
      END DO
      CALL image_pool%release()
      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief First and last AO columns with nonzero values on this grid panel.
!> \param values AO values at the grid points.
!> \return Inclusive range, or two zeros for an empty panel.
! **************************************************************************************************
      PURE FUNCTION ao_span(values) RESULT(span)
         REAL(dp), INTENT(IN)                               :: values(:, :)
         INTEGER                                            :: span(2)

         LOGICAL                                            :: active(SIZE(values, 2))

         active = ANY(values /= 0.0_dp, DIM=1)
         span = [FINDLOC(active, .TRUE., DIM=1), FINDLOC(active, .TRUE., DIM=1, BACK=.TRUE.)]
      END FUNCTION ao_span
   END SUBROUTINE compute_D_llp

! **************************************************************************************************
!> \brief Solve the adjoint RI-RS equations, manuscript Eq. (59),
!>
!>          Σ_l' D_ll'(q) B_l'P(q) = R_lP(q),
!>
!>        with the regularized D(q) of compute_Z_lP_q, on the q points of the SCF mesh in the
!>        layout of Z_lP_q (local_index_of_q), and, on shifted q meshes, at q = 0 with the D(0)
!>        of Z_lP_zero.
!>
!> \param ri_rs_kp RI-RS k-point data
!> \param grid_points RI-RS points r_l, indexed (Cartesian direction, l)
!> \param local_index_of_q compact owner-local index of each q point, zero for omitted points
!> \param rhs_q R(q) of the q points of this rank
!> \param B_lP_q B(q) of the q points of this rank
!> \param rhs_zero R(q=0) on every rank; allocated on shifted q meshes
!> \param B_lP_zero B(q=0) on every rank, allocated with rhs_zero
! **************************************************************************************************
   SUBROUTINE solve_adjoint_Z_lP_q(ri_rs_kp, grid_points, local_index_of_q, rhs_q, B_lP_q, rhs_zero, B_lP_zero)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: grid_points
      INTEGER, INTENT(IN)                                :: local_index_of_q(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: rhs_q(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: B_lP_q(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(IN)          :: rhs_zero(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: B_lP_zero(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'solve_adjoint_Z_lP_q'

      INTEGER                                            :: first_l, handle, last_l
      INTEGER, ALLOCATABLE                               :: cells_R_D_llp(:, :)
      REAL(KIND=dp)                                      :: zero_q(3, 1)
      REAL(KIND=dp), ALLOCATABLE                         :: D_gamma(:, :, :), D_llp_R(:, :, :)

      CALL timeset(routineN, handle)

      CALL rows_of_rank(ri_rs_kp%ri_rs%n_grid_points, ri_rs_kp%ri_rs%para_env%mepos, &
                        ri_rs_kp%ri_rs%para_env%num_pe, first_l, last_l)
      CALL build_D_llp_R(ri_rs_kp, grid_points, first_l, last_l, cells_R_D_llp, D_llp_R, D_gamma)
      CALL solve_for_Z_lP_q(ri_rs_kp, cells_R_D_llp, D_llp_R=D_llp_R, first_l=first_l, &
                            last_l=last_l, &
                            qpoints=ri_rs_kp%qpoints%xkp(:, 1:ri_rs_kp%nkp), &
                            local_index_of_q=local_index_of_q, Z_lP_q=B_lP_q, distributed=.TRUE., rhs_q=rhs_q)
      IF (ALLOCATED(rhs_zero)) THEN
         ! D(0) as for Z_lP_zero in compute_Z_lP_q
         zero_q(:, :) = 0.0_dp
         IF (ALLOCATED(D_gamma)) THEN
            CALL solve_for_Z_lP_q(ri_rs_kp, RESHAPE([0, 0, 0], [3, 1]), D_llp_R=D_gamma, &
                                  first_l=first_l, last_l=last_l, qpoints=zero_q, local_index_of_q=[1], &
                                  Z_lP_q=B_lP_zero, distributed=.FALSE., &
                                  rhs_q=RESHAPE(rhs_zero, [SHAPE(rhs_zero), 1]))
         ELSE
            CALL solve_for_Z_lP_q(ri_rs_kp, cells_R_D_llp, D_llp_R=D_llp_R, &
                                  first_l=first_l, last_l=last_l, qpoints=zero_q, local_index_of_q=[1], &
                                  Z_lP_q=B_lP_zero, distributed=.FALSE., &
                                  rhs_q=RESHAPE(rhs_zero, [SHAPE(rhs_zero), 1]))
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE solve_adjoint_Z_lP_q

END MODULE ri_rs_kp_compute_Z_lP
