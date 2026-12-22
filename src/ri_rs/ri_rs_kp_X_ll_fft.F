!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Matrices X_ll'(k) between the RI-RS grid points r_l, r_l' and their lattice transforms:
!>        unordered (r_l, r_l') distributed over the ranks, FFT between the k mesh and the cells R,
!>        projection of (r_l, r_l') matrices onto the RI basis and back.
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_X_ll_fft
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE fft_api,                         ONLY: FFT_LIBRARY_BACKEND_FFTW,&
                                              fft_backend_in_use
   USE fft_tools,                       ONLY: BWFFT,&
                                              fft_allocate,&
                                              fft_deallocate
   USE kinds,                           ONLY: dp,&
                                              int_1,&
                                              int_1_size,&
                                              int_8
   USE kpoint_lattice_fft,              ONLY: &
        fft_profile_enabled, k_grid_to_cell_execute, k_grid_to_cell_pair_major_batch, &
        k_grid_to_cell_panel_width, k_grid_to_cell_prepare, k_grid_to_cell_release, &
        k_grid_to_cell_work_type, lattice_fft_execute_pair_major, lattice_fft_profile_type, &
        lattice_fft_real_sink_type
   USE kpoint_types,                    ONLY: kpoint_type
   USE local_gemm_api,                  ONLY: local_gemm_ctxt_type,&
                                              local_gemm_pool_type,&
                                              local_zmatrix,&
                                              prepare_matrices
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: inv_3x3
   USE message_passing,                 ONLY: mp_para_env_type
   USE ri_rs_kp_setup,                  ONLY: cells_of_k_mesh,&
                                              index_of_cell_of_k_mesh,&
                                              local_index_of_q_points_of_rank
   USE ri_rs_kp_types,                  ONLY: X_ll_fft_batch_type,&
                                              X_ll_fft_type,&
                                              ll_segment_type,&
                                              ri_matrix_of_q_type,&
                                              ri_rs_kp_type
   USE ri_rs_memory_budget,             ONLY: bytes_per_GB,&
                                              complex_bytes
   USE ri_rs_types,                     ONLY: ri_rs_env

!$ USE omp_lib, ONLY: omp_get_max_threads, omp_get_thread_num
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_X_ll_fft'

   PUBLIC :: add_ll_matrices_times_vectors, add_hermitian_columns_to_real, &
             mesh_points_in_exchange_order, X_ll_fft_execute, hermitian_columns_from_real, &
             X_ll_k_to_cells, columns_per_mpi_batch, X_ll_fft_create, project_ri_matrix_to_X_ll, &
             project_X_ll_to_ri_basis, unpack_ll_columns, ri_columns_per_batch, &
             X_ll_fft_batch_bytes, ll_indices, image_weights_of_ll, ll_images_at_k_points, &
             X_ll_at_q_from_shortest_images, X_ll_at_shortest_images_only, find_shortest_images, &
             supercell_lattice_vectors, fill_conjugate_ll, mpi_batches_of_ll, pack_ll_columns, &
             send_receive_ll_batch

   ! RI columns per column_batch of the projection of (r_l, r_l') onto the RI basis
   INTEGER, PARAMETER :: ri_columns_per_batch = 64
   ! Payload limit for the batched exchanges of (r_l, r_l')
   REAL(KIND=dp), PARAMETER :: projection_round_bytes = 512.0_dp*1024.0_dp**2
   INTEGER(KIND=int_8), PARAMETER :: X_ll_fft_batch_bytes = 32_int_8*1024_int_8**2
   INTEGER, PARAMETER, PUBLIC :: ll_stencil_denominator = 4**3
   INTEGER, PARAMETER, PUBLIC :: ll_batch_cols = 32
   ! (r_l, r_l') per thread batch of the image sums of ll_images_at_k_points
   INTEGER, PARAMETER, PUBLIC :: ll_images_batch = 256
   ! Two images are equally short when their lengths differ by less than eps_equal_image_length
   ! times the shortest length (at least 1 bohr⁻¹ or 1 bohr), which also finds equal images in
   ! cells given with six or seven digits (0.866025).
   REAL(KIND=dp), PARAMETER, PUBLIC :: eps_equal_image_length = 1.0E-6_dp

   TYPE, EXTENDS(lattice_fft_real_sink_type) :: ll_extraction_type
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER :: panel(:) => NULL()
      LOGICAL :: product = .FALSE., square = .FALSE.
      REAL(KIND=dp) :: scale = 1.0_dp, square_scale = 1.0_dp
      REAL(KIND=dp), ALLOCATABLE :: norms(:, :)
      REAL(KIND=dp), CONTIGUOUS, POINTER :: values(:, :, :) => NULL(), multiply(:, :, :) => NULL()
      TYPE(X_ll_fft_type), POINTER :: fft => NULL(), square_fft => NULL()
   CONTAINS
      PROCEDURE :: consume => extract_ll
   END TYPE ll_extraction_type

CONTAINS

! **************************************************************************************************
!> \brief Consume K2R spectra once: norms of the Green's functions, physical output and next-FFT
!> input.
!> χ stores its first Green's function in the input column_batch and replaces it in place with the
!> weighted
!> product on the second call. Self-energy retains the physical product for band interpolation.
!> \param sink extraction recipe and result
!> \param first first (l,l') of this rank in this FFT column_batch
!> \param nbatch physical (r_l, r_l') in this column_batch
!> \param spectrum pair-major FFT output
!> \param cell_slot FFT slot of each physical cell
!> \param cell_phase common inverse-transform phase and normalization
! **************************************************************************************************
   SUBROUTINE extract_ll(sink, first, nbatch, spectrum, cell_slot, cell_phase)
      CLASS(ll_extraction_type), INTENT(INOUT)           :: sink
      INTEGER(KIND=int_8), INTENT(IN)                    :: first
      INTEGER, INTENT(IN)                                :: nbatch
      COMPLEX(KIND=dp), INTENT(IN)                       :: spectrum(:, :)
      INTEGER, INTENT(IN)                                :: cell_slot(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: cell_phase(:)

      COMPLEX(KIND=dp)                                   :: input_phase, phase, raw, saved
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: input(:, :), square_input(:, :)
      INTEGER                                            :: fft_count, i, i_ll, icell, j_ll, slot
      LOGICAL                                            :: collect_norm
      REAL(KIND=dp)                                      :: a, b, norm, offnorm, product_a, product_b
      TYPE(X_ll_fft_type), POINTER                       :: plan

      fft_count = (nbatch + 1)/2
      CPASSERT(sink%two_real .OR. nbatch == 1)
      NULLIFY (input, square_input)
      collect_norm = ALLOCATED(sink%norms)
      plan => sink%fft
      IF (ASSOCIATED(sink%panel)) THEN
         input(1:fft_count, 1:INT(plan%nfft_grid)) => sink%panel
         ! HFX worker panels contain pairs of real densities. Leave weights and odd tails to the general loop.
         IF (.NOT. ALLOCATED(plan%weight) .AND. MODULO(nbatch, 2) == 0) THEN
            DO icell = 1, SIZE(cell_slot)
               slot = cell_slot(icell)
               phase = 0.5_dp*cell_phase(icell)
               input_phase = plan%product_phase(icell)
               !$OMP SIMD PRIVATE(i_ll, raw, A, b)
               DO i = 1, fft_count
                  i_ll = INT(first) + 2*(i - 1)
                  raw = phase*spectrum(i, slot)
                  a = (sink%scale*REAL(raw, dp))*sink%multiply(i_ll, 1, icell)
                  b = (sink%scale*AIMAG(raw))*sink%multiply(i_ll + 1, 1, icell)
                  input(i, slot) = input_phase*CMPLX(a, b, dp)
               END DO
            END DO
            RETURN
         END IF
      ELSE IF (ASSOCIATED(plan)) THEN
         CPASSERT(MODULO(INT(first) - 1, plan%width) == 0)
         input(1:fft_count, 1:INT(plan%nfft_grid)) => plan%batches((INT(first) - 1)/plan%width + 1)%input
         IF (ASSOCIATED(sink%square_fft)) THEN
            square_input(1:fft_count, 1:INT(plan%nfft_grid)) => &
               sink%square_fft%batches((INT(first) - 1)/plan%width + 1)%input
            CPASSERT(.NOT. ASSOCIATED(square_input, input))
         END IF
      END IF
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) IF(.NOT. ASSOCIATED(sink%panel)) &
      !$OMP SHARED(sink, first, nbatch, fft_count, spectrum, cell_slot, cell_phase, plan, input) &
      !$OMP SHARED(collect_norm, square_input) &
      !$OMP PRIVATE(icell, slot, phase, i, i_ll, j_ll, raw, saved, A, b, product_a, product_b, norm, offnorm) &
      !$OMP PRIVATE(input_phase)
      DO icell = 1, SIZE(cell_slot)
         slot = cell_slot(icell)
         phase = MERGE(0.5_dp, 1.0_dp, sink%two_real)*cell_phase(icell)
         norm = 0.0_dp
         offnorm = 0.0_dp
         IF (sink%product) input_phase = plan%product_phase(icell)
         !$OMP SIMD REDUCTION(+:norm, offnorm) &
         !$OMP PRIVATE(i_ll, j_ll, raw, saved, A, b, product_a, product_b)
         DO i = 1, fft_count
            i_ll = INT(first) + 2*(i - 1)
            j_ll = MIN(i_ll + 1, INT(first) + nbatch - 1)
            raw = phase*spectrum(i, slot)
            a = REAL(raw, dp)
            b = 0.0_dp
            IF (j_ll > i_ll) b = AIMAG(raw)
            IF (collect_norm) THEN
               norm = norm + a*a + b*b
               IF (.NOT. plan%diagonal(i_ll)) offnorm = offnorm + a*a
               IF (j_ll > i_ll .AND. .NOT. plan%diagonal(j_ll)) offnorm = offnorm + b*b
            END IF
            product_a = a
            product_b = b
            IF (ASSOCIATED(sink%multiply)) THEN
               product_a = (sink%scale*a)*sink%multiply(i_ll, 1, icell)
               IF (j_ll > i_ll) product_b = (sink%scale*b)*sink%multiply(j_ll, 1, icell)
            ELSE IF (sink%square) THEN
               product_a = (sink%square_scale*a)*a
               product_b = (sink%square_scale*b)*b
            ELSE IF (sink%product) THEN
               saved = input(i, slot)
               product_a = (sink%scale*REAL(saved, dp))*a
               product_b = (sink%scale*AIMAG(saved))*b
            END IF
            IF (ASSOCIATED(sink%values)) THEN
               sink%values(i_ll, 1, icell) = product_a
               IF (j_ll > i_ll) sink%values(j_ll, 1, icell) = product_b
            END IF
            IF (.NOT. ASSOCIATED(plan)) CYCLE
            IF (.NOT. sink%product) THEN
               input(i, slot) = CMPLX(a, b, dp)
               CYCLE
            END IF
            IF (ALLOCATED(plan%weight)) THEN
               product_a = REAL(plan%weight(i_ll, icell), dp)*product_a
               product_b = REAL(plan%weight(j_ll, icell), dp)*product_b
            END IF
            input(i, slot) = input_phase*CMPLX(product_a, product_b, dp)
            ! The two real densities share a complex FFT. Square them separately before the q-mesh phase.
            IF (ASSOCIATED(square_input)) THEN
               square_input(i, slot) = sink%square_fft%product_phase(icell)* &
                                       CMPLX((sink%square_scale*a)*a, (sink%square_scale*b)*b, dp)
            END IF
         END DO
         IF (collect_norm) THEN
            sink%norms(1, icell) = sink%norms(1, icell) + norm
            sink%norms(2, icell) = sink%norms(2, icell) + offnorm
         END IF
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE extract_ll

! **************************************************************************************************
!> \brief Transform unordered (r_l, r_l') to cells and prepare products for the forward FFT.
!> The squared Frobenius norm counts each upper (r_l, r_l') at R and its missing lower partner at
!> -R; a diagonal is counted once. The MP boundary twist drops out of this squared norm.
!> \param values_k unordered (r_l, r_l') on the input mesh
!> \param work shared lattice geometry and next-FFT input
!> \param values_R optional physical field or product required by a later consumer
!> \param multiply_R second physical field for the self-energy product
!> \param product_scale finish the R2K stencil using multiply_R or the saved Green's function of χ
!> \param norm_squared original full-matrix squared norm per cell
!> \param square_scale prepare the scaled square of the physical field for the next FFT
!> \param square_plan separate q-mesh input for the square when work receives a product with multiply_R
! **************************************************************************************************
   SUBROUTINE X_ll_k_to_cells(values_k, work, values_R, multiply_R, product_scale, norm_squared, &
                              square_scale, square_plan)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: values_k(:, :, :)
      TYPE(X_ll_fft_type), INTENT(INOUT), TARGET         :: work
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT), &
         OPTIONAL, TARGET                                :: values_R(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN), OPTIONAL, &
         TARGET                                          :: multiply_R(:, :, :)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: product_scale
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: norm_squared(:)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: square_scale
      TYPE(X_ll_fft_type), INTENT(INOUT), OPTIONAL, &
         TARGET                                          :: square_plan

      CHARACTER(LEN=14), PARAMETER :: stages(9) = [CHARACTER(LEN=14) :: 'initialize', 'geometry', &
         'buffers', 'grid-fill', 'FFT-X/plan', 'FFT-Y/plan', 'FFT-Z/plan', 'extract', 'release']

      INTEGER                                            :: i, n_cells, unit_nr
      REAL(KIND=dp)                                      :: total_started
      TYPE(lattice_fft_profile_type), ALLOCATABLE        :: profile
      TYPE(ll_extraction_type)                           :: sink

      IF (fft_profile_enabled) total_started = m_walltime()
      CPASSERT(ALLOCATED(work%batches))
      CPASSERT(SIZE(values_k, 1) == work%n_ll .AND. SIZE(values_k, 2) == 1)
      n_cells = SIZE(work%inverse%cell_slot)
      sink%square = PRESENT(square_scale) .AND. .NOT. PRESENT(square_plan)
      CPASSERT(.NOT. (sink%square .AND. PRESENT(product_scale)))
      sink%product = PRESENT(product_scale) .OR. sink%square
      IF (PRESENT(square_scale)) sink%square_scale = square_scale
      IF (PRESENT(square_plan)) THEN
         CPASSERT(PRESENT(square_scale) .AND. PRESENT(multiply_R))
         CPASSERT(square_plan%first_ll == work%first_ll)
         CPASSERT(square_plan%n_ll == work%n_ll)
         CPASSERT(square_plan%width == work%width)
         CPASSERT(ALL(square_plan%nmesh == work%nmesh))
         CPASSERT(ALL(square_plan%inverse%cell_slot == work%inverse%cell_slot))
         CPASSERT(.NOT. ALLOCATED(square_plan%weight))
         sink%square_fft => square_plan
      END IF
      IF (PRESENT(product_scale)) sink%scale = product_scale
      IF (sink%product .OR. .NOT. PRESENT(values_R)) sink%fft => work
      IF (PRESENT(values_R)) THEN
         CPASSERT(ALL(SHAPE(values_R) == [work%n_ll, 1, n_cells]))
         sink%values => values_R
      END IF
      IF (PRESENT(multiply_R)) THEN
         CPASSERT(PRESENT(product_scale))
         CPASSERT(ALL(SHAPE(multiply_R) == [work%n_ll, 1, n_cells]))
         sink%multiply => multiply_R
      END IF
      IF (PRESENT(norm_squared)) THEN
         CPASSERT(ASSOCIATED(sink%fft))
         CPASSERT(SIZE(norm_squared) == n_cells)
         ALLOCATE (sink%norms(2, n_cells), SOURCE=0.0_dp)
      END IF
      IF (fft_profile_enabled) ALLOCATE (profile)
      CALL k_grid_to_cell_execute(work%inverse, values_k, require_fft=.TRUE., profile=profile, &
                                  max_workspace_bytes=X_ll_fft_batch_bytes, real_sink=sink)
      IF (PRESENT(norm_squared)) THEN
         norm_squared = sink%norms(1, :) + sink%norms(2, work%mirror_cell)
      END IF
      unit_nr = 0
      IF (fft_profile_enabled) unit_nr = cp_logger_get_default_io_unit()
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A)') &
            "K2R_FFT_PROFILE| Unordered (r_l, r_l'); logger-rank wall seconds, no MPI reduction"
         WRITE (unit_nr, '(T2,A,3I10)') 'K2R_FFT_PROFILE| source shape: ', SHAPE(values_k)
         WRITE (unit_nr, '(T2,A,6I8)') 'K2R_FFT_PROFILE| grid / padded: ', work%nmesh, profile%nfft
         WRITE (unit_nr, '(T2,A,L2)') 'K2R_FFT_PROFILE| two real outputs per complex FFT: ', profile%two_real
         WRITE (unit_nr, '(T2,A,L2)') 'K2R_FFT_PROFILE| extraction feeds next FFT input: ', ASSOCIATED(sink%fft)
         WRITE (unit_nr, '(T2,A,2I16)') 'K2R_FFT_PROFILE| FFT transforms / real outputs: ', profile%transforms, profile%elements
         WRITE (unit_nr, '(T2,A,2I16)') 'K2R_FFT_PROFILE| complex FFT elements / full: ', &
            PRODUCT(INT(profile%nfft, int_8))*profile%transforms, PRODUCT(INT(profile%nfft, int_8))*profile%elements
         WRITE (unit_nr, '(T2,A,2I16,2I8)') 'K2R_FFT_PROFILE| elements/batches/block min/max: ', &
            profile%elements, profile%batches, profile%tile_min, profile%tile_max
         WRITE (unit_nr, '(T2,A,L2)') 'K2R_FFT_PROFILE| pair-major FFT input/output: ', profile%pair_major
         WRITE (unit_nr, '(T2,A)') 'K2R_FFT_PROFILE| FFT-X/plan reports full 3D batched FFT (Y/Z entries zero)'
         DO i = 1, SIZE(stages)
            WRITE (unit_nr, '(T2,A,A14,F14.6)') 'K2R_FFT_PROFILE| ', stages(i), profile%seconds(i)
         END DO
         WRITE (unit_nr, '(T2,A,F14.6)') 'K2R_FFT_PROFILE| total         ', m_walltime() - total_started
      END IF
   END SUBROUTINE X_ll_k_to_cells

! **************************************************************************************************
!> \brief Schedule only the representatives in one rank-blocked reciprocal batch.
!> \param work FFT input order and (r_l, r_l') ownership
!> \param source representative slot for every FFT input column
!> \param env (r_l, r_l') and reciprocal point owners
!> \param first first FFT input column of the batch
!> \param n_round number of FFT input columns of the batch
!> \param owner_shift shift of cyclic source ownership (zero for k, one for q, 1 + N_q for
!>        the q points next to the Γ-point behind the N_q mesh points)
!> \param jobs native reciprocal indices to compute on this rank
!> \param n_owned number of local jobs
!> \param n_scheduled number of jobs over all ranks
!> \param recv_counts ...
!> \param recv_displs ...
!> \param input_to_native native reciprocal index of every FFT input column
! **************************************************************************************************
   SUBROUTINE mpi_batches_of_ll(work, source, env, first, n_round, owner_shift, &
                                jobs, n_owned, n_scheduled, recv_counts, recv_displs, &
                                input_to_native)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: work
      INTEGER, INTENT(IN)                                :: source(:)
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      INTEGER, INTENT(IN)                                :: first, n_round, owner_shift
      INTEGER, INTENT(OUT)                               :: jobs(:), n_owned, n_scheduled, &
                                                            recv_counts(0:), recv_displs(0:)
      INTEGER, INTENT(IN)                                :: input_to_native(:)

      INTEGER                                            :: block_first, block_size, i_input, &
                                                            i_rank, n_local, n_rank, packed, sender

      n_rank = env%num_pe
      n_local = work%ll_counts(env%mepos)
      n_owned = 0
      n_scheduled = 0
      block_first = first
      DO i_rank = 0, n_rank - 1
         sender = MODULO(i_rank + owner_shift, n_rank)
         block_size = (n_round + n_rank - 1 - i_rank)/n_rank
         packed = 0
         DO i_input = block_first, block_first + block_size - 1
            IF (source(i_input) /= i_input) CYCLE
            packed = packed + 1
            IF (sender == env%mepos) jobs(packed) = input_to_native(i_input)
         END DO
         recv_counts(sender) = n_local*packed
         recv_displs(sender) = n_local*(block_first - first)
         IF (sender == env%mepos) n_owned = packed
         n_scheduled = n_scheduled + packed
         block_first = block_first + block_size
      END DO
   END SUBROUTINE mpi_batches_of_ll

! **************************************************************************************************
!> \brief Receive one batch directly into its FFT input and expand the packed source blocks in place.
!> \param work FFT input order and (r_l, r_l') ownership
!> \param source representative slot for every FFT input column
!> \param env (r_l, r_l') and reciprocal point owners
!> \param first first FFT input column of the batch
!> \param n_round number of FFT input columns of the batch
!> \param owner_shift shift of cyclic source ownership (zero for k, one for q, 1 + N_q for
!>        the q points next to the Γ-point behind the N_q mesh points)
!> \param n_owned number of local jobs
!> \param sent (r_l, r_l') packed by destination rank
!> \param recv_counts ...
!> \param recv_displs ...
!> \param X_ll_k partially filled inverse FFT input
! **************************************************************************************************
   SUBROUTINE send_receive_ll_batch(work, source, env, first, n_round, owner_shift, &
                                    n_owned, sent, recv_counts, recv_displs, X_ll_k)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: work
      INTEGER, INTENT(IN)                                :: source(:)
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      INTEGER, INTENT(IN)                                :: first, n_round, owner_shift, n_owned
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: sent(:)
      INTEGER, CONTIGUOUS, INTENT(IN)                    :: recv_counts(0:), recv_displs(0:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT), &
         TARGET                                          :: X_ll_k(:, :, :)

      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: received(:)
      COMPLEX(KIND=dp), TARGET                           :: unused_receive(1)
      INTEGER :: block_first, block_size, i_input, i_rank, n_local, n_rank, packed, sender, &
         send_displs(0:env%num_pe - 1), send_counts(0:env%num_pe - 1)

      n_rank = env%num_pe
      n_local = SIZE(X_ll_k, 1)
      send_counts(:) = work%ll_counts*n_owned
      send_displs(:) = work%ll_displs*n_owned
      unused_receive = z_zero
      received => unused_receive
      IF (n_local > 0) received(1:n_local*n_round) => X_ll_k(:, :, first:first + n_round - 1)
      CALL env%alltoall(sent, send_counts, send_displs, received, recv_counts, recv_displs)
      IF (n_local == 0) RETURN

      ! Expand from the last column to preserve data still to be read.
      DO i_rank = 0, n_rank - 1
         sender = MODULO(i_rank + owner_shift, n_rank)
         block_first = first + recv_displs(sender)/n_local
         block_size = (n_round + n_rank - 1 - i_rank)/n_rank
         packed = block_first + recv_counts(sender)/n_local - 1
         DO i_input = block_first + block_size - 1, block_first, -1
            IF (source(i_input) /= i_input) CYCLE
            IF (i_input /= packed) X_ll_k(:, 1, i_input) = X_ll_k(:, 1, packed)
            packed = packed - 1
         END DO
      END DO
   END SUBROUTINE send_receive_ll_batch

! **************************************************************************************************
!> \brief Complete the inverse FFT input after all representatives have been exchanged.
!> \param source representative slot for every FFT input column
!> \param X_ll_k partially filled inverse FFT input
! **************************************************************************************************
   SUBROUTINE fill_conjugate_ll(source, X_ll_k)
      INTEGER, INTENT(IN)                                :: source(:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: X_ll_k(:, :, :)

      INTEGER                                            :: i_input

      IF (SIZE(X_ll_k, 1) == 0) RETURN
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC, 1) IF(SIZE(X_ll_k, 1) > 256) &
      !$OMP SHARED(X_ll_k, source) PRIVATE(i_input)
      DO i_input = 1, SIZE(source)
         IF (source(i_input) /= i_input) X_ll_k(:, 1, i_input) = CONJG(X_ll_k(:, 1, source(i_input)))
      END DO
      !$OMP END PARALLEL DO
   END SUBROUTINE fill_conjugate_ll

! **************************************************************************************************
!> \brief Compute floor(n*part/parts) without overflowing the intermediate product.
!> \param n Number of packed pairs
!> \param part Number of partitions preceding the boundary
!> \param parts Total number of partitions
!> \return Number of pairs preceding the boundary
! **************************************************************************************************
   PURE INTEGER(KIND=int_8) FUNCTION ll_boundary(n, part, parts) RESULT(boundary)
      INTEGER(KIND=int_8), INTENT(IN)                    :: n
      INTEGER, INTENT(IN)                                :: part, parts

      boundary = (n/parts)*part + MOD(n, INT(parts, int_8))*part/parts
   END FUNCTION ll_boundary

! **************************************************************************************************
!> \brief Packed unordered (r_l, r_l') blocks of all ranks.
!> Rank r owns the (r_l, r_l') displs(r)+1, ..., displs(r)+counts(r) of a batch.
!> \param n_ll unordered (r_l, r_l') of the batch
!> \param n_rank ...
!> \param counts ...
!> \param displs ...
! **************************************************************************************************
   SUBROUTINE ll_of_ranks(n_ll, n_rank, counts, displs)
      INTEGER(KIND=int_8), INTENT(IN)                    :: n_ll
      INTEGER, INTENT(IN)                                :: n_rank
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: counts(:), displs(:)

      INTEGER                                            :: i_rank

      IF (n_ll > HUGE(0)) THEN
         CPABORT('RI-RS packed batch exceeds the MPI integer range')
      END IF
      ALLOCATE (counts(0:n_rank - 1), displs(0:n_rank - 1))
      DO i_rank = 0, n_rank - 1
         displs(i_rank) = INT(ll_boundary(n_ll, i_rank, n_rank))
         counts(i_rank) = INT(ll_boundary(n_ll, i_rank + 1, n_rank)) - displs(i_rank)
      END DO

   END SUBROUTINE ll_of_ranks

! **************************************************************************************************
!> \brief Bound one exchange by its send buffer and the MPI wrapper's byte counter.
!> \param n_ll unordered (r_l, r_l') exchanged, all ranks
!> \param n_k ...
!> \param n_rank ...
!> \return source k points per rank
! **************************************************************************************************
   PURE INTEGER FUNCTION columns_per_mpi_batch(n_ll, n_k, n_rank) RESULT(width)
      INTEGER(KIND=int_8), INTENT(IN)                    :: n_ll
      INTEGER, INTENT(IN)                                :: n_k, n_rank

      REAL(KIND=dp)                                      :: ll_elements, recv_elements

      ll_elements = REAL(n_ll, dp)
      recv_elements = REAL(CEILING(ll_elements/REAL(n_rank, dp), KIND=int_8), dp)*REAL(n_rank, dp)
      width = MAX(1, MIN((n_k + n_rank - 1)/n_rank, INT(projection_round_bytes/(complex_bytes*ll_elements)), &
                         INT(REAL(HUGE(0), dp)/(complex_bytes*(ll_elements + recv_elements)))))
   END FUNCTION columns_per_mpi_batch

! **************************************************************************************************
!> \brief Write each upper-triangular column segment directly into its rank's message.
!> \param work ...
!> \param first_col ...
!> \param n_cols ...
!> \param column_batch ...
!> \param n_owned source points in this batch
!> \param i_batch point within the batch
!> \param sent destination-rank-major send buffer
! **************************************************************************************************
   SUBROUTINE pack_ll_columns(work, first_col, n_cols, column_batch, n_owned, i_batch, sent)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: work
      INTEGER, INTENT(IN)                                :: first_col, n_cols
      COMPLEX(KIND=dp), INTENT(IN)                       :: column_batch(:, :)
      INTEGER, INTENT(IN)                                :: n_owned, i_batch
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: sent(:)

      INTEGER                                            :: col, i_rank, j_col, offset, row_first, &
                                                            row_last, segment

      DO col = 1, n_cols
         j_col = first_col + col - 1
         DO segment = work%column_segments(j_col), work%column_segments(j_col + 1) - 1
            i_rank = work%segments(segment)%rank
            row_first = work%segments(segment)%first_row
            row_last = work%segments(segment)%last_row
            offset = work%ll_displs(i_rank)*n_owned + (i_batch - 1)*work%ll_counts(i_rank) + &
                     work%segments(segment)%displacement
            sent(offset + 1:offset + row_last - row_first + 1) = column_batch(row_first:row_last, col)
         END DO
      END DO
   END SUBROUTINE pack_ll_columns

! **************************************************************************************************
!> \brief Form a column column_batch of U=triu(H,1)+diag(H)/2 from the source-rank receive blocks.
!> \param work (r_l, r_l') partition and column segments
!> \param first_col First column of the column_batch
!> \param n_cols Number of columns in the column_batch
!> \param i_job Point within the current receive batch
!> \param received Source-major receive buffer
!> \param recv_displs Start of each source rank's block
!> \param column_batch Output column_batch through its last diagonal row
! **************************************************************************************************
   SUBROUTINE unpack_ll_columns(work, first_col, n_cols, i_job, received, recv_displs, column_batch)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: work
      INTEGER, INTENT(IN)                                :: first_col, n_cols, i_job
      COMPLEX(KIND=dp), INTENT(IN)                       :: received(:)
      INTEGER, INTENT(IN)                                :: recv_displs(0:)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: column_batch(:, :)

      INTEGER                                            :: i_batch_col, i_col, i_rank, last_col, &
                                                            offset, row_first, row_last, segment

      last_col = first_col + n_cols - 1
      DO i_col = first_col, last_col
         i_batch_col = i_col - first_col + 1
         DO segment = work%column_segments(i_col), work%column_segments(i_col + 1) - 1
            i_rank = work%segments(segment)%rank
            row_first = work%segments(segment)%first_row
            row_last = work%segments(segment)%last_row
            offset = recv_displs(i_rank) + (i_job - 1)*work%ll_counts(i_rank) + work%segments(segment)%displacement
            column_batch(row_first:row_last, i_batch_col) = received(offset + 1:offset + row_last - row_first + 1)
         END DO
         column_batch(i_col, i_batch_col) = CMPLX(0.5_dp*REAL(column_batch(i_col, i_batch_col), dp), 0.0_dp, dp)
         column_batch(i_col + 1:last_col, i_batch_col) = z_zero
      END DO
   END SUBROUTINE unpack_ll_columns

! **************************************************************************************************
!> \brief Prepare the common unordered-(r_l, r_l') geometry and persistent two-real R2K input
!>        column_batches.
!> The first χ K2R stores its real fields in these column_batches; the last K2R replaces them with
!> the weighted product. Cell filtering is applied after the global norms of the Green's functions
!> are known.
!> The batch i_batch of n_batches holds the (r_l, r_l') of the grid columns first_col, ..., last_col
!> of
!> the packed triangle, where last_col is the column of the (r_l, r_l') n_ll i_batch/n_batches of
!> all n_ll (r_l, r_l').
!> \param ri_rs_kp RI-RS grid points and cell (for RI_RS_RPA the grid of the first geometry),
!>        k mesh, q mesh and their cells R
!> \param i_batch batch of grid columns of the unordered (r_l, r_l')
!> \param n_batches number of batches of grid columns
!> \param env ranks sharing the k points and the (r_l, r_l') of the batch
!> \param plan cached geometry, coefficients, and next-FFT input
!> \param apply_cutoff apply the configured W distance cutoff to the centered product images
!> \param q_indices requested output q points
!> \param index_of_minus_q inversion partners in the native W mesh
!> \param inverse_on_q_mesh the inverse transform X_ll'(R) = Σ_q e^{-iq·R} X_ll'(q) and the
!>        forward transform are on the q mesh instead of the k mesh
!> \param forward_on_q_mesh the inverse transform is on the k mesh, the forward transform
!>        X_ll'(q) = Σ_R e^{iq·R} X_ll'(R) on the q mesh
!> \param reuse earlier plan sharing FFT buffers and packed inputs. The plans run in sequence and
!>        are released in reverse order.
!> \param batch_output return the full mesh in the same rank blocks as the inverse FFT input
!> \param k_mesh Γ-centred mesh of both transforms instead of the k mesh of ri_rs_kp (GW: the
!>        refined mesh of G in Σ), with the cells R of cells_of_k_mesh
! **************************************************************************************************
   SUBROUTINE X_ll_fft_create(ri_rs_kp, i_batch, n_batches, env, plan, apply_cutoff, q_indices, &
                              index_of_minus_q, inverse_on_q_mesh, forward_on_q_mesh, reuse, &
                              batch_output, &
                              k_mesh)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: i_batch, n_batches
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      TYPE(X_ll_fft_type), INTENT(INOUT), TARGET         :: plan
      LOGICAL, INTENT(IN)                                :: apply_cutoff
      INTEGER, INTENT(IN), OPTIONAL                      :: q_indices(:), index_of_minus_q(:)
      LOGICAL, INTENT(IN), OPTIONAL                      :: inverse_on_q_mesh, forward_on_q_mesh
      TYPE(X_ll_fft_type), INTENT(IN), OPTIONAL          :: reuse
      LOGICAL, INTENT(IN), OPTIONAL                      :: batch_output
      TYPE(kpoint_type), OPTIONAL, POINTER               :: k_mesh

      INTEGER :: count, fft_count, first, first_col, half_shift(3), i, i_col, i_extract, i_rank, &
         ibatch, icell, idir, ik, il, ilp, iq, isource, last_col, ll_first, ll_last, n_extract, &
         n_further_q, n_k, n_ll, n_rank, n_segments, ngrid, nmesh(3), partner_output, rank_end, &
         row_first, row_last, width
      INTEGER(KIND=int_8)                                :: first_ll, ll_before, n_ll_in_batch, &
                                                            n_ll_of_grid, nfft_grid, &
                                                            spectrum_columns
      INTEGER, ALLOCATABLE :: cells(:, :), counts(:), extract_partner(:), extract_q(:), &
         grid_linear(:), input_to_native(:), partner_linear(:), q_position(:)
      LOGICAL                                            :: tie(3), weighted
      REAL(KIND=dp)                                      :: cutoff_squared, hmat(3, 3), started, &
                                                            total_started
      REAL(KIND=dp), ALLOCATABLE                         :: fractional_grid(:, :)
      TYPE(k_grid_to_cell_work_type), POINTER            :: forward
      TYPE(k_grid_to_cell_work_type), TARGET             :: forward_on_other_mesh
      TYPE(kpoint_type), POINTER                         :: forward_mesh, kpoints, q_mesh
      TYPE(ri_rs_env), POINTER                           :: ri_rs
      TYPE(X_ll_fft_batch_type), POINTER                 :: batch

      IF (fft_profile_enabled) total_started = m_walltime()
      CPASSERT(.NOT. ALLOCATED(plan%batches))
      plan%gemm => ri_rs_kp%gemm
      ri_rs => ri_rs_kp%ri_rs
      kpoints => ri_rs_kp%kpoints
      IF (PRESENT(inverse_on_q_mesh)) THEN
         IF (inverse_on_q_mesh) kpoints => ri_rs_kp%qpoints
      END IF
      forward_mesh => kpoints
      IF (PRESENT(forward_on_q_mesh)) THEN
         IF (forward_on_q_mesh) forward_mesh => ri_rs_kp%qpoints
      END IF
      q_mesh => ri_rs_kp%qpoints
      IF (PRESENT(k_mesh)) THEN
         CPASSERT(.NOT. (PRESENT(inverse_on_q_mesh) .OR. PRESENT(forward_on_q_mesh)))
         kpoints => k_mesh
         forward_mesh => k_mesh
         q_mesh => k_mesh
      END IF
      ngrid = ri_rs%n_grid_points
      nmesh = kpoints%nkp_grid
      ALLOCATE (cells, SOURCE=cells_of_k_mesh(nmesh))
      hmat(:, :) = ri_rs%cell%hmat
      n_k = kpoints%nkp
      n_rank = env%num_pe

      ! The batch holds the (r_l, r_l') of the columns first_col, ..., last_col of the packed
      ! triangle.
      n_ll_of_grid = INT(ngrid, int_8)*(ngrid + 1_int_8)/2
      first_col = 1
      IF (i_batch > 1) THEN
         CALL ll_indices(ll_boundary(n_ll_of_grid, i_batch - 1, n_batches), il, first_col)
         first_col = first_col + 1
      END IF
      CALL ll_indices(ll_boundary(n_ll_of_grid, i_batch, n_batches), il, last_col)
      ll_before = INT(first_col - 1, int_8)*first_col/2
      n_ll_in_batch = INT(last_col, int_8)*(last_col + 1_int_8)/2 - ll_before
      CALL ll_of_ranks(n_ll_in_batch, n_rank, plan%ll_counts, plan%ll_displs)
      plan%fraction_of_all_ll = REAL(n_ll_in_batch, dp)/REAL(n_ll_of_grid, dp)
      plan%k_batch = columns_per_mpi_batch(n_ll_in_batch, n_k, n_rank)
      plan%output_batch = 1
      IF (PRESENT(batch_output)) THEN
         IF (batch_output) THEN
            CPASSERT(.NOT. PRESENT(q_indices))
            ! Reuse the inverse permutation in both directions. Keep the receive buffer bounded.
            plan%k_batch = MIN(plan%k_batch, MAX(1, INT(X_ll_fft_batch_bytes/(complex_bytes*n_ll_in_batch))))
            plan%output_batch = plan%k_batch
         END IF
      END IF
      first_ll = ll_before + plan%ll_displs(env%mepos) + 1
      n_ll = plan%ll_counts(env%mepos)
      plan%first_col = first_col
      plan%last_col = last_col
      plan%first_ll = first_ll
      ! Columns and destination blocks partition the same packed batch. Only a column
      ! or rank boundary can begin a new segment, so the map is linear in its columns + n_rank.
      ALLOCATE (plan%column_segments(first_col:last_col + 1), plan%segments(last_col - first_col + 1 + n_rank))
      i_rank = 0
      n_segments = 0
      ll_first = 1
      DO i_col = first_col, last_col
         plan%column_segments(i_col) = n_segments + 1
         ll_last = ll_first + i_col - 1
         DO WHILE (i_rank < n_rank)
            rank_end = plan%ll_displs(i_rank) + plan%ll_counts(i_rank)
            row_first = MAX(ll_first, plan%ll_displs(i_rank) + 1) - ll_first + 1
            row_last = MIN(ll_last, rank_end) - ll_first + 1
            IF (row_first <= row_last) THEN
               n_segments = n_segments + 1
               plan%segments(n_segments) = ll_segment_type(i_rank, row_first, row_last, &
                                                           ll_first + (row_first - 1) - plan%ll_displs(i_rank) - 1)
            END IF
            IF (rank_end > ll_last) EXIT
            i_rank = i_rank + 1
         END DO
         IF (i_col < last_col) ll_first = ll_last + 1
      END DO
      plan%column_segments(last_col + 1) = n_segments + 1
      ! Receive contiguous source-rank blocks; the inverse FFT owns the resulting k permutation.
      CALL mesh_points_in_exchange_order([(.TRUE., ik=1, n_k)], n_rank, 1, input_to_native, &
                                         counts, plan%k_batch)
      n_further_q = 0
      IF (PRESENT(index_of_minus_q)) n_further_q = SIZE(index_of_minus_q) - n_k
      ALLOCATE (plan%native_to_input(n_k + n_further_q))
      plan%native_to_input(input_to_native) = [(ik, ik=1, n_k)]
      ALLOCATE (plan%G_ll_source_k, SOURCE=[(ik, ik=1, n_k)])
      ALLOCATE (plan%product_phase(SIZE(cells, 2)))
      IF (PRESENT(reuse)) THEN
         CALL k_grid_to_cell_prepare(plan%inverse, kpoints%xkp(:, input_to_native), nmesh, cells, &
                                     cell_phase_forward=plan%product_phase, reuse=reuse%inverse)
      ELSE
         CALL k_grid_to_cell_prepare(plan%inverse, kpoints%xkp(:, input_to_native), nmesh, cells, &
                                     cell_phase_forward=plan%product_phase)
      END IF
      CPASSERT(ALL(plan%inverse%nfft == nmesh([3, 2, 1])))
      CPASSERT(ALLOCATED(plan%inverse%k_partner))
      ! The forward transform on another mesh than the inverse: its points and Bloch phases
      forward => plan%inverse
      IF (.NOT. ASSOCIATED(forward_mesh, kpoints)) THEN
         CALL k_grid_to_cell_prepare(forward_on_other_mesh, forward_mesh%xkp(:, input_to_native), &
                                     nmesh, cells, cell_phase_forward=plan%product_phase)
         CPASSERT(ALL(forward_on_other_mesh%nfft == plan%inverse%nfft))
         CPASSERT(ALLOCATED(forward_on_other_mesh%k_partner))
         forward => forward_on_other_mesh
      END IF
      IF (PRESENT(index_of_minus_q)) THEN
         ALLOCATE (plan%q_source(n_k))
         CALL local_index_of_q_points_of_rank(index_of_minus_q, n_rank, plan%local_index_of_q)
         DO isource = 1, n_k
            ik = input_to_native(isource)
            plan%q_source(isource) = plan%native_to_input(MIN(ik, index_of_minus_q(ik)))
         END DO
         ! further q points n_k + 1, n_k + 2, ...: the rank blocks of mpi_batches_of_ll
         CALL mesh_points_in_exchange_order([(.TRUE., i=1, n_further_q)], n_rank, 1, &
                                            plan%further_q_to_native, counts, plan%k_batch)
         plan%further_q_to_native(:) = n_k + plan%further_q_to_native
         plan%native_to_input(plan%further_q_to_native) = [(i, i=1, n_further_q)]
         ALLOCATE (plan%further_q_source(n_further_q))
         DO isource = 1, n_further_q
            ik = plan%further_q_to_native(isource)
            plan%further_q_source(isource) = plan%native_to_input(MIN(ik, index_of_minus_q(ik)))
         END DO
      END IF
      ! Half a mesh step of the q mesh: the summands e^{iq·R} X_ll'(R) Y_ll'(R) of the stencil
      ! products are then antiperiodic over the supercell, otherwise periodic
      half_shift = MODULO(NINT(2.0_dp*REAL(nmesh, dp)*q_mesh%xkp(:, 1)), 2)
      ! Use the requested q order, or the inverse rank blocks for batched HFX back-projection.
      n_extract = n_k
      IF (PRESENT(q_indices)) THEN
         IF (ANY(q_indices < 1 .OR. q_indices > n_k)) THEN
            CPABORT('Invalid GW FFT output q indices')
         END IF
         n_extract = SIZE(q_indices)
      END IF
      ! GNU Fortran can give nested vector subscripts a zero lower bound in ALLOCATE(SOURCE=...).
      ALLOCATE (grid_linear(n_extract), partner_linear(n_extract))
      DO iq = 1, n_extract
         ik = iq
         IF (PRESENT(q_indices)) ik = q_indices(iq)
         isource = plan%native_to_input(ik)
         IF (plan%output_batch > 1) isource = iq
         grid_linear(iq) = forward%k_slot(isource)
         partner_linear(iq) = forward%k_slot(forward%k_partner(isource))
      END DO
      CALL k_grid_to_cell_release(forward_on_other_mesh)
      CPASSERT(SIZE(cells, 2, KIND=int_8) == PRODUCT(INT(nmesh, int_8)))
      ALLOCATE (plan%mirror_cell(SIZE(cells, 2)), plan%diagonal(n_ll))
      ALLOCATE (plan%image_shift(3, n_ll), plan%image_tie(3, n_ll), plan%displacement(3, n_ll))
      DO icell = 1, SIZE(cells, 2)
         plan%mirror_cell(icell) = index_of_cell_of_k_mesh(-cells(:, icell), nmesh)
      END DO
      ALLOCATE (fractional_grid(3, ngrid))
      fractional_grid(:, :) = MATMUL(ri_rs%cell%h_inv, ri_rs%grid_points)
      IF (ri_rs%use_grid_and_ri_of_first_geometry) THEN
         ! RI_RS_RPA, later geometries of an MD or optimisation: the cells of every (r_l, r_l') are
         ! those
         ! of the first geometry, moved by the lattice vector by which a grid point was folded back
         ! into the cell since then
         ASSOCIATE (first_geometry => ri_rs%fractional_grid_first_geometry( &
                    :, ri_rs%grid_point_input_order))
            fractional_grid(:, :) = first_geometry + ANINT(fractional_grid - first_geometry)
         END ASSOCIATE
      END IF
      DO idir = 1, 3
         IF (ri_rs%cell%perd(idir) == 0) fractional_grid(idir, :) = 0.0_dp
      END DO
      nfft_grid = PRODUCT(INT(plan%inverse%nfft, int_8))
      width = MAX(1, k_grid_to_cell_panel_width(plan%inverse, INT(n_ll, int_8), &
                                                X_ll_fft_batch_bytes, real_output=.TRUE.))
      CPASSERT(nfft_grid*width <= HUGE(0))
      ALLOCATE (extract_q(n_extract), extract_partner(n_extract), SOURCE=0)
      spectrum_columns = 0_int_8
      ! When both q and -q are requested, one unpack produces both output columns.
      ALLOCATE (q_position(INT(nfft_grid)), SOURCE=0)
      DO ik = 1, SIZE(grid_linear)
         CPASSERT(q_position(grid_linear(ik)) == 0)
         q_position(grid_linear(ik)) = ik
      END DO
      n_extract = 0
      DO ik = 1, SIZE(grid_linear)
         partner_output = q_position(partner_linear(ik))
         IF (partner_output > 0 .AND. partner_output < ik) CYCLE
         n_extract = n_extract + 1
         extract_q(n_extract) = ik
         IF (partner_output /= ik) extract_partner(n_extract) = partner_output
      END DO
      DEALLOCATE (q_position)
      IF (fft_profile_enabled) THEN
         DO i_extract = 1, n_extract
            ik = extract_q(i_extract)
            spectrum_columns = spectrum_columns + MERGE(1_int_8, 2_int_8, grid_linear(ik) == partner_linear(ik))
         END DO
      END IF

      plan%n_ll = n_ll
      plan%width = width
      plan%nmesh = nmesh
      plan%nfft_grid = nfft_grid
      plan%spectrum_columns = spectrum_columns
      cutoff_squared = -1.0_dp
      IF (apply_cutoff .AND. ri_rs%cutoff_radius_v_w > 0.0_dp) THEN
         cutoff_squared = ri_rs%cutoff_radius_v_w**2
      END IF
      ! Without a cutoff or a q-mesh twist the image weights sum to one. The factor
      ! of 1/2 for unpacking two real transforms is needed in both cases.
      weighted = cutoff_squared > 0.0_dp .OR. ANY(half_shift /= 0)
      plan%product_phase(:) = 0.5_dp*plan%product_phase
      IF (weighted) plan%product_phase(:) = plan%product_phase/REAL(ll_stencil_denominator, dp)
      IF (fft_profile_enabled) started = m_walltime()
      ALLOCATE (plan%batches((INT(n_ll, int_8) + width - 1)/width))
      DO ibatch = 1, SIZE(plan%batches)
         first = (ibatch - 1)*width + 1
         count = MIN(width, n_ll - first + 1)
         fft_count = (count + 1)/2
         batch => plan%batches(ibatch)
         IF (PRESENT(reuse)) THEN
            IF (ibatch <= SIZE(reuse%batches)) THEN
               IF (SIZE(reuse%batches(ibatch)%input) >= nfft_grid*fft_count) THEN
                  batch%input => reuse%batches(ibatch)%input
                  batch%owns_input = .FALSE.
               END IF
            END IF
         END IF
         IF (batch%owns_input) CALL fft_allocate(batch%input, [INT(nfft_grid)*fft_count])
      END DO
      IF (fft_profile_enabled) plan%profile%seconds(3) = plan%profile%seconds(3) + m_walltime() - started
      IF (fft_profile_enabled) started = m_walltime()
      IF (weighted) ALLOCATE (plan%weight(n_ll, SIZE(cells, 2)))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(n_ll, first_ll, fractional_grid, ri_rs, cells, nmesh, half_shift, cutoff_squared, plan, hmat, weighted) &
      !$OMP PRIVATE(i, il, ilp, tie, icell)
      DO i = 1, n_ll
         CALL ll_indices(first_ll + i - 1, il, ilp)
         plan%diagonal(i) = il == ilp
         CALL ll_nearest_image(il, ilp, fractional_grid, plan%image_shift(:, i), tie)
         plan%image_tie(:, i) = MERGE(1_int_1, 0_int_1, tie)
         plan%displacement(:, i) = ri_rs%grid_points(:, il) - ri_rs%grid_points(:, ilp)
         IF (.NOT. weighted) CYCLE
         DO icell = 1, SIZE(cells, 2)
            plan%weight(i, icell) = INT(ll_stencil_weight(cells(:, icell), plan%image_shift(:, i), tie, nmesh, &
                                                          half_shift, plan%displacement(:, i), hmat, cutoff_squared), int_1)
         END DO
      END DO
      !$OMP END PARALLEL DO
      IF (fft_profile_enabled) plan%setup_seconds = plan%setup_seconds + m_walltime() - started
      CALL MOVE_ALLOC(grid_linear, plan%grid_linear)
      CALL MOVE_ALLOC(partner_linear, plan%partner_linear)
      CALL MOVE_ALLOC(input_to_native, plan%input_to_native)
      ALLOCATE (plan%extract_q, SOURCE=extract_q(:n_extract))
      ALLOCATE (plan%extract_partner, SOURCE=extract_partner(:n_extract))
      IF (fft_profile_enabled) plan%profile%seconds(2) = m_walltime() - total_started - plan%profile%seconds(3)
   END SUBROUTINE X_ll_fft_create

! **************************************************************************************************
!> \brief Execute prepared (r_l, r_l')-product column_batches after the global physical-cell
!>        filtering decision.
!> No real-space gather or packing pass is needed; active input column_batches are already in FFT order.
!> \param plan prepared geometry and product input
!> \param values_k FFT output, overwriting the input density for HFX
!> \param cell_active full-cell mask from the global norms of the Green's functions
!> \param profile_label χ or self-energy
!> \param values_R physical product retained for off-mesh self-energy projection
!> \param output_indices selected output slots in exchange order, one per conjugate pair
!> \param multiply_R for HFX, transform the density in values_k and multiply it by -V(R) first
! **************************************************************************************************
   SUBROUTINE X_ll_fft_execute(plan, values_k, cell_active, profile_label, values_R, output_indices, multiply_R)
      TYPE(X_ll_fft_type), INTENT(INOUT), TARGET         :: plan
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: values_k(:, :, :)
      LOGICAL, INTENT(IN)                                :: cell_active(:)
      CHARACTER(LEN=*), INTENT(IN)                       :: profile_label
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: values_R(:, :, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: output_indices(:)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN), OPTIONAL, &
         TARGET                                          :: multiply_R(:, :, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'X_ll_fft_execute'
      INTEGER, PARAMETER                                 :: panel_alignment = 8

      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: scratch(:)
      INTEGER                                            :: handle, ibatch, n_batches, n_extract, &
                                                            n_workers, offset, panel_size, &
                                                            unit_nr, width
      INTEGER(KIND=int_8)                                :: extract_reads, stencil_bytes
      LOGICAL                                            :: mask_cells
      REAL(KIND=dp)                                      :: elapsed, other_seconds, &
                                                            prepared_seconds, started, &
                                                            total_started
      TYPE(lattice_fft_profile_type), ALLOCATABLE        :: profile
      TYPE(ll_extraction_type)                           :: sink

      CALL timeset(routineN, handle)
      CPASSERT(ALLOCATED(plan%batches))
      CPASSERT(SIZE(cell_active) == SIZE(plan%inverse%cell_slot))
      CPASSERT(SIZE(values_k, 1) == plan%n_ll .AND. SIZE(values_k, 2) == 1)
      n_extract = SIZE(plan%extract_q)
      IF (PRESENT(output_indices)) THEN
         n_extract = SIZE(output_indices)
         CPASSERT(n_extract <= SIZE(values_k, 3))
         CPASSERT(PRESENT(multiply_R) .OR. n_extract == SIZE(values_k, 3))
      ELSE
         CPASSERT(SIZE(values_k, 3) == SIZE(plan%grid_linear))
      END IF

      width = plan%width
      n_workers = 1
      IF (PRESENT(multiply_R)) THEN
         CPASSERT(PRESENT(output_indices))
         CPASSERT(SIZE(values_k, 3) == SIZE(plan%input_to_native))
         CPASSERT(ALL(SHAPE(multiply_R) == [plan%n_ll, 1, SIZE(cell_active)]))
         ! Only FFTW supports independent concurrent transforms of disjoint density rows.
         IF (.NOT. fft_profile_enabled .AND. fft_backend_in_use() == FFT_LIBRARY_BACKEND_FFTW) THEN
!$          n_workers = MAX(1, MIN(omp_get_max_threads(), width/panel_alignment))
         END IF
         IF (n_workers == 1) CALL X_ll_k_to_cells(values_k, plan, multiply_R=multiply_R, product_scale=-1.0_dp)
      END IF
      IF (fft_profile_enabled) THEN
         total_started = m_walltime()
         ALLOCATE (profile, SOURCE=plan%profile)
         prepared_seconds = SUM(profile%seconds(1:3))
      END IF
      IF (n_workers > 1) width = panel_alignment*(width/n_workers/panel_alignment)
      panel_size = INT(plan%nfft_grid)*((width + 1)/2)
      extract_reads = 0_int_8
      mask_cells = .NOT. ALL(cell_active)
      IF (fft_profile_enabled) started = m_walltime()
      CALL fft_allocate(scratch, [n_workers*panel_size])
      IF (fft_profile_enabled) profile%seconds(3) = profile%seconds(3) + m_walltime() - started
      IF (n_workers == 1) THEN
         ! Keep the threaded FFT and extraction outside any enclosing OpenMP region.
         DO ibatch = 1, SIZE(plan%batches)
            CALL transform_batch(plan, ibatch, width, scratch, values_k, cell_active, mask_cells, n_extract, &
                                 output_indices, values_R, profile=profile, extract_reads=extract_reads)
         END DO
      ELSE
         ! Even a single planned panel can be split into disjoint worker panels.
         CPASSERT(n_workers*panel_size <= SIZE(plan%batches(1)%input))
         sink%fft => plan
         sink%multiply => multiply_R
         sink%product = .TRUE.
         sink%scale = -1.0_dp
         n_batches = 1 + (plan%n_ll - 1)/width
         !$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(n_workers) FIRSTPRIVATE(sink) PRIVATE(offset) &
         !$OMP SHARED(plan, panel_size, n_batches, scratch, width, values_k, cell_active, mask_cells, n_extract, &
         !$OMP        output_indices, values_R)
         offset = 0
!$       offset = omp_get_thread_num()*panel_size
         sink%panel => plan%batches(1)%input(offset + 1:offset + panel_size)
         !$OMP DO SCHEDULE(DYNAMIC, 1)
         DO ibatch = 1, n_batches
            CALL transform_batch(plan, ibatch, width, scratch(offset + 1:offset + panel_size), values_k, &
                                 cell_active, mask_cells, n_extract, output_indices, values_R, product_sink=sink)
         END DO
         !$OMP END DO
         !$OMP END PARALLEL
      END IF

      IF (fft_profile_enabled) started = m_walltime()
      CALL fft_deallocate(scratch)
      unit_nr = 0
      IF (fft_profile_enabled) THEN
         profile%seconds(9) = m_walltime() - started
         elapsed = m_walltime() - total_started + prepared_seconds
         other_seconds = MAX(0.0_dp, elapsed - profile%seconds(4) - SUM(profile%seconds(5:8)))
         unit_nr = cp_logger_get_default_io_unit()
      END IF
      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A)') &
            "R2K_FFT_PROFILE| GW unordered-(r_l, r_l') panels; logger-rank wall seconds"
         WRITE (unit_nr, '(T2,A,A)') 'R2K_FFT_PROFILE| operation: ', profile_label
         WRITE (unit_nr, '(T2,A,L2)') 'R2K_FFT_PROFILE| input packed by K2R extraction: ', .TRUE.
         WRITE (unit_nr, '(T2,A,2I10)') 'R2K_FFT_PROFILE| active / full input cells: ', &
            SUM(MERGE(1, 0, cell_active)), SIZE(cell_active)
         WRITE (unit_nr, '(T2,A,3I10)') 'R2K_FFT_PROFILE| source shape: ', plan%n_ll, 1, SIZE(cell_active)
         WRITE (unit_nr, '(T2,A,2I10)') 'R2K_FFT_PROFILE| extracted / full q points: ', &
            SIZE(values_k, 3), SIZE(plan%inverse%k_slot)
         WRITE (unit_nr, '(T2,A,2I10)') 'R2K_FFT_PROFILE| unpack q jobs / conjugate reuses: ', &
            n_extract, SIZE(values_k, 3) - n_extract
         WRITE (unit_nr, '(T2,A,2F14.6)') 'R2K_FFT_PROFILE| extract read/write [GB, logical]: ', &
            complex_bytes*REAL(extract_reads, dp)/bytes_per_GB, &
            complex_bytes*REAL(profile%elements, dp)*REAL(SIZE(values_k, 3), dp)/bytes_per_GB
         WRITE (unit_nr, '(T2,A)') 'R2K_FFT_PROFILE| pair-major FFT-X/plan includes the full 3D batched FFT'
         WRITE (unit_nr, '(T2,A,6I8)') 'R2K_FFT_PROFILE| grid / padded: ', plan%nmesh, plan%inverse%nfft
         WRITE (unit_nr, '(T2,A,L2)') "R2K_FFT_PROFILE| two real (r_l, r_l') per complex FFT: ", .TRUE.
         WRITE (unit_nr, '(T2,A,2I16)') "R2K_FFT_PROFILE| FFT transforms / real (r_l, r_l'): ", &
            profile%transforms, profile%elements
         WRITE (unit_nr, '(T2,A,2I16)') 'R2K_FFT_PROFILE| complex FFT elements / full: ', &
            plan%nfft_grid*profile%transforms, plan%nfft_grid*profile%elements
         WRITE (unit_nr, '(T2,A,2I16,2I8)') 'R2K_FFT_PROFILE| elements/batches/block min/max: ', &
            profile%elements, profile%batches, profile%tile_min, profile%tile_max
         WRITE (unit_nr, '(T2,A,9F12.6)') 'R2K_FFT_PROFILE| init/geometry/buffers/fill/X/Y/Z/extract/release: ', profile%seconds
         WRITE (unit_nr, '(T2,A,F14.6)') 'R2K_FFT_PROFILE| stencil-setup (included in geometry): ', plan%setup_seconds
         stencil_bytes = 0_int_8
         IF (ALLOCATED(plan%weight)) stencil_bytes = int_1_size*SIZE(plan%weight, KIND=int_8)
         WRITE (unit_nr, '(T2,A,I16)') 'R2K_FFT_PROFILE| cached real stencil [bytes]: ', stencil_bytes
         WRITE (unit_nr, '(T2,A,L2)') 'R2K_FFT_PROFILE| reused stencil cache: ', plan%cache_hit
         WRITE (unit_nr, '(T2,A,5F12.6)') 'R2K_FFT_PROFILE| grid-fill/FFT+plan/extract/other/total: ', &
            profile%seconds(4), SUM(profile%seconds(5:7)), profile%seconds(8), other_seconds, elapsed
         WRITE (unit_nr, '(T2,A,F14.6)') 'R2K_FFT_PROFILE| total         ', elapsed
      END IF
      plan%profile = lattice_fft_profile_type()
      plan%setup_seconds = 0.0_dp
      plan%cache_hit = .TRUE.
      CALL timestop(handle)
   END SUBROUTINE X_ll_fft_execute

! **************************************************************************************************
!> \brief Transform a panel of density rows and extract its reciprocal-space columns.
!> \param plan FFT geometry and packed input panels
!> \param batch panel index for the current width
!> \param width maximum number of rows in this panel
!> \param buffer scratch space for one worker
!> \param values_k k-space columns, overwritten after the inverse transform
!> \param cell_active cells retained by the real-space cutoff
!> \param mask_cells whether any cells need to be zeroed
!> \param n_extract number of independent output columns
!> \param output_indices selected output slots in exchange order
!> \param values_R optional real-space values to mask
!> \param product_sink worker-local inverse transform and product
!> \param profile timings for the single-worker path
!> \param extract_reads spectrum reads counted when profiling
! **************************************************************************************************
   SUBROUTINE transform_batch(plan, batch, width, buffer, values_k, cell_active, mask_cells, n_extract, &
                              output_indices, values_R, product_sink, profile, extract_reads)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: plan
      INTEGER, INTENT(IN)                                :: batch, width
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT), &
         TARGET                                          :: buffer(:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: values_k(:, :, :)
      LOGICAL, INTENT(IN)                                :: cell_active(:), mask_cells
      INTEGER, INTENT(IN)                                :: n_extract
      INTEGER, INTENT(IN), OPTIONAL                      :: output_indices(:)
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: values_R(:, :, :)
      TYPE(ll_extraction_type), INTENT(INOUT), OPTIONAL  :: product_sink
      TYPE(lattice_fft_profile_type), INTENT(INOUT), &
         OPTIONAL                                        :: profile
      INTEGER(KIND=int_8), INTENT(INOUT), OPTIONAL       :: extract_reads

      COMPLEX(KIND=dp)                                   :: a, b
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: fft_in(:), input(:, :), output(:, :)
      INTEGER                                            :: count, fft_count, first, i, i_extract, &
                                                            icell, ik, partner_output, &
                                                            partner_slot, slot
      REAL(KIND=dp)                                      :: t_start

      first = (batch - 1)*width + 1
      count = MIN(width, plan%n_ll - first + 1)
      fft_count = (count + 1)/2
      IF (PRESENT(product_sink)) THEN
         fft_in => product_sink%panel
         CALL k_grid_to_cell_pair_major_batch(plan%inverse, values_k, INT(first, int_8), count, &
                                              pack_real=.TRUE., real_sink=product_sink, buffer=fft_in, scratch=buffer)
      ELSE
         fft_in => plan%batches(batch)%input
      END IF
      IF (PRESENT(profile)) t_start = m_walltime()
      IF (mask_cells) THEN
         input(1:fft_count, 1:INT(plan%nfft_grid)) => fft_in
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) IF(.NOT. PRESENT(product_sink)) &
         !$OMP SHARED(cell_active, input, plan, first, count, values_R) PRIVATE(icell)
         DO icell = 1, SIZE(cell_active)
            IF (cell_active(icell)) CYCLE
            input(:, plan%inverse%cell_slot(icell)) = z_zero
            IF (PRESENT(values_R)) values_R(first:first + count - 1, 1, icell) = 0.0_dp
         END DO
         !$OMP END PARALLEL DO
      END IF
      IF (PRESENT(profile)) profile%seconds(4) = profile%seconds(4) + m_walltime() - t_start
      CALL lattice_fft_execute_pair_major(BWFFT, plan%inverse%nfft, count, fft_count, fft_in, buffer, profile)
      output(1:fft_count, 1:INT(plan%nfft_grid)) => buffer
      IF (PRESENT(profile)) t_start = m_walltime()
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) IF(.NOT. PRESENT(product_sink)) &
      !$OMP SHARED(values_k, output, plan, first, count, fft_count, n_extract, output_indices) &
      !$OMP PRIVATE(ik, slot, partner_slot, partner_output, i, A, b)
      DO i_extract = 1, n_extract
         IF (PRESENT(output_indices)) THEN
            ik = i_extract
            slot = output_indices(i_extract)
            partner_output = 0
         ELSE
            ik = plan%extract_q(i_extract)
            slot = ik
            partner_output = plan%extract_partner(i_extract)
         END IF
         ! Z = (F_a + i F_b)/2. The same sum and difference also unpack self-conjugate points.
         partner_slot = plan%partner_linear(slot)
         slot = plan%grid_linear(slot)
         !$OMP SIMD PRIVATE(A, b)
         DO i = 1, count/2
            a = output(i, slot)
            b = output(i, partner_slot)
            values_k(first + 2*i - 2, 1, ik) = a + CONJG(b)
            values_k(first + 2*i - 1, 1, ik) = CMPLX(AIMAG(a) + AIMAG(b), REAL(b, dp) - REAL(a, dp), dp)
         END DO
         ! Preserve the complex roundoff of an unpaired final row.
         IF (MODULO(count, 2) /= 0) values_k(first + count - 1, 1, ik) = 2.0_dp*output(fft_count, slot)
         IF (partner_output > 0) THEN
            values_k(first:first + count - 1, 1, partner_output) = CONJG(values_k(first:first + count - 1, 1, ik))
         END IF
      END DO
      !$OMP END PARALLEL DO
      IF (PRESENT(profile)) THEN
         profile%seconds(8) = profile%seconds(8) + m_walltime() - t_start
         extract_reads = extract_reads + INT(count/2, int_8)*plan%spectrum_columns + &
                         INT(MODULO(count, 2), int_8)*INT(n_extract, int_8)
      END IF
   END SUBROUTINE transform_batch

! **************************************************************************************************
!> \brief Exchange a batch of grid columns stored in destination-rank order.
!> \param X_ll_q packed columns of all points on this rank
!> \param para_env ...
!> \param fft ...
!> \param counts number of points of each rank
!> \param first first local point of the batch
!> \param batch_width maximum points per destination
!> \param buffer reusable MPI receive storage
!> \param received view of X_ll_q on one rank or of buffer after redistribution
!> \param recv_displs offsets of the source ranks
!> \param n_recv number of local points received
! **************************************************************************************************
   SUBROUTINE receive_ll_batch(X_ll_q, para_env, fft, counts, first, batch_width, &
                               buffer, received, recv_displs, n_recv)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET   :: X_ll_q(:, :, :)
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      TYPE(X_ll_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: counts(0:), first, batch_width
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT), &
         TARGET                                          :: buffer(:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT), POINTER :: received(:)
      INTEGER, INTENT(OUT)                               :: recv_displs(0:), n_recv

      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: sent(:)
      COMPLEX(KIND=dp), TARGET                           :: unused_send(1)
      INTEGER :: i_rank, n_local, n_selected, offset, send_displs(0:para_env%num_pe - 1), &
         send_counts(0:para_env%num_pe - 1)

      n_local = SIZE(X_ll_q, 1)
      send_counts(:) = MAX(0, MIN(batch_width, counts - first + 1))
      n_recv = send_counts(para_env%mepos)
      n_selected = SUM(send_counts)
      recv_displs(:) = fft%ll_displs*n_recv
      offset = SUM(MIN(counts, first - 1))
      sent(1:n_local*n_selected) => X_ll_q(:, :, offset + 1:offset + n_selected)
      IF (para_env%num_pe == 1) THEN
         ! The FFT already stores the columns in receive order.
         received => sent
         RETURN
      END IF

      ! The first batch has the largest receive count.
      IF (.NOT. ALLOCATED(buffer)) ALLOCATE (buffer(MAX(1, SUM(fft%ll_counts)*n_recv)))
      received => buffer
      send_counts(:) = n_local*send_counts
      send_displs(0) = 0
      DO i_rank = 1, para_env%num_pe - 1
         send_displs(i_rank) = send_displs(i_rank - 1) + send_counts(i_rank - 1)
      END DO
      unused_send = z_zero
      IF (n_local == 0) sent => unused_send
      CALL para_env%alltoall(sent, send_counts, send_displs, received, fft%ll_counts*n_recv, recv_displs)
   END SUBROUTINE receive_ll_batch

! **************************************************************************************************
!> \brief Transfer unordered (r_l, r_l') into bounded q batches and consume the Hermitian
!>        column_batches as Z(q)^H χ(q) Z(q), without expanding a full grid matrix.
!> \param X_ll_q Compact q columns in batch and destination order
!> \param para_env ...
!> \param fft (r_l, r_l') ownership and grid column segments of the batch
!> \param q_counts Number of representative q points owned by each rank
!> \param n_grid ...
!> \param n_aux ...
!> \param Z_q interpolation matrices at the q points owned by this rank, MOD(q,P)
!> \param chi_q accumulate the projected Hermitian matrices in compact local q order
!> \param i_time time slice of χ_q
!> \param batch_width Maximum q points per destination and exchange
!> \param n_workers OpenMP workers and column_batch workspaces
!> \param projection_seconds logger-rank projection wall time, excluding transfers
! **************************************************************************************************
   SUBROUTINE project_X_ll_to_ri_basis(X_ll_q, para_env, fft, q_counts, n_grid, n_aux, &
                                       Z_q, chi_q, i_time, batch_width, n_workers, projection_seconds)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET   :: X_ll_q(:, :, :)
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      TYPE(X_ll_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: q_counts(0:), n_grid, n_aux
      COMPLEX(KIND=dp), INTENT(IN) :: Z_q(n_grid, n_aux, q_counts(para_env%mepos))
      TYPE(ri_matrix_of_q_type), INTENT(INOUT)           :: chi_q(:)
      INTEGER, INTENT(IN)                                :: i_time, batch_width, n_workers
      REAL(KIND=dp), INTENT(OUT)                         :: projection_seconds

      CHARACTER(LEN=*), PARAMETER :: routineN = 'project_X_ll_to_ri_basis'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: chi_batch(:, :), column_batch(:, :), &
                                                            work(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, TARGET              :: buffer(:)
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: received(:)
      INTEGER                                            :: capacity, first_col, first_q, first_row, &
                                                            handle, i_job, i_needed, last_col, &
                                                            last_ri_batch, n_cols, n_recv, n_rows, &
                                                            t
      REAL(KIND=dp)                                      :: started
      INTEGER :: recv_displs(0:para_env%num_pe - 1)

      CALL timeset(routineN, handle)

      CPASSERT(SIZE(X_ll_q, 2) == 1)
      CPASSERT(SIZE(X_ll_q, 3) == SUM(q_counts))
      CPASSERT(SIZE(chi_q) == q_counts(para_env%mepos))
      CPASSERT(batch_width > 0 .AND. n_workers > 0)
      ! T = U^H Z has rows only in the grid columns of the batch.
      first_row = fft%first_col
      n_rows = fft%last_col - fft%first_col + 1
      capacity = MIN(batch_width, q_counts(para_env%mepos))
      ALLOCATE (work(n_rows, MERGE(n_aux, 0, capacity > 0)), &
                chi_batch(MERGE(n_aux, 0, capacity > 0), n_aux))
      last_ri_batch = 1 + (n_aux - 1)/ri_columns_per_batch*ri_columns_per_batch
      projection_seconds = 0.0_dp
      CALL fft%gemm%prepare(n_workers)
      DO first_q = 1, MAXVAL(q_counts), batch_width
         CALL receive_ll_batch(X_ll_q, para_env, fft, q_counts, first_q, batch_width, buffer, received, recv_displs, n_recv)
         IF (n_recv == 0) CYCLE
         IF (fft_profile_enabled) started = m_walltime()
         !$OMP PARALLEL DEFAULT(NONE) IF(n_workers > 1) NUM_THREADS(n_workers) &
         !$OMP SHARED(chi_batch, chi_q, fft, first_q, first_row, i_time, last_ri_batch, n_aux, n_grid, n_recv, n_rows) &
         !$OMP SHARED(received, recv_displs, work, Z_q) &
         !$OMP PRIVATE(first_col, i_job, i_needed, last_col, n_cols, column_batch, t)
         t = 1
!$       t = omp_get_thread_num() + 1
         ALLOCATE (column_batch(n_grid, MIN(n_grid, ll_batch_cols)))
         DO i_job = 1, n_recv
            i_needed = first_q + i_job - 1
            ! Each column column_batch of U contributes disjoint rows of T=U^H Z.
            !$OMP DO SCHEDULE(STATIC, 1)
            DO first_col = fft%first_col, fft%last_col, ll_batch_cols
               last_col = MIN(first_col + ll_batch_cols - 1, fft%last_col)
               n_cols = last_col - first_col + 1
               CALL unpack_ll_columns(fft, first_col, n_cols, i_job, received, recv_displs, column_batch)
               CALL fft%gemm%worker(t)%gemm_z('C', 'N', n_cols, n_aux, last_col, z_one, column_batch, n_grid, &
                                              Z_q(1, 1, i_needed), n_grid, z_zero, work(first_col - first_row + 1, 1), n_rows)
            END DO
            !$OMP END DO
            ! The upper triangle of Z^H T + T^H Z in disjoint RI column blocks, added to the real storage.
            !$OMP DO SCHEDULE(DYNAMIC, 1)
            DO first_col = last_ri_batch, 1, -ri_columns_per_batch
               n_cols = MIN(ri_columns_per_batch, n_aux - first_col + 1)
               IF (first_col > 1) THEN
                  CALL fft%gemm%worker(t)%gemm_z('C', 'N', first_col - 1, n_cols, n_rows, z_one, &
                                                 Z_q(first_row, 1, i_needed), n_grid, work(1, first_col), n_rows, &
                                                 z_zero, chi_batch(1, first_col), n_aux)
                  CALL fft%gemm%worker(t)%gemm_z('C', 'N', first_col - 1, n_cols, n_rows, z_one, work, n_rows, &
                                                 Z_q(first_row, first_col, i_needed), n_grid, z_one, chi_batch(1, first_col), n_aux)
               END IF
               CALL zher2k('U', 'C', n_cols, n_rows, z_one, Z_q(first_row, first_col, i_needed), n_grid, &
                           work(1, first_col), n_rows, 0.0_dp, chi_batch(first_col, first_col), n_aux)
               CALL add_hermitian_columns_to_real(chi_batch, first_col, n_cols, chi_q(i_needed)%values(:, :, i_time))
            END DO
            !$OMP END DO
         END DO
         DEALLOCATE (column_batch)
         !$OMP END PARALLEL
         IF (fft_profile_enabled) projection_seconds = projection_seconds + m_walltime() - started
      END DO

      CALL timestop(handle)

   END SUBROUTINE project_X_ll_to_ri_basis

! **************************************************************************************************
!> \brief Project a Hermitian interaction X(q), W(q,iτ) or the RI Coulomb interaction V(q), as
!> Z X Z^H on the (r_l, r_l') of the batch, then exchange its column_batches. Its columns l' of the
!> batch are Z (Z_l' X)^H, so X is applied to the rows of Z of the batch columns only.
!> D(q) and d(q) come from real-space real coefficients, so the RI fit obeys Z(-q)=Z(q)*.
!> Apply the same conjugation to the projected W after exchanging it with the (r_l, r_l') owners.
!> \param n_grid number of RI-RS grid points
!> \param n_RI number of RI functions
!> \param Z_q ...
!> \param interaction_q Compact local Hermitian matrices X(q) in real storage
!> \param itime ...
!> \param para_env ...
!> \param work shared geometry and exchange layout
!> \param X_ll_q ...
!> \param further_q X_ll_q at the further q points outside the q mesh instead of the q mesh
! **************************************************************************************************
   SUBROUTINE project_ri_matrix_to_X_ll(n_grid, n_RI, Z_q, interaction_q, itime, para_env, work, &
                                        X_ll_q, further_q)
      INTEGER, INTENT(IN)                                :: n_grid, n_RI
      COMPLEX(KIND=dp), INTENT(IN)                       :: Z_q(n_grid, n_RI, *)
      TYPE(ri_matrix_of_q_type), INTENT(IN)              :: interaction_q(:)
      INTEGER, INTENT(IN)                                :: itime
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(X_ll_fft_type), INTENT(IN)                    :: work
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT), TARGET  :: X_ll_q(:, :, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: further_q

      CHARACTER(LEN=*), PARAMETER :: routineN = 'project_ri_matrix_to_X_ll'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: column_batch(:, :), sent(:), &
                                                            X_columns(:, :), ZX(:, :, :)
      INTEGER :: first_col, handle, i_first, i_q, i_z, n_aux_cols, n_cols, n_ll, n_owned, n_q, &
         n_q_local, n_rank, n_round, n_rows, n_scheduled, n_threads, owner_shift, ri_block, t
      INTEGER, ALLOCATABLE                               :: input_to_native(:), jobs(:), &
                                                            q_source(:), recv_counts(:), &
                                                            recv_displs(:)
      LOGICAL                                            :: points_are_further_q

      CALL timeset(routineN, handle)

      n_q_local = SIZE(interaction_q)
      n_q = SIZE(X_ll_q, 3)
      n_rank = para_env%num_pe
      n_ll = SUM(work%ll_counts)
      CPASSERT(SIZE(X_ll_q, 1) == work%ll_counts(para_env%mepos))
      CPASSERT(ALLOCATED(work%q_source))
      ! Rank MOD(q,P) owns q; the further points follow the mesh points
      points_are_further_q = .FALSE.
      IF (PRESENT(further_q)) points_are_further_q = further_q
      IF (points_are_further_q) THEN
         owner_shift = 1 + SIZE(work%q_source)
         ALLOCATE (input_to_native, SOURCE=work%further_q_to_native)
         ALLOCATE (q_source, SOURCE=work%further_q_source)
      ELSE
         owner_shift = 1
         ALLOCATE (input_to_native, SOURCE=work%input_to_native)
         ALLOCATE (q_source, SOURCE=work%q_source)
      END IF
      CPASSERT(SIZE(q_source) == n_q)
      n_rows = work%last_col - work%first_col + 1
      ALLOCATE (sent(MAX(1, n_ll*MIN(n_q_local, work%k_batch))), ZX(n_rows, n_RI, MIN(n_q_local, work%k_batch)), &
                jobs(work%k_batch), recv_counts(0:n_rank - 1), recv_displs(0:n_rank - 1))
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      CALL work%gemm%prepare(n_threads)
      ri_block = MAX(64, (n_RI + n_threads - 1)/n_threads)

      DO i_first = 1, n_q, n_rank*work%k_batch
         n_round = MIN(n_rank*work%k_batch, n_q - i_first + 1)
         CALL mpi_batches_of_ll(work, q_source, para_env, i_first, n_round, owner_shift, &
                                jobs, n_owned, n_scheduled, recv_counts, recv_displs, &
                                input_to_native)
         IF (n_scheduled == 0) CYCLE

         !$OMP PARALLEL DEFAULT(NONE) IF(n_owned > 0) &
         !$OMP SHARED(Z_q, ZX, interaction_q, itime, work, sent, jobs, n_owned, n_grid, n_RI, n_rows, ri_block) &
         !$OMP PRIVATE(first_col, i_q, i_z, n_aux_cols, n_cols, column_batch, X_columns, t)
         t = 1
!$       t = omp_get_thread_num() + 1
         ALLOCATE (column_batch(n_grid, MIN(n_grid, ll_batch_cols)), X_columns(n_RI, ri_block))
         !$OMP DO COLLAPSE(2) SCHEDULE(STATIC)
         DO i_q = 1, n_owned
            DO first_col = 1, n_RI, ri_block
               i_z = work%local_index_of_q(jobs(i_q))
               n_aux_cols = MIN(ri_block, n_RI - first_col + 1)
               CALL hermitian_columns_from_real(interaction_q(i_z)%values(:, :, itime), first_col, n_aux_cols, X_columns)
               CALL work%gemm%worker(t)%gemm_z('N', 'N', n_rows, n_aux_cols, n_RI, z_one, &
                                               Z_q(work%first_col, 1, i_z), n_grid, X_columns, n_RI, &
                                               z_zero, ZX(1, first_col, i_q), n_rows)
            END DO
         END DO
         !$OMP END DO
         !$OMP DO COLLAPSE(2) SCHEDULE(STATIC, 1)
         DO i_q = 1, n_owned
            DO first_col = work%first_col, work%last_col, ll_batch_cols
               i_z = work%local_index_of_q(jobs(i_q))
               n_cols = MIN(ll_batch_cols, work%last_col - first_col + 1)
               CALL ll_products_of_columns(work%gemm%worker(t), n_grid, n_RI, first_col, n_cols, Z_q(:, :, i_z), &
                                           ZX(first_col - work%first_col + 1, 1, i_q), n_rows, column_batch)
               CALL pack_ll_columns(work, first_col, n_cols, column_batch, n_owned, i_q, sent)
            END DO
         END DO
         !$OMP END DO
         DEALLOCATE (column_batch, X_columns)
         !$OMP END PARALLEL

         CALL send_receive_ll_batch(work, q_source, para_env, i_first, n_round, owner_shift, &
                                    n_owned, sent, recv_counts, recv_displs, X_ll_q)
      END DO
      CALL fill_conjugate_ll(q_source, X_ll_q)

      CALL timestop(handle)

   END SUBROUTINE project_ri_matrix_to_X_ll

! **************************************************************************************************
!> \brief Add the upper triangle of columns first_col, ..., first_col + n_cols - 1 of a Hermitian
!>        matrix A to its real storage (ri_matrix_of_q_type): Re A_PQ at (P,Q), Im A_PQ at (Q,P).
!> \param A Hermitian matrix; only the upper triangle of these columns is read
!> \param first_col first column
!> \param n_cols number of columns
!> \param A_real real storage of A
! **************************************************************************************************
   SUBROUTINE add_hermitian_columns_to_real(A, first_col, n_cols, A_real)
      COMPLEX(KIND=dp), INTENT(IN)                       :: A(:, :)
      INTEGER, INTENT(IN)                                :: first_col, n_cols
      REAL(KIND=dp), INTENT(INOUT)                       :: A_real(:, :)

      INTEGER                                            :: Q

      DO Q = first_col, first_col + n_cols - 1
         A_real(1:Q, Q) = A_real(1:Q, Q) + REAL(A(1:Q, Q), dp)
         A_real(Q, 1:Q - 1) = A_real(Q, 1:Q - 1) + AIMAG(A(1:Q - 1, Q))
      END DO
   END SUBROUTINE add_hermitian_columns_to_real

! **************************************************************************************************
!> \brief Columns first_col, ..., first_col + n_cols - 1 of a Hermitian matrix A from its real
!>        storage (ri_matrix_of_q_type): A_PQ = Re + i Im for P < Q and A_PQ = (A_QP)* for P > Q.
!> \param A_real real storage of A
!> \param first_col first column
!> \param n_cols number of columns
!> \param A_columns the columns of A
! **************************************************************************************************
   SUBROUTINE hermitian_columns_from_real(A_real, first_col, n_cols, A_columns)
      REAL(KIND=dp), INTENT(IN)                          :: A_real(:, :)
      INTEGER, INTENT(IN)                                :: first_col, n_cols
      COMPLEX(KIND=dp), INTENT(OUT)                      :: A_columns(:, :)

      INTEGER                                            :: j, n, Q

      n = SIZE(A_real, 1)
      DO j = 1, n_cols
         Q = first_col + j - 1
         A_columns(1:Q - 1, j) = CMPLX(A_real(1:Q - 1, Q), A_real(Q, 1:Q - 1), KIND=dp)
         A_columns(Q, j) = CMPLX(A_real(Q, Q), 0.0_dp, KIND=dp)
         A_columns(Q + 1:n, j) = CMPLX(A_real(Q, Q + 1:n), -A_real(Q + 1:n, Q), KIND=dp)
      END DO
   END SUBROUTINE hermitian_columns_from_real

! **************************************************************************************************
!> \brief Products H(p) Y(p) of the Hermitian grid matrices H_ll'(p) of the k or q points p from
!>        X_ll_fft_execute with grid vectors Y(p) of the owner of p: each point is sent to its
!>        owner, which adds the grid columns of the batch, H Y = U Y + Uᴴ Y with
!>        U = triu(H,1) + diag(H)/2 of unpack_ll_columns.
!> \param X_ll_q H_ll'(p), indexed
!>        ((r_l, r_l') of this rank, 1, point p in destination order within each batch)
!> \param para_env parallel environment of the ranks that own the points
!> \param fft (r_l, r_l') and grid columns of the batch
!> \param counts number of points of each rank, indexed (rank), from 0
!> \param vectors Y(p), indexed (grid point l, vector, own point)
!> \param products accumulate H Y on the grid or Y† U† Y in the vector basis
!> \param batch_width points per rank per exchange (default one)
!> \param project accumulate Y† U† Y only. Complete the Hermitian sum after all batches.
!> \param local_indices local point for each received matrix (default all local points)
! **************************************************************************************************
   SUBROUTINE add_ll_matrices_times_vectors(X_ll_q, para_env, fft, counts, vectors, &
                                            products, batch_width, project, local_indices)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET   :: X_ll_q(:, :, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(X_ll_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: counts(0:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: vectors(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: products(:, :, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: batch_width
      LOGICAL, INTENT(IN), OPTIONAL                      :: project
      INTEGER, INTENT(IN), OPTIONAL                      :: local_indices(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_ll_matrices_times_vectors'

      TYPE(local_gemm_pool_type)                         :: projection_pool
      COMPLEX(KIND=dp), ALLOCATABLE, TARGET              :: buffer(:), ll_columns(:, :, :), &
                                                            work(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: received(:)
      INTEGER :: block_size, first, handle, i_job, iv, job, last, n_grid, n_jobs, n_output, &
                 n_parts, n_recv, n_vectors, n_workers, width
      LOGICAL                                            :: projected
      INTEGER :: recv_displs(0:para_env%num_pe - 1)

      CALL timeset(routineN, handle)

      n_grid = SIZE(vectors, 1)
      n_vectors = SIZE(vectors, 2)
      projected = .FALSE.
      IF (PRESENT(project)) projected = project
      n_output = MERGE(n_vectors, n_grid, projected)
      CPASSERT(SIZE(products, 1) == n_output)
      CPASSERT(SIZE(products, 2) == n_vectors)
      CPASSERT(SIZE(products, 3) == SIZE(vectors, 3))
      IF (SIZE(X_ll_q, 1, KIND=int_8)*para_env%num_pe > HUGE(0) .OR. &
          INT(MAX(n_grid, n_output), int_8)*n_vectors > HUGE(0)) THEN
         CALL cp_abort(__LOCATION__, &
                       "RI-RS: MPI counts or matrix sizes in the grid projection exceed the default integer range.")
      END IF
      CPASSERT(SIZE(X_ll_q, 2) == 1)
      CPASSERT(SIZE(X_ll_q, 3) == SUM(counts))
      IF (PRESENT(local_indices)) THEN
         CPASSERT(SIZE(local_indices) == counts(para_env%mepos))
      ELSE
         CPASSERT(SIZE(vectors, 3) == counts(para_env%mepos))
      END IF
      width = 1
      IF (PRESENT(batch_width)) width = batch_width
      CPASSERT(width > 0 .AND. width <= MAX(1, fft%k_batch))
      ! On one rank the receive buffer aliases X_ll_q, so only the local offsets limit the batch.
      IF (projected .AND. para_env%num_pe == 1) width = MAX(1, MIN(counts(0), HUGE(0)/MAX(1, SIZE(X_ll_q, 1))))
      ! When a large triangle limits the number of k points per exchange, split the AO columns too.
      n_jobs = MIN(width, counts(para_env%mepos))
      n_workers = 1
!$    n_workers = omp_get_max_threads()
      n_parts = 1
      IF (projected) n_parts = MAX(1, MIN(n_vectors/ll_batch_cols, n_workers/MAX(1, n_jobs)))
      n_workers = MAX(1, MIN(n_workers, n_jobs*n_parts))
      IF (projected) THEN
         CALL prepare_matrices(projection_pool, n_workers, para_env%num_pe, &
                               [2_int_8*n_grid*n_vectors, 2_int_8*n_vectors*n_vectors, &
                                2_int_8*n_grid*MIN(n_grid, ll_batch_cols), 2_int_8*ll_batch_cols*n_vectors], &
                               [1, 1, 1, 1], n_parts)
         n_workers = SIZE(projection_pool%worker)
      ELSE
         CALL fft%gemm%prepare(n_workers)
      END IF
      block_size = MAX(1, (n_vectors + n_parts - 1)/n_parts)
      ALLOCATE (ll_columns(n_grid, MIN(n_grid, ll_batch_cols), n_workers))
      IF (projected) ALLOCATE (work(ll_batch_cols, block_size, n_workers))
      DO first = 1, MAXVAL(counts), width
         CALL receive_ll_batch(X_ll_q, para_env, fft, counts, first, width, buffer, received, recv_displs, n_recv)
         IF (n_recv == 0 .OR. n_vectors == 0) CYCLE
         ! With one worker all columns are one block. No OpenMP region here, because inside a region
         ! (even an inactive one) every call of an OpenMP-threaded BLAS creates new threads.
         IF (n_workers == 1) THEN
            CPASSERT(block_size == n_vectors)
            DO i_job = 1, n_recv
               job = first + i_job - 1
               IF (PRESENT(local_indices)) job = local_indices(job)
               CALL apply_columns(i_job, 1, n_vectors, vectors(:, :, job), products(:, :, job))
            END DO
            CYCLE
         END IF
         ! Each worker updates disjoint columns in the original grid order.
         !$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) SCHEDULE(STATIC) NUM_THREADS(n_workers) &
         !$OMP SHARED(first, n_recv, n_vectors, block_size, vectors, products, local_indices) PRIVATE(job, last)
         DO i_job = 1, n_recv
            DO iv = 1, n_vectors, block_size
               job = first + i_job - 1
               IF (PRESENT(local_indices)) job = local_indices(job)
               last = MIN(iv + block_size - 1, n_vectors)
               CALL apply_columns(i_job, iv, last - iv + 1, vectors(:, :, job), products(:, iv:last, job))
            END DO
         END DO
         !$OMP END PARALLEL DO
      END DO
      CALL projection_pool%release()
      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Apply the triangular grid panels to one point and a block of vector columns.
!> \param point point within this receive batch
!> \param iv first column of Y to process
!> \param nv number of columns
!> \param Y full set of grid vectors
!> \param out_columns output columns on the grid or in the AO basis
! **************************************************************************************************
      RECURSIVE SUBROUTINE apply_columns(point, iv, nv, Y, out_columns)
         INTEGER, INTENT(IN)                                :: point, iv, nv
         COMPLEX(KIND=dp), INTENT(IN), TARGET               :: Y(n_grid, n_vectors)
         COMPLEX(KIND=dp), INTENT(INOUT), TARGET            :: out_columns(n_output, nv)

         INTEGER                                            :: first_col, last_col, n_cols, t
         TYPE(local_zmatrix)                                :: ao_columns, grid_vectors, &
                                                               panel_columns, projected_work

         t = 1
!$       t = omp_get_thread_num() + 1
         IF (projected) THEN
            CALL grid_vectors%create(projection_pool, Y)
            CALL ao_columns%create(projection_pool, out_columns)
            CALL panel_columns%create(projection_pool, ll_columns(:, :, t))
            CALL projected_work%create(projection_pool, work(:, :, t))
            CALL grid_vectors%upload(Y)
            CALL ao_columns%upload(out_columns)
         END IF
         DO first_col = fft%first_col, fft%last_col, ll_batch_cols
            last_col = MIN(first_col + ll_batch_cols - 1, fft%last_col)
            n_cols = last_col - first_col + 1
            CALL unpack_ll_columns(fft, first_col, n_cols, point, received, recv_displs, ll_columns(:, :, t))
            IF (projected) THEN
               ! W = U(:,C)† Y(:,J), then add Y(C,:)† W to the AO columns J.
               CALL panel_columns%upload(ll_columns(:, :, t), n_cols)
               CALL projection_pool%worker(t)%gemm('C', 'N', n_cols, nv, last_col, z_one, panel_columns, &
                                                   grid_vectors, z_zero, projected_work, multiplier_col=iv)
               CALL projection_pool%worker(t)%gemm('C', 'N', n_vectors, nv, n_cols, z_one, grid_vectors, &
                                                   projected_work, z_one, ao_columns, factor_row=first_col)
            ELSE
               CALL fft%gemm%worker(t)%gemm_z('N', 'N', last_col, nv, n_cols, z_one, ll_columns(1, 1, t), n_grid, &
                                              Y(first_col, iv), n_grid, z_one, out_columns, n_grid)
               CALL fft%gemm%worker(t)%gemm_z('C', 'N', n_cols, nv, last_col, z_one, ll_columns(1, 1, t), n_grid, &
                                              Y(1, iv), n_grid, z_one, out_columns(first_col, 1), n_grid)
            END IF
         END DO
         IF (projected) THEN
            CALL ao_columns%download(out_columns)
            CALL projected_work%free()
            CALL panel_columns%free()
            CALL ao_columns%free()
            CALL grid_vectors%free()
         END IF
      END SUBROUTINE apply_columns
   END SUBROUTINE add_ll_matrices_times_vectors

! **************************************************************************************************
!> \brief Decode an unordered (r_l, r_l') p=i+j(j-1)/2, 1<=i<=j.
!> Integer corrections keep the triangular boundaries exact for large grids.
!> \param i_ll packed upper-triangle index
!> \param il row
!> \param ilp column
! **************************************************************************************************
   PURE SUBROUTINE ll_indices(i_ll, il, ilp)
      INTEGER(KIND=int_8), INTENT(IN) :: i_ll
      INTEGER, INTENT(OUT)                               :: il, ilp

      INTEGER(KIND=int_8)                                :: column

      column = INT((1.0_dp + SQRT(8.0_dp*REAL(i_ll, dp) - 7.0_dp))/2.0_dp, int_8)
      DO WHILE (column*(column + 1_int_8)/2_int_8 < i_ll)
         column = column + 1_int_8
      END DO
      DO WHILE (column*(column - 1_int_8)/2_int_8 >= i_ll)
         column = column - 1_int_8
      END DO
      ilp = INT(column)
      il = INT(i_ll - column*(column - 1_int_8)/2_int_8)
   END SUBROUTINE ll_indices

! **************************************************************************************************
!> \brief Nearest lattice image of an unordered (r_l, r_l'), including both half-cell ties.
!> \param il row of the unordered (r_l, r_l')
!> \param ilp column of the unordered (r_l, r_l')
!> \param fractional_grid periodic fractional grid coordinates
!> \param ll_shift lower nearest image on a tie
!> \param ll_tie directions with two equidistant images
! **************************************************************************************************
   PURE SUBROUTINE ll_nearest_image(il, ilp, fractional_grid, ll_shift, ll_tie)
      INTEGER, INTENT(IN)                                :: il, ilp
      REAL(KIND=dp), INTENT(IN)                          :: fractional_grid(:, :)
      INTEGER, INTENT(OUT)                               :: ll_shift(3)
      LOGICAL, INTENT(OUT)                               :: ll_tie(3)

      INTEGER                                            :: idir
      REAL(KIND=dp)                                      :: delta(3), half_boundary, tolerance

      delta = fractional_grid(:, il) - fractional_grid(:, ilp)
      ll_shift = NINT(delta)
      ll_tie = .FALSE.
      DO idir = 1, 3
         half_boundary = ANINT(delta(idir) - 0.5_dp) + 0.5_dp
         tolerance = 64.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, ABS(delta(idir)))
         IF (ABS(delta(idir) - half_boundary) <= tolerance) THEN
            ll_shift(idir) = NINT(half_boundary - 0.5_dp)
            ll_tie(idir) = .TRUE.
         END IF
      END DO
   END SUBROUTINE ll_nearest_image

! **************************************************************************************************
!> \brief Finite-supercell image weight, averaged over equidistant (r_l, r_l') centers.
!> \param c image relative to the lower (r_l, r_l') center
!> \param n_mesh mesh length
!> \param tie two equidistant centers
!> \param boundary weight of a supercell endpoint
!> \return image weight
! **************************************************************************************************
   PURE REAL(KIND=dp) FUNCTION image_weight(c, n_mesh, tie, boundary) RESULT(weight)
      INTEGER, INTENT(IN)                                :: c, n_mesh
      LOGICAL, INTENT(IN)                                :: tie
      REAL(KIND=dp), INTENT(IN)                          :: boundary

      INTEGER                                            :: i_center, n_centers

      n_centers = MERGE(2, 1, tie)
      weight = 0.0_dp
      DO i_center = 0, n_centers - 1
         IF (2*ABS(c - i_center) < n_mesh) THEN
            weight = weight + 1.0_dp/REAL(n_centers, dp)
         ELSE IF (2*ABS(c - i_center) == n_mesh) THEN
            weight = weight + boundary/REAL(n_centers, dp)
         END IF
      END DO
   END FUNCTION image_weight

! **************************************************************************************************
!> \brief Signed stencil numerator on an inversion-closed mesh, with denominator 64.
!> All centered images share exp(2π i offset·cell); their remaining phases are signs.
!> Each one-axis image weight is a multiple of 1/4, including half-cell averaging.
!> \param cell canonical source cell
!> \param shift lower (r_l, r_l') center
!> \param tie half-cell ties
!> \param nmesh Born-von Karman mesh
!> \param half_shift twice the mesh-scaled reciprocal offset
!> \param displacement grid-point displacement in Cartesian coordinates
!> \param hmat lattice matrix
!> \param cutoff_squared squared distance cutoff; nonpositive disables truncation
!> \return signed image-weight numerator
! **************************************************************************************************
   PURE INTEGER FUNCTION ll_stencil_weight(cell, shift, tie, nmesh, half_shift, &
                                           displacement, hmat, cutoff_squared) RESULT(numerator)
      INTEGER, INTENT(IN)                                :: cell(3), shift(3)
      LOGICAL, INTENT(IN)                                :: tie(3)
      INTEGER, INTENT(IN)                                :: nmesh(3), half_shift(3)
      REAL(KIND=dp), INTENT(IN)                          :: displacement(3), hmat(3, 3), &
                                                            cutoff_squared

      INTEGER                                            :: base(3), ix, iy, iz, translated(3), &
                                                            weight, weights(0:1, 3)
      REAL(KIND=dp)                                      :: boundary(3), distance(3)

      base = MODULO(cell - shift + nmesh/2, nmesh) - nmesh/2
      boundary = 0.5_dp*REAL(1 - MODULO(half_shift, 2), dp)
      DO ix = 1, 3
         weights(:, ix) = NINT(4.0_dp*[image_weight(base(ix), nmesh(ix), tie(ix), boundary(ix)), &
                                       image_weight(base(ix) + nmesh(ix), nmesh(ix), tie(ix), boundary(ix))])
      END DO
      ! Without a distance cutoff, the image sum separates into three one-axis sums.
      IF (cutoff_squared <= 0.0_dp) THEN
         numerator = PRODUCT(weights(0, :) + (1 - 2*MODULO(half_shift, 2))*weights(1, :))
         IF (MODULO(DOT_PRODUCT(half_shift, (shift + base - cell)/nmesh), 2) /= 0) numerator = -numerator
         RETURN
      END IF
      numerator = 0
      DO iz = 0, 1
         IF (weights(iz, 3) == 0) CYCLE
         DO iy = 0, 1
            IF (weights(iy, 2) == 0) CYCLE
            DO ix = 0, 1
               weight = weights(ix, 1)*weights(iy, 2)*weights(iz, 3)
               IF (weight == 0) CYCLE
               translated = shift + base + nmesh*[ix, iy, iz]
               distance = displacement - MATMUL(hmat, REAL(translated, dp))
               IF (SUM(distance**2) > cutoff_squared) CYCLE
               IF (MODULO(DOT_PRODUCT(half_shift, (translated - cell)/nmesh), 2) /= 0) weight = -weight
               numerator = numerator + weight
            END DO
         END DO
      END DO
   END FUNCTION ll_stencil_weight

! **************************************************************************************************
!> \brief Compute a column column_batch of A B^H through its last diagonal.
!> \param ctx GEMM context of the calling thread
!> \param n grid points
!> \param ninner contracted dimension
!> \param first first column of the column_batch
!> \param width number of columns
!> \param left A
!> \param right rows first, ..., first+width-1 of B; the caller supplies a Hermitian product
!> \param ld_right leading dimension of right
!> \param column_batch ...
! **************************************************************************************************
   SUBROUTINE ll_products_of_columns(ctx, n, ninner, first, width, left, right, ld_right, column_batch)
      TYPE(local_gemm_ctxt_type), INTENT(INOUT)          :: ctx
      INTEGER, INTENT(IN)                                :: n, ninner, first, width
      COMPLEX(KIND=dp), INTENT(IN)                       :: left(n, ninner)
      INTEGER, INTENT(IN)                                :: ld_right
      COMPLEX(KIND=dp), INTENT(IN)                       :: right(ld_right, ninner)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: column_batch(n, width)

      INTEGER                                            :: col, row

      CALL ctx%gemm('N', 'C', first + width - 1, width, ninner, z_one, left, n, &
                    right, ld_right, z_zero, column_batch, n)
      DO col = 1, width
         row = first + col - 1
         column_batch(row, col) = CMPLX(REAL(column_batch(row, col), dp), 0.0_dp, dp)
      END DO
   END SUBROUTINE ll_products_of_columns

! **************************************************************************************************
!> \brief Range of the cells c around the nearest lattice image of a (r_l, r_l')
!>        (r_l, r_l') that enter a sum over the images of the supercell of the k mesh, and the
!>        weight of every such cell: 1 inside the supercell, the boundary weight
!>        (1 + cos(2π q_1 N))/4 of the first point q_1 of the q mesh on its two end points (the
!>        summands e^{iq·R} X_ll'(R) Y_ll'(R) of the stencil products are periodic on a Γ-centred
!>        q mesh), averaged
!>        over the two nearest images in the directions in which a (r_l, r_l') has two
!>        equidistant images.
!>        All (r_l, r_l') share one range, with one more cell in every direction in which any (r_l,
!>        r_l') has two equidistant images.
!> \param ri_rs_kp RI-RS grid points, cell and q mesh
!> \param env ranks that share all (r_l, r_l')
!> \param first_image first cell c in every direction
!> \param last_image last cell c in every direction
!> \param image_weights weight of the cell c in direction i_dim, indexed
!>        (c - first_image(i_dim) + 1, i_dim, tied), tied = 1 for a (r_l, r_l') with two equidistant
!>        images in this direction, else 0
!> \param k_mesh mesh of the supercell instead of the q mesh of ri_rs_kp (X_ll_fft_create)
! **************************************************************************************************
   SUBROUTINE image_weights_of_ll(ri_rs_kp, env, first_image, last_image, image_weights, k_mesh)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      INTEGER, INTENT(OUT)                               :: first_image(3), last_image(3)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: image_weights(:, :, :)
      TYPE(kpoint_type), OPTIONAL, POINTER               :: k_mesh

      INTEGER                                            :: i_dim, i_image, il, ilp, n_grid, &
                                                            nmesh(3), shift(3), tied, &
                                                            tied_directions(3)
      INTEGER(KIND=int_8)                                :: first_ll, i_ll, n_ll
      LOGICAL                                            :: tie(3)
      REAL(KIND=dp)                                      :: boundary(3)
      REAL(KIND=dp), ALLOCATABLE                         :: fractional_grid(:, :)
      TYPE(kpoint_type), POINTER                         :: q_mesh

      q_mesh => ri_rs_kp%qpoints
      IF (PRESENT(k_mesh)) q_mesh => k_mesh
      n_grid = ri_rs_kp%ri_rs%n_grid_points
      n_ll = INT(n_grid, int_8)*(n_grid + 1_int_8)/2
      first_ll = ll_boundary(n_ll, env%mepos, env%num_pe) + 1
      n_ll = ll_boundary(n_ll, env%mepos + 1, env%num_pe) - first_ll + 1
      ALLOCATE (fractional_grid(3, n_grid))
      fractional_grid(:, :) = MATMUL(ri_rs_kp%ri_rs%cell%h_inv, ri_rs_kp%ri_rs%grid_points)
      DO i_dim = 1, 3
         IF (ri_rs_kp%ri_rs%cell%perd(i_dim) == 0) fractional_grid(i_dim, :) = 0.0_dp
      END DO
      tied_directions(:) = 0
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(first_ll, fractional_grid, n_ll) PRIVATE(i_ll, il, ilp, shift, tie) &
      !$OMP REDUCTION(MAX:tied_directions)
      DO i_ll = 1, n_ll
         CALL ll_indices(first_ll + i_ll - 1, il, ilp)
         CALL ll_nearest_image(il, ilp, fractional_grid, shift, tie)
         tied_directions(:) = MAX(tied_directions, MERGE(1, 0, tie))
      END DO
      !$OMP END PARALLEL DO
      CALL env%max(tied_directions)
      DEALLOCATE (fractional_grid)

      nmesh = q_mesh%nkp_grid
      boundary = 0.25_dp*(1.0_dp + COS(twopi*q_mesh%xkp(:, 1)*nmesh))
      ! Leave out the end points with zero weight for both nearest images.
      first_image = -nmesh/2
      DO i_dim = 1, 3
         IF (image_weight(first_image(i_dim), nmesh(i_dim), .FALSE., boundary(i_dim)) == 0.0_dp) THEN
            first_image(i_dim) = first_image(i_dim) + 1
         END IF
      END DO
      last_image = -first_image + tied_directions
      ALLOCATE (image_weights(MAXVAL(last_image - first_image + 1), 3, 0:1))
      DO tied = 0, 1
         DO i_dim = 1, 3
            DO i_image = first_image(i_dim), last_image(i_dim)
               image_weights(i_image - first_image(i_dim) + 1, i_dim, tied) = &
                  image_weight(i_image, nmesh(i_dim), tied == 1, boundary(i_dim))
            END DO
         END DO
      END DO

   END SUBROUTINE image_weights_of_ll

! **************************************************************************************************
!> \brief X_ll'(k) = Σ_R e^{2πik·R} X_ll'(R) of the (r_l, r_l') of this rank at any k points.
!>        Every (r_l, r_l') sums its images R = s + c around the lattice shift s nearest to
!>        H⁻¹(r_l - r_l'), weighted by image_weights in each direction (image_weights_of_ll); on the
!>        k mesh this is the lattice FFT of X_ll_fft_execute. All (r_l, r_l') share the phases
!>        e^{2πik·c}, so batches of (r_l, r_l') are summed by two real GEMMs.
!> \param fft image shift s, ties and displacement of the (r_l, r_l') of this rank
!> \param values_R X_ll'(R) on the cells of the k mesh, indexed (ll', 1, cell)
!> \param nmesh k mesh of values_R
!> \param first_image first cell c in every direction
!> \param last_image last cell c in every direction
!> \param image_weights weights of the cells c of image_weights_of_ll
!> \param xkp k points in units of the reciprocal lattice vectors
!> \param values_k X_ll'(k) is written to the columns of values_k, indexed (ll', column)
!> \param columns column of values_k of every k point
!> \param hmat cell matrix, given with cutoff_squared
!> \param cutoff_squared images with |r_l - r_l' - R|² above this value are left out
!> \param antiperiodic directions i in which X_ll'(R + N_i a_i) = -X_ll'(R)
! **************************************************************************************************
   SUBROUTINE ll_images_at_k_points(fft, values_R, nmesh, first_image, last_image, image_weights, &
                                    xkp, &
                                    values_k, columns, hmat, cutoff_squared, antiperiodic)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: fft
      REAL(KIND=dp), INTENT(IN)                          :: values_R(:, :, :)
      INTEGER, INTENT(IN)                                :: nmesh(3), first_image(3), last_image(3)
      REAL(KIND=dp), INTENT(IN)                          :: image_weights(:, :, 0:), xkp(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: values_k(:, :)
      INTEGER, INTENT(IN)                                :: columns(:)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: hmat(3, 3), cutoff_squared
      LOGICAL, INTENT(IN), OPTIONAL                      :: antiperiodic(3)

      INTEGER                                            :: c1, c2, c3, i_c, i_first, i_k, i_ll, &
                                                            i_local, lower(3), n_c, n_k, n_ll, &
                                                            shift(3), sign_of_wrap(3), tied(3), &
                                                            wrapped(3)
      REAL(KIND=dp)                                      :: angle, cell(3, 3), cutoff, distance(3), &
                                                            weight
      REAL(KIND=dp), ALLOCATABLE                         :: cos_c(:, :), images(:, :), sin_c(:, :), &
                                                            sum_im(:, :), sum_re(:, :)

      n_k = SIZE(xkp, 2)
      IF (n_k == 0) RETURN
      cutoff = -1.0_dp
      cell(:, :) = 0.0_dp
      IF (PRESENT(cutoff_squared)) THEN
         cutoff = cutoff_squared
         cell(:, :) = hmat
      END IF
      lower = -nmesh/2
      ! X_ll'(R + n N_i a_i) = (-1)^(n sign_of_wrap(i)) X_ll'(R)
      sign_of_wrap(:) = 0
      IF (PRESENT(antiperiodic)) sign_of_wrap(:) = MERGE(1, 0, antiperiodic)
      n_c = PRODUCT(last_image - first_image + 1)
      ALLOCATE (cos_c(n_c, n_k), sin_c(n_c, n_k))
      DO i_k = 1, n_k
         i_c = 0
         DO c3 = first_image(3), last_image(3)
            DO c2 = first_image(2), last_image(2)
               DO c1 = first_image(1), last_image(1)
                  i_c = i_c + 1
                  angle = twopi*DOT_PRODUCT(xkp(:, i_k), REAL([c1, c2, c3], dp))
                  cos_c(i_c, i_k) = COS(angle)
                  sin_c(i_c, i_k) = SIN(angle)
               END DO
            END DO
         END DO
      END DO

      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(cell, columns, cos_c, cutoff, fft, first_image, image_weights, last_image) &
      !$OMP SHARED(lower, n_c, n_k, nmesh, sign_of_wrap, sin_c, values_k, values_R, xkp) &
      !$OMP PRIVATE(angle, c1, c2, c3, distance, i_c, i_first, i_k, i_ll, i_local, images) &
      !$OMP PRIVATE(n_ll, shift) &
      !$OMP PRIVATE(sum_im, sum_re, tied, weight, wrapped)
      ALLOCATE (images(n_c, ll_images_batch), sum_re(ll_images_batch, n_k), &
                sum_im(ll_images_batch, n_k))
      !$OMP DO SCHEDULE(DYNAMIC)
      DO i_first = 1, SIZE(values_R, 1), ll_images_batch
         n_ll = MIN(ll_images_batch, SIZE(values_R, 1) - i_first + 1)
         DO i_ll = 1, n_ll
            i_local = i_first + i_ll - 1
            shift = fft%image_shift(:, i_local)
            tied = INT(fft%image_tie(:, i_local))
            i_c = 0
            DO c3 = first_image(3), last_image(3)
               DO c2 = first_image(2), last_image(2)
                  DO c1 = first_image(1), last_image(1)
                     i_c = i_c + 1
                     images(i_c, i_ll) = 0.0_dp
                     weight = image_weights(c1 - first_image(1) + 1, 1, tied(1))* &
                              image_weights(c2 - first_image(2) + 1, 2, tied(2))* &
                              image_weights(c3 - first_image(3) + 1, 3, tied(3))
                     IF (weight == 0.0_dp) CYCLE
                     IF (cutoff > 0.0_dp) THEN
                        distance = fft%displacement(:, i_local) - &
                                   MATMUL(cell, REAL(shift + [c1, c2, c3], dp))
                        IF (SUM(distance**2) > cutoff) CYCLE
                     END IF
                     wrapped = MODULO(shift + [c1, c2, c3] - lower, nmesh) + lower
                     IF (MODULO(DOT_PRODUCT(sign_of_wrap, &
                                            (shift + [c1, c2, c3] - wrapped)/nmesh), 2) /= 0) THEN
                        weight = -weight
                     END IF
                     images(i_c, i_ll) = &
                        weight*values_R(i_local, 1, 1 + wrapped(3) - lower(3) + &
                                        nmesh(3)*(wrapped(2) - lower(2) + &
                                                  nmesh(2)*(wrapped(1) - lower(1))))
                  END DO
               END DO
            END DO
         END DO
         CALL dgemm('T', 'N', n_ll, n_k, n_c, 1.0_dp, images, n_c, cos_c, n_c, 0.0_dp, sum_re, &
                    ll_images_batch)
         CALL dgemm('T', 'N', n_ll, n_k, n_c, 1.0_dp, images, n_c, sin_c, n_c, 0.0_dp, sum_im, &
                    ll_images_batch)
         DO i_k = 1, n_k
            DO i_ll = 1, n_ll
               angle = twopi*DOT_PRODUCT(xkp(:, i_k), &
                                         REAL(fft%image_shift(:, i_first + i_ll - 1), dp))
               values_k(i_first + i_ll - 1, columns(i_k)) = &
                  EXP(CMPLX(0.0_dp, angle, KIND=dp))*CMPLX(sum_re(i_ll, i_k), sum_im(i_ll, i_k), &
                                                           KIND=dp)
            END DO
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (images, sum_re, sum_im)
      !$OMP END PARALLEL
      DEALLOCATE (cos_c, sin_c)

   END SUBROUTINE ll_images_at_k_points

! **************************************************************************************************
!> \brief X_ll'(q) = Σ_R e^{2πiq·R} X_ll'(R) of the (r_l, r_l') of this rank at any q points, where
!>        every cell R of the k mesh is replaced by its image R + N L with the shortest distance
!>        |r_l - r_l' - R - N L|; equally short images share the weight. In contrast to
!>        ll_images_at_k_points, the images fill the Wigner-Seitz cell of the supercell around
!>        r_l - r_l' and keep the point symmetry.
!> \param fft displacement r_l - r_l' of the (r_l, r_l') of this rank and the k mesh
!> \param values_R X_ll'(R), indexed (ll', 1, cell)
!> \param hmat cell matrix
!> \param periodic periodic directions (1) of the cell
!> \param xkp q points in units of the reciprocal lattice vectors
!> \param values_q X_ll'(q), indexed (ll', 1, q)
! **************************************************************************************************
   SUBROUTINE X_ll_at_q_from_shortest_images(fft, values_R, hmat, periodic, xkp, values_q)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: fft
      REAL(KIND=dp), INTENT(IN)                          :: values_R(:, :, :), hmat(3, 3)
      INTEGER, INTENT(IN)                                :: periodic(3)
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: values_q(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: phase_of_cell(:, :), &
                                                            phase_of_image(:, :), sum_q(:)
      INTEGER                                            :: i_image, i_ll, icell, iq, n_images, &
                                                            n_shortest
      INTEGER, ALLOCATABLE                               :: cells(:, :), image_cells(:, :)
      LOGICAL, ALLOCATABLE                               :: is_shortest(:)
      REAL(KIND=dp)                                      :: d(3), inscribed_radius, longest_d
      REAL(KIND=dp), ALLOCATABLE                         :: cell_vectors(:, :), image_vectors(:, :)

      CPASSERT(ALL(SHAPE(values_q) == [SIZE(values_R, 1), 1, SIZE(xkp, 2)]))
      ALLOCATE (cells, SOURCE=cells_of_k_mesh(fft%nmesh))
      ALLOCATE (cell_vectors(3, SIZE(cells, 2)))
      cell_vectors(:, :) = MATMUL(hmat, REAL(cells, dp))
      longest_d = MAXVAL(NORM2(cell_vectors, DIM=1)) + &
                  MAXVAL([0.0_dp, NORM2(fft%displacement, DIM=1)])
      CALL supercell_lattice_vectors(fft%nmesh, hmat, periodic, longest_d, image_cells, &
                                     image_vectors, inscribed_radius)
      n_images = SIZE(image_cells, 2)
      ALLOCATE (phase_of_image(SIZE(xkp, 2), n_images), phase_of_cell(SIZE(xkp, 2), SIZE(cells, 2)))
      DO i_image = 1, n_images
         DO iq = 1, SIZE(xkp, 2)
            phase_of_image(iq, i_image) = &
               EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(xkp(:, iq), REAL(image_cells(:, i_image), dp)), &
                         dp))
         END DO
      END DO
      DO icell = 1, SIZE(cells, 2)
         DO iq = 1, SIZE(xkp, 2)
            phase_of_cell(iq, icell) = &
               EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(xkp(:, iq), REAL(cells(:, icell), dp)), dp))
         END DO
      END DO

      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(cell_vectors, fft, image_vectors, inscribed_radius, n_images, phase_of_cell, phase_of_image) &
      !$OMP SHARED(values_q, values_R, xkp) &
      !$OMP PRIVATE(d, i_image, i_ll, icell, is_shortest, n_shortest, sum_q)
      ALLOCATE (is_shortest(n_images), sum_q(SIZE(xkp, 2)))
      !$OMP DO SCHEDULE(STATIC)
      DO i_ll = 1, SIZE(values_R, 1)
         sum_q(:) = z_zero
         DO icell = 1, SIZE(values_R, 3)
            IF (values_R(i_ll, 1, icell) == 0.0_dp) CYCLE
            d(:) = fft%displacement(:, i_ll) - cell_vectors(:, icell)
            IF (NORM2(d) < inscribed_radius) THEN
               sum_q(:) = sum_q + values_R(i_ll, 1, icell)*phase_of_cell(:, icell)
               CYCLE
            END IF
            CALL find_shortest_images(d, image_vectors, is_shortest)
            n_shortest = COUNT(is_shortest)
            DO i_image = 1, n_images
               IF (.NOT. is_shortest(i_image)) CYCLE
               sum_q(:) = sum_q + values_R(i_ll, 1, icell)/REAL(n_shortest, dp)* &
                          phase_of_cell(:, icell)*phase_of_image(:, i_image)
            END DO
         END DO
         values_q(i_ll, 1, :) = sum_q
      END DO
      !$OMP END DO
      DEALLOCATE (is_shortest, sum_q)
      !$OMP END PARALLEL
      DEALLOCATE (cell_vectors, cells, image_cells, image_vectors, phase_of_cell, phase_of_image)

   END SUBROUTINE X_ll_at_q_from_shortest_images

! **************************************************************************************************
!> \brief X_ll'(R) of the k mesh on the cells R' of the larger supercell of a finer mesh: X_ll'(R)
!>        is placed at the image R + N L with the shortest |r_l - r_l' - R - N L|, equally short
!>        images share it, and X_ll'(R') is zero for all other cells. For a short-ranged X_ll',
!>        which has decayed at the boundary of the supercell of the k mesh.
!> \param fft displacement r_l - r_l' of the (r_l, r_l') of this rank and the k mesh
!> \param nmesh_fine the finer mesh
!> \param hmat cell matrix
!> \param periodic periodic directions (1) of the cell
!> \param values_R X_ll'(R), indexed (ll', 1, cell), on return X_ll'(R')
! **************************************************************************************************
   SUBROUTINE X_ll_at_shortest_images_only(fft, nmesh_fine, hmat, periodic, values_R)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: fft
      INTEGER, INTENT(IN)                                :: nmesh_fine(3)
      REAL(KIND=dp), INTENT(IN)                          :: hmat(3, 3)
      INTEGER, INTENT(IN)                                :: periodic(3)
      REAL(KIND=dp), ALLOCATABLE, INTENT(INOUT)          :: values_R(:, :, :)

      INTEGER                                            :: i_image, i_ll, icell, n_images, &
                                                            n_shortest, no_shift
      INTEGER, ALLOCATABLE                               :: cells(:, :), fine_cell(:, :), &
                                                            image_cells(:, :)
      LOGICAL, ALLOCATABLE                               :: is_shortest(:)
      REAL(KIND=dp)                                      :: d(3), inscribed_radius, longest_d
      REAL(KIND=dp), ALLOCATABLE                         :: cell_vectors(:, :), image_vectors(:, :), &
                                                            values_fine(:, :, :)

      ALLOCATE (cells, SOURCE=cells_of_k_mesh(fft%nmesh))
      ALLOCATE (cell_vectors(3, SIZE(cells, 2)))
      cell_vectors(:, :) = MATMUL(hmat, REAL(cells, dp))
      longest_d = MAXVAL(NORM2(cell_vectors, DIM=1)) + &
                  MAXVAL([0.0_dp, NORM2(fft%displacement, DIM=1)])
      CALL supercell_lattice_vectors(fft%nmesh, hmat, periodic, longest_d, image_cells, &
                                     image_vectors, inscribed_radius)
      n_images = SIZE(image_cells, 2)
      no_shift = (n_images + 1)/2 ! L = 0
      ! index of R + N L among the cells of the finer mesh
      ALLOCATE (fine_cell(n_images, SIZE(cells, 2)))
      DO icell = 1, SIZE(cells, 2)
         DO i_image = 1, n_images
            fine_cell(i_image, icell) = &
               index_of_cell_of_k_mesh(cells(:, icell) + image_cells(:, i_image), nmesh_fine)
         END DO
      END DO

      ALLOCATE (values_fine(SIZE(values_R, 1), 1, PRODUCT(nmesh_fine)), SOURCE=0.0_dp)
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(cell_vectors, fft, fine_cell, image_vectors, inscribed_radius, n_images, no_shift, values_fine) &
      !$OMP SHARED(values_R) &
      !$OMP PRIVATE(d, i_image, i_ll, icell, is_shortest, n_shortest)
      ALLOCATE (is_shortest(n_images))
      !$OMP DO SCHEDULE(STATIC)
      DO i_ll = 1, SIZE(values_R, 1)
         DO icell = 1, SIZE(values_R, 3)
            d(:) = fft%displacement(:, i_ll) - cell_vectors(:, icell)
            IF (NORM2(d) < inscribed_radius) THEN
               values_fine(i_ll, 1, fine_cell(no_shift, icell)) = &
                  values_fine(i_ll, 1, fine_cell(no_shift, icell)) + values_R(i_ll, 1, icell)
               CYCLE
            END IF
            CALL find_shortest_images(d, image_vectors, is_shortest)
            n_shortest = COUNT(is_shortest)
            DO i_image = 1, n_images
               IF (.NOT. is_shortest(i_image)) CYCLE
               values_fine(i_ll, 1, fine_cell(i_image, icell)) = &
                  values_fine(i_ll, 1, fine_cell(i_image, icell)) + &
                  values_R(i_ll, 1, icell)/REAL(n_shortest, dp)
            END DO
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (is_shortest)
      !$OMP END PARALLEL
      CALL MOVE_ALLOC(values_fine, values_R)
      DEALLOCATE (cell_vectors, cells, fine_cell, image_cells, image_vectors)

   END SUBROUTINE X_ll_at_shortest_images_only

! **************************************************************************************************
!> \brief The images d - N L of a vector d that are the shortest, several if equally short.
!> \param d Cartesian vector
!> \param image_vectors Cartesian N L of supercell_lattice_vectors
!> \param is_shortest whether the image has the shortest length
! **************************************************************************************************
   PURE SUBROUTINE find_shortest_images(d, image_vectors, is_shortest)
      REAL(KIND=dp), INTENT(IN)                          :: d(3), image_vectors(:, :)
      LOGICAL, INTENT(OUT)                               :: is_shortest(:)

      INTEGER                                            :: i_image
      REAL(KIND=dp) :: length_squared(SIZE(is_shortest)), shortest

      DO i_image = 1, SIZE(is_shortest)
         length_squared(i_image) = SUM((d - image_vectors(:, i_image))**2)
      END DO
      shortest = SQRT(MINVAL(length_squared))
      is_shortest(:) = length_squared <= (shortest + eps_equal_image_length* &
                                          MAX(1.0_dp, shortest))**2

   END SUBROUTINE find_shortest_images

! **************************************************************************************************
!> \brief All lattice vectors N L of the supercell of the k mesh among which the shortest image
!>        d - N L of every vector d up to a given length is found.
!> \param nmesh k mesh N1, N2, N3
!> \param hmat cell matrix
!> \param periodic periodic directions (1) of the cell
!> \param longest_d largest length of d
!> \param image_cells N L in units of the cell vectors
!> \param image_vectors Cartesian N L
!> \param inscribed_radius radius of the circle inscribed into the Wigner-Seitz cell of the
!>        supercell: an image inside this circle is the only shortest one
! **************************************************************************************************
   SUBROUTINE supercell_lattice_vectors(nmesh, hmat, periodic, longest_d, image_cells, &
                                        image_vectors, inscribed_radius)
      INTEGER, INTENT(IN)                                :: nmesh(3)
      REAL(KIND=dp), INTENT(IN)                          :: hmat(3, 3)
      INTEGER, INTENT(IN)                                :: periodic(3)
      REAL(KIND=dp), INTENT(IN)                          :: longest_d
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: image_cells(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: image_vectors(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: inscribed_radius

      INTEGER                                            :: l_max(3)
      REAL(KIND=dp)                                      :: longest, supercell(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: image_lengths(:)

      supercell(:, :) = hmat*SPREAD(REAL(nmesh, dp), 1, 3)
      ! the shortest |d - N L| is at most half of |N₁a₁| + |N₂a₂| + |N₃a₃|, so |N L| <= |d| + that
      ! half, also in a skewed cell
      longest = 0.5_dp*SUM(NORM2(supercell, DIM=1)*periodic) + longest_d
      l_max(:) = CEILING(longest*NORM2(inv_3x3(supercell), DIM=2))*periodic
      ! L with -l_max <= L <= l_max
      ALLOCATE (image_cells, SOURCE=cells_of_k_mesh(2*l_max + 1))
      image_cells(:, :) = image_cells*SPREAD(nmesh, 2, SIZE(image_cells, 2))
      ALLOCATE (image_vectors, SOURCE=MATMUL(hmat, REAL(image_cells, dp)))
      ALLOCATE (image_lengths, SOURCE=NORM2(image_vectors, DIM=1))
      inscribed_radius = 0.5_dp*MINVAL(image_lengths, MASK=image_lengths > 0.0_dp)

   END SUBROUTINE supercell_lattice_vectors

! **************************************************************************************************
!> \brief Order of the k or q points in the exchange of add_ll_matrices_times_vectors:
!>        each exchange sends a block of needed points per rank. The owner of point i is
!>        MODULO(i - owner_shift, n_rank). On its owner, the j-th received point is its j-th own
!>        point.
!> \param needed points that are exchanged
!> \param n_rank number of MPI ranks that own the points
!> \param owner_shift 0 for the q points of χ and W, MOD(q,P); 1 for the k points of ψ_nk,
!>        MOD(k-1,P), and to number any points from rank 0 on
!> \param order needed points in exchange order
!> \param counts counts(r), number of needed points of rank r
!> \param batch_width points per rank in each exchange (default one)
! **************************************************************************************************
   SUBROUTINE mesh_points_in_exchange_order(needed, n_rank, owner_shift, order, counts, batch_width)
      LOGICAL, INTENT(IN)                                :: needed(:)
      INTEGER, INTENT(IN)                                :: n_rank, owner_shift
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: order(:), counts(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: batch_width

      INTEGER                                            :: first, i, i_order, i_rank, job, width
      INTEGER, ALLOCATABLE                               :: owned(:, :)

      ALLOCATE (counts(0:n_rank - 1), SOURCE=0)
      DO i = 1, SIZE(needed)
         IF (.NOT. needed(i)) CYCLE
         i_rank = MODULO(i - owner_shift, n_rank)
         counts(i_rank) = counts(i_rank) + 1
      END DO
      ALLOCATE (owned(MAXVAL(counts), 0:n_rank - 1), order(SUM(counts)))
      counts(:) = 0
      DO i = 1, SIZE(needed)
         IF (.NOT. needed(i)) CYCLE
         i_rank = MODULO(i - owner_shift, n_rank)
         counts(i_rank) = counts(i_rank) + 1
         owned(counts(i_rank), i_rank) = i
      END DO
      width = 1
      IF (PRESENT(batch_width)) width = batch_width
      CPASSERT(width > 0)
      i_order = 0
      DO first = 1, MAXVAL(counts), width
         DO i_rank = 0, n_rank - 1
            DO job = first, MIN(first + width - 1, counts(i_rank))
               i_order = i_order + 1
               order(i_order) = owned(job, i_rank)
            END DO
         END DO
      END DO
      DEALLOCATE (owned)

   END SUBROUTINE mesh_points_in_exchange_order

END MODULE ri_rs_kp_X_ll_fft
