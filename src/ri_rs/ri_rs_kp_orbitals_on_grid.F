!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Bloch orbitals on the RI-RS grid points r_l: the Bloch sums of the AOs
!>        ϕ_μ(k, r_l) = Σ_R exp(i k.R) ϕ_μ(r_l - R) and the Bloch orbitals
!>        ψ_n(k, r_l) = Σ_μ ϕ_μ(k, r_l) C_μn(k) of the k-points owned by this rank.
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_orbitals_on_grid
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type,&
                                              pbc
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_types,                    ONLY: cp_cfm_get_info,&
                                              cp_cfm_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_get,&
                                              cp_fm_struct_type
   USE kinds,                           ONLY: dp,&
                                              dp_size,&
                                              int_8
   USE kpoint_lattice_fft,              ONLY: fft_profile_enabled
   USE kpoint_transform,                ONLY: cell_to_k_transform,&
                                              rskp_backend_gemm
   USE mathconstants,                   ONLY: z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE ri_rs_ao_on_grid,                ONLY: evaluate_ao_basis_on_grid
   USE ri_rs_kp_types,                  ONLY: ri_rs_kp_type
   USE ri_rs_memory_budget,             ONLY: real_bytes
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_orbitals_on_grid'

   ! Memory of the AO images ϕ_μ(r_l - R) transformed at once in ao_bloch_sums_on_grid
   REAL(KIND=dp), PARAMETER :: ao_image_batch_bytes = 64.0_dp*1024.0_dp**2

   PUBLIC :: ao_bloch_sums_on_grid, bloch_orbitals_on_grid, mo_coefficients_of_rank, &
             ao_image_values_on_grid

CONTAINS

! **************************************************************************************************
!> \brief Bloch sums ϕ_μ(k, r_l) = Σ_R exp(i k.R) ϕ_μ(r_l - R) for the k-points owned by this rank
!>        (k-point ikp on rank MODULO(ikp - 1, num_pe)), or at given k points.
!> \param ri_rs_kp k mesh, RI-RS grid, AO images and para_env
!> \param phi_lmu_k ϕ_μ(k, r_l), indexed (l, μ, local k)
!> \param xkp k points of this rank in units of the reciprocal lattice vectors instead of the mesh
! **************************************************************************************************
   SUBROUTINE ao_bloch_sums_on_grid(ri_rs_kp, phi_lmu_k, xkp)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: phi_lmu_k(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: xkp(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ao_bloch_sums_on_grid'

      INTEGER                                            :: backend, first, handle, i_R, ikp, &
                                                            image_width, last, n_k_local
      REAL(dp), ALLOCATABLE                              :: k_points(:, :), phi_R(:, :, :)

      CALL timeset(routineN, handle)

      IF (PRESENT(xkp)) THEN
         ALLOCATE (k_points, SOURCE=xkp)
         backend = rskp_backend_gemm
      ELSE
         ALLOCATE (k_points, &
                   SOURCE=ri_rs_kp%kpoints%xkp(:, [(ikp, ikp=ri_rs_kp%ri_rs%para_env%mepos + 1, &
                                                    ri_rs_kp%nkp, ri_rs_kp%ri_rs%para_env%num_pe)]))
         backend = ri_rs_kp%kpoints%rskp_transform
      END IF
      n_k_local = SIZE(k_points, 2)
      ALLOCATE (phi_lmu_k(ri_rs_kp%ri_rs%n_grid_points, ri_rs_kp%n_ao, n_k_local))
      phi_lmu_k = z_zero
      IF (n_k_local > 0) THEN
         ! Retain a bounded batch of AO images; each image is sampled once.
         image_width = MAX(1, MIN(SIZE(ri_rs_kp%ao_image_cells, 2), &
                                  INT(ao_image_batch_bytes/(real_bytes* &
                                                            REAL(ri_rs_kp%ri_rs%n_grid_points, dp)*REAL(ri_rs_kp%n_ao, dp)))))
         ALLOCATE (phi_R(ri_rs_kp%ri_rs%n_grid_points, ri_rs_kp%n_ao, image_width))
         DO first = 1, SIZE(ri_rs_kp%ao_image_cells, 2), image_width
            last = MIN(first + image_width - 1, SIZE(ri_rs_kp%ao_image_cells, 2))
            DO i_R = first, last
               CALL ao_image_values_on_grid(ri_rs_kp, ri_rs_kp%ri_rs%grid_points, i_R, phi_R(:, :, i_R - first + 1))
            END DO
            CALL cell_to_k_transform(phi_R(:, :, 1:last - first + 1), &
                                     ri_rs_kp%ao_image_cells(:, first:last), &
                                     k_points, ri_rs_kp%kpoints%nkp_grid, phi_lmu_k, backend, &
                                     accumulate=.TRUE., profile_fft=fft_profile_enabled)
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE ao_bloch_sums_on_grid

! **************************************************************************************************
!> \brief Bloch orbitals ψ_n(k, r_l) = Σ_μ ϕ_μ(k, r_l) C_μn(k) for the k-points owned by this rank,
!>        from the Bloch sums ϕ_μ(k, r_l) of ao_bloch_sums_on_grid, without replicating all MO
!>        matrices.
!> \param ri_rs_kp k mesh, RI-RS grid, AO images and para_env
!> \param mo_coeff C_μn(k) of the k mesh, indexed (k, spin)
!> \param psi_lm_k ψ_n(k, r_l), indexed (l, n, local k, spin)
!> \param ao_rows rows of mo_coeff that belong to the AO functions of RI-RS, when mo_coeff is given
!>        in a larger basis (default: all rows)
! **************************************************************************************************
   SUBROUTINE bloch_orbitals_on_grid(ri_rs_kp, mo_coeff, psi_lm_k, ao_rows)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN)     :: mo_coeff
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: psi_lm_k(:, :, :, :)
      INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL        :: ao_rows

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bloch_orbitals_on_grid'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: coeff(:, :, :, :), phi_lmu_k(:, :, :)
      INTEGER                                            :: handle, ikp_local, ispin

      CALL timeset(routineN, handle)

      CALL ao_bloch_sums_on_grid(ri_rs_kp, phi_lmu_k)
      CALL mo_coefficients_of_rank(ri_rs_kp%ri_rs%para_env, mo_coeff, coeff, ao_rows)
      ALLOCATE (psi_lm_k(ri_rs_kp%ri_rs%n_grid_points, SIZE(coeff, 2), SIZE(phi_lmu_k, 3), &
                         SIZE(mo_coeff, 2)), SOURCE=z_zero)
      DO ispin = 1, SIZE(mo_coeff, 2)
         DO ikp_local = 1, SIZE(coeff, 3)
            psi_lm_k(:, :, ikp_local, ispin) = MATMUL(phi_lmu_k(:, :, ikp_local), coeff(:, :, ikp_local, ispin))
         END DO
      END DO
      DEALLOCATE (coeff, phi_lmu_k)

      CALL timestop(handle)

   END SUBROUTINE bloch_orbitals_on_grid

! **************************************************************************************************
!> \brief Dense MO coefficients of the cyclically owned SCF k points (owner of k: MODULO(k-1, ranks)).
!> Pack the local BLACS blocks by destination in bounded k-point batches. The common matrix
!> structure supplies the row and column indices for unpacking each sender's block.
!> \param para_env ranks that own the k points
!> \param mo_coeff distributed MO coefficients per k point and spin
!> \param coeff coeff(:, :, k_local, spin) for the owned k points
!> \param ao_rows only these rows of mo_coeff are kept in coeff (default: all rows)
! **************************************************************************************************
   SUBROUTINE mo_coefficients_of_rank(para_env, mo_coeff, coeff, ao_rows)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN)     :: mo_coeff
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: coeff(:, :, :, :)
      INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL        :: ao_rows

      CHARACTER(LEN=*), PARAMETER :: routineN = 'mo_coefficients_of_rank'
      INTEGER(KIND=int_8), PARAMETER :: buffer_elements = 64000000_int_8/INT(2*dp_size, int_8)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: coeff_of_ao_rows(:, :, :, :), &
                                                            received(:), sent(:)
      INTEGER :: batch_size, col, first_k, first_owned, first_owned_k, handle, i_col, i_owned, &
         i_rank, i_row, ikp, ipcol, iprow, ispin, last_k, my_rank, n_ao, n_k, n_mo, n_owned, &
         n_owned_batch, ncol_local, ncol_src, nrow_local, nrow_src, num_pe, offset
      INTEGER(KIND=int_8)                                :: matrix_size, max_block_size
      INTEGER, ALLOCATABLE                               :: block_sizes(:), cols(:, :), &
                                                            recv_counts(:), recv_displs(:), &
                                                            rows(:, :), send_counts(:), &
                                                            send_displs(:)
      INTEGER, POINTER                                   :: local_cols(:), local_rows(:)
      LOGICAL                                            :: same_layout
      TYPE(cp_blacs_env_type), POINTER                   :: context
      TYPE(cp_fm_struct_type), POINTER                   :: layout

      CALL timeset(routineN, handle)

      n_k = SIZE(mo_coeff, 1)
      num_pe = para_env%num_pe
      my_rank = para_env%mepos
      CALL cp_cfm_get_info(mo_coeff(1, 1), nrow_global=n_ao, ncol_global=n_mo, nrow_local=nrow_local, &
                           ncol_local=ncol_local, context=context, matrix_struct=layout)
      CPASSERT(layout%para_env%num_pe == num_pe)
      CPASSERT(layout%para_env%mepos == my_rank)
      CALL cp_fm_struct_get(layout, nrow_locals=local_rows, ncol_locals=local_cols)
      matrix_size = INT(n_ao, int_8)*INT(n_mo, int_8)
      max_block_size = INT(MAXVAL(local_rows), int_8)*INT(MAXVAL(local_cols), int_8)
      CPASSERT(matrix_size > 0_int_8 .AND. max_block_size > 0_int_8)
      CPASSERT(matrix_size + max_block_size <= INT(HUGE(0), int_8))
      n_owned = (n_k + num_pe - 1 - my_rank)/num_pe
      batch_size = INT(MIN(INT(n_k, int_8), INT(num_pe, int_8)*MAX(1_int_8, buffer_elements/matrix_size), &
                           MAX(1_int_8, buffer_elements/max_block_size)))
      ALLOCATE (coeff(n_ao, n_mo, n_owned, SIZE(mo_coeff, 2)), &
                sent(MAX(1, nrow_local*ncol_local*batch_size)), &
                received(MAX(1, INT(matrix_size)*MIN(n_owned, (batch_size + num_pe - 1)/num_pe))))
      ALLOCATE (rows(MAXVAL(local_rows), 0:context%num_pe(1) - 1), &
                cols(MAXVAL(local_cols), 0:context%num_pe(2) - 1), &
                recv_counts(0:num_pe - 1), recv_displs(0:num_pe - 1), &
                send_counts(0:num_pe - 1), send_displs(0:num_pe - 1), block_sizes(0:num_pe - 1))
      DO iprow = 0, context%num_pe(1) - 1
         DO i_row = 1, local_rows(iprow)
            rows(i_row, iprow) = layout%l2g_row(i_row, iprow)
         END DO
      END DO
      DO ipcol = 0, context%num_pe(2) - 1
         DO i_col = 1, local_cols(ipcol)
            cols(i_col, ipcol) = layout%l2g_col(i_col, ipcol)
         END DO
      END DO
      DO i_rank = 0, num_pe - 1
         iprow = context%mpi2blacs(1, i_rank)
         ipcol = context%mpi2blacs(2, i_rank)
         block_sizes(i_rank) = local_rows(iprow)*local_cols(ipcol)
      END DO
      CPASSERT(SUM(block_sizes) == INT(matrix_size))

      DO ispin = 1, SIZE(mo_coeff, 2)
         DO first_k = 1, n_k, batch_size
            last_k = MIN(first_k + batch_size - 1, n_k)
            first_owned_k = first_k + MODULO(my_rank + 1 - first_k, num_pe)
            first_owned = (first_owned_k - 1)/num_pe + 1
            n_owned_batch = (last_k - first_owned_k + num_pe)/num_pe
            recv_counts(:) = n_owned_batch*block_sizes
            recv_displs(0) = 0
            DO i_rank = 1, num_pe - 1
               recv_displs(i_rank) = recv_displs(i_rank - 1) + recv_counts(i_rank - 1)
            END DO

            offset = 0
            DO i_rank = 0, num_pe - 1
               send_displs(i_rank) = offset
               DO ikp = first_k + MODULO(i_rank + 1 - first_k, num_pe), last_k, num_pe
                  same_layout = ASSOCIATED(mo_coeff(ikp, ispin)%matrix_struct, layout)
                  CPASSERT(same_layout)
                  DO i_col = 1, ncol_local
                     sent(offset + 1:offset + nrow_local) = mo_coeff(ikp, ispin)%local_data(:nrow_local, i_col)
                     offset = offset + nrow_local
                  END DO
               END DO
               send_counts(i_rank) = offset - send_displs(i_rank)
            END DO

            CALL para_env%alltoall(sent, send_counts, send_displs, received, recv_counts, recv_displs)
            DO i_rank = 0, num_pe - 1
               IF (recv_counts(i_rank) == 0) CYCLE
               iprow = context%mpi2blacs(1, i_rank)
               ipcol = context%mpi2blacs(2, i_rank)
               nrow_src = local_rows(iprow)
               ncol_src = local_cols(ipcol)
               offset = recv_displs(i_rank)
               DO i_owned = first_owned, first_owned + n_owned_batch - 1
                  DO i_col = 1, ncol_src
                     col = cols(i_col, ipcol)
                     coeff(rows(:nrow_src, iprow), col, i_owned, ispin) = received(offset + 1:offset + nrow_src)
                     offset = offset + nrow_src
                  END DO
               END DO
            END DO
         END DO
      END DO
      IF (PRESENT(ao_rows)) THEN
         ALLOCATE (coeff_of_ao_rows(SIZE(ao_rows), n_mo, n_owned, SIZE(mo_coeff, 2)))
         coeff_of_ao_rows(:, :, :, :) = coeff(ao_rows, :, :, :)
         CALL MOVE_ALLOC(coeff_of_ao_rows, coeff)
      END IF

      CALL timestop(handle)

   END SUBROUTINE mo_coefficients_of_rank

! **************************************************************************************************
!> \brief Evaluate ϕ_μ(r_l-R) locally for one cell R and the supplied points r_l.
!> \param ri_rs_kp RI-RS k-point data (AO basis, atoms, cutoff radius of the AOs)
!> \param grid_points points r_l, indexed (Cartesian direction, l)
!> \param i_cell Index of R in index_to_cell_3c.
!> \param ao_values AO values indexed (l,μ), without MPI communication.
!> \param ao_gradients optional ∇ϕ_μ(r_l-R), indexed (Cartesian direction, l, μ)
! **************************************************************************************************
   SUBROUTINE ao_image_values_on_grid(ri_rs_kp, grid_points, i_cell, ao_values, ao_gradients)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      REAL(dp), INTENT(IN)                               :: grid_points(:, :)
      INTEGER, INTENT(IN)                                :: i_cell
      REAL(dp), INTENT(OUT)                              :: ao_values(:, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: ao_gradients(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ao_image_values_on_grid'

      INTEGER                                            :: first_ao, handle, i_atom, i_kind, last_ao
      REAL(dp)                                           :: cutoff_squared, source_position(3)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), POINTER                       :: particle_set(:)

      CALL timeset(routineN, handle)

      cell => ri_rs_kp%ri_rs%cell
      particle_set => ri_rs_kp%ri_rs%particle_set
      CPASSERT(SIZE(ao_values, 1) == SIZE(grid_points, 2))
      CPASSERT(SIZE(ao_values, 2) == ri_rs_kp%n_ao)
      ao_values = 0.0_dp
      IF (PRESENT(ao_gradients)) ao_gradients = 0.0_dp
      DO i_atom = 1, ri_rs_kp%ri_rs%n_atom
         i_kind = particle_set(i_atom)%atomic_kind%kind_number
         basis => ri_rs_kp%ri_rs%basis_set_AO(i_kind)%gto_basis_set
         first_ao = ri_rs_kp%i_ao_start_from_atom(i_atom)
         last_ao = ri_rs_kp%i_ao_end_from_atom(i_atom)
         source_position = &
            pbc(particle_set(i_atom)%r, cell) + &
            MATMUL(ri_rs_kp%ri_rs%cell%hmat, REAL(ri_rs_kp%ao_image_cells(1:3, i_cell), dp))
         cutoff_squared = ri_rs_kp%ri_rs%radius_ao_per_atom(i_atom)**2
         IF (ri_rs_kp%ri_rs%cutoff_radius_ri_ao > 0.0_dp) THEN
            cutoff_squared = ri_rs_kp%ri_rs%cutoff_radius_ri_ao**2
         END IF
         IF (PRESENT(ao_gradients)) THEN
            CALL evaluate_ao_basis_on_grid(ao_values(:, first_ao:last_ao), &
                                           grid_points, basis, source_position, cell, &
                                           dphi=ao_gradients(:, :, first_ao:last_ao), &
                                           cutoff_squared=cutoff_squared, minimum_image=.FALSE.)
         ELSE
            CALL evaluate_ao_basis_on_grid(ao_values(:, first_ao:last_ao), &
                                           grid_points, basis, source_position, cell, &
                                           cutoff_squared=cutoff_squared, minimum_image=.FALSE.)
         END IF
      END DO

      CALL timestop(handle)

   END SUBROUTINE ao_image_values_on_grid

END MODULE ri_rs_kp_orbitals_on_grid
