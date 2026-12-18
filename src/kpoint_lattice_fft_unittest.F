!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
PROGRAM kpoint_lattice_fft_unittest
   USE fft_api,                         ONLY: FFT_LIBRARY_BACKEND_DEFAULT,&
                                              FFT_LIBRARY_FFTW_MODE_ESTIMATE
   USE fft_tools,                       ONLY: finalize_fft,&
                                              init_fft
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_lattice_fft,              ONLY: cell_to_k_grid_fft,&
                                              k_grid_to_cell_execute,&
                                              k_grid_to_cell_prepare,&
                                              k_grid_to_cell_release,&
                                              k_grid_to_cell_work_type,&
                                              lattice_fft_profile_type
   USE lattice_preconditioner_operator, ONLY: apply_lattice_inverse_dense,&
                                              apply_lattice_state_inverse_dense,&
                                              build_lattice_inverse,&
                                              build_lattice_local_correction,&
                                              lattice_fft_cost_ratio,&
                                              lattice_grid
   USE mathconstants,                   ONLY: gaussi,&
                                              twopi,&
                                              z_zero
   USE message_passing,                 ONLY: mp_comm_type,&
                                              mp_world_finalize,&
                                              mp_world_init
   USE offload_api,                     ONLY: offload_get_device_count,&
                                              offload_set_chosen_device

   IMPLICIT NONE

   INTEGER, PARAMETER                                  :: base_block = 2, base_cell = 8, base_n = 16, &
                                                          base_ncol = 3, ncell = 31, nkp = 64, &
                                                          nselected = 3
   COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)   :: inverse_k
   COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :, :) :: state_inverse_k
   COMPLEX(KIND=dp), DIMENSION(2, 3, nkp)              :: direct, transformed
   COMPLEX(KIND=dp), DIMENSION(2, 3, nselected)         :: selected_transformed
   INTEGER                                             :: d, i, icell, info, j, jcell, ik, ix, iy, iz, &
                                                          inverse_case, inverse_nkp, status
   INTEGER, ALLOCATABLE, DIMENSION(:)                  :: correction_indices
   INTEGER, DIMENSION(3)                               :: base_dims, delta
   INTEGER, DIMENSION(3, base_cell)                    :: base_index
   INTEGER, DIMENSION(3)                               :: nkp_grid
   INTEGER, DIMENSION(3, ncell)                        :: index_to_cell
   INTEGER, DIMENSION(nselected)                       :: selected_kpoints
   LOGICAL                                             :: used_fft
   REAL(KIND=dp), DIMENSION(3, 3)                      :: hmat
   REAL(KIND=dp)                                       :: corrected_projection_error, cost_ratio, &
                                                          imaginary_residual, projection_error
   REAL(KIND=dp), DIMENSION(3, base_cell)              :: base_xkp
   REAL(KIND=dp), DIMENSION(base_n, base_n)            :: base_overlap
   REAL(KIND=dp), DIMENSION(base_n, base_n)            :: defect_operator
   REAL(KIND=dp), DIMENSION(base_n, base_ncol)          :: base_input, base_output, base_state_output
   REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)         :: coarse_inverse, local_operator
   REAL(KIND=dp), DIMENSION(base_block, base_block)    :: coarse_residual
   REAL(KIND=dp), DIMENSION(3, nkp)                    :: xkp, xkp_bad
   REAL(KIND=dp), DIMENSION(2, 3, ncell)               :: values_rs
   TYPE(mp_comm_type)                                  :: mp_comm
   TYPE(k_grid_to_cell_work_type)                      :: inverse_work
   REAL(KIND=dp), DIMENSION(9)                         :: subset_weights
   COMPLEX(KIND=dp), DIMENSION(2, 3, ncell)            :: weighted_reference, weighted_result
   REAL(KIND=dp)                                       :: real_result(2, 3, ncell)
   REAL(KIND=dp)                                       :: inverse_shift(3), inverse_weights(nkp)
   TYPE(lattice_fft_profile_type)                      :: inverse_profile

   CALL mp_world_init(mp_comm)
   ! Select the active offload device before initializing the FFT library.
   IF (offload_get_device_count() > 0) THEN
      CALL offload_set_chosen_device(MOD(mp_comm%mepos, offload_get_device_count()))
   END IF
   CALL check_image_reconstruction(mp_comm)
   CALL init_fft(FFT_LIBRARY_BACKEND_DEFAULT, alltoall=.FALSE., pool_limit=4, &
                 wisdom_file="", plan_style=FFT_LIBRARY_FFTW_MODE_ESTIMATE, status=status)
   IF (status /= 0) ERROR STOP "FFT library initalization step failed"

   nkp_grid = [4, 4, 4]
   hmat = RESHAPE([4.0_dp, 0.1_dp, 0.2_dp, &
                   0.0_dp, 5.0_dp, 0.3_dp, &
                   0.0_dp, 0.0_dp, 6.0_dp], [3, 3])

   ik = 0
   DO iz = 0, nkp_grid(3) - 1
      DO iy = 0, nkp_grid(2) - 1
         DO ix = 0, nkp_grid(1) - 1
            ik = ik + 1
            xkp(:, ik) = [(REAL(ix, dp) + 0.5_dp)/REAL(nkp_grid(1), dp), &
                          REAL(iy, dp)/REAL(nkp_grid(2), dp), &
                          (REAL(iz, dp) + 0.25_dp)/REAL(nkp_grid(3), dp)]
         END DO
      END DO
   END DO

   DO icell = 1, ncell
      index_to_cell(:, icell) = [MODULO(3*icell + 1, 11) - 5, &
                                 MODULO(5*icell + 2, 9) - 4, &
                                 MODULO(2*icell + 3, 7) - 3]
      DO d = 1, 3
         values_rs(1, d, icell) = SIN(0.13_dp*REAL(icell + 2*d, dp))
         values_rs(2, d, icell) = COS(0.17_dp*REAL(2*icell - d, dp))
      END DO
   END DO

   CALL cell_to_k_grid_fft(values_rs, index_to_cell, xkp, nkp_grid, transformed, used_fft)
   IF (.NOT. used_fft) ERROR STOP "Complete regular grid did not use lattice FFT"
   CALL direct_reference(values_rs, index_to_cell, xkp, direct)
   IF (MAXVAL(ABS(transformed - direct)) > 2.0E-12_dp) THEN
      ERROR STOP "Shifted lattice FFT differs from direct transform"
   END IF

   selected_kpoints = [64, 2, 31]
   ! A reduced request retains the full mesh spacing and shift, including a single point.
   CALL cell_to_k_grid_fft(values_rs, index_to_cell, xkp(:, selected_kpoints), nkp_grid, &
                           selected_transformed, used_fft)
   IF (.NOT. used_fft) ERROR STOP "Regular-grid subset did not use lattice FFT"
   IF (MAXVAL(ABS(selected_transformed - direct(:, :, selected_kpoints))) > 2.0E-12_dp) THEN
      ERROR STOP "Subset lattice FFT differs from direct transform"
   END IF
   CALL cell_to_k_grid_fft(values_rs, index_to_cell, xkp(:, selected_kpoints), nkp_grid, &
                           selected_transformed(:, :, 1:2), used_fft, selected_kpoints=[3, 1])
   IF (.NOT. used_fft) ERROR STOP "Selection within a subset did not use lattice FFT"
   IF (MAXVAL(ABS(selected_transformed(:, :, 1:2) - direct(:, :, selected_kpoints([3, 1])))) > 2.0E-12_dp) THEN
      ERROR STOP "Subset selection confused local and full-grid indices"
   END IF
   CALL cell_to_k_grid_fft(values_rs, index_to_cell, xkp(:, 31:31), nkp_grid, selected_transformed(:, :, 1:1), used_fft)
   IF (.NOT. used_fft) ERROR STOP "Single requested grid point did not use lattice FFT"
   IF (MAXVAL(ABS(selected_transformed(:, :, 1) - direct(:, :, 31))) > 2.0E-12_dp) THEN
      ERROR STOP "Single-point lattice FFT lost the mesh shift"
   END IF

   CALL cell_to_k_grid_fft(values_rs, index_to_cell, xkp, nkp_grid, selected_transformed, &
                           used_fft, 2, hmat, selected_kpoints=selected_kpoints)
   IF (.NOT. used_fft) ERROR STOP "Selected derivative did not use lattice FFT"
   CALL direct_reference(values_rs, index_to_cell, xkp, direct, 2, hmat)
   IF (MAXVAL(ABS(selected_transformed - direct(:, :, selected_kpoints))) > 5.0E-12_dp) THEN
      ERROR STOP "Selected lattice-FFT derivative differs from direct transform"
   END IF
   CALL cell_to_k_grid_fft(values_rs, index_to_cell, xkp(:, selected_kpoints), nkp_grid, &
                           selected_transformed, used_fft, 2, hmat)
   IF (.NOT. used_fft) ERROR STOP "Subset derivative did not use lattice FFT"
   IF (MAXVAL(ABS(selected_transformed - direct(:, :, selected_kpoints))) > 5.0E-12_dp) THEN
      ERROR STOP "Subset lattice-FFT derivative differs from direct transform"
   END IF

   xkp_bad = xkp
   xkp_bad(1, nkp) = xkp_bad(1, nkp) + 0.03125_dp
   CALL cell_to_k_grid_fft(values_rs, index_to_cell, xkp_bad, nkp_grid, transformed, used_fft)
   IF (used_fft) ERROR STOP "Irregular k-point list incorrectly used lattice FFT"
   CALL direct_reference(values_rs, index_to_cell, xkp_bad, direct)
   IF (MAXVAL(ABS(transformed - direct)) > 1.0E-14_dp) THEN
      ERROR STOP "Direct lattice-transform fallback is inconsistent"
   END IF

   ! An incomplete shifted grid must use the supplied, non-normalized weights.
   ! Include negative translations and reuse preparation for separate matrix batches.
   subset_weights = [(REAL(ik, dp)/23.0_dp, ik=1, 9)]
   transformed(:, :, 1:9) = CMPLX(values_rs(:, :, 1:9), values_rs(:, :, 2:10), KIND=dp)
   weighted_reference = z_zero
   DO icell = 1, ncell
      DO ik = 1, 9
         weighted_reference(:, :, icell) = weighted_reference(:, :, icell) + subset_weights(ik)* &
                                           EXP(-gaussi*twopi*SUM(xkp(:, ik)*REAL(index_to_cell(:, icell), dp)))* &
                                           transformed(:, :, ik)
      END DO
   END DO
   CALL k_grid_to_cell_prepare(inverse_work, xkp(:, 1:9), nkp_grid, index_to_cell, &
                               weights=subset_weights, allow_incomplete=.TRUE.)
   DO i = 1, 2
      CALL k_grid_to_cell_execute(inverse_work, transformed(i:i, :, 1:9), weighted_result(i:i, :, :), used_fft)
      IF (.NOT. used_fft) ERROR STOP "Prepared incomplete grid did not use FFT"
   END DO
   IF (MAXVAL(ABS(weighted_result - weighted_reference)) > 3.0E-12_dp) THEN
      ERROR STOP "Prepared weighted inverse differs from explicit phase sum"
   END IF
   ! A one-element FFT panel covers extraction across batch boundaries.
   CALL k_grid_to_cell_execute(inverse_work, transformed(:, :, 1:9), values_real=real_result, &
                               max_workspace_bytes=48_int_8*nkp)
   IF (MAXVAL(ABS(real_result - REAL(weighted_reference, dp))) > 3.0E-12_dp) THEN
      ERROR STOP "Tiled inverse extraction differs from the original real field"
   END IF
   real_result = values_rs
   CALL k_grid_to_cell_execute(inverse_work, transformed(:, :, 1:9), values_real=real_result, &
                               max_workspace_bytes=48_int_8*nkp)
   IF (MAXVAL(ABS(real_result - REAL(weighted_reference, dp))) > 3.0E-12_dp) THEN
      ERROR STOP "Repeated inverse extraction retained the previous real output"
   END IF
   CALL k_grid_to_cell_execute(inverse_work, transformed(1:0, :, 1:9), values_real=real_result(1:0, :, :), &
                               used_fft=used_fft)
   IF (.NOT. used_fft) ERROR STOP "An empty inverse panel did not complete"
   CALL k_grid_to_cell_release(inverse_work)

   ! Real-output pairing preserves Re(T[A]) even for arbitrary complex input with
   ! unequal +/-k weights. Cover Gamma, mixed half shifts, odd meshes and a quarter
   ! shift that must retain the unpaired execution path; native k order is permuted.
   DO inverse_case = 1, 4
      nkp_grid = [4, 3, 2]
      inverse_shift = 0.0_dp
      IF (inverse_case == 2) inverse_shift = [0.5_dp, 0.0_dp, 0.5_dp]
      IF (inverse_case == 3) THEN
         nkp_grid = [3, 3, 1]
         inverse_shift = [0.5_dp, 0.5_dp, 0.0_dp]
      END IF
      IF (inverse_case == 4) inverse_shift = [0.25_dp, 0.0_dp, 0.0_dp]
      inverse_nkp = PRODUCT(nkp_grid)
      ik = 0
      DO iz = 0, nkp_grid(3) - 1
         DO iy = 0, nkp_grid(2) - 1
            DO ix = 0, nkp_grid(1) - 1
               ik = ik + 1
               j = MODULO(5*(ik - 1) + 1, inverse_nkp) + 1
               xkp(:, j) = (REAL([ix, iy, iz], dp) + inverse_shift)/REAL(nkp_grid, dp)
            END DO
         END DO
      END DO
      DO ik = 1, inverse_nkp
         inverse_weights(ik) = REAL(2*ik - 5, dp)/REAL(3*inverse_nkp, dp)
         DO d = 1, 3
            transformed(1, d, ik) = CMPLX(SIN(REAL(ik + d, dp)), COS(REAL(2*ik - d, dp)), dp)
            transformed(2, d, ik) = CMPLX(COS(REAL(ik - d, dp)), SIN(REAL(3*ik + d, dp)), dp)
         END DO
      END DO
      weighted_reference = z_zero
      DO icell = 1, ncell
         DO ik = 1, inverse_nkp
            weighted_reference(:, :, icell) = weighted_reference(:, :, icell) + inverse_weights(ik)* &
                                              EXP(-gaussi*twopi*SUM(xkp(:, ik)*REAL(index_to_cell(:, icell), dp)))* &
                                              transformed(:, :, ik)
         END DO
      END DO
      CALL k_grid_to_cell_prepare(inverse_work, xkp(:, 1:inverse_nkp), nkp_grid, index_to_cell, &
                                  weights=inverse_weights(1:inverse_nkp))
      inverse_profile = lattice_fft_profile_type()
      CALL k_grid_to_cell_execute(inverse_work, transformed(:, :, 1:inverse_nkp), values_real=real_result, &
                                  profile=inverse_profile)
      IF (MAXVAL(ABS(real_result - REAL(weighted_reference, dp))) > 2.0E-11_dp) THEN
         ERROR STOP "Paired real-output FFT changed the weighted real projection"
      END IF
      IF (inverse_profile%two_real .NEQV. (inverse_case /= 4)) ERROR STOP "Incorrect real FFT pairing eligibility"
      IF (inverse_case /= 4 .AND. inverse_profile%transforms /= 3_int_8) ERROR STOP "Real FFT transforms were not halved"
      CALL k_grid_to_cell_execute(inverse_work, transformed(:, :, 1:inverse_nkp), weighted_result)
      IF (MAXVAL(ABS(weighted_result - weighted_reference)) > 2.0E-11_dp) THEN
         ERROR STOP "Real-output pairing changed a subsequent complex inverse transform"
      END IF
      ! Three physical elements in two-element panels exercise a lone packed tail.
      real_result = values_rs
      CALL k_grid_to_cell_execute(inverse_work, transformed(1:1, :, 1:inverse_nkp), values_real=real_result(1:1, :, :), &
                                  max_workspace_bytes=96_int_8*inverse_nkp)
      IF (MAXVAL(ABS(real_result(1, :, :) - REAL(weighted_reference(1, :, :), dp))) > 3.0E-11_dp) THEN
         ERROR STOP "Paired inverse extraction or odd tail changed the original real field"
      END IF
      CALL k_grid_to_cell_release(inverse_work)
      CALL k_grid_to_cell_prepare(inverse_work, xkp(:, 1:inverse_nkp), nkp_grid, index_to_cell)
      weighted_reference = z_zero
      DO icell = 1, ncell
         DO ik = 1, inverse_nkp
            weighted_reference(:, :, icell) = weighted_reference(:, :, icell) + &
                                              EXP(-gaussi*twopi*SUM(xkp(:, ik)*REAL(index_to_cell(:, icell), dp)))* &
                                              transformed(:, :, ik)/REAL(inverse_nkp, dp)
         END DO
      END DO
      CALL k_grid_to_cell_execute(inverse_work, transformed(:, :, 1:inverse_nkp), values_real=real_result)
      IF (MAXVAL(ABS(real_result - REAL(weighted_reference, dp))) > 2.0E-11_dp) THEN
         ERROR STOP "Paired real FFT lost the common uniform-weight normalization"
      END IF
      CALL k_grid_to_cell_release(inverse_work)
   END DO

   ! Verify the block-circulant inverse by applying the original dense operator.
   base_dims = [4, 2, 1]
   CALL lattice_grid(base_dims, base_index, base_xkp)
   base_overlap = 0.0_dp
   DO jcell = 1, base_cell
      DO icell = 1, base_cell
         delta = MODULO(base_index(:, icell) - base_index(:, jcell), base_dims)
         DO i = 1, base_block
            IF (ALL(delta == 0)) THEN
               base_overlap((icell - 1)*base_block + i, (jcell - 1)*base_block + i) = &
                  2.8_dp + 0.2_dp*REAL(i, KIND=dp)
            ELSE IF ((delta(1) == 1 .OR. delta(1) == base_dims(1) - 1) .AND. &
                     delta(2) == 0) THEN
               base_overlap((icell - 1)*base_block + i, (jcell - 1)*base_block + i) = -0.12_dp
            ELSE IF (delta(1) == 0 .AND. delta(2) == 1) THEN
               base_overlap((icell - 1)*base_block + i, (jcell - 1)*base_block + i) = -0.08_dp
            END IF
         END DO
         IF (ALL(delta == 0)) THEN
            base_overlap((icell - 1)*base_block + 1, (jcell - 1)*base_block + 2) = 0.15_dp
            base_overlap((icell - 1)*base_block + 2, (jcell - 1)*base_block + 1) = 0.15_dp
         END IF
      END DO
   END DO
   DO j = 1, base_ncol
      DO i = 1, base_n
         base_input(i, j) = SIN(0.11_dp*REAL(2*i + 3*j, KIND=dp))
      END DO
   END DO
   CALL build_lattice_inverse(base_overlap, base_dims, inverse_k, projection_error, used_fft, info)
   IF (info /= 0) ERROR STOP "Positive lattice overlap failed block Cholesky inversion"
   IF (.NOT. used_fft) ERROR STOP "Block-circulant overlap construction did not use lattice FFT"
   IF (projection_error > 2.0E-15_dp) ERROR STOP "Exact block-circulant overlap was changed by projection"
   ! Check the large-problem scale without duplicating the heuristic's formula.
   cost_ratio = lattice_fft_cost_ratio([100, 100, 1], 1000, 1000, 16)
   IF (.NOT. (cost_ratio > 1.0E-4_dp .AND. cost_ratio < 2.0E-4_dp)) THEN
      ERROR STOP "Lattice-FFT cost estimate overflowed for a large problem"
   END IF
   CALL apply_lattice_inverse_dense(inverse_k, base_dims, base_input, base_output, &
                                    used_fft, imaginary_residual)
   IF (.NOT. used_fft) ERROR STOP "Block-circulant inverse application did not use lattice FFT"
   IF (imaginary_residual > 3.0E-13_dp) ERROR STOP "Lattice inverse did not reconstruct a real matrix"
   IF (MAXVAL(ABS(MATMUL(base_overlap, base_output) - base_input)) > 2.0E-11_dp) THEN
      ERROR STOP "FFT block-circulant inverse differs from the dense operator inverse"
   END IF

   ALLOCATE (state_inverse_k(base_block, base_block, base_cell, base_ncol))
   DO j = 1, base_ncol
      state_inverse_k(:, :, :, j) = (0.5_dp + 0.25_dp*REAL(j, KIND=dp))*inverse_k
   END DO
   CALL apply_lattice_state_inverse_dense(state_inverse_k, base_dims, base_input, &
                                          base_state_output, used_fft, imaginary_residual)
   IF (.NOT. used_fft) ERROR STOP "State-dependent inverse application did not use lattice FFT"
   DO j = 1, base_ncol
      IF (MAXVAL(ABS(base_state_output(:, j) - &
                     (0.5_dp + 0.25_dp*REAL(j, KIND=dp))*base_output(:, j))) > 3.0E-12_dp) THEN
         ERROR STOP "State-dependent lattice inverse used the wrong column operator"
      END IF
   END DO
   DEALLOCATE (state_inverse_k)

   ! Check the production builder's selected columns and coarse inverse directly.
   defect_operator = base_overlap
   defect_operator(5, 5) = defect_operator(5, 5) + 0.90_dp
   defect_operator(6, 6) = defect_operator(6, 6) + 0.60_dp
   CALL build_lattice_inverse(defect_operator, base_dims, inverse_k, projection_error, used_fft, info)
   IF (info /= 0 .OR. .NOT. used_fft) ERROR STOP "Defective lattice operator failed construction"
   IF (projection_error <= 1.0E-3_dp) ERROR STOP "Localized defect did not break lattice translations"
   CALL build_lattice_local_correction( &
      defect_operator, base_dims, 1, correction_indices, local_operator, coarse_inverse, &
      corrected_projection_error, info)
   IF (info /= 0) ERROR STOP "Local correction coarse inverse failed"
   IF (SIZE(correction_indices) /= base_block) ERROR STOP "Local correction has the wrong rank"
   IF (ANY(correction_indices /= [5, 6])) ERROR STOP "Local correction selected the wrong defect cell"
   IF (corrected_projection_error >= projection_error) THEN
      ERROR STOP "Local correction did not reduce the non-circulant residual"
   END IF

   IF (MAXVAL(ABS(local_operator - defect_operator(:, correction_indices))) > 1.0E-14_dp) THEN
      ERROR STOP "Local correction returned incorrect operator columns"
   END IF
   coarse_residual = MATMUL(defect_operator(correction_indices, correction_indices), coarse_inverse)
   DO i = 1, base_block
      coarse_residual(i, i) = coarse_residual(i, i) - 1.0_dp
   END DO
   IF (MAXVAL(ABS(coarse_residual)) > 3.0E-13_dp) ERROR STOP "Local correction coarse inverse is inconsistent"
   DEALLOCATE (coarse_inverse, correction_indices, local_operator)
   DEALLOCATE (inverse_k)

   CALL finalize_fft("")
   CALL mp_world_finalize()

CONTAINS

! **************************************************************************************************
!> \brief Check triangular image storage and its signed mirror for both neighbor orientations.
!> \param comm MPI communicator
! **************************************************************************************************
   SUBROUTINE check_image_reconstruction(comm)
      USE cp_dbcsr_api, ONLY: &
         dbcsr_create, dbcsr_distribution_new, dbcsr_distribution_release, dbcsr_distribution_type, &
         dbcsr_finalize, dbcsr_finalize_lib, dbcsr_get_stored_coordinates, dbcsr_init_lib, &
         dbcsr_p_type, dbcsr_put_block, dbcsr_release, dbcsr_type_antisymmetric, &
         dbcsr_type_symmetric
      USE cp_log_handling, ONLY: cp_add_default_logger, cp_logger_create, cp_logger_release, &
                                 cp_logger_type, cp_rm_default_logger
      USE kpoint_k_r_trafo_simple, ONLY: replicate_rs_matrices
      USE kpoint_types, ONLY: kpoint_type
      USE machine, ONLY: default_output_unit
      USE message_passing, ONLY: mp_cart_type, mp_para_env_release, mp_para_env_type
      USE qs_neighbor_list_types, ONLY: add_neighbor_list, add_neighbor_node, &
                                        allocate_neighbor_list_set, deallocate_neighbor_list_set, neighbor_list_p_type
      TYPE(mp_comm_type), INTENT(IN)                     :: comm

      CHARACTER                                          :: matrix_type
      INTEGER                                            :: atom, cart_dims(2), image(3), img, io, &
                                                            mode, neighbor, orientation, owner, &
                                                            stored_owner
      INTEGER, CONTIGUOUS, POINTER                       :: col_dist(:), row_dist(:), sizes(:)
      REAL(dp)                                           :: expanded(1, 5, 5, 3), expected(5, 5, 3), &
                                                            sign, values(2, 3)
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_distribution_type)                      :: distribution
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      TYPE(kpoint_type), POINTER                         :: points
      TYPE(mp_cart_type)                                 :: cart_comm
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_p_type)                         :: neighbors

      ALLOCATE (para_env)
      CALL para_env%from_dup(comm)
      io = -1
      IF (comm%mepos == 0) io = default_output_unit
      NULLIFY (logger)
      CALL cp_logger_create(logger, para_env=para_env, default_global_unit_nr=io, &
                            close_global_unit_on_dealloc=.FALSE.)
      CALL cp_add_default_logger(logger)
      CALL dbcsr_init_lib(comm%get_handle(), io)
      cart_dims = [comm%num_pe, 1]
      CALL cart_comm%create(comm, 2, cart_dims)
      ALLOCATE (row_dist(2), col_dist(2), sizes(2))
      col_dist = 0
      sizes = [2, 3]
      ALLOCATE (points, source(1, 3))
      ALLOCATE (points%cell_to_index(-1:1, 0:0, 0:0), points%sab_nl(1))
      DO img = 1, 3
         points%cell_to_index(img - 2, 0, 0) = img
         ALLOCATE (source(1, img)%matrix)
      END DO
      values = RESHAPE([0.3_dp, -0.2_dp, 0.7_dp, 0.1_dp, -0.4_dp, 0.6_dp], [2, 3])
      DO mode = 1, 2
         matrix_type = MERGE(dbcsr_type_symmetric, dbcsr_type_antisymmetric, mode == 1)
         sign = MERGE(1.0_dp, -1.0_dp, mode == 1)
         DO orientation = 1, 2
            owner = MODULO(orientation - 1, comm%num_pe)
            row_dist = [owner, MODULO(owner + 1, comm%num_pe)]
            CALL dbcsr_distribution_new(distribution, group=cart_comm%get_handle(), &
                                        row_dist=row_dist, col_dist=col_dist)
            atom = orientation
            neighbor = 3 - orientation
            image = [3 - 2*orientation, 0, 0]
            DO img = 1, 3
               CALL dbcsr_create(source(1, img)%matrix, name="Image reconstruction", dist=distribution, &
                                 matrix_type=matrix_type, row_blk_size=sizes, col_blk_size=sizes)
            END DO
            CALL dbcsr_get_stored_coordinates(source(1, 1)%matrix, 1, 2, stored_owner)
            CALL allocate_neighbor_list_set(points%sab_nl(1)%neighbor_list_set, symmetric=.TRUE.)
            IF (cart_comm%mepos == stored_owner) THEN
               CALL add_neighbor_list(points%sab_nl(1)%neighbor_list_set, atom, neighbors%neighbor_list)
               CALL add_neighbor_node(neighbors%neighbor_list, neighbor, image, REAL(image, dp))
               CALL dbcsr_put_block(source(1, image(1) + 2)%matrix, 1, 2, values)
            END IF
            DO img = 1, 3
               CALL dbcsr_finalize(source(1, img)%matrix)
            END DO
            expanded = 0.0_dp
            CALL replicate_rs_matrices(source, points, expanded, points%cell_to_index)
            expected = 0.0_dp
            expected(1:2, 3:5, 3) = values
            expected(3:5, 1:2, 1) = sign*TRANSPOSE(values)
            IF (MAXVAL(ABS(expanded(1, :, :, :) - expected)) > 1.e-12_dp) THEN
               ERROR STOP "Image reconstruction depends on neighbor orientation"
            END IF
            DO img = 1, 3
               CALL dbcsr_release(source(1, img)%matrix)
            END DO
            CALL dbcsr_distribution_release(distribution)
            CALL deallocate_neighbor_list_set(points%sab_nl(1)%neighbor_list_set)
         END DO
      END DO
      DO img = 1, 3
         DEALLOCATE (source(1, img)%matrix)
      END DO
      DEALLOCATE (points%cell_to_index, points%sab_nl)
      DEALLOCATE (points, source)
      CALL cart_comm%free()
      DEALLOCATE (row_dist, col_dist, sizes)
      CALL dbcsr_finalize_lib()
      CALL cp_rm_default_logger()
      CALL cp_logger_release(logger)
      CALL mp_para_env_release(para_env)
   END SUBROUTINE check_image_reconstruction

! **************************************************************************************************
!> \brief ...
!> \param values_rs ...
!> \param index_to_cell ...
!> \param xkp ...
!> \param values_k ...
!> \param deriv_direction ...
!> \param hmat ...
! **************************************************************************************************
   SUBROUTINE direct_reference(values_rs, index_to_cell, xkp, values_k, deriv_direction, hmat)

      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: values_rs
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: index_to_cell
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)  :: values_k
      INTEGER, INTENT(IN), OPTIONAL                      :: deriv_direction
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN), &
         OPTIONAL                                        :: hmat

      COMPLEX(KIND=dp)                                   :: factor
      INTEGER                                            :: icell, ik
      REAL(KIND=dp), DIMENSION(3)                        :: cell_index_real, cell_vector

      values_k = z_zero
      DO ik = 1, SIZE(xkp, 2)
         DO icell = 1, SIZE(values_rs, 3)
            factor = EXP(gaussi*twopi*SUM(xkp(:, ik)*REAL(index_to_cell(:, icell), KIND=dp)))
            IF (PRESENT(deriv_direction)) THEN
               cell_index_real = REAL(index_to_cell(:, icell), KIND=dp)
               cell_vector = MATMUL(hmat, cell_index_real)
               factor = factor*gaussi*cell_vector(deriv_direction)
            END IF
            values_k(:, :, ik) = values_k(:, :, ik) + factor*values_rs(:, :, icell)
         END DO
      END DO

   END SUBROUTINE direct_reference

END PROGRAM kpoint_lattice_fft_unittest
