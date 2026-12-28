!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Green's functions, screening and self-energy for periodic RI-RS GW.
!> \author Jan Wilhelm (with help of ChatGPT, GPT-6 Sol and GPT-6 Astra)
! **************************************************************************************************
MODULE gw_ri_rs_kp_utils
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_add_on_diag,&
                                              cp_cfm_get_diag,&
                                              cp_cfm_hermitian_part,&
                                              cp_cfm_uplo_to_full
   USE cp_cfm_cholesky,                 ONLY: cp_cfm_cholesky_decompose,&
                                              cp_cfm_cholesky_invert
   USE cp_cfm_diag,                     ONLY: cp_cfm_power
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_submatrix,&
                                              cp_cfm_release,&
                                              cp_cfm_set_submatrix,&
                                              cp_cfm_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE gw_ri_rs_kp_q0_corr,             ONLY: add_gamma_corr_ll,&
                                              q_mesh_and_gamma_shell_average,&
                                              ri_metric_head_zero,&
                                              singular_head_cell_coefficients
   USE gw_ri_rs_kp_sigma_x_steep_terms, ONLY: add_sigma_x_of_steep_functions,&
                                              compensation_potential_adjoint,&
                                              coulomb_of_ri_functions_and_compensation_gaussians,&
                                              coulomb_potential_at_grid_points,&
                                              exchange_grid_blocks_and_columns
   USE gw_ri_rs_kp_types,               ONLY: gwkp_type,&
                                              sigma_projection_type
   USE input_constants,                 ONLY: G0W0,&
                                              evGW0
   USE kinds,                           ONLY: dp,&
                                              int_1_size,&
                                              int_8
   USE machine,                         ONLY: m_flush,&
                                              m_walltime
   USE mathconstants,                   ONLY: fourpi,&
                                              gaussi,&
                                              pi,&
                                              twopi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: vector_product
   USE message_passing,                 ONLY: mp_comm_split_type_shared,&
                                              mp_comm_type,&
                                              mp_mem_avail_per_rank_GB,&
                                              mp_para_env_release,&
                                              mp_para_env_type,&
                                              mp_request_type,&
                                              mp_waitall
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type,&
                                              stabilize_exp
   USE post_scf_bandstructure_utils,    ONLY: greens_function_half_exponent,&
                                              occupied_and_empty_band_range,&
                                              orbital_occupation
   USE qs_environment_types,            ONLY: qs_environment_type
   USE ri_rs_api,                       ONLY: &
        G_ll_minus_k_from_conjugate_G_ll_k, X_ll_fft_batch_bytes, X_ll_fft_create, &
        X_ll_fft_execute, X_ll_fft_release, X_ll_fft_type, X_ll_k_to_cells, &
        add_hermitian_columns_to_real, ao_image_values_on_grid, bloch_orbitals_on_grid, &
        budget_after_reserve, bytes_per_GB, columns_per_mpi_batch, complex_bytes, &
        compute_G_ll_k_from_MOs, compute_metric_inverse_at_q_zero, compute_ri_interaction_q, &
        coulomb_matrix_from_K_q, hermitian_columns_from_real, image_weights_of_ll, library_bytes, &
        ll_batch_cols, ll_batch_range, ll_images_at_k_points, ll_images_batch, &
        mo_coefficients_of_rank, neutralise_fitted_ll_charge, project_X_ll_to_ri_basis, &
        project_ri_matrix_to_X_ll, real_bytes, regularized_inverse_eigenvalues, &
        ri_columns_per_batch, ri_matrix_of_q_type, ri_rs_kp_create, ri_rs_kp_release, &
        unpack_ll_columns, write_ri_rs_progress

!$ USE omp_lib, ONLY: omp_get_max_threads, omp_get_thread_num
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_kp_utils'

   PUBLIC :: compute_Sigma_x, &
             exchange_of_steep_functions_for_forces, &
             prepare_band_orbitals_of_sigma_c, &
             compute_chi, &
             compute_W0, &
             compute_sigma_c_from_w_pq, &
             prepare_ri_rs, &
             release_gw_work, &
             sum_of_squared_occupations, &
             f_one_minus_f_and_derivative, &
             start_time_loop_progress, &
             count_time_loop_k_points, &
             compute_G_ll_k_tau, &
             band_weights_of_greens_function, &
             band_weights_follow_eigenvalues, &
             collect_band_bloch_orbitals, &
             chi_zero_times_grid_vectors, &
             cosine_transform_ri_q

   ! Blocking limits and named slots in the six existing CP2K matrix workspaces.
   INTEGER, PARAMETER :: column_block_cols = 32
   INTEGER, PARAMETER :: band_kpoints_per_pass = 512, sigma_rhs_cols = 64
   INTEGER, PARAMETER :: w_chi = 1, w_metric = 2, w_tmp = 3, w_dielectric = 4, &
                         w_output = 5, n_w_matrices = 5

   ! A single stage may use stage_memory_share of the available memory.
   REAL(KIND=dp), PARAMETER :: stage_memory_share = 0.5_dp

CONTAINS

! **************************************************************************************************
!> \brief Set up the RI-RS k-point data of GW and RPA (references to bs_env, RI-RS grid, Z_lP(q))
!>        and the Bloch orbitals ψ_n(k, r_l) on the grid.
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Temporary periodic GW work data.
! **************************************************************************************************
   SUBROUTINE prepare_ri_rs(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'prepare_ri_rs'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! Green's functions, χ and W use the same native reciprocal mesh.
      IF (.NOT. ALL(bs_env%kpoints_chi_eps_W%xkp(:, 1:bs_env%nkp_scf_desymm) == bs_env%kpoints_scf_desymm%xkp)) THEN
         CPABORT('GW lattice transforms require one native reciprocal mesh')
      END IF
      ASSOCIATE (kp_W => bs_env%kpoints_chi_eps_W, kp_scf => bs_env%kpoints_scf_desymm)
         CPASSERT(ALL(kp_W%nkp_grid == kp_scf%nkp_grid))
         CPASSERT(kp_W%rskp_transform == kp_scf%rskp_transform)
      END ASSOCIATE
      CALL ri_rs_kp_create(bs_env%ri_rs_kp, bs_env%ri_rs, bs_env%kpoints_scf_desymm, &
                           bs_env%nkp_scf_desymm, bs_env%auto_ri, bs_env%index_to_cell_3c, &
                           bs_env%fm_RI_RI%matrix_struct, bs_env%eps_filter, &
                           bs_env%regularization_RI, gwkp_env%rpa_derivative)
      IF (ALLOCATED(bs_env%valence_aos)) THEN
         ! all-electron GW: χ, W and Σᶜ from the orbitals projected onto the valence basis
         CALL bloch_orbitals_on_grid(bs_env%ri_rs_kp, &
                                     bs_env%cfm_mo_coeff_kp_valence(1:bs_env%nkp_scf_desymm, :), &
                                     gwkp_env%psi_lm_k, bs_env%valence_aos)
         IF (gwkp_env%rpa_derivative) THEN
            CALL bloch_orbitals_on_grid(bs_env%ri_rs_kp, &
                                        bs_env%cfm_mo_coeff_kp(1:bs_env%nkp_scf_desymm, :), &
                                        gwkp_env%psi_valence_rows_lm_k, bs_env%valence_aos)
         END IF
      ELSE
         CALL bloch_orbitals_on_grid(bs_env%ri_rs_kp, &
                                     bs_env%cfm_mo_coeff_kp(1:bs_env%nkp_scf_desymm, :), &
                                     gwkp_env%psi_lm_k)
      END IF
      IF (bs_env%gw_flavour == evGW0) THEN
         CPASSERT(ALLOCATED(gwkp_env%eigenvalues_G))
         CPASSERT(ALLOCATED(bs_env%eigenval_evGW0))
         CPASSERT(SIZE(bs_env%eigenval_scf, 2) >= bs_env%nkp_scf_desymm)
         bs_env%eigenval_evGW0(:, :, :) = bs_env%eigenval_scf
      END IF

      CALL timestop(handle)

   END SUBROUTINE prepare_ri_rs

! **************************************************************************************************
!> \brief Compute ε, Wᶜ and its imaginary-time transform, Eqs. (7)-(8), and the RPA correlation
!>        energy per unit cell from the same Cholesky factors of ε(q,iω):
!>        E_c^RPA = 1/(2π N_k) Σ_q ∫_0^∞ dω Tr[ln ε(q,iω) - ε(q,iω) + I],
!>        stored in gwkp_env%e_c_rpa. The minimax weights w_j integrate 4 ∫_0^∞ dω (normalization of get_rpa_minimax_coeff),
!>        and ε(-q) = ε(q)* contributes the same trace as ε(q). Wᶜ is computed for GW and for the
!>        RPA derivatives, which store N_k dE_c/dχ(q,iω_j) = w_j/(8π) Wᶜ(q,iω_j), i.e. dE_c/dχ
!>        without the factor 1/N_k of the q sum, in W_PQ_tau.
!> \param qs_env Required by the existing two-centre integral interfaces.
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Periodic GW work data.
! **************************************************************************************************
   SUBROUTINE compute_W0(qs_env, bs_env, gwkp_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_W0'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: chi_k_w(:, :), MWM_k_w(:, :)
      INTEGER :: handle, i_batch, i_group_size, ikp, ikp_local, j_w, my_qgroup, n_qgroups, n_RI, &
         next_progress, nkp, nkp_local, q_group, q_owner, q_root
      INTEGER, ALLOCATABLE                               :: group_load(:), q_batch(:, :), q_roots(:)
      LOGICAL                                            :: need_W, neutralise_charge
      REAL(KIND=dp)                                      :: available_GB, required_bytes, &
                                                            rpa_integrand, t_start
      TYPE(cp_blacs_env_type), POINTER                   :: w_blacs
      TYPE(cp_cfm_type)                                  :: w_matrices(n_w_matrices)
      TYPE(cp_fm_struct_type), POINTER                   :: w_matrix_struct
      TYPE(mp_para_env_type), POINTER                    :: w_group_env

      CALL timeset(routineN, handle)

      ! orbitals projected onto the valence basis are not normalised: no charge δ_nm to restore
      neutralise_charge = .NOT. ALLOCATED(bs_env%valence_aos)

      CALL compute_K_q_and_charge_neutralisation_of_chi(bs_env, qs_env, gwkp_env)
      ! Σˣ and Σᶜ use the band-path orbitals, which include the SCF mesh. The RPA derivatives use
      ! the orbitals of the SCF mesh.
      IF (.NOT. gwkp_env%rpa_derivative) DEALLOCATE (gwkp_env%psi_lm_k)
      ! GW needs Wᶜ(q,iτ); the RPA derivatives need dE_c/dχ(q,iω_j) = w_j/(8π N_k) Wᶜ(q,iω_j),
      ! Wᶜ = K(ε⁻¹ - I)Kᴴ, which is stored without the factor 1/N_k
      need_W = bs_env%do_gw .OR. gwkp_env%rpa_derivative
      n_RI = bs_env%n_RI
      nkp = bs_env%nkp_scf_desymm
      IF (bs_env%nkp_chi_eps_W_orig_plus_extra /= nkp) THEN
         CPABORT("Periodic RI-RS GW requires the complete SCF transfer mesh")
      END IF
      IF (ANY(bs_env%nkp_grid_chi_eps_W_orig /= &
              bs_env%kpoints_scf_desymm%nkp_grid)) THEN
         CPABORT("Periodic RI-RS GW requires the SCF mesh dimensions for W")
      END IF
      nkp_local = SIZE(bs_env%ri_rs_kp%K_q, 3)
      ! Distributed solver matrices plus equal workspace reserve; owner buffers remain local.
      ! Select the smallest feasible divisor, independently of the number of q points.
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
      DO i_group_size = 1, bs_env%para_env%num_pe
         IF (MODULO(bs_env%para_env%num_pe, i_group_size) /= 0) CYCLE
         required_bytes = REAL(n_RI, dp)**2*(2.0_dp*complex_bytes + &
                                             2.0_dp*complex_bytes*n_w_matrices/REAL(i_group_size, dp)) + &
                          complex_bytes*REAL(n_RI, dp)*REAL(column_block_cols, dp)
         IF (required_bytes <= stage_memory_share*MAX(0.0_dp, available_GB)*bytes_per_GB) EXIT
      END DO
      IF (i_group_size > bs_env%para_env%num_pe) THEN
         ! All ranks solve each q.
         CPWARN('RPA ε(q,iω): estimated memory exceeds the available memory')
         i_group_size = bs_env%para_env%num_pe
      ELSE IF (required_bytes + &
               real_bytes*REAL(bs_env%num_time_freq_points, dp)*REAL(n_RI, dp)**2 > &
               budget_after_reserve(available_GB)) THEN
         ! W(q,iω) of the q in transit comes on top of the solver matrices.
         CPWARN('RPA ε(q,iω): estimated memory exceeds the available memory')
      END IF
      n_qgroups = bs_env%para_env%num_pe/i_group_size
      CALL grouped_w_partition(bs_env%para_env, n_qgroups, my_qgroup, q_roots)
      ! Store W only at the first q of each inversion pair. Its conjugate is
      ! reconstructed after projecting to (r_l, r_l') in the correlation step.
      ALLOCATE (group_load(0:n_qgroups - 1), SOURCE=0)
      DO ikp = 1, nkp
         IF (bs_env%ri_rs_kp%local_index_of_q(ikp) > 0) group_load(MODULO(ikp, n_qgroups)) = group_load(MODULO(ikp, n_qgroups)) + 1
      END DO
      ALLOCATE (q_batch(MAXVAL(group_load), 0:n_qgroups - 1), SOURCE=0)
      group_load(:) = 0
      DO ikp = 1, nkp
         IF (bs_env%ri_rs_kp%local_index_of_q(ikp) == 0) CYCLE
         q_group = MODULO(ikp, n_qgroups)
         group_load(q_group) = group_load(q_group) + 1
         q_batch(group_load(q_group), q_group) = ikp
      END DO
      ! The RPA energy needs only E_c^RPA from the Cholesky factor of ε; GW and the RPA derivatives
      ! also store W
      IF (need_W) ALLOCATE (gwkp_env%W_PQ_tau(nkp_local))
      IF (gwkp_env%rpa_derivative) THEN
         ALLOCATE (gwkp_env%gamma_K(n_RI, n_RI, nkp_local), &
                   gwkp_env%gamma_metric(n_RI, n_RI, nkp_local), &
                   SOURCE=z_zero)
      END IF
      IF (nkp_local > 0 .OR. bs_env%para_env%mepos == q_roots(my_qgroup + 1)) THEN
         ALLOCATE (chi_k_w(n_RI, n_RI), MWM_k_w(n_RI, n_RI))
      ELSE
         ALLOCATE (chi_k_w(0, 0), MWM_k_w(0, 0))
      END IF

      ALLOCATE (w_group_env)
      CALL w_group_env%from_split(bs_env%para_env, my_qgroup)
      CALL grouped_w_create(w_matrices, w_blacs, w_matrix_struct, w_group_env, n_RI)
      next_progress = 1
      t_start = m_walltime()
      ! Each group holds one q at a time, reusing K(q) for all frequencies. Group MODULO(q, n_qgroups)
      ! handles q, so with one rank per group the owner of q solves it without communication.
      ! Ordered world transfers also cover incomplete batches and idle groups.
      DO i_batch = 1, SIZE(q_batch, 1)
         DO q_group = 0, n_qgroups - 1
            ikp = q_batch(i_batch, q_group)
            IF (ikp == 0) CYCLE
            q_root = q_roots(q_group + 1)
            q_owner = MODULO(ikp, bs_env%para_env%num_pe)
            ikp_local = bs_env%ri_rs_kp%local_index_of_q(ikp)
            IF (bs_env%para_env%mepos == q_owner) THEN
               CALL grouped_w_copy_matrix(bs_env%para_env, n_RI, q_owner, q_root, &
                                          bs_env%ri_rs_kp%K_q(:, :, ikp_local), chi_k_w)
               IF (need_W) ALLOCATE (gwkp_env%W_PQ_tau(ikp_local)%values( &
                                     n_RI, n_RI, bs_env%num_time_freq_points), SOURCE=0.0_dp)
            ELSE
               CALL grouped_w_copy_matrix(bs_env%para_env, n_RI, q_owner, q_root, MWM_k_w, chi_k_w)
            END IF
            IF (q_group == my_qgroup) THEN
               CALL set_owner_matrix(w_matrices(w_metric), chi_k_w, w_group_env, 0, n_RI)
            END IF
         END DO
         DO j_w = 1, bs_env%num_time_freq_points
            DO q_group = 0, n_qgroups - 1
               ikp = q_batch(i_batch, q_group)
               IF (ikp == 0) CYCLE
               q_owner = MODULO(ikp, bs_env%para_env%num_pe)
               ikp_local = bs_env%ri_rs_kp%local_index_of_q(ikp)
               IF (bs_env%para_env%mepos == q_owner) THEN
                  CALL hermitian_columns_from_real(gwkp_env%chi_q_frequency(ikp_local)%values(:, :, j_w), &
                                                   1, n_RI, MWM_k_w)
                  ! The RI fit gives occupied-virtual pair densities a spurious charge m_ia that makes
                  ! ε_00 - 1 ~ C(ω)/q and the q sum log-divergent. As in the Γ-point model (P = 1 - c c^H),
                  ! remove it from the fitted coefficients, d' = d - (c/|c|) m, i.e. Z^H ρ' = Z^H ρ - e m:
                  ! χ' = χ - e X^H - X e^H + L0 e e^H. m and d are taken at q = 0, so the physical
                  ! O(q) dipole charge is kept; the error is O(q). e and X carry the Bloch phases
                  ! exp(i q.τ_A) of the atoms (compute_ri_interaction_q).
                  IF (neutralise_charge) THEN
                     CALL neutralise_fitted_ll_charge(gwkp_env%leak_l0(j_w), &
                                                      gwkp_env%leak_e(:, ikp_local), &
                                                      gwkp_env%leak_x(:, j_w, ikp_local), MWM_k_w)
                  END IF
               END IF
               CALL grouped_w_copy_matrix(bs_env%para_env, n_RI, q_owner, q_roots(q_group + 1), MWM_k_w, chi_k_w)
            END DO
            ikp = q_batch(i_batch, my_qgroup)
            IF (ikp > 0) THEN
               CALL grouped_w_solve(w_matrices, w_group_env, n_RI, 0, chi_k_w, &
                                    bs_env%eps_eigval_mat_RI, MWM_k_w, rpa_integrand, need_W, &
                                    bs_env%do_gw)
               IF (w_group_env%mepos == 0) THEN
                  gwkp_env%e_c_rpa = gwkp_env%e_c_rpa + MERGE(1.0_dp, 2.0_dp, bs_env%ri_rs_kp%index_of_minus_q(ikp) == ikp)* &
                                     bs_env%time_frequency_grid%frequency_weights(j_w)*rpa_integrand/ &
                                     (8.0_dp*pi*REAL(nkp, dp))
               END IF
            END IF
            DO q_group = 0, n_qgroups - 1
               ikp = q_batch(i_batch, q_group)
               IF (ikp == 0) CYCLE
               q_owner = MODULO(ikp, bs_env%para_env%num_pe)
               ikp_local = bs_env%ri_rs_kp%local_index_of_q(ikp)
               IF (need_W) THEN
                  CALL grouped_w_copy_matrix(bs_env%para_env, n_RI, q_roots(q_group + 1), q_owner, MWM_k_w, chi_k_w)
                  IF (bs_env%para_env%mepos == q_owner) THEN
                     IF (gwkp_env%rpa_derivative) THEN
                        chi_k_w(:, :) = chi_k_w*bs_env%time_frequency_grid%frequency_weights(j_w)/ &
                                        (8.0_dp*pi)
                        CALL accumulate_metric_coulomb_adjoint(bs_env, gwkp_env, ikp, j_w, chi_k_w)
                     END IF
                     CALL add_hermitian_columns_to_real(chi_k_w, 1, n_RI, gwkp_env%W_PQ_tau(ikp_local)%values(:, :, j_w))
                  END IF
               END IF
               IF (bs_env%para_env%mepos == q_owner .AND. j_w == bs_env%num_time_freq_points) THEN
                  DEALLOCATE (gwkp_env%chi_q_frequency(ikp_local)%values)
               END IF
            END DO
         END DO
         DO q_group = 0, n_qgroups - 1
            ikp = q_batch(i_batch, q_group)
            IF (ikp == 0 .OR. .NOT. bs_env%do_gw) CYCLE
            IF (bs_env%para_env%mepos /= MODULO(ikp, bs_env%para_env%num_pe)) CYCLE
            CALL cosine_transform_ri_q(gwkp_env%W_PQ_tau(bs_env%ri_rs_kp%local_index_of_q(ikp)), &
                                       bs_env%time_frequency_grid%cosine_frequency_to_time)
         END DO
         CALL write_ri_rs_progress(bs_env%unit_nr, &
                                   TRIM(MERGE('GW W(q,iω) q points  ', 'RPA ε(q,iω) q points', &
                                              bs_env%do_gw)), &
                                   INT(COUNT(q_batch(1:i_batch, :) > 0), int_8), &
                                   INT(COUNT(q_batch > 0), int_8), next_progress, t_start)
      END DO
      CALL bs_env%para_env%sum(gwkp_env%e_c_rpa)

      CALL grouped_w_release(w_matrices, w_matrix_struct, w_blacs)
      CALL mp_para_env_release(w_group_env)

      ! Release the matrices that carried K(q), χ(q,iω) and W(q,iω) of one q between its owner and
      ! its q group.
      DEALLOCATE (chi_k_w, MWM_k_w)

      CPASSERT(gwkp_env%ngroups == 1 .AND. gwkp_env%my_group == 0)
      CPASSERT(gwkp_env%group_env%num_pe == bs_env%para_env%num_pe)
      CPASSERT(gwkp_env%group_env%mepos == bs_env%para_env%mepos)

      DEALLOCATE (group_load, q_batch, gwkp_env%leak_x, gwkp_env%leak_l0)
      ! RPA forces and stress: e(q) is used once more in chi_adjoint_to_time
      IF (.NOT. gwkp_env%rpa_derivative) DEALLOCATE (gwkp_env%leak_e)
      IF (ALLOCATED(gwkp_env%chi_q_frequency)) DEALLOCATE (gwkp_env%chi_q_frequency)

      CALL timestop(handle)

   END SUBROUTINE compute_W0

! **************************************************************************************************
!> \brief Exchange self-energy Σˣ_nn(k) of all bands.
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Temporary periodic GW work data.
! **************************************************************************************************
   SUBROUTINE compute_Sigma_x(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_Sigma_x'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL collect_band_bloch_orbitals(bs_env, bs_env%cfm_mo_coeff_kp, gwkp_env%band_orbitals)
      CALL prepare_sigma_projection(bs_env, bs_env%para_env, gwkp_env%band_orbitals, gwkp_env%sigma_projection)
      CALL compute_Sigma_x_from_V(bs_env, gwkp_env)

      CALL timestop(handle)

   END SUBROUTINE compute_Sigma_x

! **************************************************************************************************
!> \brief Band orbitals of Σᶜ, distributed over the self-energy groups.
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Temporary periodic GW work data.
!> \param n_batches Grid batches selected for the time groups of Σc.
! **************************************************************************************************
   SUBROUTINE prepare_band_orbitals_of_sigma_c(bs_env, gwkp_env, n_batches)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env
      INTEGER, INTENT(OUT)                               :: n_batches

      CHARACTER(LEN=*), PARAMETER :: routineN = 'prepare_band_orbitals_of_sigma_c'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      IF (ALLOCATED(bs_env%cfm_mo_coeff_kp_valence)) THEN
         ! all-electron GW: Σᶜ with the orbitals projected onto the valence basis, as χ and W
         DEALLOCATE (gwkp_env%sigma_projection%partner_orbitals)
         CALL collect_band_bloch_orbitals(bs_env, bs_env%cfm_mo_coeff_kp_valence, &
                                          gwkp_env%band_orbitals)
         CALL prepare_sigma_projection(bs_env, bs_env%para_env, gwkp_env%band_orbitals, &
                                       gwkp_env%sigma_projection)
      END IF
      CALL prepare_self_energy_groups(bs_env, gwkp_env, n_batches)
      IF (gwkp_env%ngroups > 1) THEN
         DEALLOCATE (gwkp_env%sigma_projection%partner_orbitals)
         CALL band_orbitals_to_groups(bs_env, gwkp_env)
         CALL prepare_sigma_projection(bs_env, gwkp_env%group_env, gwkp_env%band_orbitals, gwkp_env%sigma_projection)
      END IF

      CALL timestop(handle)

   END SUBROUTINE prepare_band_orbitals_of_sigma_c

! **************************************************************************************************
!> \brief Select time groups and grid-column batches for χ or Σc.
!>        For GW on multiple uniform nodes, try groups of one or more whole nodes.
!>        Otherwise try a single batch per group before splitting the grid over all ranks.
!> \param bs_env Band-structure settings.
!> \param gwkp_env World-distributed inputs.
!> \param available_GB Free memory per rank before splitting.
!> \param group_size Ranks per time group.
!> \param n_batches Batches of whole columns of the packed triangle.
!> \param q_batch For χ, q points per rank in one exchange.
!> \param projection_workers For χ, threads projecting the received columns.
! **************************************************************************************************
   SUBROUTINE choose_time_groups(bs_env, gwkp_env, available_GB, group_size, n_batches, q_batch, projection_workers)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      REAL(KIND=dp), INTENT(IN)                          :: available_GB
      INTEGER, INTENT(OUT)                               :: group_size, n_batches
      INTEGER, INTENT(OUT), OPTIONAL                     :: q_batch, projection_workers

      INTEGER :: first_size, g, i, limit, n_ao, n_aux, n_grid, n_groups, n_k, n_local_time, &
         n_q_local, n_targets, n_threads, n_time, n_world, node_size, prev_batches, threads
      INTEGER(KIND=int_8)                                :: max_ll
      LOGICAL                                            :: chi
      REAL(dp) :: budget, chi_bytes, extra, fixed, free, input_bytes, orbital_bytes, panel_bytes, &
         peak, persistent, prev_peak, result_bytes, slice_bytes, transfer, z_bytes
      TYPE(mp_comm_type)                                 :: node_env

      chi = PRESENT(q_batch)
      CPASSERT(chi .EQV. PRESENT(projection_workers))
      n_world = bs_env%para_env%num_pe
      n_grid = bs_env%ri_rs%n_grid_points
      n_k = bs_env%nkp_scf_desymm
      n_aux = bs_env%n_RI
      n_ao = bs_env%n_ao
      n_time = bs_env%num_time_freq_points
      threads = 1
!$    threads = omp_get_max_threads()
      n_threads = threads
      CALL bs_env%para_env%max(n_threads)

      ! The column broadcasts require equal-sized groups of consecutive world ranks.
      ! With the world rank as key, the local rank must be its offset in that group.
      node_size = 0
      IF (bs_env%do_gw .AND. n_world > 1) THEN
         CALL node_env%from_split_type(bs_env%para_env, mp_comm_split_type_shared, key=bs_env%para_env%mepos)
         node_size = node_env%num_pe
         CALL bs_env%para_env%max(node_size)
         IF (node_env%num_pe /= node_size .OR. node_env%mepos /= MODULO(bs_env%para_env%mepos, node_size)) node_size = 0
         CALL node_env%free()
         CALL bs_env%para_env%min(node_size)
         ! On a single node every group size keeps the exchanges local.
         IF (node_size == n_world) node_size = 0
      END IF

      z_bytes = complex_bytes*REAL(n_grid, dp)*REAL(n_aux, dp)
      orbital_bytes = complex_bytes*REAL(n_grid, dp)*REAL(n_ao, dp)*REAL(bs_env%n_spin, dp)
      slice_bytes = real_bytes*REAL(n_aux, dp)**2
      panel_bytes = complex_bytes*REAL(n_grid, dp)*REAL(MIN(n_grid, ll_batch_cols), dp)
      n_targets = n_k
      input_bytes = 0.0_dp
      result_bytes = 0.0_dp
      IF (.NOT. chi) THEN
         n_targets = bs_env%nkp_bs_and_DOS
         input_bytes = complex_bytes*REAL(SIZE(bs_env%ri_rs_kp%Z_lP_q, KIND=int_8), dp) + &
                       real_bytes*REAL(ri_q_storage_elements(gwkp_env%W_PQ_tau), dp)
         CALL bs_env%para_env%min(input_bytes)
         result_bytes = 2.0_dp*real_bytes*REAL(n_ao, dp)*REAL(n_targets, dp)*REAL(n_time*bs_env%n_spin, dp)
      END IF

      first_size = node_size
      IF (first_size == 0) first_size = MIN(2, MAX(1, n_world/2))
      DO g = first_size, n_world, MAX(1, node_size)
         IF (MODULO(n_world, g) /= 0) CYCLE
         n_groups = n_world/g
         IF (n_groups > n_time) CYCLE
         n_local_time = (n_time + n_groups - 1)/n_groups
         n_q_local = 0
         DO i = 1, MIN(n_k, g)
            n_q_local = MAX(n_q_local, COUNT(bs_env%ri_rs_kp%local_index_of_q(i:n_k:g) > 0))
         END DO
         budget = budget_after_reserve(available_GB)
         persistent = slice_bytes*REAL(n_q_local, dp)*REAL(n_local_time, dp)
         fixed = MERGE(persistent, result_bytes, chi)
         IF (n_groups > 1) THEN
            ! χ retains the world inputs. Σc replaces Z and W, with both copies
            ! live during the exchange. Bound the partner orbitals before balancing.
            persistent = persistent + z_bytes*REAL(n_q_local, dp)
            IF (persistent > budget) CYCLE
            fixed = persistent + orbital_bytes*REAL((n_targets + g - 1)/g, dp)
            IF (.NOT. chi) fixed = fixed - input_bytes + result_bytes + orbital_bytes*REAL(n_q_local, dp)
         ELSE
            budget = MAX(budget, stage_memory_share*available_GB*bytes_per_GB)
         END IF
         IF (chi) THEN
            ! After releasing the orbitals, each world-owned q replaces its partial
            ! time slices by a full set. One q also needs the cosine transform output.
            transfer = persistent + library_bytes + slice_bytes*(REAL(n_time + n_local_time, dp) + &
                                                 REAL(n_time - n_local_time, dp)*REAL(MAXVAL(bs_env%ri_rs_kp%local_index_of_q), dp))
            IF (n_groups > 1 .AND. transfer > budget) CYCLE
         END IF
         IF (n_groups > 1 .AND. fixed + library_bytes > budget) CYCLE

         ! At n_groups batches, each rank holds the same share of grid pairs per
         ! batch as with one batch over all ranks, up to whole-column rounding.
         limit = 1
         IF (node_size > 0) limit = MIN(n_groups, (n_grid + 1)/2)
         IF (g == n_world) limit = (n_grid + 1)/2
         n_batches = 1
         prev_batches = 0
         prev_peak = HUGE(0.0_dp)
         DO
            IF (chi) THEN
               peak = grid_workspace_bytes(bs_env, g, n_batches, n_q_local, n_threads, chi_bytes=chi_bytes, max_ll=max_ll)
               peak = MAX(fixed + peak, transfer)
            ELSE
               peak = fixed + grid_workspace_bytes(bs_env, g, n_batches, n_q_local, n_threads, gwkp_env%sigma_projection)
            END IF
            IF (peak <= budget .OR. n_batches == limit .OR. n_batches == prev_batches) EXIT
            ! Try every allowed batch count before increasing the group size.
            IF (n_groups > 1) THEN
               n_batches = n_batches + 1
               CYCLE
            END IF
            IF (prev_peak - peak < 0.01_dp*budget) THEN
               n_batches = prev_batches
               CYCLE
            END IF
            prev_peak = peak
            prev_batches = n_batches
            n_batches = MIN(limit, 2*n_batches)
         END DO
         IF (peak <= budget .OR. g == n_world) EXIT
      END DO
      group_size = g
      IF (.NOT. chi) RETURN
      IF (peak > budget) THEN
         CPWARN("GW χ(iτ): estimated memory exceeds the available memory")
      END IF

      ! Spend the remaining memory on projection threads, then wider q exchanges.
      free = MAX(0.0_dp, budget - fixed - chi_bytes)
      extra = free
      IF (group_size > 1) extra = MAX(0.0_dp, free - complex_bytes*REAL(max_ll, dp))
      projection_workers = 1 + INT(MIN(REAL(n_threads - 1, dp), extra/panel_bytes))
      projection_workers = MIN(projection_workers, MAX(1, n_grid/ll_batch_cols, n_aux/ri_columns_per_batch))
      free = MAX(0.0_dp, free - panel_bytes*REAL(projection_workers - 1, dp))
      projection_workers = MIN(projection_workers, threads)
      q_batch = columns_per_mpi_batch(max_ll, n_k, group_size)
      IF (group_size > 1) q_batch = MAX(1, INT(MIN(REAL(q_batch, dp), free/(complex_bytes*REAL(max_ll, dp)))))
   END SUBROUTINE choose_time_groups

! **************************************************************************************************
!> \brief Distribute grid batches of the last incomplete round of time points.
!>        Each group owns one time point per full round. In the last round, groups
!>        with the same time point take turns doing its batches. Each group still
!>        stores at most ceil(n_time/n_groups) slices.
!> \param n_time Number of imaginary-time points.
!> \param n_groups Number of time groups.
!> \param my_group Zero-based group index.
!> \param n_batches Number of grid-column batches to execute.
!> \param time_index Global time indices in cyclic group order, including shared slices.
!> \param times_per_batch Number of local time points to process in each batch.
!> \param min_batches Original batch count that fixed the distribution of W for Σc.
! **************************************************************************************************
   PURE SUBROUTINE schedule_time_batches(n_time, n_groups, my_group, n_batches, time_index, times_per_batch, min_batches)
      INTEGER, INTENT(IN)                                :: n_time, n_groups, my_group, n_batches
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: time_index(:), times_per_batch(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: min_batches

      INTEGER                                            :: batches_per_group, i, initial_batches, &
                                                            n_extra, n_share

      n_extra = MODULO(n_time, n_groups)
      n_share = 1
      IF (n_extra > 0) THEN
         ! Use the fewest groups per remaining time point that attain the smallest
         ! maximum batch count. W stays on these groups even if Σc needs more batches.
         initial_batches = n_batches
         IF (PRESENT(min_batches)) initial_batches = min_batches
         batches_per_group = 1 + (initial_batches - 1)/(n_groups/n_extra)
         n_share = 1 + (initial_batches - 1)/batches_per_group
      END IF

      ALLOCATE (time_index(n_time + (n_share - 1)*n_extra), times_per_batch(n_batches))
      DO i = 1, n_time
         time_index(i) = i
      END DO
      DO i = n_time + 1, SIZE(time_index)
         time_index(i) = time_index(i - n_extra)
      END DO
      times_per_batch(:) = n_time/n_groups
      IF (my_group < n_share*n_extra) THEN
         times_per_batch(1 + my_group/n_extra::n_share) = n_time/n_groups + 1
      END IF
   END SUBROUTINE schedule_time_batches

! **************************************************************************************************
!> \brief Retain Z and fixed W in the selected time groups.
!>
!> A shared time point needs W in each group processing its grid batches. Within a group,
!> Z and W retain the representative q points, in native order within owner MOD(q,g).
!> \param bs_env Band-structure settings.
!> \param gwkp_env Work arrays and their MPI distribution.
!> \param n_batches Grid batches selected for the time groups of Σc.
! **************************************************************************************************
   SUBROUTINE prepare_self_energy_groups(bs_env, gwkp_env, n_batches)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env
      INTEGER, INTENT(OUT)                               :: n_batches

      CHARACTER(LEN=*), PARAMETER :: routineN = 'prepare_self_energy_groups'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: Z_group(:, :, :)
      INTEGER :: handle, i_dest, i_group_size, i_q_world, i_root, i_slot, i_source, i_tag, iq, &
         iq_local, it, it_local, n_aux, n_k, n_local_q, n_local_time, n_time, n_world
      INTEGER, ALLOCATABLE                               :: time_index(:), times_per_batch(:)
      REAL(dp)                                           :: available_GB
      TYPE(mp_comm_type)                                 :: column_env
      TYPE(ri_matrix_of_q_type), ALLOCATABLE             :: W_group(:)

      CALL timeset(routineN, handle)

      n_world = bs_env%para_env%num_pe
      n_aux = bs_env%n_RI
      n_k = bs_env%nkp_scf_desymm
      n_time = bs_env%num_time_freq_points
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
      CALL choose_time_groups(bs_env, gwkp_env, available_GB, i_group_size, n_batches)
      gwkp_env%ngroups = n_world/i_group_size
      gwkp_env%my_group = bs_env%para_env%mepos/i_group_size
      CALL mp_para_env_release(gwkp_env%group_env)
      ALLOCATE (gwkp_env%group_env)
      CALL gwkp_env%group_env%from_split(bs_env%para_env, gwkp_env%my_group)
      CPASSERT(gwkp_env%group_env%num_pe == i_group_size)
      IF (gwkp_env%ngroups == 1) THEN
         CALL timestop(handle)
         RETURN
      END IF
      CALL column_env%from_split(bs_env%para_env, gwkp_env%group_env%mepos)
      CALL gather_group_columns(bs_env, gwkp_env, column_env, i_group_size, gwkp_env%group_env%mepos, Z_group)
      CALL MOVE_ALLOC(Z_group, bs_env%ri_rs_kp%Z_lP_q)
      n_local_q = SIZE(bs_env%ri_rs_kp%Z_lP_q, 3)
      CALL schedule_time_batches(n_time, gwkp_env%ngroups, gwkp_env%my_group, n_batches, time_index, times_per_batch)
      n_local_time = MAXVAL(times_per_batch)
      ALLOCATE (W_group(n_local_q))
      iq_local = 0
      DO iq = MODULO(gwkp_env%group_env%mepos - 1, i_group_size) + 1, n_k, i_group_size
         i_q_world = bs_env%ri_rs_kp%local_index_of_q(iq)
         IF (i_q_world == 0) CYCLE
         i_root = MODULO(iq, n_world)/i_group_size
         iq_local = iq_local + 1
         ALLOCATE (W_group(iq_local)%values(n_aux, n_aux, n_local_time))
         DO i_slot = 1, SIZE(time_index)
            it = time_index(i_slot)
            i_dest = MODULO(i_slot - 1, gwkp_env%ngroups)
            it_local = (i_slot - 1)/gwkp_env%ngroups + 1
            IF (column_env%mepos == i_root) THEN
               IF (i_dest == i_root) THEN
                  W_group(iq_local)%values(:, :, it_local) = gwkp_env%W_PQ_tau(i_q_world)%values(:, :, it)
               ELSE
                  CALL column_env%send(gwkp_env%W_PQ_tau(i_q_world)%values(:, :, it), i_dest, 0)
               END IF
            ELSE IF (column_env%mepos == i_dest) THEN
               i_source = i_root
               i_tag = 0
               CALL column_env%recv(W_group(iq_local)%values(:, :, it_local), i_source, i_tag)
            END IF
         END DO
         IF (column_env%mepos == i_root) DEALLOCATE (gwkp_env%W_PQ_tau(i_q_world)%values)
      END DO
      CALL column_env%free()
      CALL MOVE_ALLOC(W_group, gwkp_env%W_PQ_tau)

      CALL timestop(handle)

   END SUBROUTINE prepare_self_energy_groups

! **************************************************************************************************
!> \brief Copy the Z(q), and optionally the orbitals ψ(k), needed by one rank of a time group
!> from their world owners.
!> World rank r owns k with MOD(k-1,n_world)=r and q with MOD(q,n_world)=r. Group rank i
!> receives k with MOD(k-1,g)=i and q with MOD(q,g)=i. column_env connects the ranks with
!> the same group rank; its rank is the time-group index.
!> \param bs_env Band-structure settings.
!> \param gwkp_env World-distributed ψ(k) and Z(q).
!> \param column_env Ranks with the same within-group index.
!> \param group_size Ranks per time group g.
!> \param group_rank Within-group index i.
!> \param Z_group Z(q) of this group rank, indexed (grid, RI, local q).
!> \param psi_group ψ(k) of this group rank, indexed (grid, AO, local k, spin).
! **************************************************************************************************
   SUBROUTINE gather_group_columns(bs_env, gwkp_env, column_env, group_size, group_rank, Z_group, psi_group)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      TYPE(mp_comm_type), INTENT(IN)                     :: column_env
      INTEGER, INTENT(IN)                                :: group_size, group_rank
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: Z_group(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT), &
         OPTIONAL                                        :: psi_group(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gather_group_columns'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: psi_block(:, :, :)
      INTEGER                                            :: handle, i_root, ik, ik_local, iq, &
                                                            iq_first, iq_local, n_grid, n_k, &
                                                            n_world

      CALL timeset(routineN, handle)

      n_world = bs_env%para_env%num_pe
      n_grid = bs_env%ri_rs%n_grid_points
      n_k = bs_env%nkp_scf_desymm
      IF (PRESENT(psi_group)) THEN
         ALLOCATE (psi_group(n_grid, bs_env%n_ao, COUNT([(MODULO(ik - 1, group_size) == group_rank, ik=1, n_k)]), &
                             bs_env%n_spin))
         ALLOCATE (psi_block(n_grid, bs_env%n_ao, bs_env%n_spin))
         ik_local = 0
         DO ik = group_rank + 1, n_k, group_size
            i_root = MODULO(ik - 1, n_world)/group_size
            IF (column_env%mepos == i_root) psi_block(:, :, :) = gwkp_env%psi_lm_k(:, :, (ik - 1)/n_world + 1, :)
            CALL column_env%bcast(psi_block, i_root)
            ik_local = ik_local + 1
            psi_group(:, :, ik_local, :) = psi_block
         END DO
         DEALLOCATE (psi_block)
      END IF
      iq_first = MODULO(group_rank - 1, group_size) + 1
      ALLOCATE (Z_group(n_grid, bs_env%n_RI, COUNT(bs_env%ri_rs_kp%local_index_of_q(iq_first:n_k:group_size) > 0)))
      iq_local = 0
      DO iq = iq_first, n_k, group_size
         IF (bs_env%ri_rs_kp%local_index_of_q(iq) == 0) CYCLE
         i_root = MODULO(iq, n_world)/group_size
         iq_local = iq_local + 1
        IF (column_env%mepos == i_root) Z_group(:, :, iq_local) = bs_env%ri_rs_kp%Z_lP_q(:, :, bs_env%ri_rs_kp%local_index_of_q(iq))
         CALL column_env%bcast(Z_group(:, :, iq_local), i_root)
      END DO

      CALL timestop(handle)

   END SUBROUTINE gather_group_columns

! **************************************************************************************************
!> \brief Compute χ_PQ^R(i τ) through the periodic real-space grid representation.
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Periodic GW work data.
! **************************************************************************************************
   SUBROUTINE compute_chi(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT), TARGET             :: gwkp_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_chi'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: chi_grid_q(:, :, :), G_grid_k(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, TARGET              :: psi_time(:, :, :, :), Z_group(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: Z_time(:, :, :)
      COMPLEX(KIND=dp), POINTER                          :: psi_values(:, :, :, :)
      INTEGER :: handle, i_batch, i_group, i_needed, i_q_world, i_rank, i_root, i_size, i_slot, &
         i_t, i_tag, i_time_group, i_time_local, iq, iq_local, ispin, n_aux, n_cells, n_grid, &
         n_groups, n_ll_batches, n_local, n_needed_local, n_ref, n_time_local, n_world, &
         projection_workers, q_batch
      INTEGER, ALLOCATABLE                               :: G_columns(:), needed_q(:), q_counts(:), &
                                                            time_index(:), times_per_batch(:)
      LOGICAL, ALLOCATABLE                               :: cell_active(:), needed(:)
      REAL(KIND=dp)                                      :: available_GB, n_q_of_rank, peak, tau
      REAL(KIND=dp), ALLOCATABLE                         :: greens_function_norms(:, :)
      TYPE(mp_comm_type)                                 :: column_env
      TYPE(mp_para_env_type), POINTER                    :: chi_env
      TYPE(ri_matrix_of_q_type), ALLOCATABLE             :: chi_partial(:)
      TYPE(X_ll_fft_type)                                :: fft_stencil_work

      CALL timeset(routineN, handle)

      CPASSERT(.NOT. ASSOCIATED(gwkp_env%group_env))
      gwkp_env%group_env => bs_env%para_env
      CALL gwkp_env%group_env%retain()
      n_grid = bs_env%ri_rs%n_grid_points
      n_aux = bs_env%n_RI
      n_world = gwkp_env%group_env%num_pe
      ALLOCATE (needed(bs_env%nkp_scf_desymm))
      needed(:) = bs_env%ri_rs_kp%local_index_of_q > 0
      ALLOCATE (needed_q(COUNT(needed)))
      CALL mp_mem_avail_per_rank_GB(gwkp_env%group_env, available_GB)
      n_cells = SIZE(bs_env%ri_rs_kp%cells_R_of_k_mesh, 2)
      CALL choose_time_groups(bs_env, gwkp_env, available_GB, i_size, n_ll_batches, q_batch, projection_workers)
      ! The step after χ(iτ) keeps χ(q,iω) of the q of the rank, adds K(q) (and for the RPA
      ! derivatives the eigenvectors of M(q) and V(q)) of every q of the rank, the work matrices
      ! of compute_ri_interaction_q, W(q,iω) of the q in transit in compute_W0 and, for
      ! a slab on a Γ-centred mesh, V(0) of Σˣ.
      n_q_of_rank = REAL(COUNT([(MODULO(iq, n_world) == gwkp_env%group_env%mepos .AND. needed(iq), &
                                 iq=1, bs_env%nkp_scf_desymm)]), dp)
      n_ref = n_aux
      IF (bs_env%auto_ri%enabled) n_ref = SUM(bs_env%auto_ri%sizes_ref_RI)
      peak = real_bytes*REAL(bs_env%num_time_freq_points, dp)*REAL(n_aux, dp)**2*(n_q_of_rank + &
                                                                                  1.0_dp) + &
             complex_bytes*REAL(n_aux, dp)**2*n_q_of_rank*MERGE(3.0_dp, 1.0_dp, &
                                                                gwkp_env%rpa_derivative) + &
             complex_bytes*(4.0_dp*REAL(n_aux, dp)**2 + 2.0_dp*REAL(n_ref, dp)**2)
      CALL gwkp_env%group_env%max(peak)
      IF (peak > budget_after_reserve(available_GB)) THEN
         CPWARN("GW W(q): the step after χ(iτ) may exceed the available memory")
      END IF
      n_groups = n_world/i_size
      i_group = gwkp_env%group_env%mepos/i_size
      ALLOCATE (chi_env)
      CALL chi_env%from_split(gwkp_env%group_env, i_group)
      CALL column_env%from_split(gwkp_env%group_env, chi_env%mepos)

      ALLOCATE (q_counts(0:i_size - 1))
      BLOCK
         INTEGER :: first_q, job, n_send, next_q(0:i_size - 1)

         DO i_rank = 0, i_size - 1
            first_q = MODULO(i_rank - 1, i_size) + 1
            q_counts(i_rank) = COUNT(needed(first_q:SIZE(needed):i_size))
            next_q(i_rank) = first_q
         END DO
         q_batch = MIN(q_batch, MAX(1, MAXVAL(q_counts)))
         ! R2K writes the compact q columns directly in the order of the outgoing messages.
         i_needed = 0
         DO first_q = 1, MAXVAL(q_counts), q_batch
            DO i_rank = 0, i_size - 1
               n_send = MAX(0, MIN(q_batch, q_counts(i_rank) - first_q + 1))
               iq = next_q(i_rank)
               DO job = 1, n_send
                  DO WHILE (.NOT. needed(iq))
                     iq = iq + i_size
                  END DO
                  i_needed = i_needed + 1
                  needed_q(i_needed) = iq
                  iq = iq + i_size
               END DO
               next_q(i_rank) = iq
            END DO
         END DO
         CPASSERT(i_needed == SIZE(needed_q))
      END BLOCK
      IF (n_groups > 1) THEN
         CALL gather_group_columns(bs_env, gwkp_env, column_env, i_size, chi_env%mepos, Z_group, psi_time)
         psi_values => psi_time
         Z_time => Z_group
      ELSE
         psi_values => gwkp_env%psi_lm_k
         Z_time => bs_env%ri_rs_kp%Z_lP_q
      END IF
      CALL schedule_time_batches(bs_env%num_time_freq_points, n_groups, i_group, n_ll_batches, time_index, times_per_batch)
      n_time_local = MAXVAL(times_per_batch)
      n_needed_local = SIZE(Z_time, 3)
      CPASSERT(n_needed_local == q_counts(chi_env%mepos))
      ALLOCATE (chi_partial(n_needed_local))
      DO iq_local = 1, n_needed_local
         ALLOCATE (chi_partial(iq_local)%values(n_aux, n_aux, n_time_local), SOURCE=0.0_dp)
      END DO
      ALLOCATE (greens_function_norms(n_cells, 2), cell_active(n_cells))
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,I0)') 'GW χ projection q points per rank and exchange: ', q_batch
         IF (n_ll_batches > 1) WRITE (bs_env%unit_nr, '(T2,A,T71,I10)') &
            "GW χ(iτ): batches of grid columns of the (r_l, r_l')", n_ll_batches
      END IF
      CALL start_time_loop_progress(bs_env, 'χ(iτ)', 'k points of G and q points of χ', n_groups, i_size, &
                                    SUM(INT(times_per_batch, int_8))*INT(bs_env%n_spin, int_8)* &
                                    INT(2*bs_env%nkp_scf_desymm + COUNT(needed), int_8))
      ! χ_PQ(q) = Σ_ll' Z_lP(q)* χ_ll'(q) Z_l'Q(q) is a sum over (r_l, r_l'): each batch of grid
      ! columns adds its (r_l, r_l') to the stored time slices.
      DO i_batch = 1, n_ll_batches
         CALL X_ll_fft_create(bs_env%ri_rs_kp, i_batch, n_ll_batches, chi_env, fft_stencil_work, &
                              .FALSE., needed_q)
         CALL G_ll_minus_k_from_conjugate_G_ll_k(fft_stencil_work, bs_env%gwkp_env%eigenvalues_G(:, :, 1), &
                                                 band_weights_follow_eigenvalues(bs_env))
         DO i_time_local = 1, times_per_batch(i_batch)
            i_t = time_index(i_group + 1 + (i_time_local - 1)*n_groups)
            tau = bs_env%time_frequency_grid%imaginary_time(i_t)
            DO ispin = 1, bs_env%n_spin
               ALLOCATE (G_grid_k(fft_stencil_work%n_ll, 1, bs_env%nkp_scf_desymm))
               CALL compute_G_ll_k_tau(bs_env, psi_values(:, :, :, ispin), chi_env, tau, ispin, &
                                       .TRUE., fft_stencil_work, G_grid_k, k_columns=G_columns)
               CALL X_ll_k_to_cells(G_grid_k, fft_stencil_work, norm_squared=greens_function_norms(:, 1), &
                                    k_columns=G_columns)
               CALL compute_G_ll_k_tau(bs_env, psi_values(:, :, :, ispin), chi_env, tau, ispin, &
                                       .FALSE., fft_stencil_work, G_grid_k, k_columns=G_columns)
               CALL X_ll_k_to_cells(G_grid_k, fft_stencil_work, norm_squared=greens_function_norms(:, 2), &
                                    product_scale=bs_env%spin_degeneracy, k_columns=G_columns)
               ! Each Green's function is filtered by its own Frobenius norm over the (r_l, r_l') of
               ! the batch,
               ! scaled to all (r_l, r_l'), so that the cells dropped in all batches stay below
               ! EPS_FILTER.
               ! Scalar cell masks commute with their product: (m_o G_o)(m_v G_v)=m_o m_v G_o G_v.
               CPASSERT(bs_env%n_atom > 0)
               CALL chi_env%sum(greens_function_norms)
               greens_function_norms(:, :) = greens_function_norms/fft_stencil_work%fraction_of_all_ll
               cell_active(:) = .NOT. (SQRT(greens_function_norms(:, 1))/REAL(bs_env%n_atom, dp)**2 < bs_env%eps_filter) .AND. &
                                .NOT. (SQRT(greens_function_norms(:, 2))/REAL(bs_env%n_atom, dp)**2 < bs_env%eps_filter)
               DEALLOCATE (G_grid_k)
               ALLOCATE (chi_grid_q(fft_stencil_work%n_ll, 1, SIZE(needed_q)))
               CALL X_ll_fft_execute(fft_stencil_work, chi_grid_q, cell_active)

               CALL project_X_ll_to_ri_basis(chi_grid_q, chi_env, fft_stencil_work, q_counts, n_grid, n_aux, &
                                             Z_time, chi_partial, i_time_local, q_batch, projection_workers)
               DEALLOCATE (chi_grid_q)
               CALL count_time_loop_k_points(bs_env, INT(COUNT(needed), int_8))
            END DO
         END DO
         CALL X_ll_fft_release(fft_stencil_work)
      END DO
      bs_env%gwkp_env%k_points_total = 0

      IF (ALLOCATED(psi_time)) DEALLOCATE (psi_time)
      n_local = SIZE(bs_env%ri_rs_kp%Z_lP_q, 3)
      ALLOCATE (gwkp_env%chi_q_frequency(n_local))
      iq_local = 0
      DO iq = MODULO(chi_env%mepos - 1, i_size) + 1, bs_env%nkp_scf_desymm, i_size
         IF (.NOT. needed(iq)) CYCLE
         iq_local = iq_local + 1
         i_root = MODULO(iq, n_world)/i_size
         i_q_world = bs_env%ri_rs_kp%local_index_of_q(iq)
         IF (column_env%mepos == i_root) THEN
            ALLOCATE (gwkp_env%chi_q_frequency(i_q_world)%values(n_aux, n_aux, &
                                                                 bs_env%num_time_freq_points))
         END IF
         ! The world q owner collects the first contribution to each time point
         ! before adding any remaining grid batches from the other groups.
         DO i_slot = 1, SIZE(time_index)
            i_t = time_index(i_slot)
            i_time_group = MODULO(i_slot - 1, n_groups)
            i_time_local = (i_slot - 1)/n_groups + 1
            IF (column_env%mepos == i_root) THEN
               i_tag = 0
               ASSOCIATE (chi => gwkp_env%chi_q_frequency(i_q_world)%values(:, :, i_t))
                  IF (i_slot > bs_env%num_time_freq_points) THEN
                     IF (i_time_group /= i_root) THEN
                        ! The first round is complete. Reuse its local slice as a receive buffer.
                        i_time_local = 1
                        CALL column_env%recv(chi_partial(iq_local)%values(:, :, i_time_local), i_time_group, i_tag)
                     END IF
                     chi(:, :) = chi + chi_partial(iq_local)%values(:, :, i_time_local)
                  ELSE IF (i_time_group == i_root) THEN
                     chi(:, :) = chi_partial(iq_local)%values(:, :, i_time_local)
                  ELSE
                     CALL column_env%recv(chi, i_time_group, i_tag)
                  END IF
               END ASSOCIATE
            ELSE IF (column_env%mepos == i_time_group) THEN
               CALL column_env%send(chi_partial(iq_local)%values(:, :, i_time_local), i_root, 0)
            END IF
         END DO
         IF (column_env%mepos == i_root) THEN
            CALL cosine_transform_ri_q(gwkp_env%chi_q_frequency(i_q_world), &
                                       bs_env%time_frequency_grid%cosine_time_to_frequency)
         END IF
         DEALLOCATE (chi_partial(iq_local)%values)
      END DO
      DEALLOCATE (chi_partial)
      NULLIFY (Z_time)
      IF (ALLOCATED(Z_group)) DEALLOCATE (Z_group)
      CALL column_env%free()
      CALL mp_para_env_release(chi_env)
      DEALLOCATE (needed, needed_q, greens_function_norms, cell_active)

      CALL timestop(handle)

   END SUBROUTINE compute_chi

! **************************************************************************************************
!> \brief K(q) = M(q)^-1 V(q)^1/2 and the vectors of the charge neutralisation of χ_PQ(q,iω),
!>        e(q) = M(q) D(q) c/|c| and X(q,iω) = M(q) D(q) M(0)⁻¹ X0(iω) with the Bloch phases
!>        D_PP(q) = exp(i q.τ_A(P)) of the atoms (compute_ri_interaction_q) and
!>        X0(iω) = χ(q=0,iω) M(0)⁻¹ c/|c| (compute_charge_leak_q0). For the RPA derivatives the
!>        neutralisation vectors of q = 0 and the Bloch phases are kept.
!> The head of W in the mesh cell around the Γ-point is corrected separately from these operators,
!> with the charges of the fitted densities of the grid points for a slab. For Σˣ of a slab on a
!> Γ-centred mesh, M(0)⁻¹ V(0) M(0)⁻¹ is kept in full.
!> \param bs_env q mesh of χ, ε and W, RI basis and para_env
!> \param qs_env cell, atoms and basis sets for the two-centre integrals of M and V
!> \param gwkp_env the neutralisation vectors for the q points owned by this rank, the charges
!>        of the Γ-point model and V(0)
! **************************************************************************************************
   SUBROUTINE compute_K_q_and_charge_neutralisation_of_chi(bs_env, qs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_K_q_and_charge_neutralisation_of_chi'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: charge_coefficients(:), charge_hat(:), &
                                                            M_zero_inv(:, :), X0(:, :), &
                                                            x_coefficients(:, :)
      INTEGER                                            :: handle, iq_local, iq_zero
      LOGICAL :: low_dimensional_without_frozen_core, slab_without_frozen_core
      REAL(KIND=dp)                                      :: area, charge_norm

      CALL timeset(routineN, handle)

      CPASSERT(bs_env%nkp_chi_eps_W_orig == bs_env%nkp_scf_desymm)
      CALL compute_metric_inverse_at_q_zero(bs_env%ri_rs_kp, qs_env, M_zero_inv, charge_hat, charge_norm)
      ALLOCATE (charge_coefficients, SOURCE=MATMUL(M_zero_inv, charge_hat))
      ! The charge column Z_l0(0) of the Γ-point fit is M_0(0) Q_l/√A with the exact charges Q_l and
      ! the layer area A. V_ll'(q) and W_ll'(q) of a slab are built from the RI-fitted densities,
      ! whose charges Σ_P Z_lP(0) [M(0)⁻¹ c]_P differ from Q_l by the RI error; the head of the
      ! Γ-point model must carry the same charges. In 3D the exact charges are kept: there M(0)⁻¹ c
      ! of a dense crystal can be dominated by near-null directions of M(0) (H₂ crystal of the
      ! regtests), and the band edges then alternate between even and odd k meshes. All-electron GW
      ! with frozen core bands keeps the exact charges and its own treatment of q = 0. The fitted
      ! charges also weight the q -> 0 singularity of E^EXX of a slab or wire (RPA).
      slab_without_frozen_core = ALL(bs_env%periodic == [1, 1, 0]) .AND. &
                                 bs_env%n_frozen_core_bands == 0
      low_dimensional_without_frozen_core = ANY(bs_env%periodic == 0) .AND. &
                                            bs_env%n_frozen_core_bands == 0
      IF (low_dimensional_without_frozen_core) THEN
         ! When q = 0 is a mesh point, Z(0) of the mesh, whose derivative the RPA forces take.
         ! Z(0) of the separate Γ-point fit gives the same charges of all orbital products but
         ! differs in grid directions orthogonal to them, which enter the derivative of ψ(r_l).
         iq_zero = bs_env%ri_rs_kp%iq_zero
         IF (iq_zero == 0) THEN
            ALLOCATE (gwkp_env%fitted_grid_charges, &
                      SOURCE=MATMUL(bs_env%ri_rs_kp%Z_lP_zero(:, 2:, 1), charge_coefficients)*charge_norm)
         ELSE
            ALLOCATE (gwkp_env%fitted_grid_charges(bs_env%ri_rs%n_grid_points), SOURCE=z_zero)
            IF (MODULO(iq_zero, bs_env%para_env%num_pe) == bs_env%para_env%mepos) THEN
               iq_local = bs_env%ri_rs_kp%local_index_of_q(iq_zero)
               gwkp_env%fitted_grid_charges(:) = MATMUL(bs_env%ri_rs_kp%Z_lP_q(:, :, iq_local), &
                                                        charge_coefficients)*charge_norm
            END IF
            CALL bs_env%para_env%sum(gwkp_env%fitted_grid_charges)
         END IF
         gwkp_env%fitted_charge_norm = charge_norm
      END IF
      IF (bs_env%do_gw) THEN
         ALLOCATE (gwkp_env%gamma_model_charges(bs_env%ri_rs%n_grid_points))
         IF (slab_without_frozen_core) THEN
            area = NORM2(vector_product(bs_env%hmat(:, 1), bs_env%hmat(:, 2)))
            gwkp_env%gamma_model_charges(:) = gwkp_env%fitted_grid_charges* &
                                              (ri_metric_head_zero(bs_env%ri_metric)/SQRT(area))
         ELSE
            gwkp_env%gamma_model_charges(:) = bs_env%ri_rs_kp%Z_lP_zero(:, 1, 1)
         END IF
      END IF
      ! The fitted densities enter χ as Z^H ρ = M d. Neutralise the fitted coefficients d, which are
      ! continuous in q: X0 = Σ (Z(0)^H ρ) m* becomes M(0)^-1 X0 = Σ d m*, and M(q) M(0)^-1 X0 at q.
      ! Carrying X0 itself to q would let M(q)^-1 amplify its O(q) mismatch in ill-conditioned metrics.
      CALL compute_charge_leak_q0(bs_env, gwkp_env, charge_coefficients, 1.0_dp/charge_norm, X0)
      ALLOCATE (x_coefficients(bs_env%n_RI, bs_env%num_time_freq_points))
      x_coefficients(:, :) = MATMUL(M_zero_inv, X0)
      IF (gwkp_env%rpa_derivative) THEN
         ALLOCATE (gwkp_env%leak_charge_coefficients, SOURCE=charge_coefficients)
         ALLOCATE (gwkp_env%leak_charge_direction, SOURCE=charge_hat)
         ALLOCATE (gwkp_env%leak_x_zero, SOURCE=X0)
         ALLOCATE (gwkp_env%leak_x_coefficients, SOURCE=x_coefficients)
      END IF
      DEALLOCATE (X0, M_zero_inv)
      ! frozen core: (φ_P|v|g_c)(q) of the compensation Gaussians, turned into fit coefficients
      IF (ALLOCATED(bs_env%valence_aos)) THEN
         CALL coulomb_of_ri_functions_and_compensation_gaussians(bs_env, qs_env, &
                                                                 gwkp_env%compensation_potential_fit)
      END IF
      gwkp_env%full_slab_coulomb_at_q_zero = bs_env%do_gw .AND. slab_without_frozen_core .AND. &
                                             bs_env%ri_rs_kp%iq_zero > 0
      ! Slab (Σˣ) or slab and wire (E^EXX of RPA) on a Γ-centred mesh: V(0) in full. RPA makes K(0)
      ! positive with μ ĉ ĉᴴ, which ε(0,iω) does not see.
      CALL compute_ri_interaction_q(bs_env%ri_rs_kp, qs_env, charge_hat, &
                                    x_coefficients, gwkp_env%leak_e, &
                                    gwkp_env%leak_x, gwkp_env%leak_bloch_phases, &
                                    gwkp_env%ri_function_atom, &
                                    full_coulomb_zero=MERGE(slab_without_frozen_core, &
                                                            low_dimensional_without_frozen_core, &
                                                            bs_env%do_gw), &
                                    positive_coulomb_zero=low_dimensional_without_frozen_core .AND. &
                                    .NOT. bs_env%do_gw, &
                                    coulomb_of_functions=gwkp_env%compensation_potential_fit)
      DEALLOCATE (charge_coefficients, charge_hat, x_coefficients)
      IF (gwkp_env%rpa_derivative) THEN
         ALLOCATE (gwkp_env%leak_bloch_phase_gradient(3, bs_env%n_atom), SOURCE=0.0_dp)
      ELSE
         DEALLOCATE (gwkp_env%leak_bloch_phases, gwkp_env%ri_function_atom)
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_K_q_and_charge_neutralisation_of_chi

! **************************************************************************************************
!> \brief Spurious charge of the fitted q = 0 pair densities. The RI fit gives the pair density
!>        ρ_nm = ψ_nk* ψ_mk the charge (in units of |c|)
!>
!>          m_nm(k) = Σ_l g_l* ψ_nk(r_l)* ψ_mk(r_l),   g = Z(0) v0,  v0 = M(0)⁻¹ c/|c|,
!>
!>        whose exact value is δ_nm t, t = 1/|c|. Summed with the time dependence and the
!>        cosine transform of compute_chi over all (r_l, r_l'), |m|² gives L0(iω) = v0ᴴ χ(q=0,iω) v0
!>        and the overlap with the fitted pair densities X0(iω) = χ(q=0,iω) v0, both in the
!>        projection space Z(0)ᴴ ρ. On meshes that contain q = 0 they are taken from χ_PQ(q=0,iω)
!>        itself, so that E_c depends on the orbitals only through χ_PQ(q,iω), as the RPA
!>        derivatives require; otherwise (even k meshes) they are summed over the orbitals with
!>        chi_zero_times_grid_vectors.
!>
!>        At finite temperature, χ(q=0) also contains the terms n = m, ψ_nk(r) ψ*_nk(r), of every
!>        partially occupied state, with the weight f_nk (1 - f_nk) at every time point, i.e.
!>        f_nk (1 - f_nk) S_j at frequency point j, S_j = Σ_t c_jt the sum of the cosine weights.
!>        The exact charge t of these terms is physical; only the fit error m_nn - t of their
!>        charge is removed:
!>
!>          X0_j ← X0_j - t S_j Ŷ,   L0_j ← L0_j - 2 t S_j Re(v0ᴴ Ŷ) + t² S_j N,   Ŷ = Z(0)ᴴ ρ,
!>
!>        with
!>
!>          ρ_l = (s/N_k) Σ_kn f_nk (1 - f_nk) |ψ_nk(r_l)|²,   N = (s/N_k) Σ_kn f_nk (1 - f_nk).
!>
!> \param bs_env q mesh of χ, imaginary-time grid with the cosine weights, number of RI functions,
!>        para_env that owns the q points
!> \param gwkp_env χ_PQ(q,iω) of the owned q points or Z_lP(q=0) and ψ_nk(r_l) of the SCF
!>        mesh; leak_l0 = L0(iω) is set here, and for the RPA derivatives at finite temperature
!>        ρ and t
!> \param v0 M(0)⁻¹ c/|c|
!> \param exact_ll_charge t = 1/|c|, the exact charge of |ψ_nk|² in units of |c|
!> \param X0 X0(iω), indexed (RI function, frequency point)
! **************************************************************************************************
   SUBROUTINE compute_charge_leak_q0(bs_env, gwkp_env, v0, exact_ll_charge, X0)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: v0(:)
      REAL(KIND=dp), INTENT(IN)                          :: exact_ll_charge
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: X0(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_charge_leak_q0'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: chi(:, :), g0(:, :, :), T_tau(:, :, :), &
                                                            X_tau(:, :), Y_fit(:)
      INTEGER                                            :: handle, iq_zero, j_t, j_w, n_t
      REAL(KIND=dp)                                      :: sum_f_one_minus_f
      REAL(KIND=dp), ALLOCATABLE                         :: cosine_weight_sum(:), &
                                                            density_f_one_minus_f(:), L_tau(:)

      CALL timeset(routineN, handle)

      n_t = bs_env%num_time_freq_points
      ALLOCATE (X0(bs_env%n_RI, n_t), SOURCE=z_zero)
      ALLOCATE (gwkp_env%leak_l0(n_t), SOURCE=0.0_dp)
      iq_zero = bs_env%ri_rs_kp%iq_zero
      IF (iq_zero > 0) THEN
         ! X0(iω) = χ_PQ(q=0,iω) v0 and L0(iω) = v0ᴴ X0(iω) on the owner of q = 0
         IF (MODULO(iq_zero, bs_env%para_env%num_pe) == bs_env%para_env%mepos) THEN
            ALLOCATE (chi(bs_env%n_RI, bs_env%n_RI))
            DO j_w = 1, n_t
               ASSOCIATE (chi_q0 => gwkp_env%chi_q_frequency(bs_env%ri_rs_kp%local_index_of_q(iq_zero))% &
                          values(:, :, j_w))
                  CALL hermitian_columns_from_real(chi_q0, 1, bs_env%n_RI, chi)
               END ASSOCIATE
               X0(:, j_w) = MATMUL(chi, v0)
               gwkp_env%leak_l0(j_w) = REAL(DOT_PRODUCT(v0, X0(:, j_w)), dp)
            END DO
            DEALLOCATE (chi)
         END IF
         CALL bs_env%para_env%sum(X0)
         CALL bs_env%para_env%sum(gwkp_env%leak_l0)
      ELSE
         ! T(iτ) = χ(q=0,iτ) g on the grid, X(iτ) = Z(0)ᴴ T(iτ), L(iτ) = gᴴ T(iτ), then the cosine
         ! transform to iω
         ALLOCATE (g0(bs_env%ri_rs%n_grid_points, 1, 1), X_tau(bs_env%n_RI, n_t), L_tau(n_t))
         g0(:, 1, 1) = MATMUL(bs_env%ri_rs_kp%Z_lP_zero(:, 2:, 1), v0)
         CALL chi_zero_times_grid_vectors(bs_env, gwkp_env, g0, T_tau)
         CALL ZGEMM("C", "N", bs_env%n_RI, n_t, bs_env%ri_rs%n_grid_points, z_one, &
                    bs_env%ri_rs_kp%Z_lP_zero(:, 2:, 1), bs_env%ri_rs%n_grid_points, T_tau(:, 1, :), &
                    bs_env%ri_rs%n_grid_points, z_zero, X_tau, bs_env%n_RI)
         DO j_t = 1, n_t
            L_tau(j_t) = REAL(DOT_PRODUCT(g0(:, 1, 1), T_tau(:, 1, j_t)), dp)
         END DO
         X0(:, :) = MATMUL(X_tau, TRANSPOSE(bs_env%time_frequency_grid%cosine_time_to_frequency))
         gwkp_env%leak_l0(:) = MATMUL(bs_env%time_frequency_grid%cosine_time_to_frequency, L_tau)
         DEALLOCATE (g0, L_tau, T_tau, X_tau)
      END IF
      IF (bs_env%temperature > 0.0_dp) THEN
         CALL density_f_one_minus_f_on_grid(bs_env, gwkp_env, density_f_one_minus_f, &
                                            sum_f_one_minus_f)
         ALLOCATE (Y_fit(bs_env%n_RI))
         Y_fit(:) = MATMUL(CONJG(TRANSPOSE(bs_env%ri_rs_kp%Z_lP_zero(:, 2:, 1))), &
                           CMPLX(density_f_one_minus_f, 0.0_dp, dp))
         ! S_j = Σ_t c_jt
         ALLOCATE (cosine_weight_sum(n_t))
         cosine_weight_sum(:) = SUM(bs_env%time_frequency_grid%cosine_time_to_frequency, DIM=2)
         DO j_w = 1, n_t
            X0(:, j_w) = X0(:, j_w) - exact_ll_charge*cosine_weight_sum(j_w)*Y_fit
            gwkp_env%leak_l0(j_w) = gwkp_env%leak_l0(j_w) + &
                                    cosine_weight_sum(j_w)*exact_ll_charge* &
                                    (exact_ll_charge*sum_f_one_minus_f - &
                                     2.0_dp*REAL(DOT_PRODUCT(v0, Y_fit), dp))
         END DO
         IF (gwkp_env%rpa_derivative) THEN
            CALL MOVE_ALLOC(density_f_one_minus_f, gwkp_env%density_f_one_minus_f)
            gwkp_env%exact_ll_charge = exact_ll_charge
         ELSE
            DEALLOCATE (density_f_one_minus_f)
         END IF
         DEALLOCATE (cosine_weight_sum, Y_fit)
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_charge_leak_q0

! **************************************************************************************************
!> \brief Terms n = m of χ(q=0) at finite temperature on the RI-RS grid,
!>
!>          ρ_l = (s/N_k) Σ_σ Σ_kn f_nk (1 - f_nk) |ψ_nk(r_l)|²,
!>
!>          N = (s/N_k) Σ_σ Σ_kn f_nk (1 - f_nk).
!>
!> \param bs_env SCF mesh, Fermi level, k_B T, spin degeneracy s and para_env that owns the
!>        k points
!> \param gwkp_env ψ_nk(r_l) and ε_nk of the SCF mesh k points owned by this rank, MOD(k-1,P)
!> \param density ρ_l, summed over all ranks
!> \param sum_f_one_minus_f N
! **************************************************************************************************
   SUBROUTINE density_f_one_minus_f_on_grid(bs_env, gwkp_env, density, sum_f_one_minus_f)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: density(:)
      REAL(KIND=dp), INTENT(OUT)                         :: sum_f_one_minus_f

      INTEGER                                            :: ikp, ikp_local, ispin, n
      REAL(KIND=dp)                                      :: derivative, weight

      ALLOCATE (density(bs_env%ri_rs%n_grid_points), SOURCE=0.0_dp)
      sum_f_one_minus_f = 0.0_dp
      DO ispin = 1, bs_env%n_spin
         DO ikp = bs_env%para_env%mepos + 1, bs_env%nkp_scf_desymm, bs_env%para_env%num_pe
            ikp_local = (ikp - 1)/bs_env%para_env%num_pe + 1
            DO n = 1, bs_env%n_ao
               CALL f_one_minus_f_and_derivative(gwkp_env%eigenvalues_G(n, ikp, ispin) - &
                                                 bs_env%e_fermi(ispin), bs_env%temperature, &
                                                 weight, derivative)
               IF (weight == 0.0_dp) CYCLE
               density(:) = density + weight*ABS(gwkp_env%psi_lm_k(:, n, ikp_local, ispin))**2
               sum_f_one_minus_f = sum_f_one_minus_f + weight
            END DO
         END DO
      END DO
      CALL bs_env%para_env%sum(density)
      CALL bs_env%para_env%sum(sum_f_one_minus_f)
      density(:) = bs_env%spin_degeneracy/REAL(bs_env%nkp_scf_desymm, dp)*density
      sum_f_one_minus_f = bs_env%spin_degeneracy/REAL(bs_env%nkp_scf_desymm, dp)*sum_f_one_minus_f

   END SUBROUTINE density_f_one_minus_f_on_grid

! **************************************************************************************************
!> \brief Weight w = f (1 - f) of a term n = m of χ(q=0) at finite temperature and its
!>        derivative with respect to the orbital energy at fixed μ,
!>
!>          dw/dε = f' (1 - 2f),   f' = -f (1 - f)/k_BT.
!>
!> \param energy ε - μ
!> \param kT k_B T
!> \param weight w
!> \param derivative dw/dε
! **************************************************************************************************
   ELEMENTAL SUBROUTINE f_one_minus_f_and_derivative(energy, kT, weight, derivative)
      REAL(KIND=dp), INTENT(IN)                          :: energy, kT
      REAL(KIND=dp), INTENT(OUT)                         :: weight, derivative

      REAL(KIND=dp)                                      :: occupation

      occupation = orbital_occupation(energy, kT)
      weight = occupation*orbital_occupation(-energy, kT)
      derivative = -weight*(1.0_dp - 2.0_dp*occupation)/kT

   END SUBROUTINE f_one_minus_f_and_derivative

! **************************************************************************************************
!> \brief products(:, v, t) = χ(q=0,iτ_t) vectors(:, v, t) on the RI-RS grid, with
!>        χ_ll'(q=0,iτ) = (s/N_k) Σ_k Σ_ia ψ_ik(r_l) ψ_ak(r_l)* ψ_ik(r_l')* ψ_ak(r_l')
!>                        f_ik(τ) f_ak(τ),
!>        the q = 0 term of χ_ll'(R,iτ) = s G^occ_ll'(R,iτ) G^emp_ll'(R,iτ) of compute_chi with the
!>        band weights f_nk(τ) of band_weights_of_greens_function; at finite temperature i and a run over
!>        the occupied and empty band ranges, including the pairs i = a, as in χ_PQ(q=0).
!> \param bs_env SCF mesh, Fermi level, imaginary-time grid, spin degeneracy s and para_env that
!>        owns the k points
!> \param gwkp_env ψ_nk(r_l) of the SCF mesh k points owned by this rank, MOD(k-1,P)
!> \param vectors indexed (grid point l, vector, time point); with one time point the same vectors
!>        are used at all time points
!> \param products summed over all ranks, indexed (grid point l, vector, time point)
! **************************************************************************************************
   SUBROUTINE chi_zero_times_grid_vectors(bs_env, gwkp_env, vectors, products)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: vectors(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: products(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'chi_zero_times_grid_vectors'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: pair_amplitude(:, :), psi_vector(:, :), &
                                                            virtual_sum(:, :)
      INTEGER                                            :: a, first_vir, handle, i, ikp, ikp_local, &
                                                            ispin, n, n_ao, n_grid, n_occ, n_t, &
                                                            n_t_vectors, n_vectors, n_vir, t, v
      REAL(KIND=dp)                                      :: tau, tau_E
      REAL(KIND=dp), ALLOCATABLE                         :: occupied_weights(:), virtual_weights(:)

      CALL timeset(routineN, handle)

      n_grid = bs_env%ri_rs%n_grid_points
      n_vectors = SIZE(vectors, 2)
      n_t_vectors = SIZE(vectors, 3)
      n_t = bs_env%num_time_freq_points
      n_ao = bs_env%n_ao
      ALLOCATE (products(n_grid, n_vectors, n_t), SOURCE=z_zero)
      ALLOCATE (occupied_weights(n_ao), virtual_weights(n_ao))
      DO ispin = 1, bs_env%n_spin
         CALL occupied_and_empty_band_range(bs_env, gwkp_env%eigenvalues_G(:, :, ispin), ispin, n_occ, first_vir)
         n_vir = n_ao - first_vir + 1
         IF (n_occ == 0 .OR. n_vir == 0) CYCLE
         ALLOCATE (pair_amplitude(n_occ, n_vir), psi_vector(n_grid, n_occ), &
                   virtual_sum(n_grid, n_occ))
         DO ikp = bs_env%para_env%mepos + 1, bs_env%nkp_scf_desymm, bs_env%para_env%num_pe
            ikp_local = (ikp - 1)/bs_env%para_env%num_pe + 1
            ASSOCIATE (psi_occ => gwkp_env%psi_lm_k(:, 1:n_occ, ikp_local, ispin))
               DO t = 1, n_t
                  tau = bs_env%time_frequency_grid%imaginary_time(t)
                  occupied_weights(:) = 0.0_dp
                  virtual_weights(:) = 0.0_dp
                  DO n = 1, n_ao
                     tau_E = greens_function_half_exponent(bs_env, &
                                                           gwkp_env%eigenvalues_G(n, ikp, ispin) - &
                                                           bs_env%e_fermi(ispin), tau)
                     IF (tau_E < stabilize_exp) occupied_weights(n) = EXP(-2.0_dp*tau_E)
                     tau_E = greens_function_half_exponent(bs_env, bs_env%e_fermi(ispin) - &
                                                           gwkp_env%eigenvalues_G(n, ikp, ispin), &
                                                           tau)
                     IF (tau_E < stabilize_exp) virtual_weights(n) = EXP(-2.0_dp*tau_E)
                  END DO
                  occupied_weights(1:bs_env%n_frozen_core_bands) = 0.0_dp
                  DO v = 1, n_vectors
                     ! Σ_l' ψ_i(r_l')* ψ_a(r_l') vector_l' f_i f_a,
                     ! then Σ_ia ψ_i(r_l) ψ_a(r_l)* of it
                     DO i = 1, n_occ
                        psi_vector(:, i) = CONJG(psi_occ(:, i))*vectors(:, v, MIN(t, n_t_vectors))
                     END DO
                     CALL ZGEMM("T", "N", n_occ, n_vir, n_grid, z_one, psi_vector, n_grid, &
                                gwkp_env%psi_lm_k(:, first_vir:n_ao, ikp_local, ispin), n_grid, &
                                z_zero, pair_amplitude, n_occ)
                     DO a = 1, n_vir
                        pair_amplitude(:, a) = pair_amplitude(:, a)*occupied_weights(1:n_occ)* &
                                               virtual_weights(first_vir + a - 1)
                     END DO
                     ! conjugate of ψ_a(r_l) pair_amplitudeᴴ
                     CALL ZGEMM("N", "C", n_grid, n_occ, n_vir, z_one, &
                                gwkp_env%psi_lm_k(:, first_vir:n_ao, ikp_local, ispin), n_grid, &
                                pair_amplitude, n_occ, z_zero, virtual_sum, n_grid)
                     virtual_sum(:, :) = CONJG(virtual_sum)
                     products(:, v, t) = products(:, v, t) + SUM(psi_occ*virtual_sum, DIM=2)
                  END DO
               END DO
            END ASSOCIATE
         END DO
         DEALLOCATE (pair_amplitude, psi_vector, virtual_sum)
      END DO
      CALL bs_env%para_env%sum(products)
      products(:, :, :) = bs_env%spin_degeneracy/REAL(bs_env%nkp_scf_desymm, dp)*products
      DEALLOCATE (occupied_weights, virtual_weights)

      CALL timestop(handle)

   END SUBROUTINE chi_zero_times_grid_vectors

! **************************************************************************************************
!> \brief Contract the occupied density with the bare RI Coulomb operator.
!>        For a slab on a Γ-centred mesh, V_ll'(q = 0) is projected from M(0)⁻¹ V(0) M(0)⁻¹ with
!>        all eigenvalues (Ewald sum without the singular term at q + G = 0). The regular part of
!>        V(q) is continuous at q = 0 with a cusp ∝ |q|, so this value is the limit from every
!>        direction; the average over the neighbours of the Γ-point is off by O(1/N).
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Periodic GW work data.
! **************************************************************************************************
   SUBROUTINE compute_Sigma_x_from_V(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT), TARGET             :: gwkp_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_Sigma_x_from_V'

      COMPLEX(KIND=dp), ALLOCATABLE :: G_grid_k(:, :, :), head_cell_coefficient(:), &
         potential_of_compensation(:, :, :)
      INTEGER                                            :: first_own_point, handle, i_batch, ispin, &
                                                            n_cells, n_grid, n_ll_batches
      INTEGER, ALLOCATABLE                               :: G_columns(:), mesh_order(:), mesh_slot(:)
      LOGICAL                                            :: with_core_functions
      LOGICAL, ALLOCATABLE                               :: cell_active(:)
      REAL(KIND=dp)                                      :: head_metric_zero
      REAL(KIND=dp), ALLOCATABLE                         :: Sigma_grid_R(:, :, :), V_grid_R(:, :, :)
      TYPE(ri_matrix_of_q_type), ALLOCATABLE             :: coulomb_q(:)
      TYPE(X_ll_fft_type)                                :: fft_stencil_work

      CALL timeset(routineN, handle)

      with_core_functions = ALLOCATED(bs_env%valence_aos)
      ALLOCATE (gwkp_env%sigma_x_bands(bs_env%n_ao, bs_env%nkp_bs_and_DOS, bs_env%n_spin), SOURCE=0.0_dp)
      n_grid = bs_env%ri_rs%n_grid_points
      IF (SIZE(bs_env%ri_rs_kp%Z_lP_zero, 2) /= bs_env%n_RI + 1 .OR. SIZE(bs_env%ri_rs_kp%Z_lP_zero, 3) /= 1) THEN
         CPABORT("Periodic RI-RS GW requires the direct Gamma auxiliary fit")
      END IF
      CPASSERT(SIZE(bs_env%ri_rs_kp%Z_lP_q, 2) == bs_env%n_RI)
      n_cells = SIZE(bs_env%ri_rs_kp%cells_R_of_k_mesh, 2)
      CALL singular_head_cell_coefficients(bs_env, bs_env%ri_rs_kp%cells_R_of_k_mesh, &
                                           gwkp_env%full_slab_coulomb_at_q_zero, head_cell_coefficient)
      head_metric_zero = ri_metric_head_zero(bs_env%ri_metric)
      head_cell_coefficient = (MERGE(twopi, fourpi, ALL(bs_env%periodic == [1, 1, 0]))/head_metric_zero**2)*head_cell_coefficient
      CALL coulomb_matrix_from_K_q(bs_env%ri_rs_kp, coulomb_q)
      ALLOCATE (cell_active(n_cells), SOURCE=.TRUE.)
      ! Same (r_l, r_l') distribution as Σc with q owners MOD(q,P), one batch of grid columns at a
      ! time.
      n_ll_batches = self_energy_ll_batches(bs_env, gwkp_env, bs_env%para_env, 'Σˣ')
      DO i_batch = 1, n_ll_batches
         CALL X_ll_fft_create(bs_env%ri_rs_kp, i_batch, n_ll_batches, bs_env%para_env, &
                              fft_stencil_work, .FALSE., index_of_minus_q=bs_env%ri_rs_kp%index_of_minus_q)
         CALL G_ll_minus_k_from_conjugate_G_ll_k(fft_stencil_work, bs_env%gwkp_env%eigenvalues_G(:, :, 1), &
                                                 band_weights_follow_eigenvalues(bs_env))
         CALL sigma_mesh_order(fft_stencil_work, gwkp_env%sigma_projection, mesh_order, mesh_slot)
         ALLOCATE (G_grid_k(fft_stencil_work%n_ll, 1, bs_env%nkp_scf_desymm))
         ALLOCATE (V_grid_R(fft_stencil_work%n_ll, 1, n_cells))
         IF (ALLOCATED(gwkp_env%sigma_projection%image_weights)) ALLOCATE (Sigma_grid_R, MOLD=V_grid_R)
         CALL project_ri_matrix_to_X_ll(n_grid, bs_env%n_RI, bs_env%ri_rs_kp%Z_lP_q, coulomb_q, 1, bs_env%para_env, &
                                        fft_stencil_work, G_grid_k)
         ! all-electron GW: V(q = 0) without its G = 0 term and no Γ-point correction; the q → 0
         ! limit of the whole pair densities, valence and steep parts, is added in
         ! add_sigma_x_of_steep_functions. Slab on a Γ-centred mesh: V(q = 0) keeps its own value.
         IF (.NOT. (with_core_functions .OR. gwkp_env%full_slab_coulomb_at_q_zero)) THEN
            CALL q_mesh_and_gamma_shell_average(bs_env, values_q=G_grid_k, &
                                                q_order=fft_stencil_work%input_to_native, &
                                                ll_displacement=fft_stencil_work%displacement)
         END IF
         CALL X_ll_k_to_cells(G_grid_k, fft_stencil_work, values_R=V_grid_R)
         IF (.NOT. with_core_functions) THEN
            CALL add_gamma_corr_ll(bs_env, bs_env%ri_rs_kp%cells_R_of_k_mesh, &
                                   head_cell_coefficient, &
                                   gwkp_env%gamma_model_charges, fft_stencil_work, V_grid_R)
         END IF
         DO ispin = 1, bs_env%n_spin
            ! the density matrix of Σˣ holds all occupied bands, the frozen core bands included
            CALL compute_G_ll_k_tau(bs_env, gwkp_env%band_orbitals(:, :, :, ispin), bs_env%para_env, &
                                    0.0_dp, ispin, .TRUE., fft_stencil_work, G_grid_k, &
                                    with_frozen_core_bands=.TRUE., k_columns=G_columns)
            CALL X_ll_k_to_cells(G_grid_k, fft_stencil_work, values_R=Sigma_grid_R, multiply_R=V_grid_R, &
                                 product_scale=-1.0_dp, k_columns=G_columns)
            CALL X_ll_fft_execute(fft_stencil_work, G_grid_k(:, :, :SIZE(mesh_order)), &
                                  cell_active, Sigma_grid_R, output_indices=mesh_order)
            CALL self_energy_ll_to_Bloch(bs_env, G_grid_k, mesh_slot, Sigma_grid_R, bs_env%para_env, &
                                         fft_stencil_work, gwkp_env%sigma_projection, gwkp_env%band_orbitals, &
                                         ispin, gwkp_env%sigma_x_bands(:, :, ispin), .FALSE.)
         END DO
         DEALLOCATE (G_grid_k, V_grid_R)
         IF (ALLOCATED(Sigma_grid_R)) DEALLOCATE (Sigma_grid_R)
         CALL X_ll_fft_release(fft_stencil_work)
      END DO

      ! all-electron GW: the terms with a steep function in a pair density; their compensation
      ! Gaussians ĝ interact with the valence pair densities through the RI-RS Coulomb potential
      IF (with_core_functions) THEN
         CALL coulomb_potential_at_grid_points(bs_env, gwkp_env%compensation_potential_fit, &
                                               first_own_point, potential_of_compensation)
         DEALLOCATE (gwkp_env%compensation_potential_fit)
      END IF
      DEALLOCATE (coulomb_q, cell_active, head_cell_coefficient)
      CALL bs_env%para_env%sum(gwkp_env%sigma_x_bands)
      IF (with_core_functions) THEN
         CALL add_sigma_x_of_steep_functions(bs_env, potential_of_compensation, first_own_point, &
                                             gwkp_env%sigma_x_bands)
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_Sigma_x_from_V

! **************************************************************************************************
!> \brief RPA forces with core functions: the exchange energy E_steep of all pair densities with a
!>        steep (core) function, E_steep = s/(2N_k) Σ_σ Σ_k Σ_(n occupied) Σˣ_nn(k) with Σˣ of
!>        add_sigma_x_of_steep_functions, and its derivatives at fixed orbitals: Σˣ_pq(k) in the
!>        orbital basis is added to the one-body operator of the unrelaxed density matrix,
!>        dE_steep/dϕ_μ(k, r_l) to Ξ, dE_steep/dZ to R, dE_steep/dM to Γ, and the explicit
!>        position and strain derivatives to dE_dR and the virial.
!> \param bs_env ...
!> \param qs_env ...
!> \param gwkp_env compensation_potential_fit (released here), gamma_metric
!> \param one_body_mo ⟨ψ_pk|O|ψ_qk⟩, indexed (p, q, local k, spin); Σˣ_pq(k) is added
!> \param xi Ξ_lμ(k) of compute_rpa_theta, allocated here
!> \param chi_z_adjoint R_lP(q) of compute_chi_z_adjoint, allocated here
!> \param dE_dR dE_steep/dR_A
!> \param virial -dE_steep/dε
!> \param e_exx_steep E_steep
! **************************************************************************************************
   SUBROUTINE exchange_of_steep_functions_for_forces(bs_env, qs_env, gwkp_env, one_body_mo, xi, &
                                                     chi_z_adjoint, dE_dR, virial, e_exx_steep)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: one_body_mo(:, :, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: xi(:, :, :, :), chi_z_adjoint(:, :, :)
      REAL(KIND=dp), INTENT(OUT)                         :: dE_dR(:, :), virial(3, 3), e_exx_steep

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_of_steep_functions_for_forces'

      COMPLEX(KIND=dp), ALLOCATABLE :: potential_adjoint(:, :, :), &
         potential_of_compensation(:, :, :), xi_own(:, :, :, :)
      INTEGER                                            :: first_own_point, handle, i_kp, ispin, nkp
      INTEGER, ALLOCATABLE                               :: owner_of_k(:)
      REAL(KIND=dp), ALLOCATABLE                         :: sigma_x_bands(:, :, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      nkp = bs_env%nkp_scf_desymm
      CALL coulomb_potential_at_grid_points(bs_env, gwkp_env%compensation_potential_fit, &
                                            first_own_point, potential_of_compensation)
      ALLOCATE (sigma_x_bands(bs_env%n_ao, bs_env%nkp_bs_and_DOS, bs_env%n_spin), SOURCE=0.0_dp)
      ALLOCATE (xi_own(SIZE(potential_of_compensation, 1), SIZE(bs_env%valence_aos), nkp, bs_env%n_spin), &
                SOURCE=z_zero)
      ALLOCATE (potential_adjoint, MOLD=potential_of_compensation)
      potential_adjoint(:, :, :) = z_zero
      dE_dR(:, :) = 0.0_dp
      virial(:, :) = 0.0_dp
      CALL add_sigma_x_of_steep_functions(bs_env, potential_of_compensation, first_own_point, &
                                          sigma_x_bands, one_body_mo, virial, dE_dR, &
                                          xi_own, potential_adjoint)
      e_exx_steep = 0.0_dp
      DO ispin = 1, bs_env%n_spin
         e_exx_steep = e_exx_steep + SUM(sigma_x_bands(1:bs_env%n_occ(ispin), 1:nkp, ispin))
      END DO
      e_exx_steep = 0.5_dp*bs_env%spin_degeneracy*e_exx_steep/REAL(nkp, dp)

      ! Ξ to the owners of k, as in compute_rpa_theta
      ALLOCATE (owner_of_k(nkp))
      owner_of_k(:) = [(MODULO(i_kp - 1, env%num_pe), i_kp=1, nkp)]
      ALLOCATE (xi(bs_env%ri_rs%n_grid_points, SIZE(bs_env%valence_aos), COUNT(owner_of_k == env%mepos), &
                   bs_env%n_spin))
      DO ispin = 1, bs_env%n_spin
         CALL exchange_grid_blocks_and_columns(env, owner_of_k, xi(:, :, :, ispin), xi_own(:, :, :, ispin), &
                                               to_blocks=.FALSE.)
      END DO
      DEALLOCATE (xi_own)
      ALLOCATE (chi_z_adjoint(bs_env%ri_rs%n_grid_points, bs_env%n_RI, SIZE(bs_env%ri_rs_kp%Z_lP_q, 3)), &
                SOURCE=z_zero)
      CALL compensation_potential_adjoint(bs_env, qs_env, gwkp_env%compensation_potential_fit, &
                                          potential_adjoint, chi_z_adjoint, gwkp_env%gamma_metric, &
                                          dE_dR, virial)
      DEALLOCATE (gwkp_env%compensation_potential_fit)
      CALL env%sum(dE_dR)
      CALL env%sum(virial)

      CALL timestop(handle)

   END SUBROUTINE exchange_of_steep_functions_for_forces

! **************************************************************************************************
!> \brief (s/N_k) Σ_σ Σ_nk f_nk², the prefactor of the 1/q² term of the E^EXX integrand (from the
!>        pair densities |ψ_nk|², weighted f_nk²). At T = 0 the number of electrons.
!> \param bs_env ...
!> \return (s/N_k) Σ_σ Σ_nk f_nk²
! **************************************************************************************************
   FUNCTION sum_of_squared_occupations(bs_env) RESULT(occupation_sum)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp)                                      :: occupation_sum

      INTEGER                                            :: ispin

      occupation_sum = 0.0_dp
      DO ispin = 1, bs_env%n_spin
         ASSOCIATE (eigenvalues => bs_env%eigenval_scf(:, 1:bs_env%nkp_scf_desymm, ispin))
            occupation_sum = occupation_sum + &
                             SUM(orbital_occupation(eigenvalues - bs_env%e_fermi(ispin), &
                                                    bs_env%temperature)**2)
         END ASSOCIATE
      END DO
      occupation_sum = bs_env%spin_degeneracy*occupation_sum/REAL(bs_env%nkp_scf_desymm, dp)

   END FUNCTION sum_of_squared_occupations

! **************************************************************************************************
!> \brief Form Σc with one owner per unordered (r_l, r_l') through both lattice FFTs.
!> \param bs_env Band-structure settings and physical results.
!> \param gwkp_env Periodic GW work data.
!> \param min_batches Grid batches selected for the time groups of Σc.
! **************************************************************************************************
   SUBROUTINE compute_Sigma_c_from_W_PQ(bs_env, gwkp_env, min_batches)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT), TARGET             :: gwkp_env
      INTEGER, INTENT(IN)                                :: min_batches

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_Sigma_c_from_W_PQ'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: G_grid_k(:, :, :)
      INTEGER                                            :: handle, i_batch, i_component, i_t, &
                                                            i_time_local, ispin, n_cells, n_grid, &
                                                            n_ll_batches
      INTEGER, ALLOCATABLE                               :: G_columns(:), mesh_order(:), &
                                                            mesh_slot(:), time_index(:), &
                                                            times_per_batch(:)
      LOGICAL, ALLOCATABLE                               :: cell_active(:)
      REAL(KIND=dp)                                      :: tau
      REAL(KIND=dp), ALLOCATABLE                         :: greens_function_norms(:), &
                                                            Sigma_grid_R(:, :, :), &
                                                            W_grid_R(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: sigma_result_buffer(:)
      TYPE(X_ll_fft_type)                                :: fft_stencil_work

      CALL timeset(routineN, handle)

      CPASSERT(ALLOCATED(gwkp_env%band_orbitals))
      IF (ALLOCATED(gwkp_env%sigma_c_bands)) DEALLOCATE (gwkp_env%sigma_c_bands)
      n_cells = SIZE(bs_env%ri_rs_kp%cells_R_of_k_mesh, 2)
      n_grid = bs_env%ri_rs%n_grid_points
      ALLOCATE (greens_function_norms(n_cells), cell_active(n_cells))
      CPASSERT(bs_env%n_atom > 0)
      ALLOCATE (gwkp_env%sigma_c_bands(bs_env%n_ao, bs_env%nkp_bs_and_DOS, &
                                       bs_env%num_time_freq_points, 2, bs_env%n_spin), SOURCE=0.0_dp)
      ! Keep the chosen batches, rechecking the available memory after redistribution.
      n_ll_batches = self_energy_ll_batches(bs_env, gwkp_env, gwkp_env%group_env, 'Σ_c(iτ)', min_batches)

      CALL schedule_time_batches(bs_env%num_time_freq_points, gwkp_env%ngroups, gwkp_env%my_group, n_ll_batches, &
                                 time_index, times_per_batch, min_batches)
      CALL start_time_loop_progress(bs_env, 'Σ_c(iτ)', 'k points of G and Σ_c', gwkp_env%ngroups, &
                                    gwkp_env%group_env%num_pe, SUM(INT(times_per_batch, int_8))*INT(2*bs_env%n_spin, int_8)* &
                                    INT(bs_env%nkp_scf_desymm + bs_env%nkp_bs_and_DOS, int_8))
      ! Σ_ll'(R,τ) = G_ll'(R,τ) W_ll'(R,τ) and its projection on the band orbitals are local in the
      ! (r_l, r_l'): each batch of grid columns adds its (r_l, r_l') to Σc of the band points.
      DO i_batch = 1, n_ll_batches
         CALL X_ll_fft_create(bs_env%ri_rs_kp, i_batch, n_ll_batches, gwkp_env%group_env, &
                              fft_stencil_work, .TRUE., index_of_minus_q=bs_env%ri_rs_kp%index_of_minus_q)
         CALL G_ll_minus_k_from_conjugate_G_ll_k(fft_stencil_work, bs_env%gwkp_env%eigenvalues_G(:, :, 1), &
                                                 band_weights_follow_eigenvalues(bs_env))
         CALL sigma_mesh_order(fft_stencil_work, gwkp_env%sigma_projection, mesh_order, mesh_slot)
         ALLOCATE (G_grid_k(fft_stencil_work%n_ll, 1, bs_env%nkp_scf_desymm))
         ALLOCATE (W_grid_R(fft_stencil_work%n_ll, 1, n_cells))
         IF (ALLOCATED(gwkp_env%sigma_projection%image_weights)) ALLOCATE (Sigma_grid_R, MOLD=W_grid_R)
         DO i_time_local = 1, times_per_batch(i_batch)
            i_t = time_index(gwkp_env%my_group + 1 + (i_time_local - 1)*gwkp_env%ngroups)
            CALL project_ri_matrix_to_X_ll(n_grid, bs_env%n_RI, bs_env%ri_rs_kp%Z_lP_q, gwkp_env%W_PQ_tau, i_time_local, &
                                           gwkp_env%group_env, fft_stencil_work, G_grid_k)
            CALL q_mesh_and_gamma_shell_average(bs_env, values_q=G_grid_k, q_order=fft_stencil_work%input_to_native, &
                                                ll_displacement=fft_stencil_work%displacement)
            CALL X_ll_k_to_cells(G_grid_k, fft_stencil_work, values_R=W_grid_R)
            CALL add_gamma_corr_ll(bs_env, bs_env%ri_rs_kp%cells_R_of_k_mesh, &
                                   gwkp_env%gamma_correction%head_cell_tau(:, i_t), &
                                   gwkp_env%gamma_model_charges, fft_stencil_work, W_grid_R, &
                                   gwkp_env%gamma_correction, i_t)
            tau = bs_env%time_frequency_grid%imaginary_time(i_t)
            DO ispin = 1, bs_env%n_spin
               ! Preserve the component order: occupied (2, -G W), then virtual (1, +G W).
               DO i_component = 2, 1, -1
                  CALL compute_G_ll_k_tau(bs_env, gwkp_env%band_orbitals(:, :, :, ispin), gwkp_env%group_env, &
                                          tau, ispin, i_component == 2, fft_stencil_work, G_grid_k, k_columns=G_columns)
                  CALL X_ll_k_to_cells(G_grid_k, fft_stencil_work, values_R=Sigma_grid_R, multiply_R=W_grid_R, &
                                       product_scale=MERGE(-1.0_dp, 1.0_dp, i_component == 2), norm_squared=greens_function_norms, &
                                       k_columns=G_columns)
                  ! Cells are filtered by the Frobenius norm of G over the (r_l, r_l') of the batch,
                  ! scaled to
                  ! all (r_l, r_l'), so that the cells dropped in all batches stay below EPS_FILTER.
                  CALL gwkp_env%group_env%sum(greens_function_norms)
                  greens_function_norms(:) = greens_function_norms/fft_stencil_work%fraction_of_all_ll
                  cell_active(:) = .NOT. (SQRT(greens_function_norms)/REAL(bs_env%n_atom, dp)**2 < bs_env%eps_filter)
                  CALL X_ll_fft_execute(fft_stencil_work, G_grid_k(:, :, :SIZE(mesh_order)), &
                                        cell_active, Sigma_grid_R, output_indices=mesh_order)
                  CALL self_energy_ll_to_Bloch(bs_env, G_grid_k, mesh_slot, Sigma_grid_R, gwkp_env%group_env, &
                                               fft_stencil_work, gwkp_env%sigma_projection, gwkp_env%band_orbitals, &
                                               ispin, gwkp_env%sigma_c_bands(:, :, i_t, i_component, ispin), .TRUE.)
               END DO
            END DO
         END DO
         DEALLOCATE (G_grid_k, W_grid_R)
         IF (ALLOCATED(Sigma_grid_R)) DEALLOCATE (Sigma_grid_R)
         CALL X_ll_fft_release(fft_stencil_work)
      END DO
      gwkp_env%k_points_total = 0

      ! Sum the contributions of all grid batches, including those shared across time groups.
      sigma_result_buffer(1:SIZE(gwkp_env%sigma_c_bands)) => gwkp_env%sigma_c_bands
      CALL bs_env%para_env%sum(sigma_result_buffer)

      DEALLOCATE (greens_function_norms, cell_active)

      CALL timestop(handle)

   END SUBROUTINE compute_Sigma_c_from_W_PQ

! **************************************************************************************************
!> \brief Print how the imaginary-time points of χ or Σc are split into groups of MPI ranks and
!> start the progress count of the group of rank 0.
!> Groups may share the grid batches of the last incomplete round of time points.
!> Only rank 0 writes output, so the progress lines are those of the group of rank 0.
!> \param bs_env Band-structure settings.
!> \param quantity χ(iτ) or Σ_c(iτ).
!> \param counted_in What the progress counts.
!> \param n_groups Number of groups that compute time points in parallel.
!> \param group_size MPI ranks per group.
!> \param k_points_total Number of k and q points the group of rank 0 processes in the time loop.
! **************************************************************************************************
   SUBROUTINE start_time_loop_progress(bs_env, quantity, counted_in, n_groups, group_size, k_points_total)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: quantity, counted_in
      INTEGER, INTENT(IN)                                :: n_groups, group_size
      INTEGER(KIND=int_8), INTENT(IN)                    :: k_points_total

      INTEGER                                            :: n_time

      bs_env%gwkp_env%k_points_done = 0
      bs_env%gwkp_env%k_points_total = k_points_total
      bs_env%gwkp_env%next_progress = 1
      bs_env%gwkp_env%progress_start = m_walltime()
      bs_env%gwkp_env%progress_label = quantity//' progress of group'
      IF (bs_env%unit_nr <= 0) RETURN
      n_time = bs_env%num_time_freq_points
      IF (n_groups == 1) THEN
         WRITE (bs_env%unit_nr, '(/,T2,3A,I0,A,I0,A)') 'GW ', quantity, ': all ', n_time, &
            ' time points computed by one group of ', group_size, ' MPI ranks'
      ELSE
         WRITE (bs_env%unit_nr, '(/,T2,3A,I0,A,I0,A,I0,A)') 'GW ', quantity, ': ', n_time, &
            ' time points split over ', n_groups, ' groups of ', group_size, ' MPI ranks'
      END IF
      WRITE (bs_env%unit_nr, '(T2,6A)') 'GW ', quantity, ': progress of one group, counted in ', counted_in
      CALL m_flush(bs_env%unit_nr)

   END SUBROUTINE start_time_loop_progress

! **************************************************************************************************
!> \brief Count k points processed in the χ or Σc time loop and print the progress of the group of
!>        rank 0 at 0.1, 0.3, 1, 3, 10, 30, 60, 90 and 100 %. Does nothing outside these loops.
!> \param bs_env Band-structure settings.
!> \param n_k_points Number of k points just processed by the group.
! **************************************************************************************************
   SUBROUTINE count_time_loop_k_points(bs_env, n_k_points)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER(KIND=int_8), INTENT(IN)                    :: n_k_points

      TYPE(gwkp_type), POINTER                           :: gwkp_env

      gwkp_env => bs_env%gwkp_env
      IF (gwkp_env%k_points_total == 0) RETURN
      gwkp_env%k_points_done = gwkp_env%k_points_done + n_k_points
      CALL write_ri_rs_progress(bs_env%unit_nr, TRIM(gwkp_env%progress_label), gwkp_env%k_points_done, &
                                gwkp_env%k_points_total, gwkp_env%next_progress, gwkp_env%progress_start)

   END SUBROUTINE count_time_loop_k_points

! **************************************************************************************************
!> \brief Green's function on the unordered (r_l, r_l′) of the batch,
!>
!>          G_ll′(k,iτ) = Σ_n w_nk(τ) ψ_n(k,r_l) ψ_n*(k,r_l′),
!>
!>        with the band weights w_nk(τ) of band_weights_of_greens_function.
!> \param bs_env eigenvalues ε_nk, Fermi level and electronic temperature
!> \param orbitals ψ_n(k,r_l) of one spin at the k points owned in env, MOD(k-1,P), indexed
!>        (l, n, (k-1)/P+1)
!> \param env Ranks that share the (r_l, r_l′) of the batch and the k points.
!> \param tau |τ|
!> \param ispin spin of the orbitals
!> \param occupied G(-i|τ|) of the occupied bands (.FALSE.: G(+i|τ|) of the empty bands)
!> \param plan (r_l, r_l′) of the batch, their owners and the order of the k points
!> \param G_ll_k G_ll′(k,iτ), indexed ((l,l′) of this rank, 1, k in the order of the plan)
!> \param with_frozen_core_bands see band_weights_of_greens_function
!> \param k_columns return compact G_ll_k and the column map for X_ll_k_to_cells
! **************************************************************************************************
   SUBROUTINE compute_G_ll_k_tau(bs_env, orbitals, env, tau, ispin, occupied, plan, G_ll_k, &
                                 with_frozen_core_bands, k_columns)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: orbitals(:, :, :)
      TYPE(mp_para_env_type), POINTER                    :: env
      REAL(KIND=dp), INTENT(IN)                          :: tau
      INTEGER, INTENT(IN)                                :: ispin
      LOGICAL, INTENT(IN)                                :: occupied
      TYPE(X_ll_fft_type), INTENT(IN)                    :: plan
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT), TARGET  :: G_ll_k(:, :, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: with_frozen_core_bands
      INTEGER, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: k_columns(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_G_ll_k_tau'

      INTEGER                                            :: handle
      REAL(KIND=dp), ALLOCATABLE                         :: band_weights(:, :)
      TYPE(gwkp_type), POINTER                           :: gwkp_env

      CALL timeset(routineN, handle)

      gwkp_env => bs_env%gwkp_env
      ! k points owned in env, indexed (n, (k-1)/P+1)
      ALLOCATE (band_weights(bs_env%n_ao, (bs_env%nkp_scf_desymm - 1)/env%num_pe + 1))
      CALL band_weights_of_greens_function(bs_env, env, ispin, tau, occupied, band_weights, &
                                           with_frozen_core_bands=with_frozen_core_bands)
      CALL compute_G_ll_k_from_MOs(plan, env, orbitals, band_weights, G_ll_k, bs_env%unit_nr, &
                                   TRIM(gwkp_env%progress_label), gwkp_env%k_points_done, &
                                   gwkp_env%k_points_total, gwkp_env%next_progress, &
                                   gwkp_env%progress_start, k_columns)
      DEALLOCATE (band_weights)

      CALL timestop(handle)

   END SUBROUTINE compute_G_ll_k_tau

! **************************************************************************************************
!> \brief Weights w_nk(τ) of the bands in the Green's function
!>        G(k,iτ) = Σ_n w_nk(τ) ψ_nk ψ_nk* and their derivatives dw_nk/dε_nk at fixed μ, for the
!>        k points owned in env, MOD(k-1,P):
!>
!>          w_nk(τ) = f_nk e^{τ(ε_nk-μ)}        (occupied bands, G(-iτ)),
!>          w_nk(τ) = (1 - f_nk) e^{-τ(ε_nk-μ)}  (empty bands, G(+iτ)),
!>
!>        with the occupations f_nk. At T = 0, w_nk(τ) = e^{-τ|ε_nk-ε_F|} for the n_occ lowest
!>        bands (occupied) or the other bands (empty) and 0 else. Bands with
!>        w_nk(τ) <= e^{-2 stabilize_exp} are left out, w_nk = 0, and so are the bands above
!>        n_mo_retained, whose energies the time and frequency grids do not cover, and the frozen
!>        core
!>        bands of all-electron GW (GW%FROZEN_CORE_BELOW_VBM).
!> \param bs_env ε_nk of G, Fermi level μ, k_B T, number of occupied bands n_occ
!> \param env ranks that own the k points
!> \param ispin spin of the bands
!> \param tau |τ| (1/Hartree)
!> \param occupied weights of the occupied bands (.FALSE.: of the empty bands)
!> \param band_weights w_nk(τ), indexed (n, (k-1)/P+1)
!> \param band_weight_derivatives dw_nk/dε_nk, indexed (n, (k-1)/P+1)
!> \param with_frozen_core_bands keep the frozen core bands (density matrix of Σˣ)
! **************************************************************************************************
   SUBROUTINE band_weights_of_greens_function(bs_env, env, ispin, tau, occupied, band_weights, &
                                              band_weight_derivatives, with_frozen_core_bands)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), INTENT(IN)                          :: tau
      LOGICAL, INTENT(IN)                                :: occupied
      REAL(KIND=dp), INTENT(OUT)                         :: band_weights(:, :)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: band_weight_derivatives(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: with_frozen_core_bands

      INTEGER                                            :: first_band, ikp, ikp_local, n
      REAL(KIND=dp)                                      :: empty_part_per_kT, energy, &
                                                            half_exponent, occupied_sign

      ! energy = ε_n - μ (occupied) or μ - ε_n (empty); w_n = f(energy) e^{τ energy}
      occupied_sign = MERGE(1.0_dp, -1.0_dp, occupied)
      band_weights(:, :) = 0.0_dp
      IF (PRESENT(band_weight_derivatives)) band_weight_derivatives(:, :) = 0.0_dp
      first_band = bs_env%n_frozen_core_bands + 1
      IF (PRESENT(with_frozen_core_bands)) THEN
         IF (with_frozen_core_bands) first_band = 1
      END IF
      DO ikp = env%mepos + 1, bs_env%nkp_scf_desymm, env%num_pe
         ikp_local = (ikp - 1)/env%num_pe + 1
         DO n = first_band, MIN(bs_env%n_mo_retained, bs_env%n_ao)
            IF (bs_env%temperature == 0.0_dp .AND. &
                ((n <= bs_env%n_occ(ispin)) .NEQV. occupied)) CYCLE
            energy = occupied_sign*(bs_env%gwkp_env%eigenvalues_G(n, ikp, ispin) - &
                                    bs_env%e_fermi(ispin))
            half_exponent = greens_function_half_exponent(bs_env, energy, tau)
            IF (half_exponent >= stabilize_exp) CYCLE
            band_weights(n, ikp_local) = EXP(-2.0_dp*half_exponent)
            IF (PRESENT(band_weight_derivatives)) THEN
               ! dw/dε = ±[τ - (1 - f(energy))/k_BT] w with f' = -f (1 - f)/k_BT; at T = 0 ±τ w
               empty_part_per_kT = 0.0_dp
               IF (bs_env%temperature > 0.0_dp) THEN
                  empty_part_per_kT = orbital_occupation(-energy, bs_env%temperature)/ &
                                      bs_env%temperature
               END IF
               band_weight_derivatives(n, ikp_local) = occupied_sign*(tau - empty_part_per_kT)* &
                                                       band_weights(n, ikp_local)
            END IF
         END DO
      END DO

   END SUBROUTINE band_weights_of_greens_function

! **************************************************************************************************
!> \brief Evaluate the band Bloch orbitals of the k points owned by this rank, MOD(k-1,P), one AO
!> cell at a time. No rank stores the orbitals of other k points.
!>        All-electron GW: the RI-RS grid knows the valence functions only, so the bands are formed
!>        from the valence rows of the coefficients.
!> \param bs_env ...
!> \param mo_coeff C_μn(k) of all band k points, indexed (k, spin)
!> \param orbitals orbitals(:, :, (k-1)/P+1, spin) on the RI-RS grid
! **************************************************************************************************
   SUBROUTINE collect_band_bloch_orbitals(bs_env, mo_coeff, orbitals)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_cfm_type), DIMENSION(:, :), INTENT(IN)     :: mo_coeff
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: orbitals(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'collect_band_bloch_orbitals'

      COMPLEX(dp)                                        :: bloch_phase
      COMPLEX(dp), ALLOCATABLE                           :: coefficients(:, :, :, :), phi_k(:, :)
      INTEGER                                            :: handle, i_kp, i_local, i_R, ispin, &
                                                            n_ao_grid, n_grid, n_own, n_partner
      REAL(dp)                                           :: available_GB, orbital_bytes
      REAL(dp), ALLOCATABLE                              :: phi_R(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_grid = bs_env%ri_rs%n_grid_points
      IF (ALLOCATED(bs_env%valence_aos)) THEN
         CALL mo_coefficients_of_rank(bs_env%para_env, mo_coeff, coefficients, bs_env%valence_aos)
      ELSE
         CALL mo_coefficients_of_rank(bs_env%para_env, mo_coeff, coefficients)
      END IF
      n_ao_grid = bs_env%ri_rs_kp%n_ao
      n_own = SIZE(coefficients, 3)
      n_partner = 0
      DO i_kp = env%mepos + 1, bs_env%nkp_scf_desymm, env%num_pe
         IF (bs_env%ri_rs_kp%index_of_minus_q(i_kp) > i_kp) n_partner = n_partner + 1
      END DO
      orbital_bytes = REAL(n_grid, dp)*REAL(bs_env%n_ao, dp)* &
                      (complex_bytes*REAL((n_own + n_partner)*bs_env%n_spin, dp) + complex_bytes + real_bytes)
      CALL mp_mem_avail_per_rank_GB(env, available_GB)
      CALL env%min(available_GB)
      CALL env%max(orbital_bytes)
      IF (orbital_bytes > stage_memory_share*MAX(0.0_dp, available_GB)*bytes_per_GB) THEN
         CPWARN("GW band-path orbitals: estimated memory exceeds the limit")
      END IF
      ALLOCATE (phi_R(n_grid, n_ao_grid))
      ALLOCATE (orbitals(n_grid, bs_env%n_ao, n_own, bs_env%n_spin))
      orbitals = z_zero
      ! ϕ_μ(k, r_l) in the first n_ao_grid columns of the orbitals of spin 1
      DO i_R = 1, SIZE(bs_env%index_to_cell_3c, 2)
         IF (n_own == 0) EXIT
         CALL ao_image_values_on_grid(bs_env%ri_rs_kp, bs_env%ri_rs%grid_points, i_R, phi_R)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(bs_env, env, i_R, n_ao_grid, n_own, orbitals, phi_R) &
         !$OMP PRIVATE(bloch_phase, i_kp, i_local)
         DO i_local = 1, n_own
            i_kp = env%mepos + 1 + (i_local - 1)*env%num_pe
            bloch_phase = EXP(gaussi*twopi*SUM(bs_env%kpoints_DOS%xkp(:, i_kp)* &
                                               REAL(bs_env%index_to_cell_3c(:, i_R), dp)))
            orbitals(:, 1:n_ao_grid, i_local, 1) = orbitals(:, 1:n_ao_grid, i_local, 1) &
                                                   + phi_R*bloch_phase
         END DO
         !$OMP END PARALLEL DO
      END DO
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(bs_env, coefficients, n_ao_grid, n_grid, n_own, orbitals) &
      !$OMP PRIVATE(i_local, ispin, phi_k)
      ALLOCATE (phi_k(n_grid, n_ao_grid))
      !$OMP DO SCHEDULE(STATIC)
      DO i_local = 1, n_own
         phi_k(:, :) = orbitals(:, 1:n_ao_grid, i_local, 1)
         DO ispin = 1, bs_env%n_spin
            CALL zgemm('N', 'N', n_grid, bs_env%n_ao, n_ao_grid, z_one, &
                       phi_k, n_grid, coefficients(:, :, i_local, ispin), &
                       n_ao_grid, z_zero, orbitals(:, :, i_local, ispin), n_grid)
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (phi_k)
      !$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE collect_band_bloch_orbitals

! **************************************************************************************************
!> \brief Move the band orbitals from their owners in all ranks, MOD(k-1,P), to their owners in
!> the time groups of Σc, MOD(k-1,g). As g divides P, both owners have the same rank within their
!> group, so every k point is broadcast once among the ranks with this group rank.
!> \param bs_env ...
!> \param gwkp_env ...
! **************************************************************************************************
   SUBROUTINE band_orbitals_to_groups(bs_env, gwkp_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'band_orbitals_to_groups'

      COMPLEX(dp), ALLOCATABLE                           :: group_orbitals(:, :, :, :)
      INTEGER                                            :: handle, i_kp, i_local, i_root, ispin, &
                                                            n_group, n_own, n_rank
      TYPE(mp_comm_type)                                 :: column_env

      CALL timeset(routineN, handle)

      n_rank = bs_env%para_env%num_pe
      n_group = gwkp_env%group_env%num_pe
      n_own = (bs_env%nkp_bs_and_DOS - gwkp_env%group_env%mepos + n_group - 1)/n_group
      ALLOCATE (group_orbitals(SIZE(gwkp_env%band_orbitals, 1), SIZE(gwkp_env%band_orbitals, 2), &
                               n_own, bs_env%n_spin))
      CALL column_env%from_split(bs_env%para_env, gwkp_env%group_env%mepos)
      DO i_local = 1, n_own
         i_kp = gwkp_env%group_env%mepos + 1 + (i_local - 1)*n_group
         i_root = MODULO(i_kp - 1, n_rank)/n_group
         DO ispin = 1, bs_env%n_spin
            IF (column_env%mepos == i_root) THEN
               group_orbitals(:, :, i_local, ispin) = gwkp_env%band_orbitals(:, :, (i_kp - 1)/n_rank + 1, ispin)
            END IF
            CALL column_env%bcast(group_orbitals(:, :, i_local, ispin), i_root)
         END DO
      END DO
      CALL column_env%free()
      CALL MOVE_ALLOC(group_orbitals, gwkp_env%band_orbitals)

      CALL timestop(handle)

   END SUBROUTINE band_orbitals_to_groups

! **************************************************************************************************
!> \brief Return the SCF-mesh index of a band k point, or 0 if it lies off the mesh.
!> The first nkp_scf_desymm band points are the SCF mesh in the same order.
!> \param bs_env ...
!> \param i_kp_eval Band k point.
!> \return ...
! **************************************************************************************************
   FUNCTION native_q_index(bs_env, i_kp_eval) RESULT(native_iq)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_kp_eval
      INTEGER                                            :: native_iq

      INTEGER                                            :: iq
      REAL(KIND=dp)                                      :: delta_k(3)

      native_iq = 0
      DO iq = 1, bs_env%nkp_scf_desymm
         IF (i_kp_eval <= bs_env%nkp_scf_desymm .AND. iq /= i_kp_eval) CYCLE
         delta_k = bs_env%kpoints_DOS%xkp(:, i_kp_eval) - bs_env%kpoints_scf_desymm%xkp(:, iq)
         IF (MAXVAL(ABS(delta_k - ANINT(delta_k))) <= 64.0_dp*EPSILON(1.0_dp)) THEN
            native_iq = iq
            RETURN
         END IF
      END DO

   END FUNCTION native_q_index

! **************************************************************************************************
!> \brief Schedule one Σ matrix per native inversion pair and cache the actual partner orbitals.
!> \param bs_env ...
!> \param env ...
!> \param orbitals Orbitals with cyclic ownership, MOD(k-1,P).
!> \param plan Destination-rank job lists and conjugated partner orbitals.
! **************************************************************************************************
   SUBROUTINE prepare_sigma_projection(bs_env, env, orbitals, plan)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      COMPLEX(KIND=dp), ASYNCHRONOUS, CONTIGUOUS, &
         INTENT(IN)                                      :: orbitals(:, :, :, :)
      TYPE(sigma_projection_type), ASYNCHRONOUS, &
         INTENT(OUT)                                     :: plan

      CHARACTER(LEN=*), PARAMETER :: routineN = 'prepare_sigma_projection'

      INTEGER :: handle, i_kp, i_local, i_partner, i_rank, i_slot, ispin, n_kp, n_mesh, n_partner, &
         n_rank, n_requests, partner_rank, paired(0:env%num_pe - 1), load(0:env%num_pe - 1)
      TYPE(mp_request_type), ALLOCATABLE                 :: requests(:)

      CALL timeset(routineN, handle)
      n_kp = bs_env%nkp_bs_and_DOS
      n_mesh = bs_env%nkp_scf_desymm
      n_rank = env%num_pe
      ALLOCATE (plan%counts(0:n_rank - 1), plan%mesh_index(n_kp), plan%partner(n_kp), plan%partner_slot(n_kp))
      ALLOCATE (plan%jobs((n_kp + n_rank - 1)/n_rank, 0:n_rank - 1))
      plan%counts(:) = 0
      plan%partner(:) = 0
      plan%partner_slot(:) = 0
      DO i_kp = 1, n_kp
         plan%mesh_index(i_kp) = native_q_index(bs_env, i_kp)
      END DO
      ! Start with the lower mesh index of each pair. Band-path targets always keep
      ! their own jobs, including points that coincide with a mesh point.
      DO i_rank = 0, n_rank - 1
         load(i_rank) = (n_kp + n_rank - 1 - i_rank)/n_rank
      END DO
      paired(:) = 0
      DO i_kp = 1, n_mesh
         i_partner = bs_env%ri_rs_kp%index_of_minus_q(i_kp)
         IF (i_partner <= i_kp) CYCLE
         IF (plan%mesh_index(i_kp) /= i_kp .OR. plan%mesh_index(i_partner) /= i_partner) CYCLE
         ! Real-space Σ is real even when evGW0 constructs both Green's functions independently.
         plan%partner(i_kp) = i_partner
         plan%partner(i_partner) = -1
         i_rank = MODULO(i_kp - 1, n_rank)
         partner_rank = MODULO(i_partner - 1, n_rank)
         paired(i_rank) = paired(i_rank) + 1
         load(partner_rank) = load(partner_rank) - 1
      END DO

      n_partner = 0
      DO i_kp = 1, n_kp
         i_partner = plan%partner(i_kp)
         IF (i_partner < 0) THEN
            plan%partner(i_kp) = 0
            CYCLE
         END IF
         i_rank = MODULO(i_kp - 1, n_rank)
         ! Switch to the other owner only if this balances the exchange without
         ! increasing the maximum number of cached partner orbitals.
         IF (i_partner > i_kp) THEN
            partner_rank = MODULO(i_partner - 1, n_rank)
            IF (load(i_rank) > load(partner_rank) + 1 .AND. paired(i_rank) > paired(partner_rank)) THEN
               load(i_rank) = load(i_rank) - 1
               load(partner_rank) = load(partner_rank) + 1
               paired(i_rank) = paired(i_rank) - 1
               paired(partner_rank) = paired(partner_rank) + 1
               plan%partner(i_partner) = i_kp
               plan%partner(i_kp) = 0
               CYCLE
            END IF
         END IF
         plan%counts(i_rank) = plan%counts(i_rank) + 1
         plan%jobs(plan%counts(i_rank), i_rank) = i_kp
         IF (i_rank /= env%mepos .OR. plan%partner(i_kp) == 0) CYCLE
         n_partner = n_partner + 1
         plan%partner_slot(i_kp) = n_partner
      END DO
      ALLOCATE (plan%partner_orbitals(SIZE(orbitals, 1), SIZE(orbitals, 2), n_partner, SIZE(orbitals, 4)))
      ALLOCATE (requests((n_partner + SIZE(orbitals, 3))*SIZE(orbitals, 4)))
      n_requests = 0
      ! MPI preserves message order between each pair of ranks. Both peers visit
      ! the representatives and spin channels in the same order.
      DO i_kp = 1, n_mesh
         i_partner = plan%partner(i_kp)
         IF (i_partner == 0) CYCLE
         i_rank = MODULO(i_kp - 1, n_rank)
         partner_rank = MODULO(i_partner - 1, n_rank)
         i_local = (i_partner - 1)/n_rank + 1
         i_slot = plan%partner_slot(i_kp)
         DO ispin = 1, SIZE(orbitals, 4)
            IF (env%mepos == i_rank) THEN
               IF (i_rank == partner_rank) THEN
                  plan%partner_orbitals(:, :, i_slot, ispin) = orbitals(:, :, i_local, ispin)
               ELSE
                  n_requests = n_requests + 1
                  CALL env%irecv(plan%partner_orbitals(:, :, i_slot, ispin), partner_rank, requests(n_requests), tag=0)
               END IF
            ELSE IF (env%mepos == partner_rank) THEN
               n_requests = n_requests + 1
               CALL env%isend(orbitals(:, :, i_local, ispin), i_rank, requests(n_requests), tag=0)
            END IF
         END DO
      END DO
      CALL mp_waitall(requests(:n_requests))
      !$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) SCHEDULE(STATIC) IF(n_partner > 1) &
      !$OMP SHARED(plan, n_partner, orbitals) PRIVATE(ispin, i_slot)
      DO ispin = 1, SIZE(orbitals, 4)
         DO i_slot = 1, n_partner
            plan%partner_orbitals(:, :, i_slot, ispin) = CONJG(plan%partner_orbitals(:, :, i_slot, ispin))
         END DO
      END DO
      !$OMP END PARALLEL DO
      ! The image geometry is common to Σx and every Σc time slice.
      IF (ANY(plan%mesh_index == 0)) THEN
         CALL image_weights_of_ll(bs_env%ri_rs_kp, env, plan%first_image, plan%last_image, &
                                  plan%image_weights)
      END IF
      CALL timestop(handle)
   END SUBROUTINE prepare_sigma_projection

! **************************************************************************************************
!> \brief Select each required mesh column once, in the order of the Σ exchanges.
!> \param fft FFT partition for this batch of grid columns
!> \param plan projection jobs on the band owners
!> \param mesh_order mesh indices to extract from the FFT
!> \param mesh_slot FFT output column of each band target, zero for off-mesh points
! **************************************************************************************************
   SUBROUTINE sigma_mesh_order(fft, plan, mesh_order, mesh_slot)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: fft
      TYPE(sigma_projection_type), INTENT(IN)            :: plan
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: mesh_order(:), mesh_slot(:)

      INTEGER                                            :: first, i, ik, iq, m, n, n_kp, rank
      INTEGER, ALLOCATABLE                               :: order(:), position(:)

      n_kp = SIZE(plan%mesh_index)
      m = projection_round_kpoints(SUM(INT(fft%ll_counts, int_8)), n_kp, SIZE(plan%counts))
      ALLOCATE (order(SIZE(fft%grid_linear)), position(0:SIZE(fft%grid_linear)))
      position(:) = 0
      n = 0
      DO first = 1, MAXVAL(plan%counts), m
         DO rank = 0, SIZE(plan%counts) - 1
            DO i = first, MIN(first + m - 1, plan%counts(rank))
               ik = plan%jobs(i, rank)
               iq = plan%mesh_index(ik)
               IF (iq == 0 .OR. position(iq) /= 0) CYCLE
               n = n + 1
               order(n) = iq
               position(iq) = n
            END DO
         END DO
      END DO
      ALLOCATE (mesh_order, SOURCE=order(:n))
      ALLOCATE (mesh_slot(n_kp))
      mesh_slot(:) = position(plan%mesh_index)
   END SUBROUTINE sigma_mesh_order

! **************************************************************************************************
!> \brief Exchange batched Σ matrices and contract the packed panels with the actual target orbitals.
!> \param bs_env ...
!> \param sigma_mesh Native Σ(k) in exchange order
!> \param mesh_slot FFT column for each target
!> \param sigma_R Real-space Σ for interpolation at off-mesh targets.
!> \param env (r_l, r_l') and band owners.
!> \param fft FFT (r_l, r_l') partition.
!> \param plan Projection jobs and conjugated partner orbitals.
!> \param orbitals Local band orbitals.
!> \param ispin Spin channel.
!> \param sigma_band Accumulated diagonals of the local projection jobs in band-point order.
!> \param apply_cutoff Use the W distance cutoff in off-mesh image sums.
! **************************************************************************************************
   SUBROUTINE self_energy_ll_to_Bloch(bs_env, sigma_mesh, mesh_slot, sigma_R, env, fft, plan, orbitals, &
                                      ispin, sigma_band, apply_cutoff)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), CONTIGUOUS, TARGET, INTENT(IN)   :: sigma_mesh(:, :, :)
      INTEGER, INTENT(IN)                                :: mesh_slot(:)
      REAL(KIND=dp), OPTIONAL, INTENT(IN)                :: sigma_R(:, :, :)
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      TYPE(X_ll_fft_type), INTENT(IN)                    :: fft
      TYPE(sigma_projection_type), INTENT(IN), TARGET    :: plan
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET   :: orbitals(:, :, :, :)
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), INTENT(INOUT)                       :: sigma_band(:, :)
      LOGICAL, INTENT(IN)                                :: apply_cutoff

      CHARACTER(LEN=*), PARAMETER :: routineN = 'self_energy_ll_to_Bloch'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: received(:)
      COMPLEX(KIND=dp), ALLOCATABLE, TARGET              :: send_buffer(:, :)
      COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: sent(:)
      COMPLEX(KIND=dp), TARGET                           :: unused_send(1)
      INTEGER                                            :: handle, i_first, i_rank, m, n_ao, i, start, &
                                                            n_batch, n_done, n_grid, n_kp, &
                                                            n_local, n_recv, n_round, n_send
      INTEGER, ALLOCATABLE                               :: jobs(:), recv_counts(:), recv_displs(:), &
                                                            send_counts(:), send_displs(:)

      CALL timeset(routineN, handle)

      n_grid = bs_env%ri_rs%n_grid_points
      n_ao = bs_env%n_ao
      n_kp = bs_env%nkp_bs_and_DOS
      n_local = SIZE(sigma_mesh, 1)
      n_batch = MIN(sigma_rhs_cols, n_ao)
      m = projection_round_kpoints(SUM(INT(fft%ll_counts, int_8)), n_kp, env%num_pe)
      n_round = SUM(MIN(m, plan%counts))
      n_recv = MIN(m, plan%counts(env%mepos))
      ALLOCATE (received(MAX(1, SUM(fft%ll_counts)*n_recv)), jobs(n_round))
      ALLOCATE (recv_counts(0:env%num_pe - 1), recv_displs(0:env%num_pe - 1), &
                send_counts(0:env%num_pe - 1), send_displs(0:env%num_pe - 1))
      unused_send = z_zero

      DO i_first = 1, MAXVAL(plan%counts), m
         ! The send buffer is destination-major, with consecutive k columns per destination.
         n_round = 0
         DO i_rank = 0, env%num_pe - 1
            n_send = MAX(0, MIN(m, plan%counts(i_rank) - i_first + 1))
            send_displs(i_rank) = n_local*n_round
            send_counts(i_rank) = n_local*n_send
            IF (n_send > 0) THEN
               jobs(n_round + 1:n_round + n_send) = plan%jobs(i_first:i_first + n_send - 1, i_rank)
            END IF
            n_round = n_round + n_send
         END DO
         sent => unused_send
         IF (n_local > 0) THEN
            ! Native rounds can go straight from the FFT to MPI. Only mixed rounds
            ! and repeated band points need a bounded gather or interpolation.
            start = mesh_slot(jobs(1))
            DO i = 2, n_round
               IF (mesh_slot(jobs(i)) /= start + i - 1) THEN
                  start = 0
                  EXIT
               END IF
            END DO
            IF (start > 0) THEN
               sent(1:n_local*n_round) => sigma_mesh(:, :, start:start + n_round - 1)
            ELSE
               IF (.NOT. ALLOCATED(send_buffer)) ALLOCATE (send_buffer(n_local, n_round))
               CALL band_self_energy(bs_env, sigma_mesh, mesh_slot, sigma_R, jobs(:n_round), plan, fft, &
                                     send_buffer(:, :n_round), apply_cutoff)
               sent(1:n_local*n_round) => send_buffer(:, :n_round)
            END IF
         END IF
         n_recv = MAX(0, MIN(m, plan%counts(env%mepos) - i_first + 1))
         recv_counts(:) = fft%ll_counts*n_recv
         recv_displs(:) = fft%ll_displs*n_recv
         CALL env%alltoall(sent, send_counts, send_displs, received, recv_counts, recv_displs)

         IF (n_recv > 0) CALL project_received_panels(n_ao, n_recv)
         n_done = n_round + COUNT(plan%partner(jobs(:n_round)) > 0)
         CALL count_time_loop_k_points(bs_env, INT(n_done, int_8))
      END DO

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Contract the received panels and accumulate the band diagonals on their owner.
!> \param n_ao Number of orbitals.
!> \param n_recv Number of local projection jobs in this round.
! **************************************************************************************************
      SUBROUTINE project_received_panels(n_ao, n_recv)
         INTEGER, INTENT(IN)                                :: n_ao, n_recv

         COMPLEX(KIND=dp), ALLOCATABLE                      :: panel(:, :), work(:, :)
         COMPLEX(KIND=dp), CONTIGUOUS, POINTER              :: psi(:, :)
         INTEGER                                            :: first_col, i_band, i_batch, i_job, &
                                                               i_kp, i_local, i_orbital, i_slot, &
                                                               i_target, last_col, n_cols, n_rhs
         REAL(KIND=dp)                                      :: diagonal(n_ao, 2, n_recv)

         diagonal(:, :, :) = 0.0_dp
         !$OMP PARALLEL DEFAULT(NONE) REDUCTION(+:diagonal) &
         !$OMP SHARED(env, fft, i_first, ispin, n_ao, n_batch, n_grid, n_recv, orbitals, plan, received, recv_displs) &
         !$OMP PRIVATE(first_col, i_band, i_batch, i_job, i_kp, i_local, i_orbital, i_slot, &
         !$OMP         i_target, last_col, n_cols, n_rhs, panel, psi, work)
         ALLOCATE (panel(n_grid, MIN(n_grid, ll_batch_cols)), &
                   work(n_batch, MIN(n_grid, ll_batch_cols)))
         !$OMP DO COLLAPSE(2) SCHEDULE(STATIC, 1)
         DO i_job = 1, n_recv
            DO first_col = fft%first_col, fft%last_col, ll_batch_cols
               last_col = MIN(first_col + ll_batch_cols - 1, fft%last_col)
               n_cols = last_col - first_col + 1
               CALL unpack_ll_columns(fft, first_col, n_cols, i_job, received, recv_displs, panel)
               i_kp = plan%jobs(i_first + i_job - 1, env%mepos)
               i_local = (i_kp - 1)/env%num_pe + 1
               i_slot = plan%partner_slot(i_kp)
               ! Contract Ψ^H U_panel first so the result has only one column per panel column.
               DO i_target = 1, MERGE(2, 1, i_slot > 0)
                  IF (i_target == 1) THEN
                     psi => orbitals(:, :, i_local, ispin)
                  ELSE
                     psi => plan%partner_orbitals(:, :, i_slot, ispin)
                  END IF
                  DO i_batch = 1, n_ao, n_batch
                     n_rhs = MIN(n_batch, n_ao - i_batch + 1)
                     CALL zgemm('C', 'N', n_rhs, n_cols, last_col, z_one, psi(:, i_batch:i_batch + n_rhs - 1), &
                                n_grid, panel, n_grid, z_zero, work, n_batch)
                     DO i_band = 1, n_rhs
                        i_orbital = i_batch + i_band - 1
                        diagonal(i_orbital, i_target, i_job) = diagonal(i_orbital, i_target, i_job) + &
                                                             REAL(SUM(work(i_band, :n_cols)*psi(first_col:last_col, i_orbital)), dp)
                     END DO
                  END DO
               END DO
            END DO
         END DO
         !$OMP END DO NOWAIT
         DEALLOCATE (panel, work)
         !$OMP END PARALLEL
         DO i_job = 1, n_recv
            i_kp = plan%jobs(i_first + i_job - 1, env%mepos)
            sigma_band(:, i_kp) = sigma_band(:, i_kp) + 2.0_dp*diagonal(:, 1, i_job)
            i_target = plan%partner(i_kp)
            IF (i_target > 0) sigma_band(:, i_target) = sigma_band(:, i_target) + 2.0_dp*diagonal(:, 2, i_job)
         END DO
      END SUBROUTINE project_received_panels

   END SUBROUTINE self_energy_ll_to_Bloch

! **************************************************************************************************
!> \brief Bound the peak per-rank workspace for the Σ(k) exchange and projection.
!> \param n_grid ...
!> \param n_ll unordered (r_l, r_l') of one batch, all ranks
!> \param n_rank ...
!> \param n_kp Total band targets.
!> \param n_jobs Targets exchanged after pairing conjugate matrices.
!> \param n_offmesh Targets requiring real-space interpolation.
!> \param n_images Bound of the image cells summed per (r_l, r_l').
!> \param n_ao ...
!> \param n_threads ...
!> \return ...
! **************************************************************************************************
   FUNCTION projection_workspace_bytes(n_grid, n_ll, n_rank, n_kp, n_jobs, n_offmesh, n_images, n_ao, n_threads) &
      RESULT(bytes)
      INTEGER, INTENT(IN)                                :: n_grid
      INTEGER(KIND=int_8), INTENT(IN)                    :: n_ll
      INTEGER, INTENT(IN)                                :: n_rank, n_kp, n_jobs, n_offmesh, &
                                                            n_images, n_ao, n_threads
      REAL(dp)                                           :: bytes

      REAL(dp), PARAMETER :: integer_bytes = REAL(STORAGE_SIZE(0)/8, dp)

      REAL(dp)                                           :: contraction_bytes, exchange_bytes, &
                                                            interpolation_bytes, m, n_c, n_off, &
                                                            n_round

      m = REAL(MIN(n_jobs, projection_round_kpoints(n_ll, n_kp, n_rank)), dp)
      n_round = MIN(m*REAL(n_rank, dp), REAL(n_jobs, dp))
      exchange_bytes = complex_bytes*(REAL((n_ll + n_rank - 1)/n_rank, dp)*n_round + REAL(n_ll, dp)*m + 2.0_dp) + &
                       integer_bytes*(n_round + 4.0_dp*REAL(n_rank, dp))
      n_off = MIN(n_round, REAL(n_offmesh, dp))
      interpolation_bytes = integer_bytes*n_round
      IF (n_off > 0.0_dp) THEN
         n_c = REAL(n_images, dp)
         interpolation_bytes = interpolation_bytes + &
                               real_bytes*((2.0_dp*n_c + 3.0_dp)*n_off + &
                                           REAL(n_threads*ll_images_batch, dp)*(n_c + 2.0_dp*n_off))
      END IF
      contraction_bytes = REAL(n_threads, dp)*complex_bytes*REAL(MIN(n_grid, ll_batch_cols), dp)* &
                          REAL(n_grid + MIN(sigma_rhs_cols, n_ao), dp) + &
                          2.0_dp*real_bytes*REAL(n_ao, dp)*m*REAL(n_threads + 1, dp)
      ! The interpolation temporaries are released before the panel contraction allocates its work arrays.
      bytes = exchange_bytes + MAX(interpolation_bytes, contraction_bytes)
   END FUNCTION projection_workspace_bytes

! **************************************************************************************************
!> \brief Band k points per rank and projection round: a round evaluates up to
!> band_kpoints_per_pass k points, with the exchange width bounded as for G and W.
!> \param n_ll unordered (r_l, r_l') of one batch, all ranks
!> \param n_kp ...
!> \param n_rank ...
!> \return ...
! **************************************************************************************************
   PURE INTEGER FUNCTION projection_round_kpoints(n_ll, n_kp, n_rank) RESULT(m)
      INTEGER(KIND=int_8), INTENT(IN)                    :: n_ll
      INTEGER, INTENT(IN)                                :: n_kp, n_rank

      m = MAX(1, MIN(band_kpoints_per_pass/n_rank, columns_per_mpi_batch(n_ll, n_kp, n_rank)))
   END FUNCTION projection_round_kpoints

! **************************************************************************************************
!> \brief Σ_ll′(k) = Σ_R exp(2πik·R) Σ_ll′(R) at the band k points of one projection round.
!> Gather repeated mesh points in a band batch. Elsewhere every (r_l, r_l') sums its images
!> R = s+c around the lattice shift s nearest to H⁻¹(r_l-r_l′), weighted by image_weight in
!> each direction; on the native mesh this is the (r_l, r_l')-centered lattice FFT. The two images
!> on the supercell boundary share (1+cos(2πk₀N))/2 for the mesh offset k₀: on a Γ-centered mesh
!> they are equivalent, on a half-shifted mesh G and W are antiperiodic there and the images
!> cancel. All (r_l, r_l') share the phases exp(2πik·c), so batches of (r_l, r_l') are summed by two
!> real GEMMs.
!> \param bs_env ...
!> \param sigma_mesh extracted mesh columns
!> \param mesh_slot FFT column for each target
!> \param sigma_R ...
!> \param k_targets band k points in send-buffer order
!> \param plan image range and weights for off-mesh interpolation
!> \param fft lattice images of the (l,l') of this ranks
!> \param sigma_k ...
!> \param apply_cutoff use the W distance cutoff on the same centered images as the native FFT
! **************************************************************************************************
   SUBROUTINE band_self_energy(bs_env, sigma_mesh, mesh_slot, sigma_R, k_targets, plan, fft, sigma_k, apply_cutoff)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: sigma_mesh(:, :, :)
      INTEGER, INTENT(IN)                                :: mesh_slot(:)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: sigma_R(:, :, :)
      INTEGER, INTENT(IN)                                :: k_targets(:)
      TYPE(sigma_projection_type), INTENT(IN)            :: plan
      TYPE(X_ll_fft_type), INTENT(IN)                    :: fft
      COMPLEX(KIND=dp), INTENT(OUT)                      :: sigma_k(:, :)
      LOGICAL, INTENT(IN)                                :: apply_cutoff

      INTEGER                                            :: i_col, n_off, native_iq
      INTEGER, ALLOCATABLE                               :: offmesh_col(:)
      REAL(KIND=dp)                                      :: cutoff_squared

      ALLOCATE (offmesh_col(SIZE(sigma_k, 2)))
      n_off = 0
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(k_targets, mesh_slot, sigma_k, sigma_mesh) PRIVATE(i_col, native_iq)
      DO i_col = 1, SIZE(sigma_k, 2)
         native_iq = mesh_slot(k_targets(i_col))
         IF (native_iq > 0) sigma_k(:, i_col) = sigma_mesh(:, 1, native_iq)
      END DO
      !$OMP END PARALLEL DO
      DO i_col = 1, SIZE(sigma_k, 2)
         IF (mesh_slot(k_targets(i_col)) > 0) CYCLE
         n_off = n_off + 1
         offmesh_col(n_off) = i_col
      END DO
      IF (n_off == 0) RETURN
      CPASSERT(PRESENT(sigma_R))

      cutoff_squared = -1.0_dp
      IF (apply_cutoff .AND. bs_env%ri_rs%cutoff_radius_v_w > 0.0_dp) THEN
         cutoff_squared = bs_env%ri_rs%cutoff_radius_v_w**2
      END IF
      CALL ll_images_at_k_points(fft, sigma_R, bs_env%kpoints_scf_desymm%nkp_grid, &
                                 plan%first_image, plan%last_image, plan%image_weights, &
                                 bs_env%kpoints_DOS%xkp(:, k_targets(offmesh_col(1:n_off))), &
                                 sigma_k, offmesh_col(1:n_off), bs_env%hmat, cutoff_squared)
      DEALLOCATE (offmesh_col)
   END SUBROUTINE band_self_energy

! **************************************************************************************************
!> \brief k points for which G_ll′(-k,iτ) = G_ll′(k,iτ)* can be used
!>        (G_ll_minus_k_from_conjugate_G_ll_k) in spin-restricted G₀W₀. G is built from
!>        scalar Kohn-Sham states even when spin-orbit coupling is added after GW.
!>        The band selection in band_weights_of_greens_function must be insensitive to
!>        numerical noise in ε_nk at every time point. Occupied and empty bands must not be degenerate.
!>        Eigenvalue updates in evGW₀ may give k and -k different weights.
!> \param bs_env eigenvalues ε_nk of G, Fermi level and time grid
!> \return .TRUE. for the k points whose band weights are fixed by ε_nk, indexed (k)
! **************************************************************************************************
   FUNCTION band_weights_follow_eigenvalues(bs_env) RESULT(weights_follow_eigenvalues)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      LOGICAL :: weights_follow_eigenvalues(bs_env%nkp_scf_desymm)

      INTEGER                                            :: first_empty, i_time, ik, last_occupied
      REAL(KIND=dp)                                      :: energy_tolerance, tau

      weights_follow_eigenvalues(:) = .FALSE.
      IF (bs_env%gw_flavour == G0W0 .AND. bs_env%n_spin == 1) THEN
         ASSOCIATE (energies => bs_env%gwkp_env%eigenvalues_G(:, :, 1))
            CALL occupied_and_empty_band_range(bs_env, energies, 1, last_occupied, first_empty)
            DO ik = 1, bs_env%nkp_scf_desymm
               energy_tolerance = 1024.0_dp*EPSILON(1.0_dp)* &
                                  MAX(1.0_dp, MAXVAL(ABS(energies(:, ik))))
               IF (last_occupied > 0 .AND. last_occupied < first_empty .AND. &
                   first_empty <= bs_env%n_ao) THEN
                  ! A projector cannot select part of a degenerate eigenspace.
                  IF (energies(first_empty, ik) - energies(last_occupied, ik) <= &
                      2.0_dp*energy_tolerance) CYCLE
               END IF
               ! a band whose weight changes between ε - tolerance and ε + tolerance
               DO i_time = 1, bs_env%num_time_freq_points
                  tau = ABS(bs_env%time_frequency_grid%imaginary_time(i_time))
                  IF (ANY((greens_function_half_exponent(bs_env, energies(:, ik) - energy_tolerance - bs_env%e_fermi(1), &
                                                         tau) < stabilize_exp) .NEQV. &
                          (greens_function_half_exponent(bs_env, energies(:, ik) + energy_tolerance - bs_env%e_fermi(1), &
                                                         tau) < stabilize_exp)) .OR. &
                      ANY((greens_function_half_exponent(bs_env, bs_env%e_fermi(1) - energies(:, ik) - energy_tolerance, &
                                                         tau) < stabilize_exp) .NEQV. &
                          (greens_function_half_exponent(bs_env, bs_env%e_fermi(1) - energies(:, ik) + energy_tolerance, &
                                                         tau) < stabilize_exp))) EXIT
               END DO
               IF (i_time <= bs_env%num_time_freq_points) CYCLE
               weights_follow_eigenvalues(ik) = .TRUE.
            END DO
         END ASSOCIATE
      END IF

   END FUNCTION band_weights_follow_eigenvalues

! **************************************************************************************************
!> \brief Cosine transform of one q block between imaginary time and frequency,
!>        X_PQ(q,j) = Σ_i T_ji Y_PQ(q,i), as one GEMM over all (P,Q).
!> \param block Y on input, X on output
!> \param transform T, the real minimax cosine transform in either direction
! **************************************************************************************************
   SUBROUTINE cosine_transform_ri_q(block, transform)
      TYPE(ri_matrix_of_q_type), INTENT(INOUT)           :: block
      REAL(KIND=dp), INTENT(IN)                          :: transform(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cosine_transform_ri_q'

      INTEGER                                            :: handle, n_elements
      REAL(KIND=dp), ALLOCATABLE                         :: values(:, :, :)

      CALL timeset(routineN, handle)

      ! T is real, so it transforms the real and imaginary parts in the real storage separately.
      CPASSERT(SIZE(transform, 2) == SIZE(block%values, 3))
      n_elements = SIZE(block%values, 1)*SIZE(block%values, 2)
      ALLOCATE (values(SIZE(block%values, 1), SIZE(block%values, 2), SIZE(transform, 1)))
      CALL dgemm('N', 'T', n_elements, SIZE(transform, 1), SIZE(transform, 2), 1.0_dp, block%values, &
                 n_elements, transform, SIZE(transform, 1), 0.0_dp, values, n_elements)
      CALL MOVE_ALLOC(values, block%values)

      CALL timestop(handle)

   END SUBROUTINE cosine_transform_ri_q

! **************************************************************************************************
!> \brief Count live real elements across independently allocated q blocks.
!> \param blocks ...
!> \return ...
! **************************************************************************************************
   FUNCTION ri_q_storage_elements(blocks) RESULT(nelements)
      TYPE(ri_matrix_of_q_type), INTENT(IN)              :: blocks(:)
      INTEGER(KIND=int_8)                                :: nelements

      INTEGER                                            :: iq

      nelements = 0_int_8
      DO iq = 1, SIZE(blocks)
         IF (ALLOCATED(blocks(iq)%values)) THEN
            nelements = nelements + SIZE(blocks(iq)%values, KIND=int_8)
         END IF
      END DO
   END FUNCTION ri_q_storage_elements

! **************************************************************************************************
!> \brief ...
!> \param distributed ...
!> \param owner_matrix ...
!> \param group_env ...
!> \param root ...
!> \param n ...
! **************************************************************************************************
   SUBROUTINE set_owner_matrix(distributed, owner_matrix, group_env, root, n)
      TYPE(cp_cfm_type), INTENT(IN)                      :: distributed
      COMPLEX(KIND=dp), INTENT(IN)                       :: owner_matrix(:, :)
      TYPE(mp_para_env_type), INTENT(INOUT)              :: group_env
      INTEGER, INTENT(IN)                                :: root, n

      COMPLEX(KIND=dp), ALLOCATABLE                      :: column_block(:, :)
      INTEGER                                            :: first, width

      IF (group_env%mepos == root) THEN
         CPASSERT(ALL(SHAPE(owner_matrix) == [n, n]))
      END IF
      ALLOCATE (column_block(n, column_block_cols))
      DO first = 1, n, column_block_cols
         width = MIN(column_block_cols, n - first + 1)
         IF (group_env%mepos == root) column_block(:, 1:width) = owner_matrix(:, first:first + width - 1)
         CALL group_env%bcast(column_block(:, 1:width), root)
         CALL cp_cfm_set_submatrix(distributed, column_block(:, 1:width), &
                                   start_row=1, start_col=first)
      END DO
      DEALLOCATE (column_block)
   END SUBROUTINE set_owner_matrix

! **************************************************************************************************
!> \brief ...
!> \param distributed ...
!> \param owner_matrix ...
!> \param group_env ...
!> \param root ...
!> \param n ...
! **************************************************************************************************
   SUBROUTINE get_owner_matrix(distributed, owner_matrix, group_env, root, n)
      TYPE(cp_cfm_type), INTENT(IN)                      :: distributed
      COMPLEX(KIND=dp), INTENT(OUT)                      :: owner_matrix(:, :)
      TYPE(mp_para_env_type), INTENT(INOUT)              :: group_env
      INTEGER, INTENT(IN)                                :: root, n

      COMPLEX(KIND=dp), ALLOCATABLE                      :: column_block(:, :)
      INTEGER                                            :: first, width

      IF (group_env%mepos == root) THEN
         CPASSERT(ALL(SHAPE(owner_matrix) == [n, n]))
      END IF
      ALLOCATE (column_block(n, column_block_cols))
      DO first = 1, n, column_block_cols
         width = MIN(column_block_cols, n - first + 1)
         CALL cp_cfm_get_submatrix(distributed, column_block(:, 1:width), &
                                   start_row=1, start_col=first)
         IF (group_env%mepos == root) owner_matrix(:, first:first + width - 1) = column_block(:, 1:width)
      END DO
      DEALLOCATE (column_block)
   END SUBROUTINE get_owner_matrix

! **************************************************************************************************
!> \brief Partition MPI ranks into balanced contiguous q groups.
!> \param para_env ...
!> \param n_qgroups ...
!> \param my_qgroup ...
!> \param q_roots ...
! **************************************************************************************************
   SUBROUTINE grouped_w_partition(para_env, n_qgroups, my_qgroup, q_roots)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: n_qgroups
      INTEGER, INTENT(OUT)                               :: my_qgroup
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: q_roots(:)

      INTEGER                                            :: i_first, i_group, i_last

      CPASSERT(n_qgroups > 0 .AND. n_qgroups <= para_env%num_pe)
      ALLOCATE (q_roots(n_qgroups))
      DO i_group = 0, n_qgroups - 1
         i_first = (para_env%num_pe*i_group)/n_qgroups
         i_last = (para_env%num_pe*(i_group + 1))/n_qgroups - 1
         q_roots(i_group + 1) = i_first
         IF (para_env%mepos >= i_first .AND. para_env%mepos <= i_last) my_qgroup = i_group
      END DO

   END SUBROUTINE grouped_w_partition

! **************************************************************************************************
!> \brief ...
!> \param matrices ...
!> \param blacs ...
!> \param matrix_struct ...
!> \param group_env ...
!> \param n ...
!> Construct block-cyclic matrices on the MPI ranks assigned to a q group.
! **************************************************************************************************
   SUBROUTINE grouped_w_create(matrices, blacs, matrix_struct, group_env, n)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrices(n_w_matrices)
      TYPE(cp_blacs_env_type), POINTER                   :: blacs
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(mp_para_env_type), INTENT(INOUT), TARGET      :: group_env
      INTEGER, INTENT(IN)                                :: n

      CPASSERT(n > 0)
      CALL cp_blacs_env_create(blacs, group_env)
      CALL cp_fm_struct_create(matrix_struct, context=blacs, &
                               nrow_global=n, ncol_global=n)
      CALL cp_cfm_create(matrices(w_chi), matrix_struct)
      CALL cp_cfm_create(matrices(w_metric), matrix_struct)
      CALL cp_cfm_create(matrices(w_tmp), matrix_struct)
      CALL cp_cfm_create(matrices(w_dielectric), matrix_struct)
      CALL cp_cfm_create(matrices(w_output), matrix_struct)
   END SUBROUTINE grouped_w_create

! **************************************************************************************************
!> \brief ...
!> \param world ...
!> \param n ...
!> \param source_rank ...
!> \param destination_rank ...
!> \param source ...
!> \param destination ...
!> Transfer a matrix between world owners without a full-size communication buffer.
! **************************************************************************************************
   SUBROUTINE grouped_w_copy_matrix(world, n, source_rank, destination_rank, source, destination)
      TYPE(mp_para_env_type), INTENT(INOUT)              :: world
      INTEGER, INTENT(IN)                                :: n, source_rank, destination_rank
      COMPLEX(KIND=dp), INTENT(IN)                       :: source(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: destination(:, :)

      INTEGER                                            :: first, last, sender, tag

      IF (source_rank == destination_rank) THEN
         IF (world%mepos == source_rank) destination = source
         RETURN
      END IF
      DO first = 1, n, column_block_cols
         last = MIN(first + column_block_cols - 1, n)
         IF (world%mepos == source_rank) THEN
            CALL world%send(source(:, first:last), destination_rank, 0)
         ELSE IF (world%mepos == destination_rank) THEN
            sender = source_rank
            tag = 0
            CALL world%recv(destination(:, first:last), sender, tag)
         END IF
      END DO
   END SUBROUTINE grouped_w_copy_matrix

! **************************************************************************************************
!> \brief Evaluate screened W with a distributed positive-definite dielectric inverse.
!> For ε=I+BᴴχB (GW: after the positive χ filter), Cholesky gives ε⁻¹.
!> Reuse K=M^-1 V^1/2 to form W=K(ε^-1-I)Kᴴ.
!> The Cholesky factor ε = UᴴU also gives the RPA integrand Tr[ln ε - ε + I] = Σ_P [2 ln U_PP - ε_PP + 1].
!> \param matrices distributed work matrices of grouped_w_create; w_metric holds K
!> \param group_env ranks of the q group
!> \param n number of RI functions
!> \param root rank in the group that holds χ and receives W
!> \param chi_owner χ_PQ(q,iω) on the root rank
!> \param cutoff eigenvalue threshold of the χ filter (GW only)
!> \param output_owner W on the root rank, only computed with compute_W
!> \param rpa_integrand Tr[ln ε - ε + I] on all ranks of the group
!> \param compute_W W is needed by GW and by the RPA derivatives; the RPA energy needs only the RPA
!>        integrand
!> \param do_gw GW drops the eigenvalues of χ below cutoff
! **************************************************************************************************
   SUBROUTINE grouped_w_solve(matrices, group_env, n, root, chi_owner, cutoff, output_owner, rpa_integrand, &
                              compute_W, do_gw)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrices(n_w_matrices)
      TYPE(mp_para_env_type), INTENT(INOUT)              :: group_env
      INTEGER, INTENT(IN)                                :: n, root
      COMPLEX(KIND=dp), INTENT(IN)                       :: chi_owner(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: cutoff
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: output_owner(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: rpa_integrand
      LOGICAL, INTENT(IN)                                :: compute_W, do_gw

      COMPLEX(KIND=dp), ALLOCATABLE                      :: diag_eps(:), diag_U(:)
      INTEGER                                            :: info

      CPASSERT(root >= 0 .AND. root < group_env%num_pe)
      CALL set_owner_matrix(matrices(w_chi), chi_owner, group_env, root, n)

      ! Match the dense reference: symmetrize before each Hermitian eigensolve.
      CALL cp_cfm_hermitian_part(matrices(w_chi), matrices(w_output))
      ! RPA keeps all eigenvalues: the neutralised χ' of compute_W0 has tiny negative eigenvalues,
      ! and dropping them would make E_c^RPA non-differentiable. ε stays positive definite
      ! (Cholesky check).
      IF (do_gw) CALL cp_cfm_power(matrices(w_chi), exponent=1.0_dp, threshold=cutoff)
      CALL parallel_gemm('C', 'N', n, n, n, z_one, matrices(w_metric), &
                         matrices(w_chi), z_zero, matrices(w_tmp))
      CALL parallel_gemm('N', 'N', n, n, n, z_one, matrices(w_tmp), &
                         matrices(w_metric), z_zero, matrices(w_dielectric))
      CALL cp_cfm_add_on_diag(matrices(w_dielectric), z_one)
      CALL cp_cfm_hermitian_part(matrices(w_dielectric), matrices(w_output))
      ALLOCATE (diag_eps(n), diag_U(n))
      CALL cp_cfm_get_diag(matrices(w_dielectric), diag_eps)
      ! GW: χ is positive semidefinite after the eigenvalue filter, so ε = I + Kᴴ χ K has
      ! λ_min >= 1. RPA: χ is not filtered and may have tiny negative eigenvalues; the factorization
      ! below aborts if ε is not positive definite.
      CALL cp_cfm_cholesky_decompose(matrices(w_dielectric), info_out=info)
      IF (info /= 0) THEN
         CPABORT("Screened dielectric Cholesky factorization failed")
      END IF
      CALL cp_cfm_get_diag(matrices(w_dielectric), diag_U)
      rpa_integrand = SUM(2.0_dp*LOG(REAL(diag_U, dp)) - REAL(diag_eps, dp) + 1.0_dp)
      DEALLOCATE (diag_eps, diag_U)
      IF (.NOT. compute_W) RETURN
      CALL cp_cfm_cholesky_invert(matrices(w_dielectric), info_out=info)
      IF (info /= 0) CPABORT("Screened dielectric Cholesky inversion failed")
      CALL cp_cfm_uplo_to_full(matrices(w_dielectric), matrices(w_output), uplo='U')
      CALL cp_cfm_add_on_diag(matrices(w_dielectric), -z_one)
      ! With K=M^-1 V^1/2 and Hermitian M^-1, W=K(ε^-1-I)Kᴴ.
      ! The existing Cholesky factor removes two matrix products at every later frequency.
      CALL parallel_gemm('N', 'N', n, n, n, z_one, matrices(w_metric), &
                         matrices(w_dielectric), z_zero, matrices(w_tmp))
      CALL parallel_gemm('N', 'C', n, n, n, z_one, matrices(w_tmp), &
                         matrices(w_metric), z_zero, matrices(w_output))
      CALL get_owner_matrix(matrices(w_output), output_owner, group_env, root, n)
   END SUBROUTINE grouped_w_solve

! **************************************************************************************************
!> \brief Release the distributed dielectric workspaces for a q-point group.
!> \param matrices Distributed matrix storage.
!> \param matrix_struct ...
!> \param blacs ...
! **************************************************************************************************
   SUBROUTINE grouped_w_release(matrices, matrix_struct, blacs)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrices(n_w_matrices)
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(cp_blacs_env_type), POINTER                   :: blacs

      CALL cp_cfm_release(matrices(w_chi))
      CALL cp_cfm_release(matrices(w_metric))
      CALL cp_cfm_release(matrices(w_tmp))
      CALL cp_cfm_release(matrices(w_dielectric))
      CALL cp_cfm_release(matrices(w_output))
      CALL cp_fm_struct_release(matrix_struct)
      CALL cp_blacs_env_release(blacs)
   END SUBROUTINE grouped_w_release

! **************************************************************************************************
!> \brief Release all periodic RI-RS work data after the last quasiparticle iteration.
!> \param bs_env Band-structure environment owning the work data.
! **************************************************************************************************
   SUBROUTINE release_gw_work(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'release_gw_work'

      INTEGER                                            :: handle
      TYPE(gwkp_type), POINTER                           :: gwkp_env

      CALL timeset(routineN, handle)

      gwkp_env => bs_env%gwkp_env
      CALL mp_para_env_release(gwkp_env%group_env)
      IF (ALLOCATED(gwkp_env%eigenvalues_G)) DEALLOCATE (gwkp_env%eigenvalues_G)
      ! GW releases the AO images in the Γ-point contraction of W; RPA never contracts them.
      IF (ASSOCIATED(gwkp_env%gamma_corr_d)) CALL dbcsr_deallocate_matrix_set(gwkp_env%gamma_corr_d)
      IF (ASSOCIATED(gwkp_env%gamma_corr_h)) CALL dbcsr_deallocate_matrix_set(gwkp_env%gamma_corr_h)
      IF (ASSOCIATED(gwkp_env%gamma_corr_s)) CALL dbcsr_deallocate_matrix_set(gwkp_env%gamma_corr_s)
      IF (ASSOCIATED(gwkp_env%gamma_corr_index_to_cell)) DEALLOCATE (gwkp_env%gamma_corr_index_to_cell)
      IF (ASSOCIATED(gwkp_env%gamma_corr_cell_to_index)) DEALLOCATE (gwkp_env%gamma_corr_cell_to_index)
      DEALLOCATE (bs_env%gwkp_env)
      NULLIFY (gwkp_env)
      CALL ri_rs_kp_release(bs_env%ri_rs_kp)

      CALL timestop(handle)

   END SUBROUTINE release_gw_work

! **************************************************************************************************
!> \brief Peak per rank of the grid batches, both when choosing time groups and after redistribution.
!> \param bs_env Band-structure settings.
!> \param n_rank Ranks per time group.
!> \param n_batches Batches of whole columns of the packed triangle.
!> \param n_q_local Representative q points stored on the rank.
!> \param n_threads OpenMP threads per rank.
!> \param projection For Σ, the mesh and off-mesh band targets.
!> \param chi_bytes For χ, the peak projection workspace before receiving q matrices.
!> \param max_ll For χ, the largest packed triangle batch across all ranks.
!> \return Workspace in bytes, excluding inputs and results.
! **************************************************************************************************
   FUNCTION grid_workspace_bytes(bs_env, n_rank, n_batches, n_q_local, n_threads, projection, chi_bytes, max_ll) RESULT(peak)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: n_rank, n_batches, n_q_local, n_threads
      TYPE(sigma_projection_type), INTENT(IN), OPTIONAL  :: projection
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: chi_bytes
      INTEGER(KIND=int_8), INTENT(OUT), OPTIONAL         :: max_ll
      REAL(KIND=dp)                                      :: peak

      INTEGER                                            :: first_col, i_batch, k_batch, last_col, &
                                                            n_ao, n_aux, n_grid, n_images, n_jobs, &
                                                            n_k, n_offmesh, ri_block
      INTEGER(KIND=int_8)                                :: ll_before, n_ll, n_ll_total
      REAL(KIND=dp)                                      :: band_bytes, fft_bytes, green_bytes, &
                                                            grid_bytes, matrix_bytes, n_local, &
                                                            pair_bytes, panel_bytes, w_bytes

      n_grid = bs_env%ri_rs%n_grid_points
      n_ll_total = INT(n_grid, int_8)*(n_grid + 1_int_8)/2
      n_k = bs_env%nkp_scf_desymm
      n_aux = bs_env%n_RI
      n_ao = bs_env%n_ao
      ! Packed FFT input, stencil and image geometry. Allow for the last unpaired real field.
      pair_bytes = (real_bytes + int_1_size)*REAL(n_k, dp) + 3*real_bytes + 3*int_1_size + &
                   (3*STORAGE_SIZE(0) + STORAGE_SIZE(.TRUE.))/8
      fft_bytes = library_bytes + MAX(REAL(X_ll_fft_batch_bytes, dp), 3*complex_bytes*REAL(n_k, dp)) + &
                  real_bytes*REAL(n_k, dp)
      panel_bytes = complex_bytes*REAL(n_grid, dp)*REAL(MIN(n_grid, ll_batch_cols), dp)
      IF (PRESENT(projection)) THEN
         n_jobs = SUM(projection%counts)
         n_offmesh = COUNT(projection%mesh_index == 0)
         n_images = PRODUCT(bs_env%kpoints_scf_desymm%nkp_grid + 2)
         ri_block = MAX(ri_columns_per_batch, (n_aux + n_threads - 1)/n_threads)
         ! G(k) doubles as the receive buffer alongside W(R) or V(R) and optional Σ(R).
         pair_bytes = pair_bytes + (complex_bytes + real_bytes)*REAL(n_k, dp)
         IF (ALLOCATED(projection%image_weights)) pair_bytes = pair_bytes + real_bytes*REAL(n_k, dp)
      ELSE
         CPASSERT(PRESENT(chi_bytes) .AND. PRESENT(max_ll))
         n_jobs = COUNT(bs_env%ri_rs_kp%local_index_of_q > 0)
         chi_bytes = 0.0_dp
         max_ll = 0_int_8
      END IF
      peak = 0.0_dp
      DO i_batch = 1, n_batches
         ! A shorter batch can fit more k points into a single exchange.
         CALL ll_batch_range(n_ll_total, i_batch, n_batches, first_col, last_col, ll_before, n_ll)
         n_local = REAL((n_ll + n_rank - 1)/n_rank, dp)
         grid_bytes = pair_bytes*n_local + fft_bytes
         k_batch = columns_per_mpi_batch(n_ll, n_k, n_rank)
         matrix_bytes = complex_bytes*REAL(n_ll, dp)
         ! G and W use separate send buffers and per-thread panels in successive calls.
         green_bytes = panel_bytes*REAL(n_threads, dp) + &
                       complex_bytes*REAL(n_grid, dp)*REAL(n_ao, dp)*REAL(MIN(k_batch, n_threads), dp) + &
                       real_bytes*REAL(n_ao, dp)*REAL((n_k + n_rank - 1)/n_rank, dp)
         IF (n_rank > 1) green_bytes = green_bytes + matrix_bytes*REAL(k_batch, dp)
         IF (PRESENT(projection)) THEN
            w_bytes = panel_bytes*REAL(n_threads, dp) + complex_bytes*REAL(n_threads, dp)*REAL(n_aux, dp)*REAL(ri_block, dp) + &
                      REAL(MIN(n_q_local, k_batch), dp)*(matrix_bytes + &
                                                         complex_bytes*REAL(last_col - first_col + 1, dp)*REAL(n_aux, dp))
            band_bytes = projection_workspace_bytes(n_grid, n_ll, n_rank, bs_env%nkp_bs_and_DOS, &
                                                    n_jobs, n_offmesh, n_images, n_ao, n_threads)
            peak = MAX(peak, grid_bytes + MAX(green_bytes, w_bytes, band_bytes))
         ELSE
            ! G(k) is released before the compact χ(q) grid and one receive matrix are allocated.
            peak = MAX(peak, grid_bytes + green_bytes + complex_bytes*n_local*REAL(n_k, dp))
            max_ll = MAX(max_ll, n_ll)
            chi_bytes = MAX(chi_bytes, grid_bytes + panel_bytes + complex_bytes* &
                            (n_local*REAL(n_jobs, dp) + REAL(last_col - first_col + 1 + n_aux, dp)*REAL(n_aux, dp)))
         END IF
      END DO
      ! With one rank the projection reads the FFT output in place.
      IF (.NOT. PRESENT(projection)) peak = MAX(peak, chi_bytes + MERGE(complex_bytes*REAL(max_ll, dp), 0.0_dp, n_rank > 1))
   END FUNCTION grid_workspace_bytes

! **************************************************************************************************
!> \brief Fewest batches of grid columns of the packed (r_l, r_l') triangle for Σx or Σc whose (r_l,
!>        r_l')
!>        arrays and exchange buffers fit into the free memory per rank. Each batch holds at least
!>        one full column, so at most (n_grid+1)/2 batches are formed; if these do not fit either,
!>        a warning is printed.
!> \param bs_env ...
!> \param gwkp_env stored q points and band projection
!> \param env ranks that share the (r_l, r_l')
!> \param quantity Σˣ or Σ_c(iτ), for the output
!> \param min_batches Batches selected together with the time groups for Σc.
!> \return number of batches
! **************************************************************************************************
   FUNCTION self_energy_ll_batches(bs_env, gwkp_env, env, quantity, min_batches) RESULT(n_batches)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(IN)                        :: gwkp_env
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      CHARACTER(LEN=*), INTENT(IN)                       :: quantity
      INTEGER, INTENT(IN), OPTIONAL                      :: min_batches
      INTEGER                                            :: n_batches

      INTEGER                                            :: max_batches, n_threads, previous_batches
      REAL(KIND=dp)                                      :: available_GB, budget, peak, &
                                                            previous_peak, stage_budget

      n_threads = 1
!$    n_threads = omp_get_max_threads()
      CALL mp_mem_avail_per_rank_GB(bs_env%para_env, available_GB)
      budget = budget_after_reserve(available_GB)
      ! The available memory already excludes the time-group inputs. As for χ, allow the
      ! single-stage share if the entire workspace fits, including the library reserve.
      stage_budget = MAX(budget, stage_memory_share*available_GB*bytes_per_GB)
      max_batches = MAX(1, (bs_env%ri_rs%n_grid_points + 1)/2)
      n_batches = 1
      IF (PRESENT(min_batches)) n_batches = min_batches
      previous_peak = HUGE(0.0_dp)
      DO
         peak = grid_workspace_bytes(bs_env, env%num_pe, n_batches, SIZE(bs_env%ri_rs_kp%Z_lP_q, 3), &
                                     n_threads, gwkp_env%sigma_projection)
         CALL bs_env%para_env%max(peak)
         IF (peak <= stage_budget .OR. n_batches == max_batches) EXIT
         ! More batches only repeat the per-batch work once the memory left is not held by the (r_l,
         ! r_l').
         IF (previous_peak - peak < 0.01_dp*budget) THEN
            n_batches = previous_batches
            peak = previous_peak
            EXIT
         END IF
         previous_peak = peak
         previous_batches = n_batches
         n_batches = MIN(max_batches, 2*n_batches)
      END DO
      IF (peak > stage_budget) THEN
         CPWARN("GW "//quantity//": estimated memory exceeds the available memory")
      END IF
      IF (bs_env%unit_nr > 0 .AND. n_batches > 1) THEN
         WRITE (bs_env%unit_nr, '(T2,A,T71,I10)') 'GW '//quantity//": batches of grid columns of the (r_l, r_l')", n_batches
      END IF
   END FUNCTION self_energy_ll_batches

! **************************************************************************************************
!> \brief Adds the frequency term j of the adjoints of K(q) = M⁻¹ V M⁻¹ and of the direct M(q)
!>        dependence of the neutralised χ' = χ + L0 e eᴴ - e Xᴴ - X eᴴ, e = M D c/|c|, X = M D a,
!>        a = M(0)⁻¹ X0, with the Bloch phases D_PP(q) = exp(i q.τ_A(P)) of the atoms. With the
!>        integrand c_j [ln det(I + χ' K) - Tr(χ' K)] and A = dE_c/dχ' = c_j [K (I + χ' K)⁻¹ - K]
!>        (W_PQ_tau, without 1/N_k), dE_c/dK = -χ'(A + c_j K)χ' and, for the e and X of this q,
!>        Tr[Γ dM] with Γ = Dc uᴴ + u (Dc)ᴴ - Da (A e)ᴴ - (A e) (Da)ᴴ, u = A (L0 e - X).
!>        On the owner of q = 0, χ_PQ(0,iω_j) is kept. The phases depend on the atom positions:
!>        with dD_PP = i q.dτ_A(P) D_PP,
!>        Tr[A dχ'] = Σ_P q.dτ_A(P) 2 Im[(Dc)_P* (M u)_P - (Da)_P* (M A e)_P],
!>        accumulated for both q and -q in leak_bloch_phase_gradient as the derivative with respect
!>        to the fractional atom coordinates. dE_c/dK is accumulated in the eigenbasis of
!>        M(q) = U λ Uᴴ, where K = f(λ) Uᴴ V U f(λ) with the regularized inverse eigenvalues f(λ).
!> \param bs_env q mesh, frequency weights w_j (c_j = w_j/(8π)), regularization of M
!> \param gwkp_env chi_q_frequency of the owned q; gamma_K, gamma_metric updated
!> \param ikp q index, owned by this rank
!> \param j_w frequency index
!> \param A_j A_PQ(q,iω_j) of compute_W0, including c_j, without 1/N_k
! **************************************************************************************************
   SUBROUTINE accumulate_metric_coulomb_adjoint(bs_env, gwkp_env, ikp, j_w, A_j)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gwkp_type), INTENT(INOUT)                     :: gwkp_env
      INTEGER, INTENT(IN)                                :: ikp, j_w
      COMPLEX(KIND=dp), INTENT(IN)                       :: A_j(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: A_e(:), a_q(:), c_q(:), chi(:, :), &
                                                            M_A_e(:), M_u(:), &
                                                            partial_product(:, :), &
                                                            screened_coulomb(:, :), u_vector(:)
      INTEGER                                            :: i, i_RI, ikp_local, j, n_RI
      LOGICAL                                            :: neutralised
      REAL(KIND=dp)                                      :: q_multiplicity, weight
      REAL(KIND=dp), ALLOCATABLE                         :: f_lambda(:)

      ! with core functions, compute_W0 does not neutralise χ
      neutralised = .NOT. ALLOCATED(bs_env%valence_aos)
      n_RI = bs_env%n_RI
      ikp_local = bs_env%ri_rs_kp%local_index_of_q(ikp)
      q_multiplicity = MERGE(1.0_dp, 2.0_dp, bs_env%ri_rs_kp%index_of_minus_q(ikp) == ikp)
      weight = bs_env%time_frequency_grid%frequency_weights(j_w)/(8.0_dp*pi)
      ALLOCATE (chi(n_RI, n_RI), screened_coulomb(n_RI, n_RI), partial_product(n_RI, n_RI), &
                u_vector(n_RI), A_e(n_RI), &
                f_lambda(n_RI), a_q(n_RI), c_q(n_RI), M_u(n_RI), M_A_e(n_RI))
      CALL hermitian_columns_from_real(gwkp_env%chi_q_frequency(ikp_local)%values(:, :, j_w), 1, &
                                       n_RI, chi)
      IF (ikp == bs_env%ri_rs_kp%iq_zero .AND. neutralised) THEN
         IF (.NOT. ALLOCATED(gwkp_env%chi_zero)) THEN
            ALLOCATE (gwkp_env%chi_zero(n_RI, n_RI, bs_env%num_time_freq_points))
         END IF
         gwkp_env%chi_zero(:, :, j_w) = chi
      END IF
      ASSOCIATE (e => gwkp_env%leak_e(:, ikp_local), X => gwkp_env%leak_x(:, j_w, ikp_local), &
                 a => gwkp_env%leak_x_coefficients(:, j_w))
         IF (neutralised) CALL neutralise_fitted_ll_charge(gwkp_env%leak_l0(j_w), e, X, chi)
         chi(:, :) = 0.5_dp*(chi + CONJG(TRANSPOSE(chi)))
         ASSOCIATE (U => bs_env%ri_rs_kp%metric_vectors(:, :, ikp_local), &
                    V => bs_env%ri_rs_kp%coulomb_in_metric_eigenbasis_q(:, :, ikp_local))
            f_lambda(:) = regularized_inverse_eigenvalues( &
                          bs_env%ri_rs_kp%metric_eigenvalues(:, ikp_local), bs_env%regularization_RI)
            ! χ' and A + c_j K in the eigenbasis of M, then dE_c/dK -= χ' (A + c_j K) χ'
            CALL zgemm('N', 'N', n_RI, n_RI, n_RI, z_one, chi, n_RI, U, n_RI, z_zero, &
                       partial_product, n_RI)
            CALL zgemm('C', 'N', n_RI, n_RI, n_RI, z_one, U, n_RI, partial_product, n_RI, z_zero, &
                       chi, n_RI)
            CALL zgemm('N', 'N', n_RI, n_RI, n_RI, z_one, A_j, n_RI, U, n_RI, z_zero, &
                       partial_product, n_RI)
            CALL zgemm('C', 'N', n_RI, n_RI, n_RI, z_one, U, n_RI, partial_product, n_RI, z_zero, &
                       screened_coulomb, n_RI)
            DO j = 1, n_RI
               DO i = 1, n_RI
                  screened_coulomb(i, j) = screened_coulomb(i, j) + &
                                           weight*f_lambda(i)*V(i, j)*f_lambda(j)
               END DO
            END DO
            CALL zgemm('N', 'N', n_RI, n_RI, n_RI, z_one, screened_coulomb, n_RI, chi, n_RI, &
                       z_zero, partial_product, n_RI)
            CALL zgemm('N', 'N', n_RI, n_RI, n_RI, -z_one, chi, n_RI, partial_product, n_RI, &
                       z_one, &
                       gwkp_env%gamma_K(:, :, ikp_local), n_RI)
         END ASSOCIATE
         ! dE_c/dM through the neutralisation vectors e(q), X(q) and their Bloch phases
         IF (neutralised) THEN
            A_e(:) = MATMUL(A_j, e)
            ! u = A (L0 e - X) of the header
            u_vector(:) = MATMUL(A_j, gwkp_env%leak_l0(j_w)*e - X)
            c_q(:) = gwkp_env%leak_bloch_phases(:, ikp_local)*gwkp_env%leak_charge_direction
            a_q(:) = gwkp_env%leak_bloch_phases(:, ikp_local)*a
            CALL zgerc(n_RI, n_RI, z_one, c_q, 1, u_vector, 1, &
                       gwkp_env%gamma_metric(:, :, ikp_local), n_RI)
            CALL zgerc(n_RI, n_RI, z_one, u_vector, 1, c_q, 1, &
                       gwkp_env%gamma_metric(:, :, ikp_local), n_RI)
            CALL zgerc(n_RI, n_RI, -z_one, a_q, 1, A_e, 1, gwkp_env%gamma_metric(:, :, ikp_local), &
                       n_RI)
            CALL zgerc(n_RI, n_RI, -z_one, A_e, 1, a_q, 1, gwkp_env%gamma_metric(:, :, ikp_local), &
                       n_RI)
            ASSOCIATE (vectors => bs_env%ri_rs_kp%metric_vectors(:, :, ikp_local), &
                       lambda => bs_env%ri_rs_kp%metric_eigenvalues(:, ikp_local))
               M_u(:) = MATMUL(vectors, lambda*MATMUL(CONJG(TRANSPOSE(vectors)), u_vector))
               M_A_e(:) = MATMUL(vectors, lambda*MATMUL(CONJG(TRANSPOSE(vectors)), A_e))
            END ASSOCIATE
            DO i_RI = 1, n_RI
               ASSOCIATE (gradient => &
                          gwkp_env%leak_bloch_phase_gradient(:, gwkp_env%ri_function_atom(i_RI)))
                  gradient(:) = gradient + &
                                q_multiplicity*twopi*bs_env%kpoints_chi_eps_W%xkp(1:3, ikp)*2.0_dp* &
                                AIMAG(CONJG(c_q(i_RI))*M_u(i_RI) - CONJG(a_q(i_RI))*M_A_e(i_RI))
               END ASSOCIATE
            END DO
         END IF
      END ASSOCIATE
      DEALLOCATE (chi, screened_coulomb, partial_product, u_vector, A_e, f_lambda, a_q, c_q, M_u, &
                  M_A_e)

   END SUBROUTINE accumulate_metric_coulomb_adjoint

END MODULE gw_ri_rs_kp_utils
