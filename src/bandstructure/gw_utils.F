!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief
!> \par History
!>      01.2026 Maximilian Graml: add more bounds to exploit sparsity in 3c integrals, fixes
!> \author Jan Wilhelm
!> \date 07.2023
! **************************************************************************************************
MODULE gw_utils
   USE admm_types,                      ONLY: admm_type
   USE ai_onecenter,                    ONLY: sg_overlap
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE auto_ri_basis_optimization,      ONLY: create_auto_ri_reference_pool,&
                                              generate_auto_ri_basis
   USE auto_ri_types,                   ONLY: print_auto_ri_input,&
                                              read_auto_ri_input
   USE basis_set_types,                 ONLY: allocate_gto_basis_set,&
                                              gto_basis_set_p_type,&
                                              gto_basis_set_type,&
                                              init_cphi_and_sphi
   USE bibliography,                    ONLY: Fei2021,&
                                              Graml2024,&
                                              cite_reference
   USE cell_types,                      ONLY: cell_type,&
                                              get_cell,&
                                              pbc,&
                                              scaled_to_real
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_type
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_gemm
   USE cp_cfm_diag,                     ONLY: cp_cfm_power
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_release,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_copy, dbcsr_create, dbcsr_distribution_release, dbcsr_distribution_type, &
        dbcsr_p_type, dbcsr_release, dbcsr_set, dbcsr_type, dbcsr_type_no_symmetry, &
        dbcsr_type_symmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              cp_dbcsr_dist2d_to_dist,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_files,                        ONLY: close_file,&
                                              open_file
   USE cp_fm_basic_linalg,              ONLY: cp_fm_scale_and_add
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_retain,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_generate_filename,&
                                              cp_print_key_should_output
   USE dbt_api,                         ONLY: &
        dbt_clear, dbt_create, dbt_destroy, dbt_filter, dbt_iterator_blocks_left, &
        dbt_iterator_next_block, dbt_iterator_start, dbt_iterator_stop, dbt_iterator_type, &
        dbt_mp_environ_pgrid, dbt_pgrid_create, dbt_pgrid_destroy, dbt_pgrid_type, dbt_type
   USE distribution_2d_types,           ONLY: distribution_2d_type
   USE gw_gamma_q0_corr,                ONLY: q0_corr_ao_form_factors,&
                                              q0_corr_ao_head_wanted,&
                                              q0_corr_commutator_matrices
   USE gw_gamma_q0_corr_types,          ONLY: q0_corr_type
   USE gw_ri_rs_Gamma_q0_corr_kernels,  ONLY: q0_corr_slab_axes
   USE gw_ri_rs_kp_q0_corr,             ONLY: prepare_ri_rs_gamma_correction
   USE gw_utils_compute_V_and_W,        ONLY: get_V_tr_R,&
                                              restart_file_name,&
                                              restart_matrix_name
   USE gw_utils_fm,                     ONLY: fm_invert,&
                                              fm_regularized_metric_inverse
   USE gw_utils_nevanlinna,             ONLY: &
        gw_qp_summary_type, nevanlinna_create_windows, nevanlinna_prepare_window_grid, &
        nevanlinna_qp_maxz_radius, nevanlinna_qp_newton_max_step, nevanlinna_qp_wide_above, &
        nevanlinna_qp_wide_below, nevanlinna_rcond_weights, nevanlinna_sigma_fit_scale, &
        nevanlinna_type, nevanlinna_window_freq_max, nevanlinna_window_freq_min, &
        nevanlinna_window_grid_type, nevanlinna_window_min_points, nevanlinna_window_spread
   USE hfx_ri_rs_gamma,                 ONLY: hfx_ri_rs_gamma_release_kept_panels
   USE hfx_types,                       ONLY: hfx_type
   USE input_constants,                 ONLY: &
        G0W0, cohsex_qp_update, do_potential_coulomb, do_potential_id, do_potential_short, &
        do_potential_truncated, evGW0, gw_ac_nevanlinna, gw_ac_pade, ri_rpa_g0w0_crossing_newton, &
        ri_rs_Gamma, ri_rs_Gamma_static_cohsex, ri_rs_kp, ri_rs_non_periodic, &
        ri_rs_non_periodic_static_cohsex, rtp_bse_kernel_ri_ao, rtp_method_bse, &
        rtp_method_bse_linearized, smear_fermi_dirac, tensor_Gamma, tensor_Gamma_static_cohsex, &
        tensor_kp, xc_none
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get,&
                                              section_vals_val_set
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: default_path_length,&
                                              default_string_length,&
                                              dp,&
                                              int_8
   USE kpoint_k_r_trafo_simple,         ONLY: rs_to_kp
   USE kpoint_methods,                  ONLY: kpoint_init_cell_index
   USE kpoint_transform,                ONLY: rskp_prepared_transform_type,&
                                              rskp_transform,&
                                              rskp_transform_evaluate,&
                                              rskp_transform_release
   USE kpoint_types,                    ONLY: kpoint_create,&
                                              kpoint_release,&
                                              kpoint_type
   USE machine,                         ONLY: m_flush,&
                                              m_walltime
   USE mathconstants,                   ONLY: pi,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: gcd,&
                                              get_pseudo_inverse_diag
   USE message_passing,                 ONLY: mp_cart_type,&
                                              mp_mem_avail_per_rank_GB,&
                                              mp_mem_used_per_rank_GB,&
                                              mp_para_env_type
   USE mp2_gpw,                         ONLY: create_mat_munu
   USE mp2_ri_2c,                       ONLY: trunc_coulomb_for_exchange
   USE parallel_gemm_api,               ONLY: contract_ABA_diag
   USE particle_methods,                ONLY: get_particle_set
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: angstrom,&
                                              evolt,&
                                              kelvin
   USE post_scf_bandstructure_types,    ONLY: Sigma_c_freq_zero_name,&
                                              Sigma_n_name,&
                                              Sigma_p_name,&
                                              Sigma_x_name,&
                                              W_time_name,&
                                              chi_name,&
                                              post_scf_bandstructure_type
   USE post_scf_bandstructure_utils,    ONLY: G_occ_vir_column_factors,&
                                              compute_xkp,&
                                              gw_flavour_label,&
                                              prepare_bandstructure_transform,&
                                              states_below_chemical_potential
   USE qs_energy_types,                 ONLY: qs_energy_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_env_part_release,&
                                              qs_environment_type
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_ks_methods,                   ONLY: qs_ks_build_kohn_sham_matrix
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type,&
                                              release_neighbor_list_sets
   USE qs_rho_methods,                  ONLY: qs_rho_update_rho
   USE qs_rho_types,                    ONLY: qs_rho_type
   USE qs_tensors,                      ONLY: build_2c_integrals,&
                                              build_2c_neighbor_lists,&
                                              build_3c_integrals,&
                                              build_3c_neighbor_lists,&
                                              get_tensor_occupancy,&
                                              neighbor_list_3c_destroy
   USE qs_tensors_types,                ONLY: create_2c_tensor,&
                                              create_3c_tensor,&
                                              distribution_3d_create,&
                                              distribution_3d_type,&
                                              neighbor_list_3c_type
   USE ri_rs_api,                       ONLY: build_3c_integral_block,&
                                              local_complex_power,&
                                              min_screening_exponent,&
                                              read_ri_rs_input,&
                                              ri_2c_matrix_gamma,&
                                              ri_rs_set_basis_and_parallel_environment,&
                                              set_ri_rs_gamma_ri_metric,&
                                              set_ri_rs_kp_defaults
   USE rpa_gw,                          ONLY: continuation_pade
   USE rpa_gw_im_time_util,             ONLY: build_ao_propagator
   USE scf_control_types,               ONLY: scf_control_type
   USE smearing_utils,                  ONLY: Smearkp
   USE time_frequency_grids,            ONLY: build_finite_temperature_minimax_grid,&
                                              build_finite_temperature_sigma_grid,&
                                              build_minimax_time_frequency_grid,&
                                              minimax_energy_range_kept_in_input,&
                                              time_frequency_grid_release,&
                                              time_frequency_grid_type,&
                                              transform_time_to_frequency
   USE util,                            ONLY: sort
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   PUBLIC :: create_and_init_bs_env_for_gw, &
             de_init_bs_env, &
             qp_energies_at_k, &
             add_R, &
             is_cell_in_index_to_cell, &
             G_occ_vir

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_utils'

   ! relative eigenvalue cut x_c of the RI metric in the Γ-point correction: drops λ < x_c λ_max
   REAL(KIND=dp), PARAMETER, PRIVATE :: metric_cut_q0_correction = 1.0E-4_dp

   ! grid points per order of magnitude of the energy range: numerically stable weights of the
   ! minimax Fourier integration
   INTEGER, PARAMETER, PRIVATE :: num_points_per_magnitude = 200

   ! eigenvalues of overlap matrices below this are left out of their pseudo-inverse (all-electron GW,
   ! diffuse parts of the AO functions)
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_pseudo_inverse = 1.0E-10_dp

CONTAINS

! **************************************************************************************************
!> \brief Initializes the GW environment from the input and electronic-structure data.
!> \param qs_env ...
!> \param bs_env Band-structure environment containing GW parameters.
!> \param bs_sec BAND_STRUCTURE input section
!> \param rpa_sec WF_CORRELATION%RI_RS_RPA section; when present, it holds the χ/ε keywords and
!>        qs_env stays complete for the following SCF steps
! **************************************************************************************************
   SUBROUTINE create_and_init_bs_env_for_gw(qs_env, bs_env, bs_sec, rpa_sec)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(section_vals_type), POINTER                   :: bs_sec
      TYPE(section_vals_type), OPTIONAL, POINTER         :: rpa_sec

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_and_init_bs_env_for_gw'

      INTEGER                                            :: handle
      LOGICAL                                            :: keep_gapw_env
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(section_vals_type), POINTER                   :: input

      CALL timeset(routineN, handle)

      CALL cite_reference(Graml2024)

      CALL set_ri_rs_geometry_pointers(qs_env, bs_env)

      CALL set_electronic_temperature_and_chemical_potential(qs_env, bs_env)

      CALL read_gw_input_parameters(qs_env, bs_env, bs_sec, rpa_sec)

      ! GPW slab with the Γ-point W: the head and zone remainder of the 2D Γ-point correction
      ! enter Σ^c in the AO basis, not W, so W(iω = 0) of PROPERTIES%BSE lacks them
      bs_env%q0_corr%ao_head = q0_corr_ao_head_wanted(qs_env, bs_env)
      IF (bs_env%q0_corr%ao_head .AND. bs_env%keep_W_freq_zero) THEN
         CALL cp_abort(__LOCATION__, "Gamma-only GW of a slab with GPW: BSE is not available, "// &
                       "because the 2D Gamma-point correction is added to the self-energy and "// &
                       "W at zero frequency does not contain it.")
      END IF

      CALL print_header_and_input_parameters(bs_env)

      CALL set_heuristic_parameters(bs_env, qs_env)

      CALL setup_AO_and_RI_basis_set(qs_env, bs_env)

      IF (bs_env%auto_ri%enabled) THEN
         ! of the Γ-point and the k-point arrays, only those of this calculation are allocated
         CALL generate_auto_ri_basis( &
            qs_env, bs_env%auto_ri, bs_env%ri_rs, bs_env%do_periodic, bs_env%n_occ(:bs_env%n_spin), &
            bs_env%n_mo_retained, bs_env%fm_mo_coeff_Gamma(:bs_env%n_spin), bs_env%eigenval_scf_Gamma, &
            bs_env%cfm_mo_coeff_kp, bs_env%eigenval_scf, bs_env%kpoints_scf_desymm, &
            bs_env%temperature, bs_env%e_fermi(:bs_env%n_spin), bs_env%valence_aos)
         bs_env%sizes_RI(:) = bs_env%auto_ri%sizes_opt_RI
      END IF

      CALL get_RI_basis(qs_env, bs_env)

      ! v^xc enters the quasiparticle energies only; the RPA without k-points does not need it
      IF (.NOT. bs_env%do_ri_rs_rpa .OR. bs_env%gw_implementation == ri_rs_kp) THEN
         CALL compute_V_xc(qs_env, bs_env)
      END IF

      ! Release the panels Z_p Ṽ Zᵀ kept by the RI-RS HFX before the RI-RS GW / RPA
      IF (bs_env%do_gw_ri_rs) CALL hfx_ri_rs_gamma_release_kept_panels(qs_env)

      CALL init_interaction_radii(bs_env)

      ! The RI-RS drivers build their (µν|P) blocks on the fly through gw_3c_ctx
      ! RT-BSE with the AO-RI kernel need nl_3c it after GW, so
      ! keep everything when an RT-BSE run follows.
      IF (.NOT. bs_env%do_gw_ri_rs .OR. &
          bs_env%rtp_method == rtp_method_bse .OR. &
          bs_env%rtp_method == rtp_method_bse_linearized) THEN
         CALL create_tensors(qs_env, bs_env)
      END IF

      CALL allocate_GW_eigenvalues(bs_env)

      IF (bs_env%frozen_core_below_vbm > 0.0_dp) CALL count_frozen_core_bands(bs_env)

      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma, tensor_Gamma_static_cohsex)

         CALL check_sparsity_3c(qs_env, bs_env)

         CALL set_sparsity_parallelization_parameters(bs_env)

         CALL check_for_restart_files(qs_env, bs_env)

      CASE (ri_rs_Gamma, ri_rs_Gamma_static_cohsex, ri_rs_non_periodic, &
            ri_rs_non_periodic_static_cohsex)

         CALL check_for_restart_files(qs_env, bs_env)

      CASE (tensor_kp)

         CALL compute_3c_integrals(qs_env, bs_env)

         CALL setup_cells_Delta_R(bs_env)

         CALL setup_parallelization_Delta_R(bs_env)

         CALL allocate_matrices_kp_tensor(qs_env, bs_env)

         CALL heuristic_RI_regularization(qs_env, bs_env)

      CASE (ri_rs_kp)

         ! all-electron GW: C̃(k) of χ, W and Σᶜ, before the minimax grids, since bands without
         ! weight in the valence basis are left out of G
         IF (ALLOCATED(bs_env%valence_aos)) CALL project_mo_coeff_onto_valence_basis(qs_env, bs_env)

         CALL prepare_ri_rs_gamma_correction(qs_env, bs_env)

      END SELECT

      ! settings of the RI-RS grid and Z_lP build of the Γ-only and molecular GW and of RT-BSE
      CALL set_ri_rs_gamma_build_settings(qs_env, bs_env)

      IF (bs_env%temperature == 0.0_dp) THEN
         CALL setup_time_and_frequency_minimax_grid(qs_env, bs_env)
      ELSE
         CALL setup_finite_temperature_time_frequency_grid(bs_env)
      END IF

      ! Γ-point W correction: [H, r^α] = −∂^α + [V_nl, r^α] needs the neighbor list sap_ppnl of the
      ! nonlocal pseudopotential, which is released below; the RPA has no Γ-point W correction.
      IF (bs_env%gamma_point_W .AND. .NOT. bs_env%do_ri_rs_rpa) THEN
         IF (ASSOCIATED(bs_env%q0_corr%mat_commutator)) THEN
            CALL dbcsr_deallocate_matrix_set(bs_env%q0_corr%mat_commutator)
         END IF
         CALL q0_corr_commutator_matrices(qs_env, bs_env%q0_corr%mat_commutator)
         ! GPW slab: E^n = ⟨ϕ_λ| e^{−nκ|z − z_s|} |ϕ_σ⟩, n = 1, 2, on the SCF grid (released below)
         IF (bs_env%q0_corr%ao_head) CALL q0_corr_ao_form_factors(qs_env, bs_env)
      END IF

      ! Free memory in qs_env. SCF real-space grids, task  lists, neighbor
      ! lists and work arrays on large systems hold GBs per rank for the whole run.
      ! Not required by GW. LDOS, RT-BSE and the GAPW MO cubes of static COHSEX QP_UPDATE
      ! (DFT%PRINT%MO_CUBES; the GPW cubes use private grids) still need this information.
      !
      ! Recommendation in case of memory issues: first perform GW calculation without calculating
      !                                          LDOS (to save memory). Then, use GW restart files
      !                                          in a subsequent calculation to calculate the LDOS
      keep_gapw_env = .FALSE.
      IF (bs_env%cohsex_flavor == cohsex_qp_update) THEN
         CALL get_qs_env(qs_env, input=input, dft_control=dft_control)
         logger => cp_get_default_logger()
         keep_gapw_env = dft_control%qs_control%gapw .AND. &
                         cp_print_key_should_output(logger%iter_info, input, &
                                                    "DFT%PRINT%MO_CUBES") /= 0
      END IF
      IF (.NOT. bs_env%do_ldos .AND. .NOT. PRESENT(rpa_sec) .AND. .NOT. keep_gapw_env .AND. &
          bs_env%rtp_method /= rtp_method_bse .AND. &
          bs_env%rtp_method /= rtp_method_bse_linearized) THEN
         CALL qs_env_part_release(qs_env)
      END IF

      CALL timestop(handle)

   END SUBROUTINE create_and_init_bs_env_for_gw

! **************************************************************************************************
!> \brief Number of frozen core bands of FROZEN_CORE_BELOW_VBM: the bands whose highest ε_nk lies
!>        more than the keyword below the valence band maximum (the Fermi level with SCF%SMEAR)
!> \param bs_env eigenvalues and Fermi level; n_frozen_core_bands is set
! **************************************************************************************************
   SUBROUTINE count_frozen_core_bands(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      INTEGER                                            :: ispin, n_core
      REAL(KIND=dp)                                      :: vbm

      DO ispin = 1, bs_env%n_spin
         vbm = bs_env%e_fermi(ispin)
         IF (bs_env%temperature == 0.0_dp) vbm = MAXVAL(bs_env%eigenval_scf(bs_env%n_occ(ispin), :, ispin))
         n_core = COUNT(vbm - MAXVAL(bs_env%eigenval_scf(:, :, ispin), DIM=2) > bs_env%frozen_core_below_vbm)
         IF (ispin == 2 .AND. n_core /= bs_env%n_frozen_core_bands) THEN
            CPABORT("Different numbers of frozen core bands for the two spins.")
         END IF
         bs_env%n_frozen_core_bands = n_core
      END DO

   END SUBROUTINE count_frozen_core_bands

! **************************************************************************************************
!> \brief Points bs_env%ri_rs%atomic_kind_set, %cell and %particle_set to those of qs_env.
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE set_ri_rs_geometry_pointers(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CALL get_qs_env(qs_env, atomic_kind_set=bs_env%ri_rs%atomic_kind_set, &
                      cell=bs_env%ri_rs%cell, particle_set=bs_env%ri_rs%particle_set)

   END SUBROUTINE set_ri_rs_geometry_pointers

! **************************************************************************************************
!> \brief Stores the settings of build_ri_rs_grid_and_Z_lP_gamma in bs_env%ri_rs: EPS_FILTER, the
!>        restart prefix, the RT-BSE W0 cut radius and whether Z_lP is written to the restart file.
!>        The GW builds the grid, with the grid-block centroids of the W0 cut, before the RT-BSE starts.
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE set_ri_rs_gamma_build_settings(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: input

      NULLIFY (input)
      CALL get_qs_env(qs_env, input=input)
      bs_env%ri_rs%eps_filter = bs_env%eps_filter
      bs_env%ri_rs%restart_prefix = bs_env%prefix
      ! a positive RT-BSE W0 cut radius makes the RI-RS build the grid-block centroids
      CALL section_vals_val_get(input, "DFT%REAL_TIME_PROPAGATION%RTBSE%CUTOFF_RADIUS_W0", &
                                r_val=bs_env%ri_rs%cutoff_radius_w0)
      logger => cp_get_default_logger()
      bs_env%ri_rs%write_Z_lP_restart = BTEST(cp_print_key_should_output(logger%iter_info, input, &
                                                                         'PROPERTIES%BANDSTRUCTURE%GW%PRINT%RESTART'), &
                                              cp_p_file)
      ! RPA neither reads nor writes the Z_lP restart file
      IF (bs_env%do_ri_rs_rpa) THEN
         bs_env%ri_rs%Z_lP_exists = .FALSE.
         bs_env%ri_rs%write_Z_lP_restart = .FALSE.
      END IF
      ! AUTO_RI: Z_lp of the AUTO_RI functions is neither read from nor written to the restart file
      IF (bs_env%auto_ri%enabled) THEN
         bs_env%ri_rs%Z_lP_exists = .FALSE.
         bs_env%ri_rs%write_Z_lP_restart = .FALSE.
      END IF

   END SUBROUTINE set_ri_rs_gamma_build_settings

! **************************************************************************************************
!> \brief Reads the GW input parameters.
!> \param qs_env ...
!> \param bs_env ...
!> \param bs_sec BAND_STRUCTURE input section
!> \param rpa_sec WF_CORRELATION%RI_RS_RPA section; when present, its χ/ε keywords are read
!>        instead of those of BANDSTRUCTURE%GW
! **************************************************************************************************
   SUBROUTINE read_gw_input_parameters(qs_env, bs_env, bs_sec, rpa_sec)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(section_vals_type), POINTER                   :: bs_sec
      TYPE(section_vals_type), OPTIONAL, POINTER         :: rpa_sec

      CHARACTER(LEN=*), PARAMETER :: routineN = 'read_gw_input_parameters'

      INTEGER                                            :: handle, n_l
      LOGICAL                                            :: cutoff_ri_explicit, do_evgw0
      REAL(KIND=dp), DIMENSION(:), POINTER               :: threshold_per_l
      TYPE(section_vals_type), POINTER                   :: auto_ri_sec, chi_sec, cohsex_sec, &
                                                            evgw0_sec, gw_sec, input, ri_rs_sec, &
                                                            rtbse_sec

      CALL timeset(routineN, handle)

      NULLIFY (auto_ri_sec, chi_sec, cohsex_sec, evgw0_sec, gw_sec, input, ri_rs_sec)
      gw_sec => section_vals_get_subs_vals(bs_sec, "GW")
      chi_sec => gw_sec
      IF (PRESENT(rpa_sec)) THEN
         chi_sec => rpa_sec
         bs_env%minimax_energy_range_kept_in_input = .TRUE.
      END IF
      cohsex_sec => section_vals_get_subs_vals(gw_sec, "COHSEX")
      evgw0_sec => section_vals_get_subs_vals(gw_sec, "EVGW0")
      ri_rs_sec => section_vals_get_subs_vals(chi_sec, "RI_RS")
      auto_ri_sec => section_vals_get_subs_vals(ri_rs_sec, "AUTO_RI")

      ! Γ-point W, W(q = 0) plus the Γ-point head-and-wing correction, for every periodic cell of
      ! the large-cell Γ-point GW and static COHSEX (RI-RS and tensor-based)
      SELECT CASE (bs_env%gw_implementation)
      CASE (ri_rs_Gamma, ri_rs_Gamma_static_cohsex, tensor_Gamma, &
            tensor_Gamma_static_cohsex)
         bs_env%gamma_point_W = bs_env%do_periodic
      CASE DEFAULT
         bs_env%gamma_point_W = .FALSE.
      END SELECT

      CALL section_vals_val_get(chi_sec, "NUM_TIME_FREQ_POINTS", i_val=bs_env%num_time_freq_points)
      CALL section_vals_val_get(chi_sec, "EPS_FILTER", r_val=bs_env%eps_filter)
      CALL section_vals_val_get(chi_sec, "REGULARIZATION_RI", r_val=bs_env%input_regularization_RI)
      CALL section_vals_val_get(chi_sec, "REGULARIZATION_MINIMAX", r_val=bs_env%input_regularization_minimax)
      CALL section_vals_val_get(chi_sec, "CUTOFF_RADIUS_RI", r_val=bs_env%ri_metric%cutoff_radius, &
                                explicit=cutoff_ri_explicit)
      ! Γ-point W uses the erfc metric, whose range follows from RI_CUTOFF_ATTENUATION
      IF (cutoff_ri_explicit .AND. bs_env%gamma_point_W) THEN
         CALL cp_warn(__LOCATION__, "CUTOFF_RADIUS_RI is ignored with the Gamma-point W of "// &
                      "the large-cell Gamma-point GW: its RI metric is "// &
                      "erfc(omega r)/r with omega = RI_CUTOFF_ATTENUATION")
      END IF
      CALL section_vals_val_get(chi_sec, "RI_CUTOFF_ATTENUATION", r_val=bs_env%ri_metric%omega)
      CALL section_vals_val_get(gw_sec, "MEMORY_PER_PROC", r_val=bs_env%input_memory_per_proc_GB)
      CALL section_vals_val_get(gw_sec, "SIZE_LATTICE_SUM", i_val=bs_env%size_lattice_sum_V)
      CALL section_vals_val_get(gw_sec, "KPOINTS_W", i_vals=bs_env%nkp_grid_chi_eps_W_input)
      CALL section_vals_val_get(gw_sec, "HEDIN_SHIFT", l_val=bs_env%do_hedin_shift)
      CALL section_vals_val_get(gw_sec, "FREQ_MAX_FIT", r_val=bs_env%freq_max_fit)
      CALL section_vals_val_get(gw_sec, "ANALYTIC_CONTINUATION", i_val=bs_env%ac_method)
      CALL section_vals_val_get(cohsex_sec, "SCALE_OCC", r_val=bs_env%cohsex_scale_occ)
      CALL section_vals_val_get(cohsex_sec, "SCALE_VIRT", r_val=bs_env%cohsex_scale_virt)
      CALL section_vals_val_get(chi_sec, "FROZEN_CORE_BELOW_VBM", r_val=bs_env%frozen_core_below_vbm)
      CALL section_vals_val_get(chi_sec, "SEPARATE_CORE_VALENCE_BASIS", r_vals=threshold_per_l)
      ! one value per l = 0, 1, ...; the last value holds for all higher l
      n_l = MIN(SIZE(threshold_per_l), SIZE(bs_env%core_valence_exponent_threshold))
      bs_env%core_valence_exponent_threshold(0:n_l - 1) = threshold_per_l(1:n_l)
      bs_env%core_valence_exponent_threshold(n_l:) = threshold_per_l(n_l)
      CALL read_ri_rs_input(bs_env%ri_rs, ri_rs_sec)
      ! k points: set_ri_rs_kp_defaults
      IF (bs_env%ri_rs%tikhonov < 0.0_dp .AND. bs_env%gw_implementation /= ri_rs_kp) THEN
         bs_env%ri_rs%tikhonov = 1.0E-8_dp
      END IF
      CALL read_evgw0_input(bs_env, evgw0_sec, do_evgw0)
      CALL read_auto_ri_input(bs_env%auto_ri, auto_ri_sec, PRESENT(rpa_sec))
      ! AUTO_RI depends on a subsequent RT-BSE (checked in check_gw_input)
      CALL get_qs_env(qs_env, input=input)
      rtbse_sec => section_vals_get_subs_vals(input, "DFT%REAL_TIME_PROPAGATION%RTBSE")
      CALL check_gw_input(bs_env, do_evgw0, gw_sec, rtbse_sec, auto_ri_sec, rpa_sec)

      CALL timestop(handle)

   END SUBROUTINE read_gw_input_parameters

! **************************************************************************************************
!> \brief Reads the eigenvalue-self-consistent GW input.
!> \param bs_env GW environment receiving the evGW0 convergence settings
!> \param evgw0_sec EVGW0 input section
!> \param do_evgw0 whether the EVGW0 section is activated
! **************************************************************************************************
   SUBROUTINE read_evgw0_input(bs_env, evgw0_sec, do_evgw0)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(section_vals_type), POINTER                   :: evgw0_sec
      LOGICAL, INTENT(OUT)                               :: do_evgw0

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'read_evgw0_input'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL section_vals_val_get(evgw0_sec, "_SECTION_PARAMETERS_", l_val=do_evgw0)
      CALL section_vals_val_get(evgw0_sec, "MAX_ITER", i_val=bs_env%evgw0_n_iter)
      CALL section_vals_val_get(evgw0_sec, "EPS_ITER", r_val=bs_env%evgw0_eps_iter)

      CALL timestop(handle)

   END SUBROUTINE read_evgw0_input

! **************************************************************************************************
!> \brief Checks compatibility among the GW input sections and assigns the GW flavour.
!> \param bs_env ...
!> \param do_evgw0 whether eigenvalue self-consistency is requested
!> \param gw_sec GW section
!> \param rtbse_sec REAL_TIME_PROPAGATION%RTBSE section, read when AUTO_RI precedes an RT-BSE
!> \param auto_ri_sec RI_RS%AUTO_RI section
!> \param rpa_sec WF_CORRELATION%RI_RS_RPA section, present for RI-RS RPA
! **************************************************************************************************
   SUBROUTINE check_gw_input(bs_env, do_evgw0, gw_sec, rtbse_sec, auto_ri_sec, rpa_sec)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      LOGICAL, INTENT(IN)                                :: do_evgw0
      TYPE(section_vals_type), POINTER                   :: gw_sec, rtbse_sec, auto_ri_sec
      TYPE(section_vals_type), OPTIONAL, POINTER         :: rpa_sec

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'check_gw_input'
      CHARACTER(LEN=21), DIMENSION(3), PARAMETER :: ac_keywords = [CHARACTER(LEN=21) :: &
         "HEDIN_SHIFT", "FREQ_MAX_FIT", "ANALYTIC_CONTINUATION"]
      REAL(KIND=dp), PARAMETER                           :: eps_slab_plane = 1.0E-8_dp

      INTEGER                                            :: handle, i_keyword, i_normal, k, kernel_ri
      INTEGER, DIMENSION(2)                              :: i_par
      LOGICAL                                            :: explicit, linearized
      REAL(KIND=dp)                                      :: energy_cutoff_empty, energy_cutoff_occ

      CALL timeset(routineN, handle)

      ! the values of GRID_OPTIMIZATION are checked in validate_ri_rs_grid_optimization_input
      IF (bs_env%ri_rs%grid_opt%enabled .AND. .NOT. bs_env%do_gw_ri_rs) THEN
         CPABORT("RI_RS%GRID_OPTIMIZATION is available only with RI-RS GW")
      END IF
      ! Static COHSEX (tensor-based Γ code; with RI_RS for molecules and periodic Γ-only cells,
      ! gw_ri_rs_gamma_static_cohsex): no eigenvalue self-consistency and no analytic
      ! continuation (one frequency ω = 0, no Σ^c(iτ))
      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma_static_cohsex, ri_rs_Gamma_static_cohsex, &
            ri_rs_non_periodic_static_cohsex)
         IF (do_evgw0) THEN
            CALL cp_abort(__LOCATION__, "Static COHSEX (GW%COHSEX) cannot be combined with "// &
                          "GW%EVGW0")
         END IF
         ! the keywords of the analytic continuation Σ^c(iω) -> Σ^c(ϵ) have no effect
         DO i_keyword = 1, SIZE(ac_keywords)
            CALL section_vals_val_get(gw_sec, TRIM(ac_keywords(i_keyword)), explicit=explicit)
            IF (explicit) THEN
               CALL cp_abort(__LOCATION__, "GW%"//TRIM(ac_keywords(i_keyword))//" has no effect "// &
                             "with static COHSEX (GW%COHSEX): the self-energy is evaluated at "// &
                             "ω = 0 without analytic continuation")
            END IF
         END DO
      END SELECT
      IF (bs_env%do_gw_ri_rs) THEN
         IF (bs_env%gw_implementation == ri_rs_kp) THEN
            IF (bs_env%do_gw .AND. bs_env%size_lattice_sum_V < 1) THEN
               CPABORT("GW%SIZE_LATTICE_SUM must be positive")
            END IF
         END IF
      END IF
      IF (bs_env%gw_implementation == ri_rs_kp .OR. &
          bs_env%gw_implementation == ri_rs_Gamma) THEN
         ! full-k GW: slabs in the xy plane and bulk; full-k RPA also wires; Γ-only: any periodic cell
         IF (bs_env%gw_implementation == ri_rs_kp .AND. &
             .NOT. (ALL(bs_env%periodic == [1, 1, 0]) .OR. ALL(bs_env%periodic == 1) .OR. &
                    (COUNT(bs_env%periodic == 1) == 1 .AND. .NOT. bs_env%do_gw))) THEN
            CPABORT("Full-k RI-RS: GW needs PERIODIC XY or XYZ, RPA also wires")
         END IF
      END IF
      ! Γ-point W of a slab (periodic axes i_par, normal i_normal): the periodic cell vectors lie
      ! in the layer, |(a_{i_par(k)})_{i_normal}| ≤ eps_slab_plane |a_{i_par(k)}|, k = 1, 2
      IF (bs_env%gamma_point_W .AND. COUNT(bs_env%periodic == 1) == 2) THEN
         CALL q0_corr_slab_axes(bs_env%periodic, i_par, i_normal)
         DO k = 1, 2
            IF (ABS(bs_env%hmat(i_normal, i_par(k))) > eps_slab_plane*NORM2(bs_env%hmat(:, i_par(k)))) THEN
               CALL cp_abort(__LOCATION__, "Gamma-point correction: the periodic cell vectors of a "// &
                             "slab must be perpendicular to its non-periodic Cartesian axis (e.g. "// &
                             "PERIODIC XY with A = a_x a_y 0 and B = b_x b_y 0)")
            END IF
         END DO
      END IF
      ! Γ-point W: W = W(q = 0) plus the Γ-point head-and-wing correction
      ! (gw_ri_rs_Gamma_q0_corr), so KPOINTS_W must be 1 1 1 or the input default
      ! -1 -1 -1. No RT-BSE on top: RT-BSE is set up for non-periodic cells only, and in 3D the
      ! head and wings enter Σ^c (q0_corr_sigma_shifts), not W(iω = 0).
      IF (bs_env%gamma_point_W) THEN
         IF (ANY(bs_env%nkp_grid_chi_eps_W_input /= 1) .AND. &
             ANY(bs_env%nkp_grid_chi_eps_W_input /= -1)) THEN
            CALL cp_abort(__LOCATION__, "The Gamma-point W of the large-cell Gamma-point GW "// &
                          "requires KPOINTS_W 1 1 1, which is its default")
         END IF
         IF (bs_env%rtp_method == rtp_method_bse .OR. &
             bs_env%rtp_method == rtp_method_bse_linearized) THEN
            CALL cp_abort(__LOCATION__, "RT-BSE on top of the large-cell Gamma-point GW "// &
                          "requires a non-periodic cell (PERIODIC NONE)")
         END IF
      END IF
      IF (.NOT. do_evgw0) bs_env%evgw0_n_iter = 1
      ! Σ^c at finite electronic temperature is known only at the Matsubara frequencies: Padé
      IF (bs_env%do_gw .AND. bs_env%gw_implementation == ri_rs_kp .AND. &
          bs_env%temperature > 0.0_dp) THEN
         IF (do_evgw0) CPABORT("evGW0 with SMEAR is not implemented; use G0W0")
         CALL section_vals_val_get(gw_sec, "ANALYTIC_CONTINUATION", explicit=explicit)
         IF (explicit .AND. bs_env%ac_method /= gw_ac_pade) THEN
            CPABORT("GW with SMEAR needs ANALYTIC_CONTINUATION PADE")
         END IF
         bs_env%ac_method = gw_ac_pade
         CALL section_vals_val_get(gw_sec, "FREQ_MAX_FIT", explicit=explicit)
         IF (.NOT. explicit) bs_env%freq_max_fit = 300.0_dp/evolt
      END IF
      IF (do_evgw0 .AND. bs_env%evgw0_eps_iter <= 0.0_dp) THEN
         CPABORT("EVGW0%EPS_ITER must be positive")
      END IF

      IF (do_evgw0 .AND. .NOT. bs_env%do_gw_ri_rs) THEN
         CPABORT("GW%EVGW0 is implemented only for RI-RS GW")
      END IF
      IF (bs_env%auto_ri%enabled) THEN
         IF (.NOT. bs_env%do_gw_ri_rs) CPABORT("AUTO_RI is available only with RI-RS GW")
         ! RT-BSE: the RI basis must also represent the empty-empty products of the BSE kernel.
         bs_env%auto_ri%include_empty_empty_products = (bs_env%rtp_method == rtp_method_bse .OR. &
                                                        bs_env%rtp_method == rtp_method_bse_linearized)
         IF (bs_env%auto_ri%include_empty_empty_products) THEN
            IF (bs_env%do_periodic) CPABORT("AUTO_RI with RT-BSE requires PERIODIC NONE")
            ! bs_env%rtp_method is rtp_method_bse also for the linearized RT-BSE, so read the keyword.
            CALL section_vals_val_get(rtbse_sec, "LINEARIZED_BSE_PROPAGATION", l_val=linearized)
            IF (.NOT. linearized) THEN
               CPABORT("AUTO_RI with RT-BSE requires RTBSE%LINEARIZED_BSE_PROPAGATION")
            END IF
            ! The AO-RI kernels integrate over the reference RI basis, not over the AUTO_RI functions.
            ! AUTO_RI implies RI-RS GW, so KERNEL_RI DEFAULT resolves to RS.
            CALL section_vals_val_get(rtbse_sec, "KERNEL_RI", i_val=kernel_ri)
            IF (kernel_ri == rtp_bse_kernel_ri_ao) THEN
               CPABORT("AUTO_RI with RT-BSE requires RTBSE%KERNEL_RI RS or DEFAULT")
            END IF
            ! The RT-BSE propagates the orbitals within ENERGY_CUTOFF_OCC below the HOMO and
            ! ENERGY_CUTOFF_EMPTY above the LUMO, all orbitals for a non-positive cutoff. The RI
            ! basis is optimized for the larger of the cutoff and OCC_EMPTY_FRONTIER_ORBITAL_WINDOW.
            CALL section_vals_val_get(rtbse_sec, "ENERGY_CUTOFF_OCC", r_val=energy_cutoff_occ)
            CALL section_vals_val_get(rtbse_sec, "ENERGY_CUTOFF_EMPTY", r_val=energy_cutoff_empty)
            IF (energy_cutoff_occ > 0.0_dp) THEN
               bs_env%auto_ri%energy_window_below_homo = MAX(bs_env%auto_ri%energy_window_below_homo, &
                                                             energy_cutoff_occ)
            ELSE
               bs_env%auto_ri%energy_window_below_homo = HUGE(1.0_dp)
            END IF
            IF (energy_cutoff_empty > 0.0_dp) THEN
               bs_env%auto_ri%energy_window_above_lumo = MAX(bs_env%auto_ri%energy_window_above_lumo, &
                                                             energy_cutoff_empty)
            ELSE
               bs_env%auto_ri%energy_window_above_lumo = HUGE(1.0_dp)
            END IF
         END IF
      END IF

      ! Keywords of the sections shared with GW that RI-RS RPA does not use
      IF (PRESENT(rpa_sec)) THEN
         ! molecules: truncated Coulomb RI metric of radius CUTOFF_RADIUS_RI
         CALL section_vals_val_get(rpa_sec, "CUTOFF_RADIUS_RI", explicit=explicit)
         IF (explicit .AND. bs_env%do_periodic) THEN
            CALL cp_abort(__LOCATION__, "RI_RS_RPA: CUTOFF_RADIUS_RI is not used in periodic "// &
                          "cells, the RI metric is set by RI_CUTOFF_ATTENUATION")
         END IF
         CALL section_vals_val_get(auto_ri_sec, "OCC_EMPTY_FRONTIER_ORBITAL_WINDOW", explicit=explicit)
         IF (explicit) THEN
            CALL cp_abort(__LOCATION__, &
                          "RI_RS_RPA: RI_RS%AUTO_RI%OCC_EMPTY_FRONTIER_ORBITAL_WINDOW "// &
                          "is a GW keyword and cannot be set")
         END IF
         IF (bs_env%ri_rs%cutoff_radius_v_w > 0.0_dp) THEN
            CALL cp_abort(__LOCATION__, "RI_RS_RPA: RI_RS%CUTOFF_RADIUS_RL_W is a GW keyword "// &
                          "and must stay -1")
         END IF
      END IF

      bs_env%gw_flavour = G0W0
      IF (do_evgw0) THEN
         bs_env%gw_flavour = evGW0
         CALL cp_warn(__LOCATION__, &
                      "evGW0 in the RI-RS GW code is experimental. The quasiparticle energies "// &
                      "of the previous cycle are fed back into the Green's function, so the "// &
                      "error of the analytic continuation propagates and accumulates over the "// &
                      "cycles instead of affecting one state only, as it does in G0W0. In "// &
                      "tests on small molecules the resulting deviation stayed below 100 meV, "// &
                      "but this has not been established in general. Use at your own risk and "// &
                      "check the convergence of the reported states.")
      END IF

      IF (bs_env%frozen_core_below_vbm > 0.0_dp .AND. &
          (bs_env%gw_implementation /= ri_rs_kp .OR. ANY(bs_env%periodic /= 1))) THEN
         CPABORT("FROZEN_CORE_BELOW_VBM needs RI-RS GW or RPA with k-points in 3D")
      END IF

      CALL resolve_memory_per_proc(bs_env)

      CALL timestop(handle)

   END SUBROUTINE check_gw_input

! **************************************************************************************************
!> \brief Determine memory per processor available for low-sclaing tensor GW routines.
!>
!>        MEMORY_PER_PROC = -1 (the default) : Automatically detect available memory from the system.
!>        MEMORY_PER_PROC > 0.0 : Override with user-defined value (in GB).
!>
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE resolve_memory_per_proc(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'resolve_memory_per_proc'
      REAL(KIND=dp), PARAMETER :: detected_memory_fraction = 0.8_dp, &
         fallback_memory_per_proc_GB = 2.0_dp

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: mem_free_per_proc_GB, mem_occ_per_proc_GB

      CALL timeset(routineN, handle)

      bs_env%auto_memory_per_proc = bs_env%input_memory_per_proc_GB <= 0.0_dp

      IF (bs_env%auto_memory_per_proc) THEN

         CALL mp_mem_avail_per_rank_GB(bs_env%para_env, mem_free_per_proc_GB)
         CALL mp_mem_used_per_rank_GB(bs_env%para_env, mem_occ_per_proc_GB)

         ! detected_memory_fraction is a safety net on the detected free memory
         bs_env%input_memory_per_proc_GB = detected_memory_fraction*mem_free_per_proc_GB &
                                           + mem_occ_per_proc_GB

         ! mp_mem_avail_per_rank_GB returns zero if the free memory cannot be detected
         IF (mem_free_per_proc_GB <= 0.0_dp) THEN
            bs_env%auto_memory_per_proc = .FALSE.
            bs_env%input_memory_per_proc_GB = fallback_memory_per_proc_GB
            CALL cp_warn(__LOCATION__, &
                         "Could not detect the available memory per MPI process. Falling back "// &
                         "to MEMORY_PER_PROC = 2 GB. Set MEMORY_PER_PROC in the GW section "// &
                         "explicitly for good performance.")
         END IF

      ELSE IF (bs_env%do_gw_ri_rs) THEN

         CALL cp_warn(__LOCATION__, &
                      "MEMORY_PER_PROC is set, but it is not used by this RI-RS GW code path, "// &
                      "which detects the available memory per MPI process automatically. The "// &
                      "keyword is ignored.")

      END IF

      CALL timestop(handle)

   END SUBROUTINE resolve_memory_per_proc

! **************************************************************************************************
!> \brief Prints the common GW input parameters and the RI-RS block when active.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE print_header_and_input_parameters(bs_env)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_header_and_input_parameters'

      INTEGER                                            :: handle, u
      LOGICAL                                            :: static_cohsex

      CALL timeset(routineN, handle)

      u = bs_env%unit_nr

      ! static COHSEX: Σ^c at ω = 0 only, no analytic continuation
      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma_static_cohsex, ri_rs_Gamma_static_cohsex, &
            ri_rs_non_periodic_static_cohsex)
         static_cohsex = .TRUE.
      CASE DEFAULT
         static_cohsex = .FALSE.
      END SELECT

      IF (u > 0) THEN
         WRITE (u, '(T2,A)') ' '
         WRITE (u, '(T2,A)') REPEAT('-', 79)
         WRITE (u, '(T2,A,A78)') '-', '-'
         IF (bs_env%do_ri_rs_rpa) THEN
            WRITE (u, '(T2,A,A46,A32)') '-', 'RPA CALCULATION', '-'
         ELSE
            WRITE (u, '(T2,A,A46,A32)') '-', 'GW CALCULATION', '-'
         END IF
         WRITE (u, '(T2,A,A78)') '-', '-'
         WRITE (u, '(T2,A)') REPEAT('-', 79)
         WRITE (u, '(T2,A)') ' '
         WRITE (u, '(T2,A,I45)') 'Input: Number of time/freq. points', bs_env%num_time_freq_points
         ! the RPA has no self-energy: no fit, analytic continuation or Hedin shift
         IF (.NOT. static_cohsex .AND. .NOT. bs_env%do_ri_rs_rpa) THEN
            WRITE (u, "(T2,A,F44.1,A)") 'Input: ω_max for fitting Σ(iω) (eV)', bs_env%freq_max_fit*evolt
            IF (bs_env%ac_method == gw_ac_nevanlinna) THEN
               WRITE (u, "(T2,A,A51)") 'Input: Analytic continuation', 'NEVANLINNA'
            ELSE
               WRITE (u, "(T2,A,A51)") 'Input: Analytic continuation', 'PADE'
            END IF
         END IF
         WRITE (u, '(T2,A,ES27.1)') 'Input: Filter threshold for sparse tensor operations', &
            bs_env%eps_filter
         IF (.NOT. static_cohsex .AND. .NOT. bs_env%do_ri_rs_rpa) THEN
            WRITE (u, "(T2,A,L55)") 'Input: Apply Hedin shift', bs_env%do_hedin_shift
         END IF
         IF (bs_env%auto_memory_per_proc) THEN
            WRITE (u, '(T2,A,F34.1,A)') 'Detected: Available memory per MPI process', &
               bs_env%input_memory_per_proc_GB, ' GB'
         ELSE
            WRITE (u, '(T2,A,F37.1,A)') 'Input: Available memory per MPI process', &
               bs_env%input_memory_per_proc_GB, ' GB'
         END IF
         IF (bs_env%do_gw_ri_rs) CALL print_gw_rirs_input(bs_env)
         SELECT CASE (bs_env%gw_implementation)
         CASE (tensor_Gamma_static_cohsex, ri_rs_Gamma_static_cohsex, &
               ri_rs_non_periodic_static_cohsex)
            IF (bs_env%do_gw_ri_rs) WRITE (u, '(A)') ' '
            IF (bs_env%cohsex_flavor == cohsex_qp_update) THEN
               WRITE (u, FMT="(T2,A,T71,A10)") "static COHSEX approximation (COHSEX)", "QP_UPDATE"
            ELSE
               WRITE (u, FMT="(T2,A,T71,A10)") "static COHSEX approximation (COHSEX)", "DIAGONAL"
            END IF
            WRITE (u, FMT="(T2,A,T74,F8.6)") "static COHSEX scaling of Σ^c, occ-occ (COHSEX%SCALE_OCC):", &
               bs_env%cohsex_scale_occ
            WRITE (u, FMT="(T2,A,T74,F8.6)") "static COHSEX scaling of Σ^c, virt-virt (COHSEX%SCALE_VIRT):", &
               bs_env%cohsex_scale_virt
         END SELECT
         WRITE (u, '(A)') ' '
      END IF

      CALL timestop(handle)

   END SUBROUTINE print_header_and_input_parameters

! **************************************************************************************************
!> \brief Prints the input parameters specific to an RI-RS GW calculation.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE print_gw_rirs_input(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_gw_rirs_input'

      INTEGER                                            :: handle, unit_nr

      CALL timeset(routineN, handle)

      unit_nr = bs_env%unit_nr

      WRITE (unit_nr, '(A)') ' '
      WRITE (unit_nr, '(T2,A,ES43.2)') 'Input: RI-RS Tikhonov regularization', &
         bs_env%ri_rs%tikhonov
      CALL print_cutoff_radius_input(unit_nr, 'AO grid hard cutoff radius', &
                                     bs_env%ri_rs%cutoff_radius_ri_ao)
      CALL print_cutoff_radius_input(unit_nr, 'G/W panel truncation radius', &
                                     bs_env%ri_rs%cutoff_radius_v_w)
      IF (.NOT. bs_env%do_ri_rs_rpa) THEN
         WRITE (unit_nr, '(T2,A,A62)') 'Input: GW flavour', TRIM(gw_flavour_label(bs_env))
      END IF

      IF (bs_env%ri_rs%grid_opt%enabled) THEN
         WRITE (unit_nr, '(A)') ' '
         WRITE (unit_nr, '(T2,A,T80,L1)') &
            'Input: RI-RS grid optimization activated', .TRUE.
         IF (bs_env%ri_rs%grid_opt%cutoff_atomic_cluster < 0.0_dp) THEN
            WRITE (unit_nr, '(T2,A,T44,A37)') &
               'Input: Atomic cluster radius', 'Automatic: first shell, up to 8 atoms'
         ELSE
            WRITE (unit_nr, '(T2,A,T73,F6.1,A)') &
               'Input: Cutoff radius for atomic clusters', &
               bs_env%ri_rs%grid_opt%cutoff_atomic_cluster*angstrom, ' Å'
         END IF
         WRITE (unit_nr, '(T2,A,T75,I6)') &
            'Input: Maximum grid optimization iterations', &
            bs_env%ri_rs%grid_opt%max_iter
      END IF

      CALL print_auto_ri_input(bs_env%auto_ri, unit_nr)

      IF (bs_env%gw_flavour == evGW0) THEN
         WRITE (unit_nr, '(T2,A,I42)') 'Input: Maximum number of evGW0 cycles', &
            bs_env%evgw0_n_iter
         WRITE (unit_nr, '(T2,A,F42.5,A)') 'Input: evGW0 convergence threshold', &
            bs_env%evgw0_eps_iter*evolt, ' eV'
      END IF

      CALL timestop(handle)

   END SUBROUTINE print_gw_rirs_input

! **************************************************************************************************
!> \brief Prints a positive RI-RS cutoff radius.
!> \param unit_nr output unit
!> \param label description of the cutoff radius
!> \param cutoff_radius cutoff radius in atomic units
! **************************************************************************************************
   SUBROUTINE print_cutoff_radius_input(unit_nr, label, cutoff_radius)
      INTEGER, INTENT(IN)                                :: unit_nr
      CHARACTER(LEN=*), INTENT(IN)                       :: label
      REAL(KIND=dp), INTENT(IN)                          :: cutoff_radius

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_cutoff_radius_input'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      IF (cutoff_radius > 0.0_dp) THEN
         WRITE (unit_nr, '(T2,2A,T73,F6.2,A)') &
            'Input: ', TRIM(label), cutoff_radius*angstrom, ' Å'
      END IF

      CALL timestop(handle)

   END SUBROUTINE print_cutoff_radius_input

! **************************************************************************************************
!> \brief Creates the AO and reference RI basis sets for every atomic kind.
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE setup_AO_and_RI_basis_set(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'setup_AO_and_RI_basis_set'

      INTEGER                                            :: handle, natom, nkind
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: ri_rs_basis_set_AO
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, &
                      qs_kind_set=qs_kind_set, &
                      particle_set=particle_set, &
                      natom=natom, nkind=nkind)

      ALLOCATE (bs_env%sizes_RI(natom), bs_env%sizes_AO(natom))
      ALLOCATE (bs_env%basis_set_RI(nkind), bs_env%basis_set_AO(nkind))
      CALL basis_set_list_setup(bs_env%basis_set_AO, "ORB", qs_kind_set)
      CALL get_particle_set(particle_set, qs_kind_set, nsgf=bs_env%sizes_AO, &
                            basis=bs_env%basis_set_AO)

      ! all-electron GW: the RI-RS grid, χ, W, Σᶜ and the RI-RS part of Σˣ use the valence basis, so
      ! the RI basis fits products of valence functions only
      IF (bs_env%frozen_core_below_vbm > 0.0_dp) THEN
         CALL split_ao_functions_into_diffuse_and_steep_parts(bs_env, particle_set)
         ri_rs_basis_set_AO => bs_env%basis_set_AO_valence
      ELSE
         ri_rs_basis_set_AO => bs_env%basis_set_AO
      END IF

      ! AUTO_RI needs a reference pool before its atom-local contraction.
      IF (bs_env%auto_ri%enabled) THEN
         ! molecules; a periodic cell, also at the Γ-point only, as with k-points
         IF (bs_env%gw_implementation /= ri_rs_kp .AND. .NOT. bs_env%do_periodic) THEN
            bs_env%auto_ri%regularization_reference_metric = bs_env%regularization_RI
         END IF
         CALL create_auto_ri_reference_pool(qs_env, "ORB", bs_env%auto_ri, bs_env%ri_metric, &
                                            bs_env%para_env, bs_env%unit_nr, ri_rs_basis_set_AO)
      END IF

      CALL basis_set_list_setup(bs_env%basis_set_RI, "RI_AUX", qs_kind_set)
      CALL get_particle_set(particle_set, qs_kind_set, nsgf=bs_env%sizes_RI, &
                            basis=bs_env%basis_set_RI)

      CALL ri_rs_set_basis_and_parallel_environment( &
         bs_env%ri_rs, bs_env%para_env, bs_env%unit_nr, ri_rs_basis_set_AO, bs_env%basis_set_RI, &
         bs_env%ri_metric, bs_env%gw_implementation == ri_rs_kp, &
         periodic_chi_and_W=(bs_env%gw_implementation == ri_rs_Gamma .OR. &
                             bs_env%gw_implementation == ri_rs_Gamma_static_cohsex))

      CALL timestop(handle)

   END SUBROUTINE setup_AO_and_RI_basis_set

! **************************************************************************************************
!> \brief All-electron GW and RPA with frozen core (FROZEN_CORE_BELOW_VBM): every contracted function is
!>        split exactly into a diffuse and a steep part, ϕ_μ = v_μ + h_μ. A primitive g_p is steep
!>        when its exponent is above GW%SEPARATE_CORE_VALENCE_BASIS of its angular momentum (the
!>        smallest value of the l range for sets with several l). In a set with only diffuse (only
!>        steep) primitives, v_μ = ϕ_μ (h_μ = ϕ_μ). In a set with both, v_μ is a weighted least-squares
!>        fit of ϕ_μ by all diffuse primitives of the set and h_μ = ϕ_μ - v_μ
!>        (fit_diffuse_parts_of_mixed_sets). A band is then
!>
!>           ψ_n(k) = Σ_μ C_μn(k) v_μ + Σ_μ C_μn(k) h_μ
!>
!>        with the same coefficients C_μn(k). The v_μ go to bs_env%basis_set_AO_valence (RI-RS grid,
!>        χ, W, Σᶜ and the RI-RS part of Σˣ), the h_μ to bs_env%basis_set_AO_steep (exchange terms
!>        on atom-centred grids). The indices μ of the functions with a diffuse part go to
!>        bs_env%valence_aos, those with a steep part to bs_env%steep_aos; a function with only
!>        diffuse (only steep) primitives has no steep (no diffuse) part. Both index arrays are
!>        allocated only if the basis has steep primitives.
!>
!> \param bs_env ...
!> \param particle_set ...
! **************************************************************************************************
   SUBROUTINE split_ao_functions_into_diffuse_and_steep_parts(bs_env, particle_set)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      INTEGER                                            :: first_ao, first_sgf, i_ao, iatom, ikind, &
                                                            iset, last_sgf, n_pgf, nkind
      LOGICAL, ALLOCATABLE :: ao_is_steep(:), ao_is_valence(:), is_diffuse_pgf(:, :), &
         is_steep_pgf(:, :), is_steep_set_pgf(:, :), is_steep_sgf(:), is_valence_sgf(:)
      REAL(KIND=dp)                                      :: threshold
      TYPE(gto_basis_set_type), POINTER                  :: basis, steep, valence

      nkind = SIZE(bs_env%basis_set_AO)
      ALLOCATE (bs_env%basis_set_AO_valence(nkind), bs_env%basis_set_AO_steep(nkind))
      ALLOCATE (ao_is_valence(bs_env%n_ao), ao_is_steep(bs_env%n_ao), SOURCE=.FALSE.)
      DO ikind = 1, nkind
         basis => bs_env%basis_set_AO(ikind)%gto_basis_set
         ALLOCATE (is_diffuse_pgf(SIZE(basis%zet, 1), basis%nset), &
                   is_steep_pgf(SIZE(basis%zet, 1), basis%nset), &
                   is_steep_set_pgf(SIZE(basis%zet, 1), basis%nset), SOURCE=.FALSE.)
         ALLOCATE (is_valence_sgf(basis%nsgf), is_steep_sgf(basis%nsgf), SOURCE=.FALSE.)
         DO iset = 1, basis%nset
            threshold = MINVAL(bs_env%core_valence_exponent_threshold(basis%lmin(iset): &
                                                                      basis%lmax(iset)))
            n_pgf = basis%npgf(iset)
            is_diffuse_pgf(1:n_pgf, iset) = basis%zet(1:n_pgf, iset) <= threshold
            is_steep_pgf(1:n_pgf, iset) = basis%zet(1:n_pgf, iset) > threshold
            ! h_μ = ϕ_μ - v_μ has all primitives of its set
            is_steep_set_pgf(1:n_pgf, iset) = ANY(is_steep_pgf(:, iset))
            first_sgf = basis%first_sgf(1, iset)
            last_sgf = basis%last_sgf(basis%nshell(iset), iset)
            is_valence_sgf(first_sgf:last_sgf) = ANY(is_diffuse_pgf(:, iset))
            is_steep_sgf(first_sgf:last_sgf) = ANY(is_steep_pgf(:, iset))
         END DO
         IF (.NOT. ANY(is_diffuse_pgf)) THEN
            CALL cp_abort(__LOCATION__, &
                          'GW%SEPARATE_CORE_VALENCE_BASIS: basis set '//TRIM(basis%name)// &
                          ' has no valence function.')
         END IF

         NULLIFY (valence, steep)
         CALL basis_set_of_marked_primitives(basis, is_diffuse_pgf, valence)
         IF (ANY(is_steep_pgf)) THEN
            CALL basis_set_of_marked_primitives(basis, is_steep_set_pgf, steep)
            CALL fit_diffuse_parts_of_mixed_sets(basis, is_diffuse_pgf, is_steep_pgf, valence, steep)
            CALL init_cphi_and_sphi(steep, lccon=.TRUE.)
         END IF
         CALL init_cphi_and_sphi(valence, lccon=.TRUE.)
         bs_env%basis_set_AO_valence(ikind)%gto_basis_set => valence
         bs_env%basis_set_AO_steep(ikind)%gto_basis_set => steep

         first_ao = 1
         DO iatom = 1, bs_env%n_atom
            IF (particle_set(iatom)%atomic_kind%kind_number == ikind) THEN
               ao_is_valence(first_ao:first_ao + basis%nsgf - 1) = is_valence_sgf
               ao_is_steep(first_ao:first_ao + basis%nsgf - 1) = is_steep_sgf
            END IF
            first_ao = first_ao + bs_env%sizes_AO(iatom)
         END DO

         IF (bs_env%unit_nr > 0) THEN
            WRITE (bs_env%unit_nr, '(T2,A,T61,2I10)') 'Steep and diffuse parts of functions of '// &
               TRIM(basis%name), COUNT(is_steep_sgf), COUNT(is_valence_sgf)
         END IF
         DEALLOCATE (is_diffuse_pgf, is_steep_pgf, is_steep_set_pgf, is_valence_sgf, is_steep_sgf)
      END DO
      IF (ANY(ao_is_steep)) THEN
         ALLOCATE (bs_env%valence_aos(COUNT(ao_is_valence)), bs_env%steep_aos(COUNT(ao_is_steep)))
         bs_env%valence_aos(:) = PACK([(i_ao, i_ao=1, bs_env%n_ao)], ao_is_valence)
         bs_env%steep_aos(:) = PACK([(i_ao, i_ao=1, bs_env%n_ao)], ao_is_steep)
      END IF

   END SUBROUTINE split_ao_functions_into_diffuse_and_steep_parts

! **************************************************************************************************
!> \brief New basis set made of the marked primitives of a basis set: each contracted function
!>        keeps the contraction coefficients of its marked primitives; sets without a marked
!>        primitive are left out. cphi, sphi, scon and ccon are set by init_cphi_and_sphi once the
!>        contraction coefficients are final.
!> \param basis ...
!> \param is_kept_pgf marked primitives (primitive, set)
!> \param part new basis set
! **************************************************************************************************
   SUBROUTINE basis_set_of_marked_primitives(basis, is_kept_pgf, part)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      LOGICAL, INTENT(IN)                                :: is_kept_pgf(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: part

      INTEGER                                            :: first_cgf, first_sgf, i_cgf, i_sgf, &
                                                            ipgf, iset, jpgf, jset, last_cgf, &
                                                            last_sgf, n_cgf, n_sgf
      INTEGER, ALLOCATABLE                               :: cgf(:), sets(:), sgf(:)
      LOGICAL, ALLOCATABLE                               :: is_kept_cgf(:), is_kept_set(:), &
                                                            is_kept_sgf(:)

      ALLOCATE (is_kept_set(basis%nset))
      is_kept_set(:) = ANY(is_kept_pgf, DIM=1)
      ALLOCATE (is_kept_cgf(basis%ncgf), is_kept_sgf(basis%nsgf), SOURCE=.FALSE.)
      DO iset = 1, basis%nset
         IF (.NOT. is_kept_set(iset)) CYCLE
         is_kept_cgf(basis%first_cgf(1, iset):basis%last_cgf(basis%nshell(iset), iset)) = .TRUE.
         is_kept_sgf(basis%first_sgf(1, iset):basis%last_sgf(basis%nshell(iset), iset)) = .TRUE.
      END DO
      ALLOCATE (sets(COUNT(is_kept_set)), cgf(COUNT(is_kept_cgf)), sgf(COUNT(is_kept_sgf)))
      sets(:) = PACK([(iset, iset=1, basis%nset)], is_kept_set)
      cgf(:) = PACK([(i_cgf, i_cgf=1, basis%ncgf)], is_kept_cgf)
      sgf(:) = PACK([(i_sgf, i_sgf=1, basis%nsgf)], is_kept_sgf)
      CALL allocate_gto_basis_set(part)
      part%name = basis%name
      part%aliases = basis%aliases
      part%norm_type = basis%norm_type
      part%nset = SIZE(sets)
      part%ncgf = SIZE(cgf)
      part%nsgf = SIZE(sgf)
      ALLOCATE (part%cgf_symbol(part%ncgf), part%norm_cgf(part%ncgf), part%lx(part%ncgf), &
                part%ly(part%ncgf), part%lz(part%ncgf))
      ALLOCATE (part%sgf_symbol(part%nsgf), part%m(part%nsgf))
      ALLOCATE (part%set_radius(part%nset), part%lmax(part%nset), part%lmin(part%nset), &
                part%ncgf_set(part%nset), part%npgf(part%nset), part%nsgf_set(part%nset), &
                part%nshell(part%nset))
      ALLOCATE (part%cphi(SIZE(basis%cphi, 1), part%ncgf), &
                part%ccon(SIZE(basis%cphi, 1), part%ncgf), &
                part%sphi(SIZE(basis%sphi, 1), part%nsgf), &
                part%scon(SIZE(basis%scon, 1), part%nsgf))
      ALLOCATE (part%pgf_radius(SIZE(basis%pgf_radius, 1), part%nset), &
                part%zet(SIZE(basis%zet, 1), part%nset), part%l(SIZE(basis%l, 1), part%nset), &
                part%n(SIZE(basis%n, 1), part%nset), &
                part%gcc(SIZE(basis%gcc, 1), SIZE(basis%gcc, 2), part%nset), &
                part%first_cgf(SIZE(basis%first_cgf, 1), part%nset), &
                part%last_cgf(SIZE(basis%last_cgf, 1), part%nset), &
                part%first_sgf(SIZE(basis%first_sgf, 1), part%nset), &
                part%last_sgf(SIZE(basis%last_sgf, 1), part%nset))
      part%cgf_symbol(:) = basis%cgf_symbol(cgf)
      part%norm_cgf(:) = basis%norm_cgf(cgf)
      part%lx(:) = basis%lx(cgf)
      part%ly(:) = basis%ly(cgf)
      part%lz(:) = basis%lz(cgf)
      part%sgf_symbol(:) = basis%sgf_symbol(sgf)
      part%m(:) = basis%m(sgf)
      part%lmax(:) = basis%lmax(sets)
      part%lmin(:) = basis%lmin(sets)
      part%ncgf_set(:) = basis%ncgf_set(sets)
      part%nsgf_set(:) = basis%nsgf_set(sets)
      part%nshell(:) = basis%nshell(sets)
      part%l(:, :) = basis%l(:, sets)
      part%n(:, :) = basis%n(:, sets)
      part%pgf_radius(:, :) = 0.0_dp
      part%zet(:, :) = 0.0_dp
      part%gcc(:, :, :) = 0.0_dp
      part%cphi(:, :) = 0.0_dp
      part%ccon(:, :) = 0.0_dp
      part%sphi(:, :) = 0.0_dp
      part%scon(:, :) = 0.0_dp
      ! indices of the contracted and spherical functions, counted within the new basis set
      n_cgf = 0
      n_sgf = 0
      DO jset = 1, SIZE(sets)
         iset = sets(jset)
         first_cgf = basis%first_cgf(1, iset)
         last_cgf = basis%last_cgf(basis%nshell(iset), iset)
         first_sgf = basis%first_sgf(1, iset)
         last_sgf = basis%last_sgf(basis%nshell(iset), iset)
         part%first_cgf(:, jset) = basis%first_cgf(:, iset) - first_cgf + n_cgf + 1
         part%last_cgf(:, jset) = basis%last_cgf(:, iset) - first_cgf + n_cgf + 1
         part%first_sgf(:, jset) = basis%first_sgf(:, iset) - first_sgf + n_sgf + 1
         part%last_sgf(:, jset) = basis%last_sgf(:, iset) - first_sgf + n_sgf + 1
         jpgf = 0
         DO ipgf = 1, basis%npgf(iset)
            IF (.NOT. is_kept_pgf(ipgf, iset)) CYCLE
            jpgf = jpgf + 1
            part%zet(jpgf, jset) = basis%zet(ipgf, iset)
            part%pgf_radius(jpgf, jset) = basis%pgf_radius(ipgf, iset)
            part%gcc(jpgf, :, jset) = basis%gcc(ipgf, :, iset)
         END DO
         part%npgf(jset) = jpgf
         part%set_radius(jset) = MAXVAL(part%pgf_radius(1:jpgf, jset))
         n_cgf = n_cgf + last_cgf - first_cgf + 1
         n_sgf = n_sgf + last_sgf - first_sgf + 1
      END DO
      part%kind_radius = MAXVAL(part%set_radius)
      part%short_kind_radius = MIN(basis%short_kind_radius, part%kind_radius)

   END SUBROUTINE basis_set_of_marked_primitives

! **************************************************************************************************
!> \brief Diffuse and steep parts of the contracted functions of the sets with diffuse and steep
!>        primitives. v_μ is the weighted least-squares fit of ϕ_μ by the diffuse primitives g_p of
!>        the set with the same l,
!>
!>           v_μ = Σ_(p diffuse) g_p T_pμ,   T_pμ = Σ_(q diffuse) [D (D S D)⁺ D]_pq ⟨g_q|r⁸|ϕ_μ⟩,
!>
!>           S_pq = ⟨g_p|r⁸|g_q⟩,   D_pq = δ_pq/√S_pp  (normalised primitives in the pseudo-inverse),
!>
!>           h_μ = ϕ_μ - v_μ.
!>
!>        The weight r⁸ suppresses the tail of h_μ: Σˣ leaves out the products of the h_μ of two
!>        different atoms, and without the weight h_μ has a small tail that reaches the neighbouring
!>        atoms.
!>
!>        The diffuse primitives with their contraction coefficients
!>        themselves can be many times larger than ϕ_μ when a contraction has steep and diffuse
!>        primitives with large coefficients of opposite sign; Σˣ of a band would then be a small
!>        difference of large terms.
!> \param basis ...
!> \param is_diffuse_pgf diffuse primitives (primitive, set)
!> \param is_steep_pgf steep primitives (primitive, set)
!> \param valence on input the diffuse primitives with the contraction coefficients of ϕ_μ
!>        (basis_set_of_marked_primitives), on output the v_μ
!> \param steep on input ϕ_μ of the sets with a steep primitive (basis_set_of_marked_primitives of all
!>        their primitives), on output the h_μ
! **************************************************************************************************
   SUBROUTINE fit_diffuse_parts_of_mixed_sets(basis, is_diffuse_pgf, is_steep_pgf, valence, steep)
      TYPE(gto_basis_set_type), POINTER                  :: basis
      LOGICAL, INTENT(IN)                                :: is_diffuse_pgf(:, :), is_steep_pgf(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: valence, steep

      INTEGER                                            :: i, ipgf, iset, l, n_diffuse, n_pgf, &
                                                            n_shell, set_h, set_v
      INTEGER, ALLOCATABLE                               :: diffuse(:), shells(:)
      REAL(KIND=dp), ALLOCATABLE                         :: norm_diffuse(:), overlap_diffuse(:, :), &
                                                            overlap_pgf(:, :), pinv_diffuse(:, :)

      set_v = 0
      set_h = 0
      DO iset = 1, basis%nset
         IF (ANY(is_diffuse_pgf(:, iset))) set_v = set_v + 1
         IF (ANY(is_steep_pgf(:, iset))) set_h = set_h + 1
         IF (.NOT. (ANY(is_diffuse_pgf(:, iset)) .AND. ANY(is_steep_pgf(:, iset)))) CYCLE
         n_pgf = basis%npgf(iset)
         n_diffuse = COUNT(is_diffuse_pgf(1:n_pgf, iset))
         ALLOCATE (diffuse(n_diffuse), norm_diffuse(n_diffuse))
         diffuse(:) = PACK([(ipgf, ipgf=1, n_pgf)], is_diffuse_pgf(1:n_pgf, iset))
         DO l = basis%lmin(iset), basis%lmax(iset)
            n_shell = COUNT(basis%l(1:basis%nshell(iset), iset) == l)
            IF (n_shell == 0) CYCLE
            ALLOCATE (shells(n_shell), overlap_pgf(n_pgf, n_pgf), &
                      overlap_diffuse(n_diffuse, n_diffuse), pinv_diffuse(n_diffuse, n_diffuse))
            shells(:) = PACK([(i, i=1, basis%nshell(iset))], basis%l(1:basis%nshell(iset), iset) == l)
            ! ⟨g_p|r⁸|g_q⟩ is the radial overlap of primitives r^l' exp(-ζ r²) with l' = l + 4
            CALL sg_overlap(overlap_pgf, l + 4, basis%zet(1:n_pgf, iset), basis%zet(1:n_pgf, iset))
            ! pseudo-inverse of ⟨g_p|r⁸|g_q⟩ from the overlap of the normalised diffuse primitives
            norm_diffuse(:) = 1.0_dp/SQRT([(overlap_pgf(diffuse(i), diffuse(i)), i=1, n_diffuse)])
            overlap_diffuse(:, :) = overlap_pgf(diffuse, diffuse)* &
                                    SPREAD(norm_diffuse, 1, n_diffuse)* &
                                    SPREAD(norm_diffuse, 2, n_diffuse)
            CALL get_pseudo_inverse_diag(overlap_diffuse, pinv_diffuse, eps_pseudo_inverse)
            pinv_diffuse(:, :) = pinv_diffuse*SPREAD(norm_diffuse, 1, n_diffuse)* &
                                 SPREAD(norm_diffuse, 2, n_diffuse)

            ! v_μ = Σ_p g_p T_pμ, h_μ = ϕ_μ - v_μ (the rows of the diffuse primitives change); v_μ and
            ! h_μ keep the norm factor norm_cgf of ϕ_μ
            valence%gcc(1:n_diffuse, shells, set_v) = &
               MATMUL(pinv_diffuse, MATMUL(overlap_pgf(diffuse, :), basis%gcc(1:n_pgf, shells, iset)))
            steep%gcc(diffuse, shells, set_h) = steep%gcc(diffuse, shells, set_h) - &
                                                valence%gcc(1:n_diffuse, shells, set_v)
            DEALLOCATE (shells, overlap_pgf, overlap_diffuse, pinv_diffuse)
         END DO
         DEALLOCATE (diffuse, norm_diffuse)
      END DO

   END SUBROUTINE fit_diffuse_parts_of_mixed_sets

! **************************************************************************************************
!> \brief Least-squares fit of the Kohn-Sham orbitals by the diffuse parts v_μ of the AO functions
!>        (all-electron GW), for χ, W and Σᶜ:
!>
!>           C̃_μn(k) = Σ_νλ [Sᵛᵛ(k)]⁺_μν Sᵛᵠ_νλ(k) C_λn(k),
!>
!>           Sᵛᵛ_μν(k) = Σ_R exp(2πik·R) ⟨v_μ,0|v_ν,R⟩,   Sᵛᵠ_νλ(k) = Σ_R exp(2πik·R) ⟨v_ν,0|ϕ_λ,R⟩.
!>
!>        μ, ν run over the diffuse parts (rows bs_env%valence_aos of C̃, the other rows are zero),
!>        λ over all AO functions. Σ_μ C̃_μn(k) v_μ is the function closest to ψ_n(k) in the span of
!>        the diffuse parts. Copying C_μn(k) to the diffuse parts instead would keep the diffuse
!>        primitives of contractions whose steep primitives cancel them near the nucleus.
!>        Sᵛᵛ(k) is singular when a set has more contractions than diffuse primitives; ⁺ is the
!>        pseudo-inverse without the eigenvalues below eps_pseudo_inverse.
!>
!>        The valence weight w_n(k) = C̃_n(k)† Sᵛᵛ(k) C̃_n(k) is about 1 for the valence and
!>        conduction bands and well below 0.1 for the high bands that are mostly made of steep
!>        functions (keV above the valence band maximum). Their part of χ and Σᶜ is negligible
!>        (weight over energy), but they set the energy range of the minimax grids;
!>        bs_env%n_mo_retained is lowered to the highest band with w_n(k) >= 0.1 at all k points,
!>        so that they are left out of G in χ and Σᶜ. An occupied band above the frozen core with
!>        w_n(k) < 0.1 aborts, one with w_n(k) < 0.9 gives a warning
!>        (G₀W₀ gaps of ZnO with such a band were 0.2 to 1.2 eV too large).
!>
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE project_mo_coeff_onto_valence_basis(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'project_mo_coeff_onto_valence_basis'
      REAL(KIND=dp), PARAMETER :: accurate_valence_weight = 0.90_dp, &
         valence_weight_threshold = 0.1_dp

      CHARACTER(LEN=512)                                 :: message
      INTEGER                                            :: handle, i_col, i_kp, i_mo, &
                                                            i_mo_smallest, i_row, ispin, n_ao, &
                                                            n_col_local, n_mo, n_row_local, n_val
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: smallest_occupied_weight
      REAL(KIND=dp), ALLOCATABLE                         :: valence_weight(:), valence_weight_k(:)
      TYPE(cp_cfm_type)                                  :: c_tilde, embedding, overlap_vphi, &
                                                            overlap_vv, pinv_vv, work_v_mo, work_vv
      TYPE(cp_fm_struct_type), POINTER                   :: struct_ao_v, struct_v_ao, struct_v_mo, &
                                                            struct_vv
      TYPE(cp_fm_type)                                   :: fm_im_vphi, fm_im_vv, fm_re_vphi, &
                                                            fm_re_vv
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: images_vphi, images_vv
      TYPE(kpoint_type), POINTER                         :: image_map_vphi, image_map_vv

      CALL timeset(routineN, handle)

      CALL cp_cfm_get_info(bs_env%cfm_mo_coeff_kp(1, 1), nrow_global=n_ao, ncol_global=n_mo)
      n_val = SIZE(bs_env%valence_aos)

      ! ⟨v_μ,0|v_ν,R⟩ and ⟨v_ν,0|ϕ_λ,R⟩ on all cells R where they are nonzero
      CALL overlap_images_of_basis_sets(qs_env, bs_env%basis_set_AO_valence, &
                                        bs_env%basis_set_AO_valence, "S_vv", image_map_vv, &
                                        images_vv)
      CALL overlap_images_of_basis_sets(qs_env, bs_env%basis_set_AO_valence, bs_env%basis_set_AO, &
                                        "S_vphi", image_map_vphi, images_vphi)

      ASSOCIATE (context => bs_env%cfm_s_kp(1)%matrix_struct%context, &
                 para_env => bs_env%cfm_s_kp(1)%matrix_struct%para_env)
         CALL cp_fm_struct_create(struct_vv, context=context, nrow_global=n_val, &
                                  ncol_global=n_val, para_env=para_env)
         CALL cp_fm_struct_create(struct_v_ao, context=context, nrow_global=n_val, &
                                  ncol_global=n_ao, para_env=para_env)
         CALL cp_fm_struct_create(struct_v_mo, context=context, nrow_global=n_val, &
                                  ncol_global=n_mo, para_env=para_env)
         CALL cp_fm_struct_create(struct_ao_v, context=context, nrow_global=n_ao, &
                                  ncol_global=n_val, para_env=para_env)
      END ASSOCIATE
      CALL cp_fm_create(fm_re_vv, struct_vv)
      CALL cp_fm_create(fm_im_vv, struct_vv)
      CALL cp_fm_create(fm_re_vphi, struct_v_ao)
      CALL cp_fm_create(fm_im_vphi, struct_v_ao)
      CALL cp_cfm_create(overlap_vv, struct_vv)
      CALL cp_cfm_create(pinv_vv, struct_vv)
      CALL cp_cfm_create(work_vv, struct_vv)
      CALL cp_cfm_create(overlap_vphi, struct_v_ao)
      CALL cp_cfm_create(c_tilde, struct_v_mo)
      CALL cp_cfm_create(work_v_mo, struct_v_mo)

      ! embedding E_μ'μ = 1 for the AO row μ' = valence_aos(μ) of the diffuse part μ
      CALL cp_cfm_create(embedding, struct_ao_v)
      CALL cp_cfm_get_info(embedding, nrow_local=n_row_local, ncol_local=n_col_local, &
                           row_indices=row_indices, col_indices=col_indices)
      embedding%local_data(:, :) = z_zero
      DO i_col = 1, n_col_local
         DO i_row = 1, n_row_local
            IF (row_indices(i_row) == bs_env%valence_aos(col_indices(i_col))) THEN
               embedding%local_data(i_row, i_col) = z_one
            END IF
         END DO
      END DO

      ALLOCATE (valence_weight(n_mo), SOURCE=HUGE(1.0_dp))
      ALLOCATE (valence_weight_k(n_mo))
      smallest_occupied_weight = HUGE(1.0_dp)
      i_mo_smallest = 0
      CALL cp_cfm_get_info(c_tilde, nrow_local=n_row_local, ncol_local=n_col_local, &
                           col_indices=col_indices)
      ALLOCATE (bs_env%cfm_mo_coeff_kp_valence(bs_env%nkp_bs_and_DOS, bs_env%n_spin))
      DO i_kp = 1, bs_env%nkp_bs_and_DOS
         CALL overlap_at_kpoint(images_vv, image_map_vv, bs_env%kpoints_DOS%xkp(1:3, i_kp), &
                                fm_re_vv, fm_im_vv, overlap_vv)
         CALL overlap_at_kpoint(images_vphi, image_map_vphi, bs_env%kpoints_DOS%xkp(1:3, i_kp), &
                                fm_re_vphi, fm_im_vphi, overlap_vphi)

         ! pseudo-inverse [Sᵛᵛ(k)]⁺: the diffuse part of a contraction with steep and diffuse
         ! exponents is a combination of the other diffuse functions of its set
         CALL cp_cfm_to_cfm(overlap_vv, pinv_vv)
         CALL cp_cfm_power(pinv_vv, work=work_vv, exponent=-1.0_dp, threshold=eps_pseudo_inverse)

         DO ispin = 1, bs_env%n_spin
            ! C̃(k) = [Sᵛᵛ(k)]⁺ Sᵛᵠ(k) C(k)
            CALL cp_cfm_gemm('N', 'N', n_val, n_mo, n_ao, z_one, overlap_vphi, &
                             bs_env%cfm_mo_coeff_kp(i_kp, ispin), z_zero, work_v_mo)
            CALL cp_cfm_gemm('N', 'N', n_val, n_mo, n_val, z_one, pinv_vv, work_v_mo, z_zero, &
                             c_tilde)
            ASSOCIATE (projected => bs_env%cfm_mo_coeff_kp_valence(i_kp, ispin))
               CALL cp_cfm_create(projected, bs_env%cfm_mo_coeff_kp(i_kp, ispin)%matrix_struct)
               CALL cp_cfm_gemm('N', 'N', n_ao, n_mo, n_val, z_one, embedding, c_tilde, z_zero, &
                                projected)
            END ASSOCIATE

            ! w_n(k) = C̃_n(k)† Sᵛᵛ(k) C̃_n(k)
            CALL cp_cfm_gemm('N', 'N', n_val, n_mo, n_val, z_one, overlap_vv, c_tilde, z_zero, &
                             work_v_mo)
            valence_weight_k(:) = 0.0_dp
            DO i_col = 1, n_col_local
               valence_weight_k(col_indices(i_col)) = &
                  REAL(SUM(CONJG(c_tilde%local_data(1:n_row_local, i_col))* &
                           work_v_mo%local_data(1:n_row_local, i_col)), dp)
            END DO
            CALL c_tilde%matrix_struct%para_env%sum(valence_weight_k)
            valence_weight(:) = MIN(valence_weight, valence_weight_k)

            ! occupied bands in G (above the frozen core) must be described by the diffuse parts
            DO i_mo = bs_env%n_frozen_core_bands + 1, bs_env%n_occ(ispin)
               IF (valence_weight_k(i_mo) < valence_weight_threshold) THEN
                  WRITE (message, '(A,I0,A,I0,A,ES8.1,A)') 'Occupied band ', i_mo, ' at k point ', &
                     i_kp, ' has the valence weight ', valence_weight_k(i_mo), ': the diffuse '// &
                     'parts of the AO functions do not describe it. Raise '// &
                     'GW%SEPARATE_CORE_VALENCE_BASIS or freeze the band with '// &
                     'GW%FROZEN_CORE_BELOW_VBM.'
                  CALL cp_abort(__LOCATION__, TRIM(message))
               END IF
               IF (valence_weight_k(i_mo) < smallest_occupied_weight) THEN
                  smallest_occupied_weight = valence_weight_k(i_mo)
                  i_mo_smallest = i_mo
               END IF
            END DO
         END DO
      END DO

      CALL cp_cfm_release(overlap_vv)
      CALL cp_cfm_release(pinv_vv)
      CALL cp_cfm_release(work_vv)
      CALL cp_cfm_release(overlap_vphi)
      CALL cp_cfm_release(c_tilde)
      CALL cp_cfm_release(work_v_mo)
      CALL cp_cfm_release(embedding)
      CALL cp_fm_release(fm_re_vv)
      CALL cp_fm_release(fm_im_vv)
      CALL cp_fm_release(fm_re_vphi)
      CALL cp_fm_release(fm_im_vphi)
      CALL cp_fm_struct_release(struct_vv)
      CALL cp_fm_struct_release(struct_v_ao)
      CALL cp_fm_struct_release(struct_v_mo)
      CALL cp_fm_struct_release(struct_ao_v)
      CALL dbcsr_deallocate_matrix_set(images_vv)
      CALL dbcsr_deallocate_matrix_set(images_vphi)
      CALL release_neighbor_list_sets(image_map_vv%sab_nl)
      CALL release_neighbor_list_sets(image_map_vphi%sab_nl)
      CALL kpoint_release(image_map_vv)
      CALL kpoint_release(image_map_vphi)

      DO i_mo = MIN(bs_env%n_mo_retained, n_mo), MAXVAL(bs_env%n_occ(1:bs_env%n_spin)) + 2, -1
         IF (valence_weight(i_mo) >= valence_weight_threshold) EXIT
      END DO
      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A,F4.1,A,T71,I10)') 'Bands with valence weight below', &
            valence_weight_threshold, &
            ' left out of G in χ and Σᶜ', MIN(bs_env%n_mo_retained, n_mo) - i_mo
         IF (i_mo_smallest > 0) THEN
            WRITE (bs_env%unit_nr, '(T2,A,T61,I10,F10.4)') &
               'Occupied band with the smallest valence weight, weight', i_mo_smallest, &
               smallest_occupied_weight
         END IF
      END IF
      IF (smallest_occupied_weight < accurate_valence_weight) THEN
         WRITE (message, '(A,I0,A,F6.3,A)') 'The diffuse parts of the AO functions describe '// &
            'the occupied band ', i_mo_smallest, ' only with the weight ', smallest_occupied_weight, &
            ', which may make χ, W and Σᶜ inaccurate. Compare the results with those of a larger '// &
            'GW%SEPARATE_CORE_VALENCE_BASIS.'
         CPWARN(TRIM(message))
      END IF
      bs_env%n_mo_retained = i_mo

      CALL timestop(handle)

   END SUBROUTINE project_mo_coeff_onto_valence_basis

! **************************************************************************************************
!> \brief Overlap ⟨a_μ,0|b_ν,R⟩ of two basis sets on all cells R where it is nonzero; the image
!>        map is built from the non-symmetric neighbor list of the pairs (a,b), since the image map
!>        of the SCF need not contain both R and -R.
!> \param qs_env ...
!> \param basis_a basis set of the rows
!> \param basis_b basis set of the columns
!> \param name ...
!> \param image_map cells R and neighbor list of the pairs (a,b), released by the caller
!> \param images overlap on the cells R, released by the caller
! **************************************************************************************************
   SUBROUTINE overlap_images_of_basis_sets(qs_env, basis_a, basis_b, name, image_map, images)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(gto_basis_set_p_type), DIMENSION(:)           :: basis_a, basis_b
      CHARACTER(LEN=*), INTENT(IN)                       :: name
      TYPE(kpoint_type), POINTER                         :: image_map
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: images

      INTEGER                                            :: img, natom, nimages
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_bsize, row_bsize
      TYPE(coulomb_operator_type)                        :: identity
      TYPE(dbcsr_distribution_type)                      :: dbcsr_dist
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:)        :: overlap
      TYPE(distribution_2d_type), POINTER                :: dist_2d
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: nl_ab
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, distribution_2d=dist_2d, particle_set=particle_set, &
                      qs_kind_set=qs_kind_set, para_env=para_env, natom=natom)
      identity%potential_type = do_potential_id

      NULLIFY (nl_ab, image_map)
      CALL build_2c_neighbor_lists(nl_ab, basis_a, basis_b, identity, name, qs_env, &
                                   sym_ij=.FALSE., dist_2d=dist_2d)
      CALL kpoint_create(image_map)
      CALL kpoint_init_cell_index(image_map, nl_ab, para_env, nimages)
      ALLOCATE (row_bsize(natom), col_bsize(natom))
      CALL get_particle_set(particle_set, qs_kind_set, nsgf=row_bsize, basis=basis_a)
      CALL get_particle_set(particle_set, qs_kind_set, nsgf=col_bsize, basis=basis_b)
      CALL cp_dbcsr_dist2d_to_dist(dist_2d, dbcsr_dist)
      ALLOCATE (overlap(nimages))
      DO img = 1, nimages
         CALL dbcsr_create(overlap(img), name, dbcsr_dist, dbcsr_type_no_symmetry, row_bsize, &
                           col_bsize)
      END DO
      DEALLOCATE (row_bsize, col_bsize)
      CALL build_2c_integrals(overlap, 0.0_dp, qs_env, nl_ab, basis_a, basis_b, identity, &
                              do_kpoints=.TRUE., ext_kpoints=image_map)

      NULLIFY (images)
      CALL dbcsr_allocate_matrix_set(images, 1, nimages)
      DO img = 1, nimages
         ALLOCATE (images(1, img)%matrix)
         CALL dbcsr_copy(images(1, img)%matrix, overlap(img))
         CALL dbcsr_release(overlap(img))
      END DO
      CALL dbcsr_distribution_release(dbcsr_dist)

   END SUBROUTINE overlap_images_of_basis_sets

! **************************************************************************************************
!> \brief S_μν(k) = Σ_R exp(2πik·R) ⟨a_μ,0|b_ν,R⟩ from the images of overlap_images_of_basis_sets.
!> \param images ...
!> \param image_map ...
!> \param xkp k point in units of the reciprocal lattice vectors
!> \param fm_re work matrix with the shape of S(k)
!> \param fm_im work matrix with the shape of S(k)
!> \param overlap_k S(k)
! **************************************************************************************************
   SUBROUTINE overlap_at_kpoint(images, image_map, xkp, fm_re, fm_im, overlap_k)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: images
      TYPE(kpoint_type), POINTER                         :: image_map
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xkp
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_re, fm_im
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: overlap_k

      TYPE(dbcsr_type)                                   :: s_im, s_re

      CALL dbcsr_create(s_re, template=images(1, 1)%matrix)
      CALL cp_dbcsr_alloc_block_from_nbl(s_re, image_map%sab_nl)
      CALL dbcsr_set(s_re, 0.0_dp)
      CALL dbcsr_create(s_im, template=s_re)
      CALL cp_dbcsr_alloc_block_from_nbl(s_im, image_map%sab_nl)
      CALL dbcsr_set(s_im, 0.0_dp)
      CALL rskp_transform(s_re, s_im, images, 1, xkp, image_map%cell_to_index, image_map%sab_nl)
      CALL copy_dbcsr_to_fm(s_re, fm_re)
      CALL copy_dbcsr_to_fm(s_im, fm_im)
      CALL cp_fm_to_cfm(fm_re, fm_im, overlap_k)
      CALL dbcsr_release(s_re)
      CALL dbcsr_release(s_im)

   END SUBROUTINE overlap_at_kpoint

! **************************************************************************************************
!> \brief Length of the shortest nonzero lattice vector L = n1 a1 + n2 a2 + n3 a3 with n_i = 0 in
!>        non-periodic directions (|n_i| <= 2 covers any reasonably reduced cell).
!> \param cell ...
!> \return ...
! **************************************************************************************************
   FUNCTION shortest_periodic_lattice_vector(cell) RESULT(l_min)
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp)                                      :: l_min

      INTEGER                                            :: n1, n2, n3, nmax(3), periodic(3)
      REAL(KIND=dp)                                      :: vec(3)

      CALL get_cell(cell=cell, periodic=periodic)
      nmax(:) = 2*periodic(:)
      l_min = HUGE(1.0_dp)
      DO n1 = -nmax(1), nmax(1)
         DO n2 = -nmax(2), nmax(2)
            DO n3 = -nmax(3), nmax(3)
               IF (n1 == 0 .AND. n2 == 0 .AND. n3 == 0) CYCLE
               vec(:) = REAL(n1, dp)*cell%hmat(:, 1) + REAL(n2, dp)*cell%hmat(:, 2) + &
                        REAL(n3, dp)*cell%hmat(:, 3)
               l_min = MIN(l_min, NORM2(vec))
            END DO
         END DO
      END DO
   END FUNCTION shortest_periodic_lattice_vector

! **************************************************************************************************
!> \brief Sets internal GW heuristics that are not exposed as user input.
!> \param bs_env ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE set_heuristic_parameters(bs_env, qs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), OPTIONAL, POINTER       :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'set_heuristic_parameters'
      REAL(KIND=dp), PARAMETER :: regularization_ri_non_periodic_and_gamma = 1.0E-6_dp

      INTEGER                                            :: exchange_grid(3), handle, u
      LOGICAL                                            :: do_BvK_cell
      TYPE(cell_type), POINTER                           :: cell

      CALL timeset(routineN, handle)

      ! Use a 16-parameter Padé fit; cap it at the available fit frequencies below.
      bs_env%nparam_pade = 16

      IF (bs_env%input_regularization_minimax > -1.0E-12_dp) THEN
         bs_env%regularization_minimax = bs_env%input_regularization_minimax
      ELSE
         ! for periodic systems and for 20 minimax points, we use a regularized minimax mesh
         ! (from experience: regularized minimax meshes converge faster for periodic systems
         !  and for 20 pts)
         IF (bs_env%do_periodic .OR. bs_env%num_time_freq_points >= 20) THEN
            bs_env%regularization_minimax = 1.0E-6_dp
         ELSE
            bs_env%regularization_minimax = 0.0_dp
         END IF
      END IF

      bs_env%eps_atom_grid_2d_mat = 1.0E-50_dp

      ! Tie rule of the RI-RS grid selection: lexicographic in the atom-relative coordinates for
      ! periodic Γ-only RI-RS GW, whose grids are copied to translated images; elsewhere the
      ! first point within 1e-8 of the maximum.
      SELECT CASE (bs_env%gw_implementation)
      CASE (ri_rs_Gamma, ri_rs_Gamma_static_cohsex)
         bs_env%ri_rs%grid_opt%reproducible_ties = bs_env%do_periodic
      CASE DEFAULT
         bs_env%ri_rs%grid_opt%reproducible_ties = .FALSE.
      END SELECT

      ! Operator v of the RI metric M_PQ = (P|v|Q) and of the 3-center integrals (μ ν|v|P):
      ! erfc(ω r)/r for full-k RI-RS GW and for the Γ-point W, truncated Coulomb
      ! otherwise (the truncated-Coulomb v(k) vanishes on |k| = 2 π j/R, where the fit is unconstrained).
      IF (bs_env%gw_implementation == ri_rs_kp) THEN
         ! RI metric, TIKHONOV, REGULARIZATION_RI and AO radius of the periodic RI-RS with k-points
         bs_env%regularization_RI = bs_env%input_regularization_RI
         CALL set_ri_rs_kp_defaults(bs_env%ri_rs, bs_env%ri_metric, bs_env%regularization_RI, &
                                    bs_env%do_gw)
      ELSE
         ! Γ-point W: v(r) = erfc(ω r)/r; otherwise v(r) = θ(R - r)/r
         CALL set_ri_rs_gamma_ri_metric(bs_env%ri_metric, bs_env%gamma_point_W)
      END IF

      bs_env%eps_eigval_mat_RI = 0.0_dp

      ! k points: regularization_RI is set with the RI metric above
      IF (bs_env%gw_implementation /= ri_rs_kp) THEN
         IF (bs_env%input_regularization_RI >= 0.0_dp) THEN
            bs_env%regularization_RI = bs_env%input_regularization_RI
         ELSE IF ((bs_env%gamma_point_W .OR. bs_env%gw_implementation == ri_rs_non_periodic .OR. &
                   bs_env%gw_implementation == ri_rs_non_periodic_static_cohsex) .AND. &
                  .NOT. (bs_env%auto_ri%enabled .AND. .NOT. bs_env%do_periodic)) THEN
            ! Γ-point W (also with AUTO_RI) and molecular RI-RS: ε of the smooth regularized
            ! inverse of the metric (compute_Minv_Gamma)
            bs_env%regularization_RI = regularization_ri_non_periodic_and_gamma
         ELSE
            ! default case:

            ! 1. for periodic systems, we use the regularized resolution of the identity per default
            bs_env%regularization_RI = 1.0E-2_dp

            ! 2. for molecules, no regularization is necessary
            IF (.NOT. bs_env%do_periodic) bs_env%regularization_RI = 0.0_dp

         END IF
      END IF
      ! Coulomb operator for the exchange self-energy. Periodic systems use the truncated
      ! operator described by Guidon, VandeVondele, and Hutter, JCTC 5, 3010 (2009).
      IF (bs_env%do_periodic) THEN
         do_BvK_cell = bs_env%gw_implementation == tensor_kp .OR. &
                       bs_env%gw_implementation == ri_rs_kp
         SELECT CASE (bs_env%gw_implementation)
         CASE (ri_rs_kp)
            ! The Born-von Karman cell follows the SCF k mesh, not the AO image-list extent.
            exchange_grid = bs_env%kpoints_scf_desymm%nkp_grid
         CASE DEFAULT
            exchange_grid = bs_env%cell_grid_scf_desymm
         END SELECT
         CALL trunc_coulomb_for_exchange(qs_env, bs_env%trunc_coulomb, &
                                         rel_cutoff_trunc_coulomb_ri_x=0.5_dp, &
                                         cell_grid=exchange_grid, &
                                         do_BvK_cell=do_BvK_cell)

         ! Γ-only supercell: the lattice-summed truncated operator sum_L θ(R_c - |r + L|)/|r + L|
         ! counts every pair separation once for R_c <= |L_min|/2, half the shortest lattice vector.
         IF (bs_env%gamma_point_W) THEN
            CALL get_qs_env(qs_env, cell=cell)
            bs_env%trunc_coulomb%cutoff_radius = 0.5_dp*shortest_periodic_lattice_vector(cell)
         END IF
      ELSE
         bs_env%trunc_coulomb%potential_type = do_potential_coulomb
         bs_env%trunc_coulomb%cutoff_radius = -1.0_dp
         bs_env%trunc_coulomb%omega = 0.0_dp
         bs_env%trunc_coulomb%filename = ""
      END IF

      u = bs_env%unit_nr
      IF (u > 0) THEN
         IF (bs_env%do_periodic .AND. .NOT. bs_env%do_ri_rs_rpa) THEN
            WRITE (u, FMT="(T2,2A,F21.1,A)") "Cutoff radius for the truncated Coulomb ", &
               "operator in Σ^x:", bs_env%trunc_coulomb%cutoff_radius*angstrom, " Å"
         ELSE IF (bs_env%do_periodic .AND. COUNT(bs_env%periodic /= 0) < 3) THEN
            ! RPA: E^EXX of 1D and 2D cells with the truncated Coulomb operator (3D: Ewald sum)
            WRITE (u, FMT="(T2,2A,F19.1,A)") "Cutoff radius for the truncated Coulomb ", &
               "operator in E^EXX:", bs_env%trunc_coulomb%cutoff_radius*angstrom, " Å"
         END IF
         SELECT CASE (bs_env%ri_metric%potential_type)
         CASE (do_potential_short)
            ! ⁻¹ takes three bytes more than two columns: column 83 in bytes is column 80 on screen.
            WRITE (u, FMT="(T2,A,T73,F11.2)") "Attenuation of the RI metric (bohr⁻¹)", &
               bs_env%ri_metric%omega
         CASE (do_potential_truncated)
            WRITE (u, FMT="(T2,2A,F15.1,A)") "Cutoff radius for the truncated Coulomb ", &
               "operator in RI metric:", bs_env%ri_metric%cutoff_radius*angstrom, " Å"
         END SELECT
         IF (bs_env%num_time_freq_points < 35) THEN
            WRITE (u, FMT="(T2,A,ES38.1)") "Regularization parameter of minimax grids", &
               bs_env%regularization_minimax
         END IF
         IF (bs_env%ac_method == gw_ac_nevanlinna .AND. .NOT. bs_env%do_ri_rs_rpa) THEN
            WRITE (u, FMT="(T2,A,ES31.1)") "SVD cutoff of minimax weights for Σ(iτ) -> Σ(iω)", &
               nevanlinna_rcond_weights
         END IF
         IF (bs_env%gw_implementation == ri_rs_kp) THEN
            WRITE (u, FMT="(T2,A,T72,A9)") "Coulomb matrix V(q) from", "Ewald sum"
            IF (ALL(bs_env%periodic == [1, 1, 0])) THEN
               WRITE (u, FMT="(T2,A,I43)") "Lattice sum size for 2D V(q=0) body:", bs_env%size_lattice_sum_V
            END IF
         ELSE IF (bs_env%do_periodic) THEN
            WRITE (u, FMT="(T2,A,I53)") "Lattice sum size for V(k):", bs_env%size_lattice_sum_V
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE set_heuristic_parameters

! **************************************************************************************************
!> \brief Sets up the RI basis, its matrix distributions, and M^-1(k=0).
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE get_RI_basis(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_RI_basis'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL set_AO_RI_basis_function_indices(qs_env, bs_env)
      CALL setup_kpoints_chi_eps_W(bs_env, bs_env%kpoints_chi_eps_W)
      IF (bs_env%gw_implementation == tensor_kp .OR. &
          bs_env%gw_implementation == ri_rs_kp) THEN
         CALL setup_cells_3c(qs_env, bs_env)
      END IF
      CALL set_parallelization_parameters(qs_env, bs_env)
      CALL allocate_matrices(qs_env, bs_env)
      IF (bs_env%gw_implementation /= tensor_kp .AND. &
          bs_env%gw_implementation /= ri_rs_kp) THEN
         CALL compute_Minv_Gamma(qs_env, bs_env)
      END IF

      CALL timestop(handle)

   END SUBROUTINE get_RI_basis

! **************************************************************************************************
!> \brief Determines the AO and RI basis-function indices for every atom.
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE set_AO_RI_basis_function_indices(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'set_AO_RI_basis_function_indices'

      INTEGER                                            :: handle, iatom, ikind, &
                                                            max_AO_bf_per_atom, n_ao_test, n_atom, &
                                                            n_kind, n_RI, u
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      ! determine RI basis set size
      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set)

      n_kind = SIZE(qs_kind_set)
      n_atom = bs_env%n_atom

      DO ikind = 1, n_kind
         CALL get_qs_kind(qs_kind_set(ikind), basis_set=basis, basis_type="RI_AUX")
         CPASSERT(ASSOCIATED(basis))
      END DO

      ALLOCATE (bs_env%i_RI_start_from_atom(n_atom))
      ALLOCATE (bs_env%i_RI_end_from_atom(n_atom))
      ALLOCATE (bs_env%i_ao_start_from_atom(n_atom))
      ALLOCATE (bs_env%i_ao_end_from_atom(n_atom))

      n_RI = 0
      DO iatom = 1, n_atom
         bs_env%i_RI_start_from_atom(iatom) = n_RI + 1
         n_RI = n_RI + bs_env%sizes_RI(iatom)
         bs_env%i_RI_end_from_atom(iatom) = n_RI
      END DO
      bs_env%n_RI = n_RI

      max_AO_bf_per_atom = 0
      n_ao_test = 0
      DO iatom = 1, n_atom
         bs_env%i_ao_start_from_atom(iatom) = n_ao_test + 1
         n_ao_test = n_ao_test + bs_env%sizes_AO(iatom)
         bs_env%i_ao_end_from_atom(iatom) = n_ao_test
         max_AO_bf_per_atom = MAX(max_AO_bf_per_atom, bs_env%sizes_AO(iatom))
      END DO
      CPASSERT(n_ao_test == bs_env%n_ao)
      bs_env%max_AO_bf_per_atom = max_AO_bf_per_atom

      u = bs_env%unit_nr
      IF (bs_env%auto_ri%enabled) THEN
         CPASSERT(bs_env%auto_ri%ready)
      ELSE IF (u > 0) THEN
         WRITE (u, FMT="(T2,A)") " "
         IF (bs_env%do_ri_rs_rpa) THEN
            WRITE (u, FMT="(T2,2A,T75,I8)") "Number of auxiliary Gaussian basis functions ", &
               "for χ, ε", n_RI
         ELSE
            WRITE (u, FMT="(T2,2A,T75,I8)") "Number of auxiliary Gaussian basis functions ", &
               "for χ, ε, W", n_RI
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE set_AO_RI_basis_function_indices

! **************************************************************************************************
!> \brief Sets the reciprocal mesh used for χ, ε, and W: the SCF mesh for full-k RI-RS GW, the mesh
!>        KPOINTS_W and a twice finer mesh for the k-point extrapolation of W in tensor-based small-cell
!>        GW, and the single point q = 0 otherwise (large-cell Γ-point GW and molecules).
!> \param bs_env ...
!> \param kpoints_chi_eps_W reciprocal mesh used for χ, ε, and W
! **************************************************************************************************
   SUBROUTINE setup_kpoints_chi_eps_W(bs_env, kpoints_chi_eps_W)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(kpoint_type), POINTER                         :: kpoints_chi_eps_W

      CHARACTER(LEN=*), PARAMETER :: routineN = 'setup_kpoints_chi_eps_W'

      INTEGER                                            :: handle, i_dim, nkp, nkp_extra, nkp_orig, &
                                                            u
      INTEGER, DIMENSION(3)                              :: nkp_grid, nkp_grid_extra, periodic
      REAL(KIND=dp)                                      :: n_dim_inv

      CALL timeset(routineN, handle)

      ! routine adapted from mp2_integrals.F
      NULLIFY (kpoints_chi_eps_W)
      CALL kpoint_create(kpoints_chi_eps_W)

      kpoints_chi_eps_W%kp_scheme = "GENERAL"
      IF (ASSOCIATED(bs_env%kpoints_scf_desymm)) THEN
         kpoints_chi_eps_W%rskp_transform = bs_env%kpoints_scf_desymm%rskp_transform
      END IF

      periodic(1:3) = bs_env%periodic(1:3)

      SELECT CASE (bs_env%gw_implementation)
      CASE (ri_rs_kp)

         ! periodic RI-RS evaluates χ, ε and W on the SCF mesh
         nkp_grid(1:3) = bs_env%kpoints_scf_desymm%nkp_grid(1:3)
         nkp_grid_extra(1:3) = 1

      CASE (tensor_kp)

         ! mesh 1: KPOINTS_W, or four times the SCF mesh for the default -1 -1 -1;
         ! mesh 2, for the k-point extrapolation of W: twice as fine as mesh 1
         IF (ALL(bs_env%nkp_grid_chi_eps_W_input(1:3) > 0)) THEN
            ! N = 1 along a periodic direction puts k = 0, where V(k) diverges, into the mesh,
            ! with a negative extrapolation weight
            IF (ANY(periodic == 1 .AND. bs_env%nkp_grid_chi_eps_W_input(1:3) == 1)) THEN
               CALL cp_abort(__LOCATION__, &
                             "KPOINTS_W needs N >= 2 along periodic directions, or the default -1 -1 -1.")
            END IF
            nkp_grid(1:3) = bs_env%nkp_grid_chi_eps_W_input(1:3)
         ELSE IF (ALL(bs_env%nkp_grid_chi_eps_W_input(1:3) == -1)) THEN
            nkp_grid(1:3) = 4*bs_env%kpoints_scf_desymm%nkp_grid(1:3)
         ELSE
            CPABORT("An error occured when setting up the k-mesh for W.")
         END IF
         DO i_dim = 1, 3
            SELECT CASE (periodic(i_dim))
            CASE (0)
               nkp_grid(i_dim) = 1
               nkp_grid_extra(i_dim) = 1
            CASE (1)
               nkp_grid_extra(i_dim) = 2*nkp_grid(i_dim)
            CASE DEFAULT
               CPABORT("Error in periodicity.")
            END SELECT
         END DO

      CASE DEFAULT

         ! large-cell Γ-point GW and molecules: the single point q = 0, no extrapolation mesh. For
         ! a periodic cell, W is W(q = 0) plus the analytic head-and-wing integral over the
         ! Brillouin zone of the supercell (gw_ri_rs_Gamma_q0_corr).
         nkp_grid(1:3) = 1
         nkp_grid_extra(1:3) = 1

      END SELECT

      nkp_orig = MAX(PRODUCT(nkp_grid)/2, 1)
      nkp_extra = PRODUCT(nkp_grid_extra)/2
      IF (bs_env%gw_implementation == ri_rs_kp) THEN
         nkp_orig = PRODUCT(nkp_grid)
         nkp_extra = 0
         CPASSERT(nkp_orig == bs_env%nkp_scf_desymm)
      END IF

      nkp = nkp_orig + nkp_extra

      kpoints_chi_eps_W%nkp_grid(1:3) = nkp_grid(1:3)
      kpoints_chi_eps_W%nkp = nkp

      bs_env%nkp_grid_chi_eps_W_orig(1:3) = nkp_grid(1:3)
      bs_env%nkp_grid_chi_eps_W_extra(1:3) = nkp_grid_extra(1:3)
      bs_env%nkp_chi_eps_W_orig = nkp_orig
      bs_env%nkp_chi_eps_W_orig_plus_extra = nkp

      ALLOCATE (kpoints_chi_eps_W%xkp(3, nkp), kpoints_chi_eps_W%wkp(nkp))

      IF (bs_env%gw_implementation == ri_rs_kp) THEN
         kpoints_chi_eps_W%xkp = bs_env%kpoints_scf_desymm%xkp(1:3, :)
      ELSE
         CALL compute_xkp(kpoints_chi_eps_W%xkp, 1, nkp_orig, nkp_grid)
         CALL compute_xkp(kpoints_chi_eps_W%xkp, nkp_orig + 1, nkp, nkp_grid_extra)
      END IF

      SELECT CASE (bs_env%gw_implementation)
      CASE (ri_rs_kp)
         kpoints_chi_eps_W%wkp = 1.0_dp/REAL(nkp, dp)
      CASE (tensor_kp)
         ! weights w_k of the two meshes that extrapolate Σ_k w_k W(k) to the infinite mesh,
         ! linear in N_k^(-1/n_dim) for n_dim periodic directions
         CPASSERT(nkp_extra > 0)
         n_dim_inv = 1.0_dp/REAL(SUM(periodic), KIND=dp)
         CALL compute_wkp(kpoints_chi_eps_W%wkp(1:nkp_orig), nkp_orig, nkp_extra, n_dim_inv)
         CALL compute_wkp(kpoints_chi_eps_W%wkp(nkp_orig + 1:nkp), &
                          nkp_extra, nkp_orig, n_dim_inv)
      CASE DEFAULT
         ! the single point q = 0 with weight one
         kpoints_chi_eps_W%wkp(1) = 1.0_dp
      END SELECT

      u = bs_env%unit_nr

      IF (u > 0 .AND. bs_env%do_periodic) THEN
         WRITE (u, FMT="(T2,A)") " "
         SELECT CASE (bs_env%gw_implementation)
         CASE (ri_rs_kp)
            WRITE (u, '(T2,A,T71,3I4)') "K-point mesh for χ, ε, W", nkp_grid
         CASE (tensor_kp)
            WRITE (u, FMT="(T2,1A,T71,3I4)") "K-point mesh 1 for χ, ε, W", nkp_grid(1:3)
            WRITE (u, FMT="(T2,2A,T71,3I4)") "K-point mesh 2 for χ, ε, W ", &
               "(for k-point extrapolation of W)", nkp_grid_extra(1:3)
         CASE DEFAULT
            ! Γ takes one byte more than its column: column 81 in bytes is column 80 on screen.
            IF (bs_env%do_ri_rs_rpa) THEN
               ! the RPA has no Γ-point correction of χ and ε
               WRITE (u, FMT="(T2,A,T76,A)") "K-point mesh for χ, ε", "Γ point"
            ELSE
               WRITE (u, FMT="(T2,A,T61,A)") "K-point mesh for χ, ε, W", "Γ point + correction"
            END IF
         END SELECT
      END IF

      CALL timestop(handle)

   END SUBROUTINE setup_kpoints_chi_eps_W

! **************************************************************************************************
!> \brief ...
!> \brief ...
!> \param wkp ...
!> \param nkp_1 ...
!> \param nkp_2 ...
!> \param exponent ...
! **************************************************************************************************
   SUBROUTINE compute_wkp(wkp, nkp_1, nkp_2, exponent)
      REAL(KIND=dp), DIMENSION(:)                        :: wkp
      INTEGER                                            :: nkp_1, nkp_2
      REAL(KIND=dp)                                      :: exponent

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_wkp'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: nkp_ratio

      CALL timeset(routineN, handle)

      nkp_ratio = REAL(nkp_2, KIND=dp)/REAL(nkp_1, KIND=dp)

      wkp(:) = 1.0_dp/REAL(nkp_1, KIND=dp)/(1.0_dp - nkp_ratio**exponent)

      CALL timestop(handle)

   END SUBROUTINE compute_wkp

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE setup_cells_3c(qs_env, bs_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'setup_cells_3c'
      REAL(KIND=dp), PARAMETER :: heuristic_filter_factor = 1.0E-4_dp

      INTEGER :: atom_i, atom_j, atom_k, block_count, handle, i, i_cell_x, i_size, ikind, img, &
         j_cell, j_cell_max, j_cell_y, j_size, k_cell, k_cell_max, k_cell_z, k_size, &
         nimage_pairs_3c, nimages_3c, nimages_3c_max, nkind, u
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kind_of, n_other_3c_images_max
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: index_to_cell_3c_max, nblocks_3c_max
      INTEGER, DIMENSION(3)                              :: cell_index, cell_max, cell_min, n_max
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: active_cell
      REAL(KIND=dp) :: alpha_ao, alpha_ri, avail_mem_per_proc_GB, cell_dist, cell_radius_3c, dij, &
         dik, distance_to_cell, djk, eps, exp_min_ao, frobenius_norm, mem_3c_GB, &
         mem_occ_per_proc_GB, radius_ao, radius_ao_product, radius_RI
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: radius_ao_kind, radius_RI_kind
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: positions
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: int_3c
      REAL(KIND=dp), DIMENSION(3)                        :: image_scaled, rij, rik, rjk, vec_cell_j, &
                                                            vec_cell_k
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, nkind=nkind, atomic_kind_set=atomic_kind_set, particle_set=particle_set, cell=cell)

      ALLOCATE (radius_ao_kind(nkind), radius_RI_kind(nkind))
      ! for small-cell GW, we need more cells than normally used by the filter bs_env%eps_filter
      ! (in particular for computing the self-energy because of higher number of cells needed)
      eps = bs_env%eps_filter*heuristic_filter_factor
      exp_min_ao = 10.0_dp
      DO ikind = 1, nkind
         alpha_ao = MIN(10.0_dp, min_screening_exponent(bs_env%basis_set_ao(ikind)%gto_basis_set%zet))
         alpha_ri = MIN(10.0_dp, min_screening_exponent(bs_env%basis_set_RI(ikind)%gto_basis_set%zet))
         radius_ao_kind(ikind) = SQRT(-LOG(eps)/alpha_ao)
         radius_RI_kind(ikind) = SQRT(-LOG(eps)/alpha_ri)
         exp_min_ao = MIN(exp_min_ao, alpha_ao)
      END DO
      radius_ao = SQRT(-LOG(eps)/exp_min_ao)
      radius_ao_product = SQRT(-LOG(eps)/(2.0_dp*exp_min_ao))
      radius_RI = MAXVAL(radius_RI_kind)

      CALL get_atomic_kind_set(atomic_kind_set=atomic_kind_set, kind_of=kind_of)

      ! For a 3c integral (μR υS | P0) we have that cell R and cell S need to be within radius_3c
      cell_radius_3c = radius_ao_product + radius_RI + bs_env%ri_metric%cutoff_radius

      n_max(1:3) = bs_env%periodic(1:3)*30

      nimages_3c_max = 0

      cell_min = 0
      cell_max = 0

      DO i_cell_x = -n_max(1), n_max(1)
         DO j_cell_y = -n_max(2), n_max(2)
            DO k_cell_z = -n_max(3), n_max(3)

               cell_index(1:3) = [i_cell_x, j_cell_y, k_cell_z]

               CALL get_cell_dist(cell_index, bs_env%hmat, cell_dist)

               IF (cell_dist < cell_radius_3c) THEN
                  nimages_3c_max = nimages_3c_max + 1
                  cell_min = MIN(cell_min, cell_index)
                  cell_max = MAX(cell_max, cell_index)
               END IF

            END DO
         END DO
      END DO

      ! get index_to_cell_3c_max for the maximum possible cell range;
      ! compute 3c integrals later in this routine and check really which cell is needed
      ALLOCATE (index_to_cell_3c_max(3, nimages_3c_max))

      img = 0
      DO i_cell_x = cell_min(1), cell_max(1)
         DO j_cell_y = cell_min(2), cell_max(2)
            DO k_cell_z = cell_min(3), cell_max(3)

               cell_index(1:3) = [i_cell_x, j_cell_y, k_cell_z]

               CALL get_cell_dist(cell_index, bs_env%hmat, cell_dist)

               IF (cell_dist < cell_radius_3c) THEN
                  img = img + 1
                  index_to_cell_3c_max(1:3, img) = cell_index(1:3)
               END IF

            END DO
         END DO
      END DO

      u = bs_env%unit_nr
      IF (u > 0) THEN
         WRITE (u, FMT="(T2,A,F52.1,A)") "Radius of atomic orbitals", radius_ao*angstrom, " Å"
         WRITE (u, FMT="(T2,A,F55.1,A)") "Radius of RI functions", radius_RI*angstrom, " Å"
      END IF

      IF (bs_env%gw_implementation == ri_rs_kp) THEN
         ! A cell R occurs in a geometrically allowed (jR kS | i0) block iff
         ! some jR is within range of i0: choosing kS = jR satisfies the other two bounds.
         ! RI-RS also folds every grid point on its own into the cell (fractional coordinates in
         ! [-1/2, 1/2] along the periodic directions), so a cell R is also needed when an AO image jR
         ! reaches the cell. Distance of jR to the cell: largest excess of a fractional coordinate
         ! beyond 1/2 times the perpendicular width of the cell (a lower bound of the true distance).
         ALLOCATE (positions(3, bs_env%n_atom), active_cell(nimages_3c_max))
         DO i = 1, bs_env%n_atom
            positions(:, i) = pbc(particle_set(i)%r, cell)
         END DO
         !$OMP PARALLEL DO DEFAULT(NONE) SHARED(active_cell, nimages_3c_max, index_to_cell_3c_max, &
         !$OMP    cell, positions, bs_env, kind_of, radius_ao_kind, radius_RI_kind) &
         !$OMP PRIVATE(vec_cell_j, atom_j, atom_i, rij, image_scaled, distance_to_cell, i)
         DO img = 1, nimages_3c_max
            CALL scaled_to_real(vec_cell_j, REAL(index_to_cell_3c_max(:, img), dp), cell)
            active_cell(img) = .FALSE.
            ao_atoms: DO atom_j = 1, bs_env%n_atom
               image_scaled = MATMUL(cell%h_inv, positions(:, atom_j) + vec_cell_j)
               distance_to_cell = 0.0_dp
               DO i = 1, 3
                  IF (bs_env%periodic(i) == 0) CYCLE
                  distance_to_cell = MAX(distance_to_cell, (ABS(image_scaled(i)) - 0.5_dp)/NORM2(cell%h_inv(i, :)))
               END DO
               IF (distance_to_cell <= MAX(radius_ao_kind(kind_of(atom_j)), bs_env%ri_rs%cutoff_radius_ri_ao)) THEN
                  active_cell(img) = .TRUE.
                  EXIT ao_atoms
               END IF
               DO atom_i = 1, bs_env%n_atom
                  rij = positions(:, atom_j) - positions(:, atom_i) + vec_cell_j
                  IF (NORM2(rij) > radius_ao_kind(kind_of(atom_j)) + radius_RI_kind(kind_of(atom_i)) &
                      + bs_env%ri_metric%cutoff_radius) CYCLE
                  active_cell(img) = .TRUE.
                  EXIT ao_atoms
               END DO
            END DO ao_atoms
         END DO
         !$OMP END PARALLEL DO
         bs_env%nimages_3c = COUNT(active_cell)
         ALLOCATE (bs_env%index_to_cell_3c(3, bs_env%nimages_3c))
         bs_env%index_to_cell_3c(:, :) = index_to_cell_3c_max(:, PACK([(img, img=1, nimages_3c_max)], active_cell))
         IF (u > 0) WRITE (u, FMT="(T2,A,I47)") "Number of cells for 3c integrals", bs_env%nimages_3c
         CALL timestop(handle)
         RETURN
      END IF

      ! get pairs of R and S which have non-zero 3c integral (μR υS | P0)
      ALLOCATE (nblocks_3c_max(nimages_3c_max, nimages_3c_max))
      nblocks_3c_max(:, :) = 0

      block_count = 0
      DO j_cell = 1, nimages_3c_max
         DO k_cell = 1, nimages_3c_max

            DO atom_j = 1, bs_env%n_atom
            DO atom_k = 1, bs_env%n_atom
            DO atom_i = 1, bs_env%n_atom

               block_count = block_count + 1
               IF (MODULO(block_count, bs_env%para_env%num_pe) /= bs_env%para_env%mepos) CYCLE

               CALL scaled_to_real(vec_cell_j, REAL(index_to_cell_3c_max(1:3, j_cell), KIND=dp), cell)
               CALL scaled_to_real(vec_cell_k, REAL(index_to_cell_3c_max(1:3, k_cell), KIND=dp), cell)

               rij = pbc(particle_set(atom_j)%r(:), cell) - pbc(particle_set(atom_i)%r(:), cell) + vec_cell_j(:)
               rjk = pbc(particle_set(atom_k)%r(:), cell) - pbc(particle_set(atom_j)%r(:), cell) &
                     + vec_cell_k(:) - vec_cell_j(:)
               rik(:) = rij(:) + rjk(:)
               dij = NORM2(rij)
               dik = NORM2(rik)
               djk = NORM2(rjk)
               IF (djk > radius_ao_kind(kind_of(atom_j)) + radius_ao_kind(kind_of(atom_k))) CYCLE
               IF (dij > radius_ao_kind(kind_of(atom_j)) + radius_RI_kind(kind_of(atom_i)) &
                   + bs_env%ri_metric%cutoff_radius) CYCLE
               IF (dik > radius_RI_kind(kind_of(atom_i)) + radius_ao_kind(kind_of(atom_k)) &
                   + bs_env%ri_metric%cutoff_radius) CYCLE

               j_size = bs_env%i_ao_end_from_atom(atom_j) - bs_env%i_ao_start_from_atom(atom_j) + 1
               k_size = bs_env%i_ao_end_from_atom(atom_k) - bs_env%i_ao_start_from_atom(atom_k) + 1
               i_size = bs_env%i_RI_end_from_atom(atom_i) - bs_env%i_RI_start_from_atom(atom_i) + 1

               ALLOCATE (int_3c(j_size, k_size, i_size))

               ! compute 3-c int. ( μ(atom j) R , ν (atom k) S | P (atom i) 0 )
               ! ("|": truncated Coulomb operator), inside build_3c_integrals: (j k | i)
               CALL build_3c_integral_block(int_3c, qs_env, bs_env%ri_metric, &
                                            basis_j=bs_env%basis_set_AO, &
                                            basis_k=bs_env%basis_set_AO, &
                                            basis_i=bs_env%basis_set_RI, &
                                            cell_j=index_to_cell_3c_max(1:3, j_cell), &
                                            cell_k=index_to_cell_3c_max(1:3, k_cell), &
                                            atom_k=atom_k, atom_j=atom_j, atom_i=atom_i)

               frobenius_norm = NORM2(int_3c)

               DEALLOCATE (int_3c)

               ! we use a higher threshold here to safe memory when storing the 3c integrals
               ! in every tensor group
               IF (frobenius_norm > eps) THEN
                  nblocks_3c_max(j_cell, k_cell) = nblocks_3c_max(j_cell, k_cell) + 1
               END IF

            END DO
            END DO
            END DO

         END DO
      END DO

      CALL bs_env%para_env%sum(nblocks_3c_max)

      ALLOCATE (n_other_3c_images_max(nimages_3c_max))
      n_other_3c_images_max(:) = 0

      nimages_3c = 0
      nimage_pairs_3c = 0

      DO j_cell = 1, nimages_3c_max
         DO k_cell = 1, nimages_3c_max
            IF (nblocks_3c_max(j_cell, k_cell) > 0) THEN
               n_other_3c_images_max(j_cell) = n_other_3c_images_max(j_cell) + 1
               nimage_pairs_3c = nimage_pairs_3c + 1
            END IF
         END DO

         IF (n_other_3c_images_max(j_cell) > 0) nimages_3c = nimages_3c + 1

      END DO

      bs_env%nimages_3c = nimages_3c
      ALLOCATE (bs_env%index_to_cell_3c(3, nimages_3c))
      ALLOCATE (bs_env%cell_to_index_3c(cell_min(1):cell_max(1), cell_min(2):cell_max(2), cell_min(3):cell_max(3)))
      bs_env%cell_to_index_3c(:, :, :) = -1

      ALLOCATE (bs_env%nblocks_3c(nimages_3c, nimages_3c))
      bs_env%nblocks_3c(:, :) = 0

      j_cell = 0
      DO j_cell_max = 1, nimages_3c_max
         IF (n_other_3c_images_max(j_cell_max) == 0) CYCLE
         j_cell = j_cell + 1
         cell_index(1:3) = index_to_cell_3c_max(1:3, j_cell_max)
         bs_env%index_to_cell_3c(1:3, j_cell) = cell_index(1:3)
         bs_env%cell_to_index_3c(cell_index(1), cell_index(2), cell_index(3)) = j_cell

         k_cell = 0
         DO k_cell_max = 1, nimages_3c_max
            IF (n_other_3c_images_max(k_cell_max) == 0) CYCLE
            k_cell = k_cell + 1

            bs_env%nblocks_3c(j_cell, k_cell) = nblocks_3c_max(j_cell_max, k_cell_max)
         END DO

      END DO

      ! we use: 8*10^-9 GB / double precision number
      mem_3c_GB = REAL(bs_env%n_RI, KIND=dp)*REAL(bs_env%n_ao, KIND=dp)**2 &
                  *REAL(nimage_pairs_3c, KIND=dp)*8E-9_dp

      CALL mp_mem_used_per_rank_GB(bs_env%para_env, mem_occ_per_proc_GB)

      ! number of processors per group that entirely stores the 3c integrals and does tensor ops
      avail_mem_per_proc_GB = bs_env%input_memory_per_proc_GB - mem_occ_per_proc_GB

      ! careful: downconvering real to integer, 1.9 -> 1; thus add 1.0 for upconversion, 1.9 -> 2
      bs_env%group_size_tensor = MAX(INT(mem_3c_GB/avail_mem_per_proc_GB + 1.0_dp), 1)

      IF (u > 0) THEN
         WRITE (u, FMT="(T2,A,I47)") "Number of cells for 3c integrals", nimages_3c
         WRITE (u, FMT="(T2,A,I42)") "Number of cell pairs for 3c integrals", nimage_pairs_3c
         WRITE (u, '(T2,A)') ''
         IF (bs_env%auto_memory_per_proc) THEN
            WRITE (u, '(T2,A,F34.1,A)') 'Detected: Available memory per MPI process', &
               bs_env%input_memory_per_proc_GB, ' GB'
         ELSE
            WRITE (u, '(T2,A,F37.1,A)') 'Input: Available memory per MPI process', &
               bs_env%input_memory_per_proc_GB, ' GB'
         END IF
         WRITE (u, '(T2,A,F35.1,A)') 'Used memory per MPI process before GW run', &
            mem_occ_per_proc_GB, ' GB'
         WRITE (u, '(T2,A,F44.1,A)') 'Memory of three-center integrals', mem_3c_GB, ' GB'
      END IF

      CALL timestop(handle)

   END SUBROUTINE setup_cells_3c

! **************************************************************************************************
!> \brief ...
!> \param cell_index ...
!> \param hmat ...
!> \param cell_dist ...
! **************************************************************************************************
   PURE SUBROUTINE get_cell_dist(cell_index, hmat, cell_dist)

      INTEGER, DIMENSION(3), INTENT(IN)                  :: cell_index
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: hmat
      REAL(KIND=dp), INTENT(OUT)                         :: cell_dist

      INTEGER, DIMENSION(3)                              :: cell_index_adj

      ! Measure from the adjacent cells by moving each nonzero index one step toward zero.
      cell_index_adj = cell_index - MAX(-1, MIN(1, cell_index))
      cell_dist = NORM2(MATMUL(hmat, REAL(cell_index_adj, dp)))

   END SUBROUTINE get_cell_dist

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE set_parallelization_parameters(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'set_parallelization_parameters'

      INTEGER                                            :: color_sub, dummy_1, dummy_2, handle, &
                                                            num_pe, num_t_groups, u
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, para_env=para_env)

      num_pe = para_env%num_pe
      ! if not already set, use all processors for the group (for large-cell GW, performance
      ! seems to be best for a single group with all MPI processes per group)
      IF (bs_env%group_size_tensor < 0 .OR. bs_env%group_size_tensor > num_pe) THEN
         bs_env%group_size_tensor = num_pe
      END IF

      ! group_size_tensor must divide num_pe without rest; otherwise everything will be complicated
      IF (MODULO(num_pe, bs_env%group_size_tensor) /= 0) THEN
         CALL find_good_group_size(num_pe, bs_env%group_size_tensor)
      END IF

      ! para_env_tensor for tensor subgroups
      color_sub = para_env%mepos/bs_env%group_size_tensor
      bs_env%tensor_group_color = color_sub

      ALLOCATE (bs_env%para_env_tensor)
      CALL bs_env%para_env_tensor%from_split(para_env, color_sub)

      num_t_groups = para_env%num_pe/bs_env%group_size_tensor
      bs_env%num_tensor_groups = num_t_groups

      CALL get_i_j_atoms(bs_env%atoms_i, bs_env%atoms_j, bs_env%n_atom_i, bs_env%n_atom_j, &
                         color_sub, bs_env)

      ALLOCATE (bs_env%atoms_i_t_group(2, num_t_groups))
      ALLOCATE (bs_env%atoms_j_t_group(2, num_t_groups))
      DO color_sub = 0, num_t_groups - 1
         CALL get_i_j_atoms(bs_env%atoms_i_t_group(1:2, color_sub + 1), &
                            bs_env%atoms_j_t_group(1:2, color_sub + 1), &
                            dummy_1, dummy_2, color_sub, bs_env)
      END DO

      u = bs_env%unit_nr
      IF (u > 0 .AND. .NOT. bs_env%do_gw_ri_rs) THEN
         WRITE (u, '(T2,A,I47)') 'Group size for tensor operations', bs_env%group_size_tensor
         IF (bs_env%group_size_tensor > 1 .AND. bs_env%n_atom < 5) THEN
            WRITE (u, '(T2,A)') 'The requested group size is > 1 which can lead to bad performance.'
            WRITE (u, '(T2,A)') 'Using more memory per MPI process might improve performance.'
            WRITE (u, '(T2,A)') '(Also increase MEMORY_PER_PROC when using more memory per process.)'
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE set_parallelization_parameters

! **************************************************************************************************
!> \brief ...
!> \param num_pe ...
!> \param group_size ...
! **************************************************************************************************
   SUBROUTINE find_good_group_size(num_pe, group_size)

      INTEGER                                            :: num_pe, group_size

      CHARACTER(LEN=*), PARAMETER :: routineN = 'find_good_group_size'

      INTEGER                                            :: group_size_minus, group_size_orig, &
                                                            group_size_plus, handle, i_diff

      CALL timeset(routineN, handle)

      group_size_orig = group_size

      DO i_diff = 1, num_pe

         group_size_minus = group_size - i_diff

         IF (MODULO(num_pe, group_size_minus) == 0 .AND. group_size_minus > 0) THEN
            group_size = group_size_minus
            EXIT
         END IF

         group_size_plus = group_size + i_diff

         IF (MODULO(num_pe, group_size_plus) == 0 .AND. group_size_plus <= num_pe) THEN
            group_size = group_size_plus
            EXIT
         END IF

      END DO

      IF (group_size_orig == group_size) CPABORT("Group size error")

      CALL timestop(handle)

   END SUBROUTINE find_good_group_size

! **************************************************************************************************
!> \brief ...
!> \param atoms_i ...
!> \param atoms_j ...
!> \param n_atom_i ...
!> \param n_atom_j ...
!> \param color_sub ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE get_i_j_atoms(atoms_i, atoms_j, n_atom_i, n_atom_j, color_sub, bs_env)

      INTEGER, DIMENSION(2)                              :: atoms_i, atoms_j
      INTEGER                                            :: n_atom_i, n_atom_j, color_sub
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_i_j_atoms'

      INTEGER                                            :: handle, i_atoms_per_group, i_group, &
                                                            ipcol, ipcol_loop, iprow, iprow_loop, &
                                                            j_atoms_per_group, npcol, nprow

      CALL timeset(routineN, handle)

      ! create a square mesh of tensor groups for iatom and jatom; code from blacs_env_create
      CALL square_mesh(nprow, npcol, bs_env%num_tensor_groups)

      i_group = 0
      DO ipcol_loop = 0, npcol - 1
         DO iprow_loop = 0, nprow - 1
            IF (i_group == color_sub) THEN
               iprow = iprow_loop
               ipcol = ipcol_loop
            END IF
            i_group = i_group + 1
         END DO
      END DO

      IF (MODULO(bs_env%n_atom, nprow) == 0) THEN
         i_atoms_per_group = bs_env%n_atom/nprow
      ELSE
         i_atoms_per_group = bs_env%n_atom/nprow + 1
      END IF

      IF (MODULO(bs_env%n_atom, npcol) == 0) THEN
         j_atoms_per_group = bs_env%n_atom/npcol
      ELSE
         j_atoms_per_group = bs_env%n_atom/npcol + 1
      END IF

      atoms_i(1) = iprow*i_atoms_per_group + 1
      atoms_i(2) = MIN((iprow + 1)*i_atoms_per_group, bs_env%n_atom)
      n_atom_i = atoms_i(2) - atoms_i(1) + 1

      atoms_j(1) = ipcol*j_atoms_per_group + 1
      atoms_j(2) = MIN((ipcol + 1)*j_atoms_per_group, bs_env%n_atom)
      n_atom_j = atoms_j(2) - atoms_j(1) + 1

      CALL timestop(handle)

   END SUBROUTINE get_i_j_atoms

! **************************************************************************************************
!> \brief ...
!> \param nprow ...
!> \param npcol ...
!> \param nproc ...
! **************************************************************************************************
   SUBROUTINE square_mesh(nprow, npcol, nproc)
      INTEGER                                            :: nprow, npcol, nproc

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'square_mesh'

      INTEGER                                            :: gcd_max, handle, ipe, jpe

      CALL timeset(routineN, handle)

      gcd_max = -1
      DO ipe = 1, CEILING(SQRT(REAL(nproc, dp)))
         jpe = nproc/ipe
         IF (ipe*jpe /= nproc) CYCLE
         IF (gcd(ipe, jpe) >= gcd_max) THEN
            nprow = ipe
            npcol = jpe
            gcd_max = gcd(ipe, jpe)
         END IF
      END DO

      CALL timestop(handle)

   END SUBROUTINE square_mesh

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE allocate_matrices(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'allocate_matrices'

      INTEGER                                            :: handle, i_t
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct, fm_struct_RI_global
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env)

      fm_struct => bs_env%fm_ks_Gamma(1)%matrix_struct

      CALL cp_fm_create(bs_env%fm_Gocc, fm_struct)
      CALL cp_fm_create(bs_env%fm_Gvir, fm_struct)

      NULLIFY (fm_struct_RI_global)
      CALL cp_fm_struct_create(fm_struct_RI_global, context=blacs_env, nrow_global=bs_env%n_RI, &
                               ncol_global=bs_env%n_RI, para_env=para_env)
      CALL cp_fm_create(bs_env%fm_RI_RI, fm_struct_RI_global)
      bs_env%fm_struct_RI_RI => fm_struct_RI_global
      CALL cp_fm_struct_retain(bs_env%fm_struct_RI_RI)
      CALL cp_fm_create(bs_env%fm_chi_Gamma_freq, fm_struct_RI_global)
      CALL cp_fm_create(bs_env%fm_W_MIC_freq, fm_struct_RI_global)
      CALL cp_fm_struct_release(fm_struct_RI_global)

      IF (.NOT. bs_env%do_gw_ri_rs) THEN
         ! create blacs_env for subgroups of tensor operations
         NULLIFY (bs_env%blacs_env_tensor)
         CALL cp_blacs_env_create(blacs_env=bs_env%blacs_env_tensor, para_env=bs_env%para_env_tensor)

         ! allocate dbcsr matrices in the tensor subgroup; actually, one only needs a small
         ! subset of blocks in the tensor subgroup, however, all atomic blocks are allocated.
         ! One might think of creating a dbcsr matrix with only the blocks that are needed
         ! in the tensor subgroup
         CALL create_mat_munu(bs_env%mat_ao_ao_tensor, qs_env, bs_env%eps_atom_grid_2d_mat, &
                              bs_env%blacs_env_tensor, do_ri_aux_basis=.FALSE.)

         CALL create_mat_munu(bs_env%mat_RI_RI_tensor, qs_env, bs_env%eps_atom_grid_2d_mat, &
                              bs_env%blacs_env_tensor, do_ri_aux_basis=.TRUE.)
      END IF

      CALL create_mat_munu(bs_env%mat_RI_RI, qs_env, bs_env%eps_atom_grid_2d_mat, &
                           blacs_env, do_ri_aux_basis=.TRUE., &
                           custom_row_blk_sizes=bs_env%sizes_RI)

      NULLIFY (bs_env%mat_chi_Gamma_tau)
      CALL dbcsr_allocate_matrix_set(bs_env%mat_chi_Gamma_tau, bs_env%num_time_freq_points)

      DO i_t = 1, bs_env%num_time_freq_points
         ALLOCATE (bs_env%mat_chi_Gamma_tau(i_t)%matrix)
         CALL dbcsr_create(bs_env%mat_chi_Gamma_tau(i_t)%matrix, template=bs_env%mat_RI_RI%matrix)
      END DO

      CALL timestop(handle)

   END SUBROUTINE allocate_matrices

! **************************************************************************************************
!> \brief Computes and stores the inverse RI metric M^-1 at the Γ-point, bs_env%fm_Minv_Gamma.
!>
!>        For the Γ-point W (gamma_point_W) and molecular RI-RS GW and RPA and for
!>        ε = REGULARIZATION_RI > 0, M^-1 is the smooth regularized inverse of the RI metric,
!>        M⁺ = U diag(f(λ_i)) Uᵀ, f(λ) = λ/(λ² + μ²), μ = ε Tr(M)/n, used for M^-1 everywhere,
!>        with no diagonal shift; it damps near-linear dependences of the RI basis. For a periodic
!>        cell the Γ-point correction uses M⁺_c = M⁺ without the eigenvectors with λ_i < x_c λ_max.
!>        AUTO_RI: periodic cell M_pq = Σ_PQ U_Pp M_PQ U_Qq, molecule M^-1 of generate_auto_ri_basis.
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE compute_Minv_Gamma(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_Minv_Gamma'

      INTEGER                                            :: handle, n_removed_corr
      LOGICAL                                            :: smooth_inverse
      REAL(KIND=dp)                                      :: eigenvalue_threshold
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_M
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)

      smooth_inverse = (bs_env%gamma_point_W .OR. &
                        bs_env%gw_implementation == ri_rs_non_periodic .OR. &
                        bs_env%gw_implementation == ri_rs_non_periodic_static_cohsex) .AND. &
                       bs_env%regularization_RI > 0.0_dp

      CALL cp_fm_create(bs_env%fm_Minv_Gamma, bs_env%fm_struct_RI_RI)
      IF (bs_env%auto_ri%enabled .AND. .NOT. bs_env%do_periodic) THEN
         ! molecular AUTO_RI basis: inverse of its metric (generate_auto_ri_basis)
         CPASSERT(bs_env%auto_ri%ready)
         CALL cp_fm_to_fm(bs_env%auto_ri%M_pq_inv, bs_env%fm_Minv_Gamma)
      ELSE
         ! M^-1(k=0), folded into W by compute_W: bare metric (AUTO_RI: M_pq = Σ_PQ U_Pp M_PQ U_Qq),
         ! inverted below as the smooth regularized inverse (smooth_inverse) or plainly.
         eigenvalue_threshold = 0.0_dp
         CALL ri_2c_matrix_gamma(qs_env, fm_M, bs_env%fm_struct_RI_RI, bs_env%ri_metric, &
                                 bs_env%auto_ri)
         IF (smooth_inverse) THEN
            ! Γ-point W and molecular RI-RS (GW and RPA): M⁺(0) of the bare metric, also used for
            ! M^-1(0) inside ε (compute_coulomb_factor_Gamma)
            qc => bs_env%q0_corr
            n_removed_corr = 0
            IF (bs_env%do_periodic .AND. .NOT. bs_env%do_ri_rs_rpa) THEN
               CALL fm_regularized_metric_inverse(fm_M(1, 1), bs_env%regularization_RI, &
                                                  metric_cut_q0_correction, qc%fm_Minv_corr, &
                                                  n_removed_corr)
            ELSE
               CALL fm_regularized_metric_inverse(fm_M(1, 1), bs_env%regularization_RI)
            END IF
            IF (bs_env%unit_nr > 0) THEN
               WRITE (bs_env%unit_nr, '(A)') ' '
               WRITE (bs_env%unit_nr, '(T2,A,T72,ES10.2)') &
                  'RI metric: ε of the smooth regularized inverse', bs_env%regularization_RI
               IF (bs_env%do_periodic .AND. .NOT. bs_env%do_ri_rs_rpa) THEN
                  WRITE (bs_env%unit_nr, '(T2,A,T72,ES10.2)') &
                     'RI metric: relative eigenvalue cut of the Γ-point correction', &
                     metric_cut_q0_correction
                  WRITE (bs_env%unit_nr, '(T2,A,T72,I10)') &
                     'RI metric: auxiliary functions not used by the Γ-point correction', &
                     n_removed_corr
               END IF
            END IF
         ELSE
            CALL fm_invert(fm_M(1, 1), eigenvalue_threshold, bs_env%unit_nr)
         END IF
         CALL cp_fm_to_fm(fm_M(1, 1), bs_env%fm_Minv_Gamma)
         CALL cp_fm_release(fm_M)
      END IF

      CALL timestop(handle)

   END SUBROUTINE compute_Minv_Gamma

! **************************************************************************************************
!> \brief Obtain the XC operator from KS builds with and without exchange and correlation.
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE compute_V_xc(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'compute_V_xc'

      INTEGER                                            :: handle, img, ispin, myfun, &
                                                            myfun_admm_aux, myfun_admm_primary, &
                                                            nimages
      LOGICAL                                            :: admm_charge_constrain, hf_present
      REAL(KIND=dp)                                      :: energy_ex, energy_exc, energy_exc1, &
                                                            energy_exc1_aux_fit, &
                                                            energy_exc_aux_fit, energy_total
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: hf_fraction
      TYPE(admm_type), POINTER                           :: admm_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_ks_without_v_xc
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks_kp, matrix_v_xc
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data
      TYPE(kpoint_type), POINTER                         :: kpoints_scf
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(section_vals_type), POINTER                   :: hf_section, input, xc_fun_admm_aux, &
                                                            xc_fun_admm_primary, xc_section

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, input=input, energy=energy, dft_control=dft_control, x_data=x_data, &
                      admm_env=admm_env)

      ! Both KS builds use the SCF images, independently of the GW integration grid.
      nimages = dft_control%nimages
      dft_control%nimages = bs_env%nimages_scf

      ! we need to reset XC functional, therefore, get XC input
      xc_section => section_vals_get_subs_vals(input, "DFT%XC")
      CALL section_vals_val_get(xc_section, "XC_FUNCTIONAL%_SECTION_PARAMETERS_", i_val=myfun)
      CALL section_vals_val_set(xc_section, "XC_FUNCTIONAL%_SECTION_PARAMETERS_", i_val=xc_none)
      hf_section => section_vals_get_subs_vals(input, "DFT%XC%HF", can_return_null=.TRUE.)
      hf_present = .FALSE.
      IF (ASSOCIATED(hf_section)) THEN
         CALL section_vals_get(hf_section, explicit=hf_present)
      END IF
      ! the KS build takes the HF fraction from x_data, not from the input section
      IF (hf_present) THEN
         ALLOCATE (hf_fraction(SIZE(x_data, 1), SIZE(x_data, 2)))
         hf_fraction(:, :) = x_data(:, :)%general_parameter%fraction
         x_data(:, :)%general_parameter%fraction = 0.0_dp
      END IF
      ! ADMM evaluates the XC functional with its own copies of the XC section
      IF (dft_control%do_admm) THEN
         xc_fun_admm_aux => section_vals_get_subs_vals(admm_env%xc_section_aux, "XC_FUNCTIONAL")
         CALL section_vals_val_get(xc_fun_admm_aux, "_SECTION_PARAMETERS_", i_val=myfun_admm_aux)
         CALL section_vals_val_set(xc_fun_admm_aux, "_SECTION_PARAMETERS_", i_val=xc_none)
         xc_fun_admm_primary => section_vals_get_subs_vals(admm_env%xc_section_primary, "XC_FUNCTIONAL")
         CALL section_vals_val_get(xc_fun_admm_primary, "_SECTION_PARAMETERS_", i_val=myfun_admm_primary)
         CALL section_vals_val_set(xc_fun_admm_primary, "_SECTION_PARAMETERS_", i_val=xc_none)
         ! ADMMQ/ADMMS charge constraint must not act on the KS matrix without XC
         admm_charge_constrain = admm_env%charge_constrain
         admm_env%charge_constrain = .FALSE.
      END IF

      ! save the energies that the KS build without XC overwrites (exc1: GAPW, *_aux_fit: ADMM)
      energy_total = energy%total
      energy_exc = energy%exc
      energy_exc1 = energy%exc1
      energy_exc_aux_fit = energy%exc_aux_fit
      energy_exc1_aux_fit = energy%exc1_aux_fit
      energy_ex = energy%ex

      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma, tensor_Gamma_static_cohsex, ri_rs_Gamma, &
            ri_rs_Gamma_static_cohsex, ri_rs_non_periodic, ri_rs_non_periodic_static_cohsex)

         NULLIFY (mat_ks_without_v_xc)
         CALL dbcsr_allocate_matrix_set(mat_ks_without_v_xc, bs_env%n_spin)

         DO ispin = 1, bs_env%n_spin
            ALLOCATE (mat_ks_without_v_xc(ispin)%matrix)
            IF (hf_present) THEN
               CALL dbcsr_create(mat_ks_without_v_xc(ispin)%matrix, template=bs_env%mat_ao_ao%matrix, &
                                 matrix_type=dbcsr_type_symmetric)
            ELSE
               CALL dbcsr_create(mat_ks_without_v_xc(ispin)%matrix, template=bs_env%mat_ao_ao%matrix)
            END IF
         END DO

         ! calculate KS-matrix without XC
         CALL qs_ks_build_kohn_sham_matrix(qs_env, calculate_forces=.FALSE., just_energy=.FALSE., &
                                           ext_ks_matrix=mat_ks_without_v_xc)

         DO ispin = 1, bs_env%n_spin
            ! transfer dbcsr matrix to fm
            CALL cp_fm_create(bs_env%fm_V_xc_Gamma(ispin), bs_env%fm_s_Gamma%matrix_struct)
            CALL copy_dbcsr_to_fm(mat_ks_without_v_xc(ispin)%matrix, bs_env%fm_V_xc_Gamma(ispin))

            ! v_xc = h_ks - h_ks(v_xc = 0)
            CALL cp_fm_scale_and_add(alpha=-1.0_dp, matrix_a=bs_env%fm_V_xc_Gamma(ispin), &
                                     beta=1.0_dp, matrix_b=bs_env%fm_ks_Gamma(ispin))
         END DO

         CALL dbcsr_deallocate_matrix_set(mat_ks_without_v_xc)

      CASE (tensor_kp, ri_rs_kp)

         ! calculate KS-matrix without XC
         IF (hf_present) CALL restart_kp_hfx_from_full_density(x_data)
         CALL build_periodic_ks_with_gapw_density(qs_env)
         CALL get_qs_env(qs_env=qs_env, matrix_ks_kp=matrix_ks_kp)

         ! Keep H(no XC) on the SCF distribution until the full KS matrix has been rebuilt.
         NULLIFY (matrix_v_xc)
         CALL dbcsr_allocate_matrix_set(matrix_v_xc, bs_env%n_spin, bs_env%nimages_scf)
         DO img = 1, bs_env%nimages_scf
            DO ispin = 1, bs_env%n_spin
               ALLOCATE (matrix_v_xc(ispin, img)%matrix)
               CALL dbcsr_copy(matrix_v_xc(ispin, img)%matrix, matrix_ks_kp(ispin, img)%matrix)
            END DO
         END DO

      END SELECT

      ! set back the energies
      energy%total = energy_total
      energy%exc = energy_exc
      energy%exc1 = energy_exc1
      energy%exc_aux_fit = energy_exc_aux_fit
      energy%exc1_aux_fit = energy_exc1_aux_fit
      energy%ex = energy_ex

      ! set the DFT functional and HF fraction back
      CALL section_vals_val_set(xc_section, "XC_FUNCTIONAL%_SECTION_PARAMETERS_", &
                                i_val=myfun)
      IF (hf_present) THEN
         x_data(:, :)%general_parameter%fraction = hf_fraction(:, :)
         DEALLOCATE (hf_fraction)
      END IF
      IF (dft_control%do_admm) THEN
         CALL section_vals_val_set(xc_fun_admm_aux, "_SECTION_PARAMETERS_", i_val=myfun_admm_aux)
         CALL section_vals_val_set(xc_fun_admm_primary, "_SECTION_PARAMETERS_", i_val=myfun_admm_primary)
         admm_env%charge_constrain = admm_charge_constrain
      END IF

      IF (bs_env%gw_implementation == tensor_kp .OR. &
          bs_env%gw_implementation == ri_rs_kp) THEN
         ! calculate KS-matrix again with XC
         IF (hf_present) CALL restart_kp_hfx_from_full_density(x_data)
         CALL build_periodic_ks_with_gapw_density(qs_env)
         CALL get_qs_env(qs_env, matrix_ks_kp=matrix_ks_kp, kpoints=kpoints_scf)

         ! V_xc(R) = H(R) - H(no XC, R). Leave the full KS matrix in the SCF environment.
         DO img = 1, bs_env%nimages_scf
            DO ispin = 1, bs_env%n_spin
               CALL dbcsr_add(matrix_v_xc(ispin, img)%matrix, matrix_ks_kp(ispin, img)%matrix, -1.0_dp, 1.0_dp)
            END DO
         END DO
         CALL trafo_V_xc_R_to_kp(bs_env, kpoints_scf, matrix_v_xc)
         CALL dbcsr_deallocate_matrix_set(matrix_v_xc)
      END IF
      dft_control%nimages = nimages

      CALL timestop(handle)

   END SUBROUTINE compute_V_xc

! **************************************************************************************************
!> \brief k-point RI-HFX adds fraction*K(P - P_previous) to its stored exchange matrix. Clearing the
!>        stored exchange matrix and density makes the next KS build evaluate fraction*K(P).
!> \param x_data ...
! **************************************************************************************************
   SUBROUTINE restart_kp_hfx_from_full_density(x_data)
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data

      INTEGER                                            :: i_img, i_spin, irep

      DO irep = 1, SIZE(x_data, 1)
         DO i_img = 1, SIZE(x_data(irep, 1)%ri_data%ks_t, 2)
            DO i_spin = 1, SIZE(x_data(irep, 1)%ri_data%ks_t, 1)
               CALL dbt_clear(x_data(irep, 1)%ri_data%ks_t(i_spin, i_img))
               CALL dbt_clear(x_data(irep, 1)%ri_data%rho_ao_t(i_spin, i_img))
            END DO
         END DO
      END DO

   END SUBROUTINE restart_kp_hfx_from_full_density

! **************************************************************************************************
!> \brief Rebuild a periodic KS matrix with the GAPW density derived from the converged AO density.
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE build_periodic_ks_with_gapw_density(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL get_qs_env(qs_env, dft_control=dft_control)
      IF (dft_control%qs_control%gapw .OR. dft_control%qs_control%gapw_xc) THEN
         CALL get_qs_env(qs_env, rho=rho)
         CALL qs_rho_update_rho(rho, qs_env)
      END IF
      CALL qs_ks_build_kohn_sham_matrix(qs_env, calculate_forces=.FALSE., just_energy=.FALSE.)

   END SUBROUTINE build_periodic_ks_with_gapw_density

! **************************************************************************************************
!> \brief Sets the interaction radii used by the GW calculation.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE init_interaction_radii(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'init_interaction_radii'

      INTEGER                                            :: handle, ibasis
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis, ri_basis

      CALL timeset(routineN, handle)

      DO ibasis = 1, SIZE(bs_env%basis_set_AO)

         orb_basis => bs_env%basis_set_AO(ibasis)%gto_basis_set
         CALL init_interaction_radii_orb_basis(orb_basis, bs_env%eps_filter)

         ri_basis => bs_env%basis_set_RI(ibasis)%gto_basis_set
         CALL init_interaction_radii_orb_basis(ri_basis, bs_env%eps_filter)

         ! all-electron GW: diffuse and steep parts of the AO functions
         IF (ALLOCATED(bs_env%basis_set_AO_valence)) THEN
            CALL init_interaction_radii_orb_basis(bs_env%basis_set_AO_valence(ibasis)%gto_basis_set, &
                                                  bs_env%eps_filter)
            IF (ASSOCIATED(bs_env%basis_set_AO_steep(ibasis)%gto_basis_set)) THEN
               CALL init_interaction_radii_orb_basis(bs_env%basis_set_AO_steep(ibasis)%gto_basis_set, &
                                                     bs_env%eps_filter)
            END IF
         END IF

      END DO

      CALL timestop(handle)

   END SUBROUTINE init_interaction_radii

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE create_tensors(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'create_tensors'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! split blocks does not improve load balancing/efficienfy for tensor contraction, so we go
      ! with the standard atomic blocks
      CALL create_3c_t(bs_env%t_RI_AO__AO, bs_env%para_env_tensor, "(RI AO | AO)", [1, 2], [3], &
                       bs_env%sizes_RI, bs_env%sizes_AO, &
                       create_nl_3c=.TRUE., nl_3c=bs_env%nl_3c, qs_env=qs_env)
      CALL create_3c_t(bs_env%t_RI__AO_AO, bs_env%para_env_tensor, "(RI | AO AO)", [1], [2, 3], &
                       bs_env%sizes_RI, bs_env%sizes_AO)

      CALL create_2c_t(bs_env)

      CALL timestop(handle)

   END SUBROUTINE create_tensors

! **************************************************************************************************
!> \brief ...
!> \param tensor ...
!> \param para_env ...
!> \param tensor_name ...
!> \param map1 ...
!> \param map2 ...
!> \param sizes_RI ...
!> \param sizes_AO ...
!> \param create_nl_3c ...
!> \param nl_3c ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE create_3c_t(tensor, para_env, tensor_name, map1, map2, sizes_RI, sizes_AO, &
                          create_nl_3c, nl_3c, qs_env)
      TYPE(dbt_type)                                     :: tensor
      TYPE(mp_para_env_type), POINTER                    :: para_env
      CHARACTER(LEN=12)                                  :: tensor_name
      INTEGER, DIMENSION(:)                              :: map1, map2
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: sizes_RI, sizes_AO
      LOGICAL, OPTIONAL                                  :: create_nl_3c
      TYPE(neighbor_list_3c_type), OPTIONAL              :: nl_3c
      TYPE(qs_environment_type), OPTIONAL, POINTER       :: qs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'create_3c_t'

      INTEGER                                            :: handle, nkind
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: dist_AO_1, dist_AO_2, dist_RI
      INTEGER, DIMENSION(3)                              :: pcoord, pdims, pdims_3d
      LOGICAL                                            :: my_create_nl_3c
      TYPE(dbt_pgrid_type)                               :: pgrid_3d
      TYPE(distribution_3d_type)                         :: dist_3d
      TYPE(mp_cart_type)                                 :: mp_comm_t3c_2
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)

      pdims_3d = 0
      CALL dbt_pgrid_create(para_env, pdims_3d, pgrid_3d)
      CALL create_3c_tensor(tensor, dist_RI, dist_AO_1, dist_AO_2, &
                            pgrid_3d, sizes_RI, sizes_AO, sizes_AO, &
                            map1=map1, map2=map2, name=tensor_name)

      IF (PRESENT(create_nl_3c)) THEN
         my_create_nl_3c = create_nl_3c
      ELSE
         my_create_nl_3c = .FALSE.
      END IF

      IF (my_create_nl_3c) THEN
         CALL get_qs_env(qs_env, nkind=nkind, particle_set=particle_set)
         CALL dbt_mp_environ_pgrid(pgrid_3d, pdims, pcoord)
         CALL mp_comm_t3c_2%create(pgrid_3d%mp_comm_2d, 3, pdims)
         CALL distribution_3d_create(dist_3d, dist_RI, dist_AO_1, dist_AO_2, &
                                     nkind, particle_set, mp_comm_t3c_2, own_comm=.TRUE.)

         CALL build_3c_neighbor_lists(nl_3c, &
                                      qs_env%bs_env%basis_set_RI, &
                                      qs_env%bs_env%basis_set_AO, &
                                      qs_env%bs_env%basis_set_AO, &
                                      dist_3d, qs_env%bs_env%ri_metric, &
                                      "GW_3c_nl", qs_env, own_dist=.TRUE.)
      END IF

      DEALLOCATE (dist_RI, dist_AO_1, dist_AO_2)
      CALL dbt_pgrid_destroy(pgrid_3d)

      CALL timestop(handle)

   END SUBROUTINE create_3c_t

! **************************************************************************************************
!> \brief Creates the AO-AO and RI-RI two-center tensors.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE create_2c_t(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'create_2c_t'

      INTEGER                                            :: handle
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: dist_1, dist_2
      INTEGER, DIMENSION(2)                              :: pdims_2d
      TYPE(dbt_pgrid_type)                               :: pgrid_2d

      CALL timeset(routineN, handle)

      ! inspired from rpa_im_time.F / hfx_types.F

      pdims_2d = 0
      CALL dbt_pgrid_create(bs_env%para_env_tensor, pdims_2d, pgrid_2d)

      CALL create_2c_tensor(bs_env%t_G, dist_1, dist_2, pgrid_2d, &
                            bs_env%sizes_AO, bs_env%sizes_AO, &
                            name="(AO | AO)")
      DEALLOCATE (dist_1, dist_2)
      CALL create_2c_tensor(bs_env%t_chi, dist_1, dist_2, pgrid_2d, &
                            bs_env%sizes_RI, bs_env%sizes_RI, &
                            name="(RI | RI)")
      DEALLOCATE (dist_1, dist_2)
      CALL create_2c_tensor(bs_env%t_W, dist_1, dist_2, pgrid_2d, &
                            bs_env%sizes_RI, bs_env%sizes_RI, &
                            name="(RI | RI)")
      DEALLOCATE (dist_1, dist_2)
      CALL dbt_pgrid_destroy(pgrid_2d)

      CALL timestop(handle)

   END SUBROUTINE create_2c_t

! **************************************************************************************************
!> \brief Allocate the arrays holding the GW quasiparticle energies
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE allocate_GW_eigenvalues(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'allocate_GW_eigenvalues'

      INTEGER                                            :: handle, n_ao, n_spin, nkp

      CALL timeset(routineN, handle)

      n_ao = bs_env%n_ao
      nkp = bs_env%nkp_bs_and_DOS
      n_spin = bs_env%n_spin

      IF (.NOT. ALLOCATED(bs_env%eigenval_GW)) THEN
         ALLOCATE (bs_env%eigenval_GW(n_ao, nkp, n_spin))
      END IF
      IF (.NOT. ALLOCATED(bs_env%eigenval_HF)) THEN
         ALLOCATE (bs_env%eigenval_HF(n_ao, nkp, n_spin))
      END IF
      IF (.NOT. ALLOCATED(bs_env%gw_unreliable)) THEN
         ALLOCATE (bs_env%gw_unreliable(n_ao, nkp, n_spin), bs_env%gw_multi_solution(n_ao, nkp, n_spin))
         bs_env%gw_unreliable(:, :, :) = .FALSE.
         bs_env%gw_multi_solution(:, :, :) = .FALSE.
      END IF

      SELECT CASE (bs_env%gw_flavour)
      CASE (G0W0, evGW0)
         IF (.NOT. ALLOCATED(bs_env%eigenval_G0W0)) THEN
            ALLOCATE (bs_env%eigenval_G0W0(n_ao, nkp, n_spin))
         END IF
      END SELECT

      IF (bs_env%gw_flavour == evGW0 .AND. .NOT. ALLOCATED(bs_env%eigenval_evGW0)) THEN
         ALLOCATE (bs_env%eigenval_evGW0(n_ao, nkp, n_spin))
      END IF

      CALL timestop(handle)

   END SUBROUTINE allocate_GW_eigenvalues

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE check_sparsity_3c(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'check_sparsity_3c'

      INTEGER                                            :: handle, n_atom_step, RI_atom
      INTEGER(int_8)                                     :: non_zero_elements_sum, nze
      REAL(dp)                                           :: max_dist_AO_atoms, occ, occupation_sum
      REAL(KIND=dp)                                      :: t1, t2
      TYPE(dbt_type), ALLOCATABLE, DIMENSION(:, :)       :: t_3c_global_array

      CALL timeset(routineN, handle)

      ! check the sparsity of 3c integral tensor (µν|P); calculate maximum distance between
      ! AO atoms µ, ν where at least a single integral (µν|P) is larger than the filter threshold

      ALLOCATE (t_3c_global_array(1, 1))
      CALL dbt_create(bs_env%t_RI_AO__AO, t_3c_global_array(1, 1))

      ! Allocate arrays to store min/max indices for overlap with other AO/RI functions on each atom
      ! (Filled during loop via get_i_j_atom_ranges)
      ALLOCATE (bs_env%min_RI_idx_from_AO_AO_atom(bs_env%n_atom, bs_env%n_atom))
      ALLOCATE (bs_env%max_RI_idx_from_AO_AO_atom(bs_env%n_atom, bs_env%n_atom))
      ALLOCATE (bs_env%min_AO_idx_from_RI_AO_atom(bs_env%n_atom, bs_env%n_atom))
      ALLOCATE (bs_env%max_AO_idx_from_RI_AO_atom(bs_env%n_atom, bs_env%n_atom))
      bs_env%min_RI_idx_from_AO_AO_atom(:, :) = bs_env%n_RI
      bs_env%max_RI_idx_from_AO_AO_atom(:, :) = 1
      bs_env%min_AO_idx_from_RI_AO_atom(:, :) = bs_env%n_AO
      bs_env%max_AO_idx_from_RI_AO_atom(:, :) = 1

      CALL bs_env%para_env%sync()
      t1 = m_walltime()

      occupation_sum = 0.0_dp
      non_zero_elements_sum = 0
      max_dist_AO_atoms = 0.0_dp
      n_atom_step = INT(SQRT(REAL(bs_env%n_atom, KIND=dp)))
      ! do not compute full 3c integrals at once because it may cause out of memory
      DO RI_atom = 1, bs_env%n_atom, n_atom_step

         CALL build_3c_integrals(t_3c_global_array, &
                                 bs_env%eps_filter, &
                                 qs_env, &
                                 bs_env%nl_3c, &
                                 int_eps=bs_env%eps_filter, &
                                 basis_i=bs_env%basis_set_RI, &
                                 basis_j=bs_env%basis_set_AO, &
                                 basis_k=bs_env%basis_set_AO, &
                                 bounds_i=[RI_atom, MIN(RI_atom + n_atom_step - 1, bs_env%n_atom)], &
                                 potential_parameter=bs_env%ri_metric, &
                                 desymmetrize=.FALSE.)

         CALL dbt_filter(t_3c_global_array(1, 1), bs_env%eps_filter)

         CALL bs_env%para_env%sync()

         CALL get_tensor_occupancy(t_3c_global_array(1, 1), nze, occ)
         non_zero_elements_sum = non_zero_elements_sum + nze
         occupation_sum = occupation_sum + occ

         CALL get_max_dist_AO_atoms(t_3c_global_array(1, 1), max_dist_AO_atoms, qs_env)

         ! Extract indices per block
         CALL get_i_j_atom_ranges(t_3c_global_array(1, 1), bs_env)

         CALL dbt_clear(t_3c_global_array(1, 1))

      END DO

      t2 = m_walltime()

      ! Sync/max for max_dist_AO_atoms is done inside each get_max_dist_AO_atoms
      bs_env%max_dist_AO_atoms = max_dist_AO_atoms
      ! occupation_sum is a global quantity, also needs no sync here
      bs_env%occupation_3c_int = occupation_sum

      CALL bs_env%para_env%min(bs_env%min_RI_idx_from_AO_AO_atom)
      CALL bs_env%para_env%max(bs_env%max_RI_idx_from_AO_AO_atom)
      CALL bs_env%para_env%min(bs_env%min_AO_idx_from_RI_AO_atom)
      CALL bs_env%para_env%max(bs_env%max_AO_idx_from_RI_AO_atom)

      CALL dbt_destroy(t_3c_global_array(1, 1))
      DEALLOCATE (t_3c_global_array)

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, '(T2,A)') ''
         WRITE (bs_env%unit_nr, '(T2,A,F27.1,A)') &
            'Computed 3-center integrals (µν|P), Exec. time', t2 - t1, ' s'
         WRITE (bs_env%unit_nr, '(T2,A,F48.3,A)') 'Percentage of non-zero (µν|P)', &
            bs_env%occupation_3c_int*100, ' %'
         WRITE (bs_env%unit_nr, '(T2,A,F33.1,A)') 'Max. distance between µ,ν in non-zero (µν|P)', &
            bs_env%max_dist_AO_atoms*angstrom, ' A'
         WRITE (bs_env%unit_nr, '(T2,2A,I20,A)') 'Required memory if storing all 3-center ', &
            'integrals (µν|P)', INT(REAL(non_zero_elements_sum, KIND=dp)*8.0E-9_dp), ' GB'
      END IF

      CALL timestop(handle)

   END SUBROUTINE check_sparsity_3c

! **************************************************************************************************
!> \brief ...
!> \param t_3c_int ...
!> \param max_dist_AO_atoms ...
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE get_max_dist_AO_atoms(t_3c_int, max_dist_AO_atoms, qs_env)
      TYPE(dbt_type)                                     :: t_3c_int
      REAL(KIND=dp), INTENT(INOUT)                       :: max_dist_AO_atoms
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_max_dist_AO_atoms'

      INTEGER                                            :: atom_1, atom_2, handle, num_cells
      INTEGER, DIMENSION(3)                              :: atom_ind
      INTEGER, DIMENSION(:, :), POINTER                  :: index_to_cell
      REAL(KIND=dp)                                      :: abs_rab
      REAL(KIND=dp), DIMENSION(3)                        :: rab
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbt_iterator_type)                            :: iter
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)

      NULLIFY (cell, particle_set, para_env)
      CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set, para_env=para_env)

      ! max_dist_AO_atoms is compared to earlier steps in the loop with step n_atom_step
      ! do not initialize/overwrite here

! IMPORTANT: Use thread-local copy for max_dist_AO_atoms via REDUCTION to avoid race conditions
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(t_3c_int, num_cells, index_to_cell, particle_set, cell) &
!$OMP PRIVATE(iter, atom_ind, rab, abs_rab, atom_1, atom_2) &
!$OMP REDUCTION(MAX:max_dist_AO_atoms)

      CALL dbt_iterator_start(iter, t_3c_int)
      DO WHILE (dbt_iterator_blocks_left(iter))
         CALL dbt_iterator_next_block(iter, atom_ind)

         atom_1 = atom_ind(2)
         atom_2 = atom_ind(3)
         rab = pbc(particle_set(atom_1)%r(1:3), particle_set(atom_2)%r(1:3), cell)
         abs_rab = SQRT(rab(1)**2 + rab(2)**2 + rab(3)**2)

         ! Reduction takes care of using a thread-local copy
         max_dist_AO_atoms = MAX(max_dist_AO_atoms, abs_rab)

      END DO
      CALL dbt_iterator_stop(iter)
!$OMP END PARALLEL

      CALL para_env%max(max_dist_AO_atoms)

      CALL timestop(handle)

   END SUBROUTINE get_max_dist_AO_atoms

! **************************************************************************************************
!> \brief ...
!> \param t_3c ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE get_i_j_atom_ranges(t_3c, bs_env)
      TYPE(dbt_type)                                     :: t_3c
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_i_j_atom_ranges'

      INTEGER                                            :: handle, idx_AO_end, idx_AO_start, &
                                                            idx_RI_end, idx_RI_start
      INTEGER, DIMENSION(3)                              :: atom_ind
      TYPE(dbt_iterator_type)                            :: iter

      CALL timeset(routineN, handle)

      ! Loop over blocks in 3c, for given min_atom: RI_min/max index from min_atom
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP SHARED(t_3c, bs_env) &
!$OMP PRIVATE(iter, atom_ind, &
!$OMP         idx_RI_start, idx_RI_end, idx_AO_start, idx_AO_end)

      CALL dbt_iterator_start(iter, t_3c)
      DO WHILE (dbt_iterator_blocks_left(iter))
         CALL dbt_iterator_next_block(iter, atom_ind)

         ! Pre-fetch indices to avoid referencing 'bs_env' twice inside the ATOMIC blocks
         idx_RI_start = bs_env%i_RI_start_from_atom(atom_ind(1))
         idx_RI_end = bs_env%i_RI_end_from_atom(atom_ind(1))

         idx_AO_start = bs_env%i_ao_start_from_atom(atom_ind(2))
         idx_AO_end = bs_env%i_ao_end_from_atom(atom_ind(2))

         ! Update values safely inside ATOMIC blocks, otherwise race conditions occur
!$OMP ATOMIC UPDATE
         bs_env%min_RI_idx_from_AO_AO_atom(atom_ind(2), atom_ind(3)) = &
            MIN(bs_env%min_RI_idx_from_AO_AO_atom(atom_ind(2), atom_ind(3)), idx_RI_start)
!$OMP ATOMIC UPDATE
         bs_env%max_RI_idx_from_AO_AO_atom(atom_ind(2), atom_ind(3)) = &
            MAX(bs_env%max_RI_idx_from_AO_AO_atom(atom_ind(2), atom_ind(3)), idx_RI_end)

!$OMP ATOMIC UPDATE
         bs_env%min_AO_idx_from_RI_AO_atom(atom_ind(1), atom_ind(3)) = &
            MIN(bs_env%min_AO_idx_from_RI_AO_atom(atom_ind(1), atom_ind(3)), idx_AO_start)
!$OMP ATOMIC UPDATE
         bs_env%max_AO_idx_from_RI_AO_atom(atom_ind(1), atom_ind(3)) = &
            MAX(bs_env%max_AO_idx_from_RI_AO_atom(atom_ind(1), atom_ind(3)), idx_AO_end)

      END DO
      CALL dbt_iterator_stop(iter)
!$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE get_i_j_atom_ranges

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE set_sparsity_parallelization_parameters(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'set_sparsity_parallelization_parameters'
      REAL(KIND=dp), PARAMETER                           :: safety_factor_memory = 0.10_dp

      INTEGER :: handle, i_ivl, IL_ivl, j_ivl, n_atom_per_IL_ivl, n_atom_per_ivl, n_intervals_i, &
         n_intervals_inner_loop_atoms, n_intervals_j, u
      INTEGER(KIND=int_8)                                :: input_memory_per_proc

      CALL timeset(routineN, handle)

      input_memory_per_proc = INT(bs_env%input_memory_per_proc_GB*1.0E9_dp, KIND=int_8)

      ! choose atomic range for λ ("i_atom"), ν ("j_atom") in
      ! M_λνP(iτ) = sum_µ (µν|P) G^occ_µλ(i|τ|,k=0)
      ! N_νλQ(iτ) = sum_σ (σλ|Q) G^vir_σν(i|τ|,k=0)
      ! such that M and N fit into the memory (safety_factor_memory: heuristic parameter to
      ! prevent out of memory)
      n_atom_per_ivl = INT(SQRT(safety_factor_memory*input_memory_per_proc &
                                *bs_env%group_size_tensor/24/bs_env%n_RI &
                                /SQRT(bs_env%occupation_3c_int)))/bs_env%max_AO_bf_per_atom

      n_intervals_i = (bs_env%n_atom_i - 1)/n_atom_per_ivl + 1
      n_intervals_j = (bs_env%n_atom_j - 1)/n_atom_per_ivl + 1

      bs_env%n_intervals_i = n_intervals_i
      bs_env%n_intervals_j = n_intervals_j

      ALLOCATE (bs_env%i_atom_intervals(2, n_intervals_i))
      ALLOCATE (bs_env%j_atom_intervals(2, n_intervals_j))

      DO i_ivl = 1, n_intervals_i
         bs_env%i_atom_intervals(1, i_ivl) = (i_ivl - 1)*n_atom_per_ivl + bs_env%atoms_i(1)
         bs_env%i_atom_intervals(2, i_ivl) = MIN(i_ivl*n_atom_per_ivl + bs_env%atoms_i(1) - 1, &
                                                 bs_env%atoms_i(2))
      END DO

      DO j_ivl = 1, n_intervals_j
         bs_env%j_atom_intervals(1, j_ivl) = (j_ivl - 1)*n_atom_per_ivl + bs_env%atoms_j(1)
         bs_env%j_atom_intervals(2, j_ivl) = MIN(j_ivl*n_atom_per_ivl + bs_env%atoms_j(1) - 1, &
                                                 bs_env%atoms_j(2))
      END DO

      ALLOCATE (bs_env%skip_Sigma_occ(n_intervals_i, n_intervals_j))
      ALLOCATE (bs_env%skip_Sigma_vir(n_intervals_i, n_intervals_j))
      bs_env%skip_Sigma_occ(:, :) = .FALSE.
      bs_env%skip_Sigma_vir(:, :) = .FALSE.
      bs_env%n_skip_chi = 0

      ALLOCATE (bs_env%skip_chi(n_intervals_i, n_intervals_j))
      bs_env%skip_chi(:, :) = .FALSE.
      bs_env%n_skip_sigma = 0

      ! choose atomic range for µ and σ ("inner loop (IL) atom") in
      ! M_λνP(iτ) = sum_µ (µν|P) G^occ_µλ(i|τ|,k=0)
      ! N_νλQ(iτ) = sum_σ (σλ|Q) G^vir_σν(i|τ|,k=0)
      n_atom_per_IL_ivl = MIN(INT(safety_factor_memory*input_memory_per_proc &
                                  *bs_env%group_size_tensor/n_atom_per_ivl &
                                  /bs_env%max_AO_bf_per_atom &
                                  /bs_env%n_RI/8/SQRT(bs_env%occupation_3c_int) &
                                  /bs_env%max_AO_bf_per_atom), bs_env%n_atom)

      n_intervals_inner_loop_atoms = (bs_env%n_atom - 1)/n_atom_per_IL_ivl + 1

      bs_env%n_intervals_inner_loop_atoms = n_intervals_inner_loop_atoms

      ALLOCATE (bs_env%inner_loop_atom_intervals(2, n_intervals_inner_loop_atoms))
      DO IL_ivl = 1, n_intervals_inner_loop_atoms
         bs_env%inner_loop_atom_intervals(1, IL_ivl) = (IL_ivl - 1)*n_atom_per_IL_ivl + 1
         bs_env%inner_loop_atom_intervals(2, IL_ivl) = MIN(IL_ivl*n_atom_per_IL_ivl, bs_env%n_atom)
      END DO

      u = bs_env%unit_nr
      IF (u > 0) THEN
         WRITE (u, '(T2,A)') ''
         WRITE (u, '(T2,A,I33)') 'Number of i and j atoms in M_λνP(τ), N_νλQ(τ):', n_atom_per_ivl
         WRITE (u, '(T2,A,I18)') 'Number of inner loop atoms for µ in M_λνP = sum_µ (µν|P) G_µλ', &
            n_atom_per_IL_ivl
      END IF

      CALL timestop(handle)

   END SUBROUTINE set_sparsity_parallelization_parameters

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE check_for_restart_files(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'check_for_restart_files'

      CHARACTER(LEN=default_path_length)                 :: f_chi, f_s_n, f_s_p, f_s_x, f_w_t, &
                                                            prefix, project_name, Z_lP_name
      INTEGER                                            :: handle, i_spin, i_t_or_w, ind, n_spin, &
                                                            num_time_freq_points
      LOGICAL :: chi_exists, chi_for_q0_corr, Sigma_neg_time_exists, Sigma_pos_time_exists, &
         Sigma_x_spin_exists, W_time_exists, Z_lP_exists
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: input, print_key

      CALL timeset(routineN, handle)

      num_time_freq_points = bs_env%num_time_freq_points
      n_spin = bs_env%n_spin

      ALLOCATE (bs_env%read_chi(num_time_freq_points))
      ALLOCATE (bs_env%calc_chi(num_time_freq_points))
      ALLOCATE (bs_env%Sigma_c_exists(num_time_freq_points, n_spin))

      CALL get_qs_env(qs_env, input=input)

      logger => cp_get_default_logger()
      print_key => section_vals_get_subs_vals(input, 'PROPERTIES%BANDSTRUCTURE%GW%PRINT%RESTART')
      project_name = cp_print_key_generate_filename(logger, print_key, extension="", &
                                                    my_local=.FALSE.)
      WRITE (prefix, '(2A)') TRIM(project_name), "-RESTART_"
      bs_env%prefix = prefix

      bs_env%all_W_exist = .TRUE.

      DO i_t_or_w = 1, num_time_freq_points

         f_chi = restart_file_name(prefix, chi_name, i_t_or_w, ".matrix")
         f_W_t = restart_file_name(prefix, restart_matrix_name(bs_env, W_time_name), i_t_or_w, ".matrix")

         INQUIRE (file=TRIM(f_chi), exist=chi_exists)
         INQUIRE (file=TRIM(f_W_t), exist=W_time_exists)

         bs_env%read_chi(i_t_or_w) = chi_exists
         bs_env%calc_chi(i_t_or_w) = .NOT. chi_exists

         bs_env%all_W_exist = bs_env%all_W_exist .AND. W_time_exists

         ! the self-energy is spin-dependent
         DO i_spin = 1, n_spin

            ind = i_t_or_w + (i_spin - 1)*num_time_freq_points

            f_S_p = restart_file_name(prefix, restart_matrix_name(bs_env, Sigma_p_name), ind, ".matrix")
            f_S_n = restart_file_name(prefix, restart_matrix_name(bs_env, Sigma_n_name), ind, ".matrix")

            INQUIRE (file=TRIM(f_S_p), exist=Sigma_pos_time_exists)
            INQUIRE (file=TRIM(f_S_n), exist=Sigma_neg_time_exists)

            bs_env%Sigma_c_exists(i_t_or_w, i_spin) = Sigma_pos_time_exists .AND. &
                                                      Sigma_neg_time_exists

         END DO

      END DO

      ! Marek : In the RTBSE run, check also for zero frequency W
      IF (bs_env%rtp_method == rtp_method_bse .OR. &
          bs_env%rtp_method == rtp_method_bse_linearized) THEN
         f_W_t = restart_file_name(prefix, "W_freq_rtp", 0, ".matrix")
         INQUIRE (file=TRIM(f_W_t), exist=W_time_exists)
         bs_env%all_W_exist = bs_env%all_W_exist .AND. W_time_exists
      END IF

      ! Check for Restart Z_lP file
      IF (bs_env%do_gw_ri_rs) THEN
         WRITE (Z_lP_name, '(3A)') TRIM(prefix), "Z_lP", ".matrix"
         INQUIRE (file=TRIM(Z_lP_name), exist=Z_lP_exists)
         bs_env%ri_rs%Z_lP_exists = Z_lP_exists
      END IF

      ! Static COHSEX builds W(iω = 0) directly from χ(iω = 0) and never reads W(iτ) files: no
      ! all_W_exist shortcut (χ is always read or computed)
      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma_static_cohsex, ri_rs_Gamma_static_cohsex, &
            ri_rs_non_periodic_static_cohsex)
         bs_env%all_W_exist = .FALSE.
      END SELECT

      ! AUTO_RI: W(iτ) restart files are not read, since every run fits its own AUTO_RI basis
      IF (bs_env%auto_ri%enabled .AND. bs_env%all_W_exist) THEN
         CALL cp_warn(__LOCATION__, "AUTO_RI: the W(iτ) restart files are not read, W is "// &
                      "computed in the AUTO_RI basis of this run")
         bs_env%all_W_exist = .FALSE.
      END IF

      ! Tensor GW with the 3D Γ-point W or the 2D head in the AO basis: the Γ-point correction of
      ! Σ^c needs χ(iτ) also when all W(iτ) are read, so χ is still read or computed per time point.
      chi_for_q0_corr = bs_env%gw_implementation == tensor_Gamma .AND. bs_env%gamma_point_W .AND. &
                        (ALL(bs_env%periodic == 1) .OR. bs_env%q0_corr%ao_head)
      IF (bs_env%all_W_exist .AND. .NOT. chi_for_q0_corr) THEN
         bs_env%read_chi(:) = .FALSE.
         bs_env%calc_chi(:) = .FALSE.
      END IF

      bs_env%Sigma_x_exists = .TRUE.
      DO i_spin = 1, n_spin
         f_S_x = restart_file_name(prefix, Sigma_x_name, i_spin, ".matrix")
         INQUIRE (file=TRIM(f_S_x), exist=Sigma_x_spin_exists)
         bs_env%Sigma_x_exists = bs_env%Sigma_x_exists .AND. Sigma_x_spin_exists
      END DO

      ! static COHSEX: Σ^c(iω=0,k=0) restart, one file per spin; if present, χ and W are not needed
      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma_static_cohsex, ri_rs_Gamma_static_cohsex, &
            ri_rs_non_periodic_static_cohsex)
         bs_env%Sigma_c_freq_zero_exists = .TRUE.
      CASE DEFAULT
         bs_env%Sigma_c_freq_zero_exists = .FALSE.
      END SELECT
      DO i_spin = 1, n_spin
         f_S_x = restart_file_name(prefix, restart_matrix_name(bs_env, Sigma_c_freq_zero_name), i_spin, &
                                   ".matrix")
         INQUIRE (file=TRIM(f_S_x), exist=Sigma_x_spin_exists)
         bs_env%Sigma_c_freq_zero_exists = bs_env%Sigma_c_freq_zero_exists .AND. Sigma_x_spin_exists
      END DO

      ! If any restart files are read, check if the SCF converged in 1 step.
      ! This is important because a re-iterated SCF can lead to spurious GW results
      IF (ANY(bs_env%read_chi(:)) &
          .OR. ANY(bs_env%Sigma_c_exists) &
          .OR. bs_env%all_W_exist &
          .OR. bs_env%Sigma_x_exists &
          .OR. bs_env%Sigma_c_freq_zero_exists &
          ) THEN

         IF (qs_env%scf_env%iter_count /= 1) THEN
            CALL cp_warn(__LOCATION__, "SCF needed more than 1 step, "// &
                         "which might lead to spurious GW results when using GW restart files. ")
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE check_for_restart_files

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE compute_3c_integrals(qs_env, bs_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_3c_integrals'

      INTEGER                                            :: handle, j_cell, k_cell, nimages_3c

      CALL timeset(routineN, handle)

      nimages_3c = bs_env%nimages_3c
      ALLOCATE (bs_env%t_3c_int(nimages_3c, nimages_3c))
      DO j_cell = 1, nimages_3c
         DO k_cell = 1, nimages_3c
            CALL dbt_create(bs_env%t_RI_AO__AO, bs_env%t_3c_int(j_cell, k_cell))
         END DO
      END DO

      CALL build_3c_integrals(bs_env%t_3c_int, &
                              bs_env%eps_filter, &
                              qs_env, &
                              bs_env%nl_3c, &
                              int_eps=bs_env%eps_filter*0.05_dp, &
                              basis_i=bs_env%basis_set_RI, &
                              basis_j=bs_env%basis_set_AO, &
                              basis_k=bs_env%basis_set_AO, &
                              potential_parameter=bs_env%ri_metric, &
                              desymmetrize=.FALSE., do_kpoints=.TRUE., cell_sym=.TRUE., &
                              cell_to_index_ext=bs_env%cell_to_index_3c)

      CALL bs_env%para_env%sync()

      CALL timestop(handle)

   END SUBROUTINE compute_3c_integrals

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE setup_cells_Delta_R(bs_env)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'setup_cells_Delta_R'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! cell sums batch wise for fixed ΔR = S_1 - R_1; for example:
      ! Σ_λσ^R = sum_PR1νS1 M^G_λ0,νS1,PR1 M^W_σR,νS1,PR1

      CALL sum_two_R_grids(bs_env%index_to_cell_3c, &
                           bs_env%index_to_cell_3c, &
                           bs_env%nimages_3c, bs_env%nimages_3c, &
                           bs_env%index_to_cell_Delta_R, &
                           bs_env%nimages_Delta_R)

      IF (bs_env%unit_nr > 0) THEN
         WRITE (bs_env%unit_nr, FMT="(T2,A,I61)") "Number of cells ΔR", bs_env%nimages_Delta_R
      END IF

      CALL timestop(handle)

   END SUBROUTINE setup_cells_Delta_R

! **************************************************************************************************
!> \brief ...
!> \param index_to_cell_1 ...
!> \param index_to_cell_2 ...
!> \param nimages_1 ...
!> \param nimages_2 ...
!> \param index_to_cell ...
!> \param nimages ...
! **************************************************************************************************
   SUBROUTINE sum_two_R_grids(index_to_cell_1, index_to_cell_2, nimages_1, nimages_2, &
                              index_to_cell, nimages)

      INTEGER, DIMENSION(:, :)                           :: index_to_cell_1, index_to_cell_2
      INTEGER                                            :: nimages_1, nimages_2
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: index_to_cell
      INTEGER                                            :: nimages

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'sum_two_R_grids'

      INTEGER                                            :: handle, i_dim, img_1, img_2, nimages_max
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: index_to_cell_tmp
      INTEGER, ALLOCATABLE, DIMENSION(:, :, :)           :: cell_to_index
      INTEGER, DIMENSION(3)                              :: cell_1, cell_2, R, R_max, R_min

      CALL timeset(routineN, handle)

      DO i_dim = 1, 3
         R_min(i_dim) = MINVAL(index_to_cell_1(i_dim, :)) + MINVAL(index_to_cell_2(i_dim, :))
         R_max(i_dim) = MAXVAL(index_to_cell_1(i_dim, :)) + MAXVAL(index_to_cell_2(i_dim, :))
      END DO

      nimages_max = (R_max(1) - R_min(1) + 1)*(R_max(2) - R_min(2) + 1)*(R_max(3) - R_min(3) + 1)

      ALLOCATE (index_to_cell_tmp(3, nimages_max))
      index_to_cell_tmp(:, :) = -1

      ALLOCATE (cell_to_index(R_min(1):R_max(1), R_min(2):R_max(2), R_min(3):R_max(3)))
      cell_to_index(:, :, :) = -1

      nimages = 0

      DO img_1 = 1, nimages_1

         DO img_2 = 1, nimages_2

            cell_1(1:3) = index_to_cell_1(1:3, img_1)
            cell_2(1:3) = index_to_cell_2(1:3, img_2)

            R(1:3) = cell_1(1:3) + cell_2(1:3)

            ! check whether we have found a new cell
            IF (cell_to_index(R(1), R(2), R(3)) == -1) THEN

               nimages = nimages + 1
               cell_to_index(R(1), R(2), R(3)) = nimages
               index_to_cell_tmp(1:3, nimages) = R(1:3)

            END IF

         END DO

      END DO

      ALLOCATE (index_to_cell(3, nimages))
      index_to_cell(:, :) = index_to_cell_tmp(1:3, 1:nimages)
      DEALLOCATE (cell_to_index, index_to_cell_tmp)

      CALL timestop(handle)

   END SUBROUTINE sum_two_R_grids

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE setup_parallelization_Delta_R(bs_env)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'setup_parallelization_Delta_R'

      INTEGER                                            :: handle, i_cell_Delta_R, i_task_local, &
                                                            n_tasks_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: i_cell_Delta_R_group, &
                                                            n_tensor_ops_Delta_R

      CALL timeset(routineN, handle)

      CALL compute_n_tensor_ops_Delta_R(bs_env, n_tensor_ops_Delta_R)

      CALL compute_Delta_R_dist(bs_env, n_tensor_ops_Delta_R, i_cell_Delta_R_group, n_tasks_local)

      bs_env%n_tasks_Delta_R_local = n_tasks_local

      ALLOCATE (bs_env%task_Delta_R(n_tasks_local))

      i_task_local = 0
      DO i_cell_Delta_R = 1, bs_env%nimages_Delta_R

         IF (i_cell_Delta_R_group(i_cell_Delta_R) /= bs_env%tensor_group_color) CYCLE

         i_task_local = i_task_local + 1

         bs_env%task_Delta_R(i_task_local) = i_cell_Delta_R

      END DO

      ALLOCATE (bs_env%skip_DR_chi(n_tasks_local))
      bs_env%skip_DR_chi(:) = .FALSE.
      ALLOCATE (bs_env%skip_DR_Sigma(n_tasks_local))
      bs_env%skip_DR_Sigma(:) = .FALSE.

      CALL allocate_skip_3xR(bs_env%skip_DR_R12_S_Goccx3c_chi, bs_env)
      CALL allocate_skip_3xR(bs_env%skip_DR_R12_S_Gvirx3c_chi, bs_env)
      CALL allocate_skip_3xR(bs_env%skip_DR_R_R2_MxM_chi, bs_env)

      CALL allocate_skip_3xR(bs_env%skip_DR_R1_S2_Gx3c_Sigma, bs_env)
      CALL allocate_skip_3xR(bs_env%skip_DR_R1_R_MxM_Sigma, bs_env)

      CALL timestop(handle)

   END SUBROUTINE setup_parallelization_Delta_R

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
!> \param n_tensor_ops_Delta_R ...
! **************************************************************************************************
   SUBROUTINE compute_n_tensor_ops_Delta_R(bs_env, n_tensor_ops_Delta_R)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_tensor_ops_Delta_R

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_n_tensor_ops_Delta_R'

      INTEGER                                            :: handle, i_cell_Delta_R, i_cell_R1, &
                                                            i_cell_R2, i_cell_R2_m_R1, i_cell_S1, &
                                                            i_cell_S1_m_R1_p_R2, nimages_Delta_R
      INTEGER, DIMENSION(3)                              :: cell_DR, cell_R1, cell_R2, cell_R2_m_R1, &
                                                            cell_S1, cell_S1_m_R2_p_R1
      LOGICAL                                            :: cell_found

      CALL timeset(routineN, handle)

      nimages_Delta_R = bs_env%nimages_Delta_R

      ALLOCATE (n_tensor_ops_Delta_R(nimages_Delta_R))
      n_tensor_ops_Delta_R(:) = 0

      ! compute number of tensor operations for specific Δ_R
      DO i_cell_Delta_R = 1, nimages_Delta_R

         IF (MODULO(i_cell_Delta_R, bs_env%num_tensor_groups) /= bs_env%tensor_group_color) CYCLE

         DO i_cell_R1 = 1, bs_env%nimages_3c

            cell_R1(1:3) = bs_env%index_to_cell_3c(1:3, i_cell_R1)
            cell_DR(1:3) = bs_env%index_to_cell_Delta_R(1:3, i_cell_Delta_R)

            ! S_1 = R_1 + ΔR (from ΔR = S_1 - R_1)
            CALL add_R(cell_R1, cell_DR, bs_env%index_to_cell_3c, cell_S1, &
                       cell_found, bs_env%cell_to_index_3c, i_cell_S1)
            IF (.NOT. cell_found) CYCLE

            DO i_cell_R2 = 1, bs_env%nimages_scf_desymm

               cell_R2(1:3) = bs_env%kpoints_scf_desymm%index_to_cell(1:3, i_cell_R2)

               ! R_2 - R_1
               CALL add_R(cell_R2, -cell_R1, bs_env%index_to_cell_3c, cell_R2_m_R1, &
                          cell_found, bs_env%cell_to_index_3c, i_cell_R2_m_R1)
               IF (.NOT. cell_found) CYCLE

               ! S_1 - R_1 + R_2
               CALL add_R(cell_S1, cell_R2_m_R1, bs_env%index_to_cell_3c, cell_S1_m_R2_p_R1, &
                          cell_found, bs_env%cell_to_index_3c, i_cell_S1_m_R1_p_R2)
               IF (.NOT. cell_found) CYCLE

               n_tensor_ops_Delta_R(i_cell_Delta_R) = n_tensor_ops_Delta_R(i_cell_Delta_R) + 1

            END DO ! i_cell_R2

         END DO ! i_cell_R1

      END DO ! i_cell_Delta_R

      CALL bs_env%para_env%sum(n_tensor_ops_Delta_R)

      CALL timestop(handle)

   END SUBROUTINE compute_n_tensor_ops_Delta_R

! **************************************************************************************************
!> \brief ...
!> \param cell_1 ...
!> \param cell_2 ...
!> \param index_to_cell ...
!> \param cell_1_plus_2 ...
!> \param cell_found ...
!> \param cell_to_index ...
!> \param i_cell_1_plus_2 ...
! **************************************************************************************************
   SUBROUTINE add_R(cell_1, cell_2, index_to_cell, cell_1_plus_2, cell_found, &
                    cell_to_index, i_cell_1_plus_2)

      INTEGER, DIMENSION(3)                              :: cell_1, cell_2
      INTEGER, DIMENSION(:, :)                           :: index_to_cell
      INTEGER, DIMENSION(3)                              :: cell_1_plus_2
      LOGICAL                                            :: cell_found
      INTEGER, DIMENSION(:, :, :), INTENT(IN), &
         OPTIONAL, POINTER                               :: cell_to_index
      INTEGER, INTENT(OUT), OPTIONAL                     :: i_cell_1_plus_2

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'add_R'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      cell_1_plus_2(1:3) = cell_1(1:3) + cell_2(1:3)

      CALL is_cell_in_index_to_cell(cell_1_plus_2, index_to_cell, cell_found)

      IF (PRESENT(i_cell_1_plus_2)) THEN
         IF (cell_found) THEN
            CPASSERT(PRESENT(cell_to_index))
            i_cell_1_plus_2 = cell_to_index(cell_1_plus_2(1), cell_1_plus_2(2), cell_1_plus_2(3))
         ELSE
            i_cell_1_plus_2 = -1000
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE add_R

! **************************************************************************************************
!> \brief ...
!> \param cell ...
!> \param index_to_cell ...
!> \param cell_found ...
! **************************************************************************************************
   SUBROUTINE is_cell_in_index_to_cell(cell, index_to_cell, cell_found)
      INTEGER, DIMENSION(3)                              :: cell
      INTEGER, DIMENSION(:, :)                           :: index_to_cell
      LOGICAL                                            :: cell_found

      CHARACTER(LEN=*), PARAMETER :: routineN = 'is_cell_in_index_to_cell'

      INTEGER                                            :: handle, i_cell, nimg
      INTEGER, DIMENSION(3)                              :: cell_i

      CALL timeset(routineN, handle)

      nimg = SIZE(index_to_cell, 2)

      cell_found = .FALSE.

      DO i_cell = 1, nimg

         cell_i(1:3) = index_to_cell(1:3, i_cell)

         IF (cell_i(1) == cell(1) .AND. cell_i(2) == cell(2) .AND. cell_i(3) == cell(3)) THEN
            cell_found = .TRUE.
         END IF

      END DO

      CALL timestop(handle)

   END SUBROUTINE is_cell_in_index_to_cell

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
!> \param n_tensor_ops_Delta_R ...
!> \param i_cell_Delta_R_group ...
!> \param n_tasks_local ...
! **************************************************************************************************
   SUBROUTINE compute_Delta_R_dist(bs_env, n_tensor_ops_Delta_R, i_cell_Delta_R_group, n_tasks_local)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_tensor_ops_Delta_R, &
                                                            i_cell_Delta_R_group
      INTEGER                                            :: n_tasks_local

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_Delta_R_dist'

      INTEGER                                            :: handle, i_Delta_R_max_op, i_group_min, &
                                                            nimages_Delta_R, u
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_tensor_ops_Delta_R_in_group

      CALL timeset(routineN, handle)

      nimages_Delta_R = bs_env%nimages_Delta_R

      u = bs_env%unit_nr

      IF (u > 0 .AND. nimages_Delta_R < bs_env%num_tensor_groups) THEN
         WRITE (u, FMT="(T2,A,I5,A,I5,A)") "There are only ", nimages_Delta_R, &
            " tasks to work on but there are ", bs_env%num_tensor_groups, " groups."
         WRITE (u, FMT="(T2,A)") "Please reduce the number of MPI processes."
         WRITE (u, '(T2,A)') ''
      END IF

      ALLOCATE (n_tensor_ops_Delta_R_in_group(bs_env%num_tensor_groups))
      n_tensor_ops_Delta_R_in_group(:) = 0
      ALLOCATE (i_cell_Delta_R_group(nimages_Delta_R))
      i_cell_Delta_R_group(:) = -1

      n_tasks_local = 0

      DO WHILE (ANY(n_tensor_ops_Delta_R(:) /= 0))

         ! get largest element of n_tensor_ops_Delta_R
         i_Delta_R_max_op = MAXLOC(n_tensor_ops_Delta_R, 1)

         ! distribute i_Delta_R_max_op to tensor group which has currently the smallest load
         i_group_min = MINLOC(n_tensor_ops_Delta_R_in_group, 1)

         ! the tensor groups are 0-index based; but i_group_min is 1-index based
         i_cell_Delta_R_group(i_Delta_R_max_op) = i_group_min - 1
         n_tensor_ops_Delta_R_in_group(i_group_min) = n_tensor_ops_Delta_R_in_group(i_group_min) + &
                                                      n_tensor_ops_Delta_R(i_Delta_R_max_op)

         ! remove i_Delta_R_max_op from n_tensor_ops_Delta_R
         n_tensor_ops_Delta_R(i_Delta_R_max_op) = 0

         IF (bs_env%tensor_group_color == i_group_min - 1) n_tasks_local = n_tasks_local + 1

      END DO

      CALL timestop(handle)

   END SUBROUTINE compute_Delta_R_dist

! **************************************************************************************************
!> \brief ...
!> \param skip ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE allocate_skip_3xR(skip, bs_env)
      LOGICAL, ALLOCATABLE, DIMENSION(:, :, :)           :: skip
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'allocate_skip_3xR'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ALLOCATE (skip(bs_env%n_tasks_Delta_R_local, bs_env%nimages_3c, bs_env%nimages_scf_desymm))
      skip(:, :, :) = .FALSE.

      CALL timestop(handle)

   END SUBROUTINE allocate_skip_3xR

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE allocate_matrices_kp_tensor(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'allocate_matrices_kp_tensor'

      INTEGER                                            :: handle, i_spin, i_t, img, n_spin, &
                                                            nimages_scf, num_time_freq_points
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      nimages_scf = bs_env%nimages_scf_desymm
      num_time_freq_points = bs_env%num_time_freq_points
      n_spin = bs_env%n_spin

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env)

      ALLOCATE (bs_env%fm_G_S(nimages_scf))
      ALLOCATE (bs_env%fm_Sigma_x_R(nimages_scf))
      ALLOCATE (bs_env%fm_chi_R_t(nimages_scf, num_time_freq_points))
      ALLOCATE (bs_env%fm_MWM_R_t(nimages_scf, num_time_freq_points))
      ALLOCATE (bs_env%fm_Sigma_c_R_neg_tau(nimages_scf, num_time_freq_points, n_spin))
      ALLOCATE (bs_env%fm_Sigma_c_R_pos_tau(nimages_scf, num_time_freq_points, n_spin))
      DO img = 1, nimages_scf
         CALL cp_fm_create(bs_env%fm_G_S(img), bs_env%fm_work_mo(1)%matrix_struct)
         CALL cp_fm_create(bs_env%fm_Sigma_x_R(img), bs_env%fm_work_mo(1)%matrix_struct)
         DO i_t = 1, num_time_freq_points
            CALL cp_fm_create(bs_env%fm_chi_R_t(img, i_t), bs_env%fm_RI_RI%matrix_struct)
            CALL cp_fm_create(bs_env%fm_MWM_R_t(img, i_t), bs_env%fm_RI_RI%matrix_struct)
            CALL cp_fm_set_all(bs_env%fm_MWM_R_t(img, i_t), 0.0_dp)
            DO i_spin = 1, n_spin
               CALL cp_fm_create(bs_env%fm_Sigma_c_R_neg_tau(img, i_t, i_spin), &
                                 bs_env%fm_work_mo(1)%matrix_struct)
               CALL cp_fm_create(bs_env%fm_Sigma_c_R_pos_tau(img, i_t, i_spin), &
                                 bs_env%fm_work_mo(1)%matrix_struct)
               CALL cp_fm_set_all(bs_env%fm_Sigma_c_R_neg_tau(img, i_t, i_spin), 0.0_dp)
               CALL cp_fm_set_all(bs_env%fm_Sigma_c_R_pos_tau(img, i_t, i_spin), 0.0_dp)
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE allocate_matrices_kp_tensor

! **************************************************************************************************
!> \brief Transform the XC potential and project it onto the scalar orbitals at each k point.
!> \param bs_env target orbitals and diagonal XC matrix elements
!> \param kpoints_scf SCF image mapping
!> \param matrix_v_xc real-space XC potential
! **************************************************************************************************
   SUBROUTINE trafo_V_xc_R_to_kp(bs_env, kpoints_scf, matrix_v_xc)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(kpoint_type), POINTER                         :: kpoints_scf
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_v_xc

      CHARACTER(LEN=*), PARAMETER :: routineN = 'trafo_V_xc_R_to_kp'

      INTEGER                                            :: handle, ikp, ispin
      TYPE(rskp_prepared_transform_type)                 :: transform

      CALL timeset(routineN, handle)

      CALL prepare_bandstructure_transform(transform, matrix_v_xc, kpoints_scf, bs_env)

      ALLOCATE (bs_env%v_xc_n(bs_env%n_ao, bs_env%nkp_bs_and_DOS, bs_env%n_spin))
      DO ispin = 1, bs_env%n_spin
         DO ikp = 1, bs_env%nkp_bs_and_DOS
            CALL rskp_transform_evaluate(transform, ispin, ikp, bs_env%kpoints_DOS%xkp, cfm=bs_env%cfm_work_mo)
            CALL contract_ABA_diag(bs_env%cfm_mo_coeff_kp(ikp, ispin), bs_env%cfm_work_mo, &
                                   bs_env%v_xc_n(:, ikp, ispin), bs_env%cfm_work_mo_2)
         END DO
      END DO
      CALL rskp_transform_release(transform)

      CALL timestop(handle)

   END SUBROUTINE trafo_V_xc_R_to_kp

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE heuristic_RI_regularization(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'heuristic_RI_regularization'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: M
      INTEGER                                            :: handle, ikp, ikp_local, n_RI, nkp, &
                                                            nkp_local, u
      REAL(KIND=dp)                                      :: cond_nr, cond_nr_max, max_ev, &
                                                            max_ev_ikp, min_ev, min_ev_ikp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: M_R

      CALL timeset(routineN, handle)

      ! compute M^R_PQ = <φ_P,0|V^tr(rc)|φ_Q,R> for RI metric
      CALL get_V_tr_R(M_R, bs_env%ri_metric, 0.0_dp, bs_env, qs_env)

      nkp = bs_env%nkp_chi_eps_W_orig_plus_extra
      n_RI = bs_env%n_RI

      nkp_local = 0
      DO ikp = 1, nkp
         ! trivial parallelization over k-points
         IF (MODULO(ikp, bs_env%para_env%num_pe) /= bs_env%para_env%mepos) CYCLE
         nkp_local = nkp_local + 1
      END DO

      ALLOCATE (M(n_RI, n_RI, nkp_local))

      ikp_local = 0
      cond_nr_max = 0.0_dp
      min_ev = 1000.0_dp
      max_ev = -1000.0_dp

      DO ikp = 1, nkp

         ! trivial parallelization
         IF (MODULO(ikp, bs_env%para_env%num_pe) /= bs_env%para_env%mepos) CYCLE

         ikp_local = ikp_local + 1

         ! M(k) = sum_R e^ikR M^R
         CALL rs_to_kp(M_R, M(:, :, ikp_local), &
                       bs_env%kpoints_scf_desymm%index_to_cell, &
                       bs_env%kpoints_chi_eps_W%xkp(1:3, ikp))

         ! compute condition number of M_PQ(k)
         CALL local_complex_power(M(:, :, ikp_local), 1.0_dp, 0.0_dp, cond_nr, min_ev_ikp, max_ev_ikp)

         IF (cond_nr > cond_nr_max) cond_nr_max = cond_nr
         IF (max_ev_ikp > max_ev) max_ev = max_ev_ikp
         IF (min_ev_ikp < min_ev) min_ev = min_ev_ikp

      END DO ! ikp

      CALL bs_env%para_env%max(cond_nr_max)
      CALL bs_env%para_env%min(min_ev)
      CALL bs_env%para_env%max(max_ev)

      u = bs_env%unit_nr
      IF (u > 0) THEN
         WRITE (u, FMT="(T2,A,ES34.1)") "Min. abs. eigenvalue of RI metric matrix M(k)", min_ev
         WRITE (u, FMT="(T2,A,ES34.1)") "Max. abs. eigenvalue of RI metric matrix M(k)", max_ev
         WRITE (u, FMT="(T2,A,ES50.1)") "Max. condition number of M(k)", cond_nr_max
      END IF

      CALL timestop(handle)

   END SUBROUTINE heuristic_RI_regularization

! **************************************************************************************************
!> \brief RPA and GW at zero electronic temperature when the indirect band gap of the SCF on the
!>        k mesh is larger than 0.5 eV: the smearing of the SCF then only helps the SCF to converge,
!>        and the algorithms at T = 0 are more robust than those at the electronic temperature.
!>        With N = number of electrons / maximum occupation of a state and ε_1(k) <= ε_2(k) <= ...
!>        the energies of all spin channels at k,
!>
!>          E_gap = min_k ε_N+1(k) - max_k ε_N(k);
!>
!>        a non-integer N (a partly filled band) or overlapping bands (E_gap <= 0) are a metal.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE zero_temperature_for_large_scf_gap(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      REAL(KIND=dp), PARAMETER :: max_gap_finite_temperature = 0.5_dp

      INTEGER                                            :: ikp, n_filled, n_kp, n_states, u
      INTEGER, ALLOCATABLE                               :: order(:)
      LOGICAL                                            :: is_metal
      REAL(KIND=dp)                                      :: cbm, gap, n_filled_real, vbm
      REAL(KIND=dp), ALLOCATABLE                         :: energies(:)

      n_kp = bs_env%nkp_scf_desymm
      n_states = bs_env%n_ao*bs_env%n_spin
      n_filled_real = REAL(SUM(bs_env%n_electron(1:bs_env%n_spin)), dp)/bs_env%spin_degeneracy
      n_filled = NINT(n_filled_real)
      is_metal = ABS(n_filled_real - REAL(n_filled, dp)) > 0.01_dp .OR. n_filled >= n_states

      gap = 0.0_dp
      IF (.NOT. is_metal) THEN
         ALLOCATE (energies(n_states), order(n_states))
         vbm = -HUGE(1.0_dp)
         cbm = HUGE(1.0_dp)
         DO ikp = 1, n_kp
            energies(:) = RESHAPE(bs_env%eigenval_scf(:, ikp, 1:bs_env%n_spin), [n_states])
            CALL sort(energies, n_states, order)
            vbm = MAX(vbm, energies(n_filled))
            cbm = MIN(cbm, energies(n_filled + 1))
         END DO
         gap = cbm - vbm
         is_metal = gap <= 0.0_dp
         DEALLOCATE (energies, order)
      END IF

      IF (gap*evolt > max_gap_finite_temperature) bs_env%temperature = 0.0_dp

      u = bs_env%unit_nr
      IF (u > 0) THEN
         WRITE (u, '(T2,A)') ''
         IF (is_metal) THEN
            WRITE (u, '(T2,A)') 'Partly filled or overlapping bands in the SCF (metal): '// &
               'RPA and GW at the'
            WRITE (u, '(T2,A)') 'electronic temperature of the Fermi-Dirac smearing of the SCF.'
         ELSE
            WRITE (u, '(T2,A,T61,F20.3)') 'Indirect band gap of the SCF on the k mesh (eV):', &
               gap*evolt
            IF (bs_env%temperature == 0.0_dp) THEN
               WRITE (u, '(T2,A)') 'Band gap of the SCF above 0.5 eV: RPA and GW at zero '// &
                  'electronic temperature,'
               WRITE (u, '(T2,A)') 'not at the temperature of the Fermi-Dirac smearing of the SCF.'
            ELSE
               WRITE (u, '(T2,A)') 'Band gap of the SCF below 0.5 eV: RPA and GW at the '// &
                  'electronic temperature'
               WRITE (u, '(T2,A)') 'of the Fermi-Dirac smearing of the SCF.'
            END IF
         END IF
      END IF

   END SUBROUTINE zero_temperature_for_large_scf_gap

! **************************************************************************************************
!> \brief RPA and GW (grand potential, self-energy) at the electronic temperature k_B T of the
!>        Fermi-Dirac smearing of the SCF for a metal or a band gap of the SCF below 0.5 eV (T = 0
!>        otherwise, and for an SCF without Fermi-Dirac smearing), and the chemical potential μ
!>        from the electron count with the occupations f_nk = 1/(e^{(ε_nk-μ)/k_BT} + 1) of all
!>        bands of the k mesh.
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE set_electronic_temperature_and_chemical_potential(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'set_electronic_temperature_and_chemical_potential'

      INTEGER                                            :: handle, n_kp, u
      REAL(KIND=dp)                                      :: cbm, kTS, mu, vbm
      REAL(KIND=dp), ALLOCATABLE                         :: occupation(:, :, :), weights_k(:)
      TYPE(scf_control_type), POINTER                    :: scf_control

      IF (bs_env%temperature == 0.0_dp) RETURN

      CALL timeset(routineN, handle)

      CALL zero_temperature_for_large_scf_gap(bs_env)
      IF (bs_env%temperature == 0.0_dp) THEN
         CALL timestop(handle)
         RETURN
      END IF

      CALL get_qs_env(qs_env, scf_control=scf_control)
      IF (scf_control%smear%fixed_mag_mom > 0.0_dp) THEN
         CALL cp_abort(__LOCATION__, "RI_RS_RPA and periodic RI-RS GW with SMEAR use one "// &
                       "chemical potential for both spin channels and need a free magnetic "// &
                       "moment (FIXED_MAGNETIC_MOMENT < 0)")
      END IF
      n_kp = bs_env%nkp_scf_desymm
      ALLOCATE (weights_k(n_kp), SOURCE=1.0_dp/REAL(n_kp, dp))
      ALLOCATE (occupation(bs_env%n_ao, n_kp, bs_env%n_spin))
      CALL Smearkp(occupation, mu, kTS, bs_env%eigenval_scf(:, 1:n_kp, :), &
                   REAL(SUM(bs_env%n_electron(1:bs_env%n_spin)), dp), weights_k, &
                   bs_env%temperature, bs_env%spin_degeneracy, smear_fermi_dirac)
      ! In a gap wider than 72 k_BT the occupations at both band edges are below ε_mach for μ in the
      ! middle, the electron count fixes μ only to some point of the gap, and G(±iτ), Σ(iν) and the
      ! orbital weights of AUTO_RI depend on that point: μ is the middle of the gap as at T = 0 (SCF
      ! mesh and band path).
      vbm = MAXVAL(bs_env%eigenval_scf, MASK=bs_env%eigenval_scf <= mu)
      cbm = MINVAL(bs_env%eigenval_scf, MASK=bs_env%eigenval_scf > mu)
      IF (cbm - vbm > -2.0_dp*LOG(EPSILON(1.0_dp))*bs_env%temperature) mu = 0.5_dp*(vbm + cbm)
      bs_env%e_fermi(:) = mu
      DEALLOCATE (occupation, weights_k)

      u = bs_env%unit_nr
      IF (u > 0) THEN
         WRITE (u, '(T2,A)') ''
         WRITE (u, '(T2,A,T61,F20.1)') 'Electronic temperature (K):', bs_env%temperature*kelvin
         WRITE (u, '(T2,A,T61,F20.6)') 'Chemical potential (eV):', mu*evolt
      END IF

      CALL timestop(handle)

   END SUBROUTINE set_electronic_temperature_and_chemical_potential

! **************************************************************************************************
!> \brief Minimax time/frequency grid of build_finite_temperature_minimax_grid at k_B T for the span
!>        ε_max - ε_min of the orbital energies. GW: the transform of Σ^c(±iτ) to the points of the
!>        analytic continuation, the fermionic Matsubara frequencies closest to the T = 0 minimax
!>        frequencies of [max(gap, πk_BT), span]; for T -> 0 they become the T = 0 points. The Padé
!>        continuation uses those below FREQ_MAX_FIT. The poles of Σ^c lie within twice the span
!>        around μ.
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE setup_finite_temperature_time_frequency_grid(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'setup_finite_temperature_time_frequency_grid'

      INTEGER                                            :: handle, i_omega, n_kp, n_matsubara, &
                                                            n_nearest, n_top, u
      INTEGER, ALLOCATABLE                               :: matsubara_index(:)
      REAL(KIND=dp) :: cbm, energy_min, energy_span, fit_errors(2), largest_energy, &
         omega_over_pi_kT, sigma_fit_error, table_errors(2), unused_error, vbm, x_max
      TYPE(time_frequency_grid_type)                     :: zero_temperature_grid

      CALL timeset(routineN, handle)

      n_kp = bs_env%nkp_scf_desymm
      n_top = MIN(bs_env%n_mo_retained, bs_env%n_ao)
      ! the frozen core bands are not in G
      energy_span = MAXVAL(bs_env%eigenval_scf(n_top, 1:n_kp, :)) - &
                    MINVAL(bs_env%eigenval_scf(bs_env%n_frozen_core_bands + 1, 1:n_kp, :))
      ! the poles of Σ^c at ε_n ± Ω_s lie up to twice the span from μ
      largest_energy = energy_span
      IF (bs_env%do_gw) largest_energy = 2.0_dp*energy_span
      CALL build_finite_temperature_minimax_grid(bs_env%num_time_freq_points, bs_env%temperature, &
                                                 largest_energy, bs_env%time_frequency_grid, &
                                                 x_max, table_errors, fit_errors)
      IF (bs_env%do_gw) THEN
         ! band edges as at T = 0: SCF mesh and band path
         vbm = MAXVAL(bs_env%eigenval_scf, MASK=bs_env%eigenval_scf <= bs_env%e_fermi(1))
         cbm = MINVAL(bs_env%eigenval_scf, MASK=bs_env%eigenval_scf > bs_env%e_fermi(1))
         energy_min = MAX(cbm - vbm, pi*bs_env%temperature)
         CALL build_minimax_time_frequency_grid(bs_env%num_time_freq_points, energy_min, &
                                                energy_span, bs_env%regularization_minimax, &
                                                num_points_per_magnitude, &
                                                zero_temperature_grid, &
                                                build_frequency=.TRUE., build_time=.FALSE., &
                                                build_transforms=.FALSE., build_sine=.FALSE., &
                                                time_scaling=2.0_dp, time_weight_scaling=1.0_dp, &
                                                max_fit_error=unused_error, print_warning=.FALSE., &
                                                unit_nr=0, prefer_external_backend=.FALSE.)
         ! ν_n = (2n+1)πk_BT closest to ω_j; ω_j with the same closest ν_n give one point. Σ(iτ) on
         ! (-β/2, β/2) determines Σ(iω) only at the ν_n: in between, the fit error of the transform
         ! is 1E-3 to 0.3 for ω < 10 k_BT
         ALLOCATE (matsubara_index(bs_env%num_time_freq_points))
         n_matsubara = 0
         DO i_omega = 1, bs_env%num_time_freq_points
            omega_over_pi_kT = zero_temperature_grid%frequency(i_omega)/(pi*bs_env%temperature)
            n_nearest = MAX(0, NINT(0.5_dp*(omega_over_pi_kT - 1.0_dp)))
            IF (n_matsubara > 0) THEN
               IF (n_nearest == matsubara_index(n_matsubara)) CYCLE
            END IF
            n_matsubara = n_matsubara + 1
            matsubara_index(n_matsubara) = n_nearest
         END DO
         CALL time_frequency_grid_release(zero_temperature_grid)
         CALL build_finite_temperature_sigma_grid(bs_env%time_frequency_grid%imaginary_time, &
                                                  bs_env%temperature, x_max, &
                                                  matsubara_index(1:n_matsubara), &
                                                  bs_env%time_frequency_grid_sigma, sigma_fit_error)
         DEALLOCATE (matsubara_index)
         bs_env%num_freq_points_pade = COUNT(bs_env%time_frequency_grid_sigma%frequency < &
                                             bs_env%freq_max_fit)
         IF (bs_env%num_freq_points_pade == 0) THEN
            CPABORT("FREQ_MAX_FIT lies below the lowest Matsubara frequency of the continuation")
         END IF
         bs_env%nparam_pade = MIN(bs_env%nparam_pade, bs_env%num_freq_points_pade)
         bs_env%num_freq_points_fit = bs_env%num_freq_points_pade
         ALLOCATE (bs_env%imag_freq_points_fit, &
                   SOURCE=bs_env%time_frequency_grid_sigma%frequency(1:bs_env%num_freq_points_fit))
      END IF

      u = bs_env%unit_nr
      IF (u > 0) THEN
         WRITE (u, '(T2,A,T61,2ES10.2)') 'Orbital energy span/(k_B T), x_max of grid:', &
            energy_span/bs_env%temperature, x_max
         WRITE (u, '(T2,A,T61,I20)') 'Time/frequency points at finite temperature:', &
            bs_env%num_time_freq_points
         WRITE (u, '(T2,A,T41,4ES10.1)') 'Max. error of grids and cosine fits:', table_errors, &
            fit_errors
         IF (bs_env%do_gw) THEN
            WRITE (u, '(T2,A,T61,F20.4)') 'Lower end of the continuation frequencies (eV):', &
               energy_min*evolt
            WRITE (u, '(T2,A,T61,I20)') 'Matsubara frequencies for the analytic continuation:', &
               bs_env%num_freq_points_fit
            WRITE (u, '(T2,A,T61,ES20.1)') 'Max. relative error of the fit Σ(iτ) -> Σ(iν):', &
               sigma_fit_error
         END IF
         WRITE (u, '(T2,A)') ''
      END IF

      CALL timestop(handle)

   END SUBROUTINE setup_finite_temperature_time_frequency_grid

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE setup_time_and_frequency_minimax_grid(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'setup_time_and_frequency_minimax_grid'
      INTEGER, PARAMETER                                 :: n_fit_pade_warn = 4
      REAL(KIND=dp), PARAMETER :: ri_rs_grid_needs_frozen_core_below_vbm = 10.0_dp

      CHARACTER(LEN=512)                                 :: message
      INTEGER                                            :: handle, homo, ispin, n_deep_bands, n_mo, &
                                                            n_top, num_time_freq_points, u
      LOGICAL                                            :: static_cohsex
      REAL(KIND=dp)                                      :: E_max, E_max_grid, E_max_ispin, E_min, &
                                                            E_min_grid, E_min_ispin, E_range, &
                                                            max_error_min, max_error_sigma
      REAL(KIND=dp), ALLOCATABLE                         :: energy_below_vbm(:)
      TYPE(section_vals_type), POINTER                   :: input

! the RI-RS grid does not represent products with orbitals of bands this far below the VBM

      CALL timeset(routineN, handle)

      n_mo = bs_env%n_ao
      num_time_freq_points = bs_env%num_time_freq_points

      ! minimum and maximum difference between eigenvalues of unoccupied and an occupied MOs
      E_min = 1000.0_dp
      E_max = -1000.0_dp
      DO ispin = 1, bs_env%n_spin
         homo = bs_env%n_occ(ispin)

         ! Highest index that is a real state. The canonical orthogonalization removes the
         ! linearly dependent basis modes and parks them at the top of the spectrum with a
         ! placeholder eigenvalue; n_mo_retained is how many real states it kept.
         n_top = MAX(MIN(bs_env%n_mo_retained, n_mo), homo + 1)

         SELECT CASE (bs_env%gw_implementation)
         CASE (tensor_Gamma, tensor_Gamma_static_cohsex, ri_rs_Gamma, &
               ri_rs_Gamma_static_cohsex, ri_rs_non_periodic, ri_rs_non_periodic_static_cohsex)
            E_min_ispin = bs_env%eigenval_scf_Gamma(homo + 1, ispin) - &
                          bs_env%eigenval_scf_Gamma(homo, ispin)
            E_max_ispin = bs_env%eigenval_scf_Gamma(n_top, ispin) - &
                          bs_env%eigenval_scf_Gamma(1, ispin)
         CASE (tensor_kp)
            E_min_ispin = MINVAL(bs_env%eigenval_scf(homo + 1, :, ispin)) - &
                          MAXVAL(bs_env%eigenval_scf(homo, :, ispin))
            E_max_ispin = MAXVAL(bs_env%eigenval_scf(n_top, :, ispin)) - &
                          MINVAL(bs_env%eigenval_scf(1, :, ispin))
         CASE (ri_rs_kp)
            ! GW%FROZEN_CORE_BELOW_VBM: the core bands (e.g. Zn 1s at -9600 eV) are not in G(-iτ)
            ! of χ and Σᶜ, so the time and frequency grids only cover the other bands
            ALLOCATE (energy_below_vbm(homo))
            energy_below_vbm(:) = MAXVAL(bs_env%eigenval_scf(homo, :, ispin)) - &
                                  MAXVAL(bs_env%eigenval_scf(1:homo, :, ispin), DIM=2)
            n_deep_bands = COUNT(energy_below_vbm > ri_rs_grid_needs_frozen_core_below_vbm)
            DEALLOCATE (energy_below_vbm)
            IF (bs_env%do_gw .AND. n_deep_bands > bs_env%n_frozen_core_bands) THEN
               WRITE (message, '(I0,A,F0.1,A,I0,A)') n_deep_bands, &
                  ' occupied bands lie more than ', ri_rs_grid_needs_frozen_core_below_vbm*evolt, &
                  ' eV below the valence band maximum, ', bs_env%n_frozen_core_bands, &
                  ' of them are frozen core bands. The RI-RS grid does not represent products'// &
                  ' with the orbitals of such bands. Set GW%FROZEN_CORE_BELOW_VBM (for example'// &
                  ' to 300 eV) and GW%SEPARATE_CORE_VALENCE_BASIS.'
               CALL cp_abort(__LOCATION__, TRIM(message))
            END IF
            E_min_ispin = MINVAL(bs_env%eigenval_scf(homo + 1, :, ispin)) - &
                          MAXVAL(bs_env%eigenval_scf(homo, :, ispin))
            E_max_ispin = MAXVAL(bs_env%eigenval_scf(n_top, :, ispin)) - &
                          MINVAL(bs_env%eigenval_scf(bs_env%n_frozen_core_bands + 1, :, ispin))
         END SELECT
         E_min = MIN(E_min, E_min_ispin)
         E_max = MAX(E_max, E_max_ispin)
      END DO

      ! Open-shell uses ONE minimax grid for the combined [min gap, max span] over both spins (the
      ! superset covers each channel, so it is accurate; per-spin grids would only be more efficient).
      IF (bs_env%n_spin > 1) THEN
         CALL cp_hint(__LOCATION__, &
                      "Open-shell GW uses one time-frequency grid spanning [min gap, max span] across both "// &
                      "spin channels; raise NUM_TIME_FREQ_POINTS if QP convergence is marginal for "// &
                      "strongly spin-asymmetric systems.")
      END IF

      ! RPA: energy range with margin, the same for all geometries of a run and after a restart
      E_min_grid = E_min
      E_max_grid = E_max
      IF (bs_env%minimax_energy_range_kept_in_input) THEN
         CALL get_qs_env(qs_env, input=input)
         CALL minimax_energy_range_kept_in_input(input, E_min, E_max, .TRUE., E_min_grid, E_max_grid, &
                                                 bs_env%unit_nr)
      END IF

      E_range = E_max_grid/E_min_grid

      ! num_points_per_magnitude: for numerically stable minimax Fourier integration weights
      CALL build_minimax_time_frequency_grid(num_time_freq_points, E_min_grid, E_max_grid, &
                                             bs_env%regularization_minimax, &
                                             num_points_per_magnitude, bs_env%time_frequency_grid, &
                                             build_frequency=.TRUE., build_time=.TRUE., build_transforms=.TRUE., &
                                             build_sine=.TRUE., time_scaling=2.0_dp, time_weight_scaling=1.0_dp, &
                                             max_fit_error=max_error_min, print_warning=.FALSE., unit_nr=0, &
                                             prefer_external_backend=.FALSE.)

      ! Σ^c(iτ) -> Σ^c(iω) has its own weights: for NEVANLINNA, a truncated SVD keeps the samples
      ! of Σ^c(iω) causal, and the fit reaches up to sigma_fit_scale*E_max, as the poles of Σ^c at
      ! ϵ_a + Ω_s lie beyond the largest KS transition; χ and W keep the regularized weights on
      ! [E_min, E_max] and do not depend on the analytic continuation
      IF (bs_env%ac_method == gw_ac_nevanlinna) THEN
         CALL build_minimax_time_frequency_grid(num_time_freq_points, E_min, E_max, bs_env%regularization_minimax, &
                                                num_points_per_magnitude, bs_env%time_frequency_grid_sigma, &
                                                build_frequency=.TRUE., build_time=.TRUE., build_transforms=.TRUE., &
                                                build_sine=.TRUE., time_scaling=2.0_dp, time_weight_scaling=1.0_dp, &
                                                max_fit_error=max_error_sigma, print_warning=.FALSE., unit_nr=0, &
                                                prefer_external_backend=.FALSE., &
                                                rcond=nevanlinna_rcond_weights, &
                                                fit_energy_max=nevanlinna_sigma_fit_scale*E_max)
      ELSE
         bs_env%time_frequency_grid_sigma = bs_env%time_frequency_grid
      END IF

      ! determine number of fit points in the interval [0,ω_max] for virt, or [-ω_max,0] for occ;
      ! a Padé fit needs at least two points (get_pade_parameters divides by the number of
      ! parameters minus one), so the two lowest frequencies are taken when fewer lie below ω_max
      bs_env%num_freq_points_fit = MAX(MIN(2, num_time_freq_points), &
                                       COUNT(bs_env%time_frequency_grid%frequency < bs_env%freq_max_fit))

      ! iω values for the analytic continuation Σ^c_n(iω,k) -> Σ^c_n(ϵ,k)
      ALLOCATE (bs_env%imag_freq_points_fit(bs_env%num_freq_points_fit))
      bs_env%imag_freq_points_fit(:) = &
         bs_env%time_frequency_grid%frequency(1:bs_env%num_freq_points_fit)

      ! reset the number of Padé parameters if smaller than the number of
      ! imaginary-frequency points for the fit
      IF (bs_env%num_freq_points_fit < bs_env%nparam_pade) THEN
         bs_env%nparam_pade = bs_env%num_freq_points_fit
      END IF

      ! the Nevanlinna interpolant goes through all imaginary frequencies; its Padé fallback keeps
      ! the points below ω_max and the number of Padé parameters of the PADE continuation
      bs_env%num_freq_points_pade = bs_env%num_freq_points_fit
      IF (bs_env%ac_method == gw_ac_nevanlinna) THEN
         bs_env%num_freq_points_fit = num_time_freq_points
         DEALLOCATE (bs_env%imag_freq_points_fit)
         ALLOCATE (bs_env%imag_freq_points_fit(num_time_freq_points))
         bs_env%imag_freq_points_fit(:) = bs_env%time_frequency_grid%frequency
      END IF

      ! PADE continuation with n <= n_fit_pade_warn fit points averages the Padé orders n, ..., 2
      ! without outlier rejection, which biases Σ(ϵ); warn, do not change the fit.
      IF (bs_env%ac_method /= gw_ac_nevanlinna .AND. bs_env%num_freq_points_fit <= n_fit_pade_warn) THEN
         WRITE (message, '(A,I0,A)') 'Only ', bs_env%num_freq_points_fit, &
            ' imaginary-frequency points lie below FREQ_MAX_FIT; the analytic continuation '// &
            'then averages in very low Pade orders. Raise FREQ_MAX_FIT (e.g. 27.211 eV) or '// &
            'NUM_TIME_FREQ_POINTS.'
         CALL cp_warn(__LOCATION__, TRIM(message))
      END IF
      SELECT CASE (bs_env%gw_implementation)
      CASE (tensor_Gamma_static_cohsex, ri_rs_Gamma_static_cohsex, &
            ri_rs_non_periodic_static_cohsex)
         static_cohsex = .TRUE.
      CASE DEFAULT
         static_cohsex = .FALSE.
      END SELECT

      u = bs_env%unit_nr
      IF (u > 0) THEN
         WRITE (u, '(T2,A)') ''
         IF (bs_env%do_periodic) THEN
            WRITE (u, '(T2,A,F50.2)') 'SCF fundamental band gap (eV)', E_min*evolt
         ELSE
            ! smallest energy of an excitation within one spin channel; for open shells, it
            ! differs from the HOMO-LUMO gap printed with the eigenvalues
            WRITE (u, '(T2,A,F53.2)') 'Min. SCF eigval diff. (eV)', E_min*evolt
         END IF
         IF (bs_env%n_frozen_core_bands > 0) THEN
            WRITE (u, '(T2,A,T71,I10)') 'Core bands left out of G in χ and Σᶜ (frozen core)', &
               bs_env%n_frozen_core_bands
         END IF
         WRITE (u, '(T2,A,F53.2)') 'Max. SCF eigval diff. (eV)', E_max*evolt
         WRITE (u, '(T2,A,F55.2)') 'E-Range for minimax grid', E_range
         ! static COHSEX evaluates Σ^c at ω = 0, without fit or analytic continuation; the RPA
         ! has no self-energy
         IF (.NOT. static_cohsex .AND. .NOT. bs_env%do_ri_rs_rpa) THEN
            IF (bs_env%ac_method == gw_ac_nevanlinna) THEN
               WRITE (u, '(T2,A,F37.2)') 'Max. energy of the fit Σ(iτ) -> Σ(iω) (eV)', &
                  nevanlinna_sigma_fit_scale*E_max*evolt
            END IF
            WRITE (u, '(T2,A,I27)') 'Number of Padé parameters for analytic continuation:', &
               bs_env%nparam_pade
         END IF
         WRITE (u, '(T2,A)') ''
      END IF

      ! in minimax grids, Fourier transforms t -> w and w -> t are split using
      ! e^(iwt) = cos(wt) + i sin(wt); we thus calculate weights for trafos with a cos and
      ! sine prefactor; details in Azizi, Wilhelm, Golze, Giantomassi, Panades-Barrueta,
      ! Rinke, Draxl, Gonze et al., 2 publications

      CALL timestop(handle)

   END SUBROUTINE setup_time_and_frequency_minimax_grid

! **************************************************************************************************
!> \brief Releases the memory-heavy GW intermediates that cannot be freed in bs_env_release,
!>        retaining the 3c neighbor list for PROPERTIES%BSE and for a following RT-BSE
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE de_init_bs_env(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'de_init_bs_env'

      INTEGER                                            :: handle
      LOGICAL                                            :: retain_nl_3c

      CALL timeset(routineN, handle)
      ! deallocate quantities here which:
      ! 1. cannot be deallocated in bs_env_release due to circular dependencies
      ! 2. consume a lot of memory and should not be kept until the quantity is
      !    deallocated in bs_env_release

      ! nl_3c feeds compute_3c_integrals after the GW: the AO-RI RT-BSE SEX self-energy and
      ! PROPERTIES%BSE (keep_3c_nl). It is kept whenever an RT-BSE (full or linearized) follows: the
      ! RT-BSE decides what it needs.
      retain_nl_3c = bs_env%keep_3c_nl .OR. &
                     (ASSOCIATED(bs_env%nl_3c%ij_list) .AND. bs_env%rtp_method == rtp_method_bse)

      IF (retain_nl_3c) THEN
         IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, *) "Keep nl_3c for BSE"
      ELSE
         CALL neighbor_list_3c_destroy(bs_env%nl_3c)
      END IF

      CALL timestop(handle)

   END SUBROUTINE de_init_bs_env

! **************************************************************************************************
!> \brief ...
!> \param bs_env ...
!> \param Sigma_c_ikp_n_freq Complex diagonal self-energy at the signed fit frequencies.
!> \param Sigma_x_ikp_n ...
!> \param V_xc_ikp_n ...
!> \param eigenval_scf ...
!> \param ikp ...
!> \param ispin ...
!> \param summary Nevanlinna diagnostics, accumulated over one GW cycle.
!> \param i_iter ...
! **************************************************************************************************
   SUBROUTINE analyt_conti_and_print(bs_env, Sigma_c_ikp_n_freq, Sigma_x_ikp_n, V_xc_ikp_n, &
                                     eigenval_scf, ikp, ispin, summary, i_iter)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: Sigma_c_ikp_n_freq
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: Sigma_x_ikp_n, V_xc_ikp_n, eigenval_scf
      INTEGER, INTENT(IN)                                :: ikp, ispin
      TYPE(gw_qp_summary_type), INTENT(INOUT)            :: summary
      INTEGER, INTENT(IN), OPTIONAL                      :: i_iter

      CHARACTER(LEN=*), PARAMETER :: routineN = 'analyt_conti_and_print'
      INTEGER, PARAMETER                                 :: max_pade_orders = 7

      CHARACTER(LEN=3)                                   :: occ_vir
      CHARACTER(LEN=default_path_length)                 :: fname
      CHARACTER(LEN=default_string_length)               :: gw_label
      INTEGER :: ac_used, first_mo, handle, i_central, i_mo, i_order, icycle, ikp_for_print, &
         iunit, n_ac_pade, n_below, n_central, n_mo, n_orders, n_ranks, n_window, nkp
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: multi_count
      INTEGER, DIMENSION(max_pade_orders)                :: order_index
      LOGICAL                                            :: do_nevanlinna, is_bandstruc_kpoint, &
                                                            multi_i, print_DOS_kpoints, print_ikp
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: multi, unstable
      REAL(KIND=dp)                                      :: ac_pick, pick_min
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenval_G, m_value, Sigma_c_ikp_n_qp, &
                                                            Sigma_x_minus_vxc, z_value
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: Sigma_c_orders
      REAL(KIND=dp), DIMENSION(max_pade_orders)          :: Sigma_c_sorted

      CALL timeset(routineN, handle)

      icycle = 1
      IF (PRESENT(i_iter)) icycle = i_iter

      n_mo = bs_env%n_ao
      n_below = states_below_chemical_potential(bs_env, eigenval_scf, ispin)
      n_ranks = bs_env%para_env%num_pe
      ! Under MODULO(i_mo, n_ranks) ownership, rank zero starts at band n_ranks.
      first_mo = MODULO(bs_env%para_env%mepos - 1, n_ranks) + 1
      ALLOCATE (z_value(n_mo), m_value(n_mo), Sigma_c_ikp_n_qp(n_mo), eigenval_G(n_mo), &
                Sigma_x_minus_vxc(n_mo), unstable(n_mo), multi(n_mo))
      Sigma_c_ikp_n_qp(:) = 0.0_dp
      Sigma_x_minus_vxc(:) = Sigma_x_ikp_n - V_xc_ikp_n
      do_nevanlinna = (bs_env%ac_method == gw_ac_nevanlinna)
      unstable(:) = .FALSE.
      multi(:) = .FALSE.
      n_window = 0
      n_ac_pade = 0
      pick_min = 0.0_dp

      ! Eigenvalues of the Green's function that produced Σ^c: the DFT ones for G0W0, the
      ! previous cycle's quasiparticle energies for evGW0. They set the Newton start value,
      ! the Z/m linearization point and the Hedin shift; the QP equation itself stays
      ! referenced to the DFT eigenvalues through the Eigenval_scf argument below.
      IF (bs_env%gw_flavour == evGW0 .AND. ALLOCATED(bs_env%eigenval_evGW0)) THEN
         eigenval_G(:) = bs_env%eigenval_evGW0(:, ikp, ispin)
      ELSE
         eigenval_G(:) = eigenval_scf(:)
      END IF

      IF (do_nevanlinna) THEN

         IF (ikp == 1 .AND. ispin == 1) THEN
            summary%start_time = m_walltime()
            IF (bs_env%unit_nr > 0) THEN
               WRITE (bs_env%unit_nr, '(/,T2,A)') 'Starting GW Nevanlinna analytic continuation'
               CALL m_flush(bs_env%unit_nr)
            END IF
         END IF

         CALL cite_reference(Fei2021)
         ALLOCATE (multi_count(n_mo))
         multi_count(:) = 0

         ! Nevanlinna continuation through all imaginary frequencies, then the median over fit
         ! windows and the marks of unreliable (*) and multi-solution (m) levels
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) IF (n_mo - first_mo >= n_ranks) &
         !$OMP SHARED(bs_env, first_mo, n_mo, n_ranks, ispin, Sigma_c_ikp_n_qp, z_value, m_value, &
         !$OMP        Sigma_c_ikp_n_freq, Sigma_x_minus_vxc, eigenval_G, eigenval_scf, multi_count) &
         !$OMP PRIVATE(ac_used, ac_pick, multi_i) REDUCTION(+:n_ac_pade) REDUCTION(MIN:pick_min)
         DO i_mo = first_mo, n_mo, n_ranks
            CALL continuation_pade(Sigma_c_ikp_n_qp, &
                                   bs_env%imag_freq_points_fit, z_value, m_value, &
                                   Sigma_c_ikp_n_freq(:, 1:bs_env%num_freq_points_fit), &
                                   Sigma_x_minus_vxc, &
                                   eigenval_G(:), eigenval_scf(:), &
                                   bs_env%do_hedin_shift, &
                                   i_mo, bs_env%n_occ(ispin), bs_env%n_vir(ispin), &
                                   bs_env%nparam_pade, bs_env%num_freq_points_fit, &
                                   ri_rpa_g0w0_crossing_newton, bs_env%n_occ(ispin), &
                                   0.0_dp, .TRUE., .FALSE., 1, e_fermi_ext=bs_env%e_fermi(ispin), &
                                   ac_method=gw_ac_nevanlinna, ac_used=ac_used, ac_pick=ac_pick, &
                                   num_fit_points_pade=bs_env%num_freq_points_pade, &
                                   qp_start_eigenval=.TRUE., &
                                   qp_newton_max_step=nevanlinna_qp_newton_max_step, &
                                   qp_maxz_radius=nevanlinna_qp_maxz_radius, qp_multi=multi_i, &
                                   qp_wide_below=nevanlinna_qp_wide_below, &
                                   qp_wide_above=nevanlinna_qp_wide_above)
            IF (multi_i) multi_count(i_mo) = 1
            IF (ac_used /= gw_ac_nevanlinna) n_ac_pade = n_ac_pade + 1
            pick_min = MIN(pick_min, ac_pick)
         END DO
         !$OMP END PARALLEL DO

         CALL bs_env%para_env%sum(Sigma_c_ikp_n_qp)
         CALL bs_env%para_env%sum(n_ac_pade)
         CALL bs_env%para_env%min(pick_min)
         CALL bs_env%para_env%sum(multi_count)
         multi(:) = (multi_count(:) > 0)

         CALL qp_median_over_windows(bs_env, Sigma_c_ikp_n_freq, Sigma_x_minus_vxc, &
                                     eigenval_G, eigenval_scf, first_mo, ispin, Sigma_c_ikp_n_qp, unstable, &
                                     multi, n_window)
         CALL propagate_unstable_marks(unstable, multi, bs_env%n_occ(ispin))
         ! kept for the RT-BSE and LR-BSE reports; evGW0 keeps its last cycle's, as eigenval_GW does
         bs_env%gw_unreliable(:, ikp, ispin) = unstable(:)
         bs_env%gw_multi_solution(:, ikp, ispin) = multi(:)
         bs_env%gw_marks_assessed = .TRUE.

      ELSE

         ! Average the central Padé orders to discard outliers due to spurious poles near a QP root.
         n_orders = MAX(1, MIN(max_pade_orders, bs_env%nparam_pade - 1))
         n_central = MIN(n_orders, 3 - MODULO(n_orders + 1, 2))
         i_central = (n_orders - n_central)/2 + 1
         ALLOCATE (Sigma_c_orders(n_mo, n_orders))
         Sigma_c_orders(:, :) = 0.0_dp

         DO i_mo = first_mo, n_mo, n_ranks
            DO i_order = 1, n_orders
               CALL continuation_pade(Sigma_c_orders(:, i_order), &
                                      bs_env%imag_freq_points_fit, z_value, m_value, &
                                      Sigma_c_ikp_n_freq(:, 1:bs_env%num_freq_points_fit), &
                                      Sigma_x_minus_vxc, &
                                      eigenval_G(:), eigenval_scf(:), &
                                      bs_env%do_hedin_shift, &
                                      i_mo, n_below, n_mo - n_below, &
                                      bs_env%nparam_pade - i_order + 1, bs_env%num_freq_points_fit, &
                                      ri_rpa_g0w0_crossing_newton, n_below, &
                                      0.0_dp, .TRUE., .FALSE., 1, e_fermi_ext=bs_env%e_fermi(ispin))
            END DO
         END DO

         CALL bs_env%para_env%sum(Sigma_c_orders)

         DO i_mo = 1, n_mo
            Sigma_c_sorted(1:n_orders) = Sigma_c_orders(i_mo, 1:n_orders)
            CALL sort(Sigma_c_sorted(1:n_orders), n_orders, order_index(1:n_orders))
            Sigma_c_ikp_n_qp(i_mo) = SUM(Sigma_c_sorted(i_central:i_central + n_central - 1))/ &
                                     REAL(n_central, KIND=dp)
         END DO

      END IF

      CALL correct_obvious_fitting_fails(Sigma_c_ikp_n_qp, n_below, bs_env)

      bs_env%eigenval_GW(:, ikp, ispin) = eigenval_scf(:) + &
                                          Sigma_c_ikp_n_qp(:) + &
                                          Sigma_x_ikp_n(:) - &
                                          V_xc_ikp_n(:)

      IF (ALLOCATED(bs_env%eigenval_G0W0) .AND. icycle == 1) THEN
         bs_env%eigenval_G0W0(:, ikp, ispin) = bs_env%eigenval_GW(:, ikp, ispin)
      END IF

      bs_env%eigenval_HF(:, ikp, ispin) = eigenval_scf(:) + Sigma_x_ikp_n(:) - V_xc_ikp_n(:)

      ! only print eigenvalues of DOS k-points in case no bandstructure path has been given
      print_DOS_kpoints = (bs_env%nkp_only_bs <= 0)
      ! in kpoints_DOS, the last nkp_only_bs are bandstructure k-points
      is_bandstruc_kpoint = (ikp > bs_env%nkp_only_DOS)
      print_ikp = print_DOS_kpoints .OR. is_bandstruc_kpoint

      IF (bs_env%para_env%is_source() .AND. print_ikp) THEN

         IF (print_DOS_kpoints) THEN
            nkp = bs_env%nkp_only_DOS
            ikp_for_print = ikp
         ELSE
            nkp = bs_env%nkp_only_bs
            ikp_for_print = ikp - bs_env%nkp_only_DOS
         END IF

         fname = "bandstructure_SCF_and_G0W0"

         ! in an evGW0 run the spectrum of every cycle is appended, so only the very first
         ! cycle replaces the file
         IF (ikp_for_print == 1 .AND. ispin == 1 .AND. icycle == 1) THEN
            CALL open_file(TRIM(fname), unit_number=iunit, file_status="REPLACE", &
                           file_action="WRITE")
         ELSE
            CALL open_file(TRIM(fname), unit_number=iunit, file_status="OLD", &
                           file_action="WRITE", file_position="APPEND")
         END IF

         IF (bs_env%gw_flavour == evGW0 .AND. ikp_for_print == 1 .AND. ispin == 1) THEN
            WRITE (iunit, "(A)") " "
            WRITE (iunit, "(A,I0)") "evGW0 cycle: ", icycle
            IF (icycle == 1) THEN
               WRITE (iunit, '(A)') '# G0W0 spectrum (first cycle, without SOC)'
            END IF
         END IF

         WRITE (iunit, "(A)") " "
         WRITE (iunit, "(A10,I7,A25,3F10.4,T90,A7,I2)") "kpoint: ", ikp_for_print, "coordinate: ", &
            bs_env%kpoints_DOS%xkp(:, ikp), "spin: ", ispin
         WRITE (iunit, "(A)") " "
         IF (do_nevanlinna) THEN
            WRITE (iunit, "(A,I6,A,I6,A,ES10.2)") " analytic continuation: Nevanlinna for", &
               n_mo - n_ac_pade, " level(s), Padé fallback for", n_ac_pade, &
               " level(s); smallest relative Pick eigenvalue", pick_min
            WRITE (iunit, "(A)") " "
         END IF
         gw_label = "ϵ_nk^"//TRIM(gw_flavour_label(bs_env))//" (eV)"
         IF (bs_env%gw_flavour == evGW0 .AND. icycle == 1) THEN
            gw_label = "ϵ_nk^G0W0 (eV)"
         END IF
         WRITE (iunit, "(A5,A12,3A17,A16,A18)") "n", "k", "ϵ_nk^DFT (eV)", "Σ^c_nk (eV)", &
            "Σ^x_nk (eV)", "v_nk^xc (eV)", TRIM(gw_label)
         WRITE (iunit, "(A)") " "

         DO i_mo = 1, n_mo
            IF (i_mo <= n_below) occ_vir = 'occ'
            IF (i_mo > n_below) occ_vir = 'vir'
            WRITE (iunit, "(I5,3A,I5,4F16.3,F17.3,A)") i_mo, ' (', occ_vir, ') ', ikp_for_print, &
               eigenval_scf(i_mo)*evolt, &
               Sigma_c_ikp_n_qp(i_mo)*evolt, &
               Sigma_x_ikp_n(i_mo)*evolt, &
               V_xc_ikp_n(i_mo)*evolt, &
               bs_env%eigenval_GW(i_mo, ikp, ispin)*evolt, &
               TRIM(MERGE('  *', '   ', unstable(i_mo)))//TRIM(MERGE('  m', '   ', multi(i_mo)))
         END DO

         WRITE (iunit, "(A)") " "
         IF (ANY(unstable)) WRITE (iunit, "(A)") &
            " * not reliable: the fit windows disagree, fewer than two fit windows have a Nevanlinna "// &
            "interpolant, or an unstable or multi-solution level "// &
            "lies between this level and the HOMO (occupied) or the LUMO (virtual)"
         IF (ANY(multi)) WRITE (iunit, "(A)") &
            " m multi-solution level: a second quasiparticle solution within 1.5 eV carries more than "// &
            "a quarter of the weight, or a solution of larger weight lies further away"

         CALL close_file(iunit)

      END IF

      IF (do_nevanlinna) CALL report_nevanlinna_progress(bs_env, summary, unstable, multi, &
                                                         n_window, n_ac_pade, ikp, ispin)

      CALL timestop(handle)

   END SUBROUTINE analyt_conti_and_print

! **************************************************************************************************
!> \brief Quasiparticle energies of one k-point and spin from Σ^c_nn(±i|τ_j|):
!>          Σ^c_nn(iτ) -> Σ^c_nn(iω)   (transform_time_to_frequency; states below μ continue from
!>                                      the lower half plane, Σ^c_nn(iω) -> Σ^c_nn(iω)*)
!>          Σ^c_nn(iω) -> Σ^c_nn(ϵ),  ϵ_nk^GW = ϵ_nk^DFT + Σ^c_nn(k, ϵ_nk^GW) + Σ^x_nn(k) − v^xc_nn(k)
!> \param bs_env band-structure environment (time-frequency grid, KS energies, occupations)
!> \param Sigma_c_n_time Σ^c_nn(±i|τ_j|), (n_ao, n_t, positive_time/negative_time)
!> \param Sigma_x_n Σ^x_nn(k)
!> \param V_xc_n v^xc_nn(k)
!> \param ikp k-point
!> \param ispin spin
!> \param qp_summary summary of the quasiparticle levels
!> \param i_iter evGW0 iteration
! **************************************************************************************************
   SUBROUTINE qp_energies_at_k(bs_env, Sigma_c_n_time, Sigma_x_n, V_xc_n, ikp, ispin, qp_summary, &
                               i_iter)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: Sigma_c_n_time
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: Sigma_x_n, V_xc_n
      INTEGER, INTENT(IN)                                :: ikp, ispin
      TYPE(gw_qp_summary_type), INTENT(INOUT)            :: qp_summary
      INTEGER, INTENT(IN), OPTIONAL                      :: i_iter

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: Sigma_c_n_freq
      INTEGER                                            :: n_below

      ! Σ^c_nn(iω_k), (n_ao, num_freq_points_fit); for k_B T > 0, the iω_k are fermionic Matsubara
      ! frequencies and the integral runs over (-β/2, β/2). States below μ are continued from -iω.
      ALLOCATE (Sigma_c_n_freq(bs_env%n_ao, bs_env%num_freq_points_fit))
      CALL transform_time_to_frequency(bs_env%time_frequency_grid_sigma, Sigma_c_n_time, Sigma_c_n_freq)
      n_below = states_below_chemical_potential(bs_env, bs_env%eigenval_scf(:, ikp, ispin), ispin)
      Sigma_c_n_freq(1:n_below, :) = CONJG(Sigma_c_n_freq(1:n_below, :))

      CALL analyt_conti_and_print(bs_env, Sigma_c_n_freq, Sigma_x_n, V_xc_n, &
                                  bs_env%eigenval_scf(:, ikp, ispin), ikp, ispin, qp_summary, i_iter)
      DEALLOCATE (Sigma_c_n_freq)

   END SUBROUTINE qp_energies_at_k

! **************************************************************************************************
!> \brief quasiparticle energies as median over Nevanlinna continuations from fit windows; each
!>        window consists of the lowest k imaginary frequencies, k >= window_min_points, with the
!>        highest frequency in [nevanlinna_window_freq_min, nevanlinna_window_freq_max]
!> \param bs_env ...
!> \param Sigma_c_ikp_n_freq Σ^c(iω) of all levels
!> \param Sigma_x_minus_vxc Exchange self-energy minus the exchange-correlation potential.
!> \param eigenval_G eigenvalues of the Green's function that produced Σ^c
!> \param eigenval_scf ...
!> \param first_mo First band owned by this MPI rank.
!> \param ispin ...
!> \param Sigma_c_ikp_n_qp Σ^c at the quasiparticle energy; replaced by the window median
!> \param unstable the window solutions of the level spread more than window_spread, or fewer than two
!>        windows have a Nevanlinna interpolant or a solution of the quasiparticle equation
!> \param multi more than half of the windows find a second solution of comparable weight
!> \param n_window number of fit windows, zero if none are available
! **************************************************************************************************
   SUBROUTINE qp_median_over_windows(bs_env, Sigma_c_ikp_n_freq, Sigma_x_minus_vxc, &
                                     eigenval_G, eigenval_scf, first_mo, ispin, Sigma_c_ikp_n_qp, &
                                     unstable, multi, n_window)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(IN)      :: Sigma_c_ikp_n_freq
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: Sigma_x_minus_vxc, eigenval_G, &
                                                            eigenval_scf
      INTEGER, INTENT(IN)                                :: first_mo, ispin
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: Sigma_c_ikp_n_qp
      LOGICAL, DIMENSION(:), INTENT(INOUT)               :: unstable, multi
      INTEGER, INTENT(OUT)                               :: n_window

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qp_median_over_windows'
      REAL(KIND=dp), PARAMETER                           :: max_abs_sigma = 1.0E3_dp

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: sig_sel
      INTEGER                                            :: handle, i_mo, i_win, j, k_w, n_mo, &
                                                            n_ranks, n_valid, n_w
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: multi_count, nev_count, order, &
                                                            sort_index, window_size
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: n_found
      LOGICAL                                            :: found_i, multi_i
      REAL(KIND=dp)                                      :: v
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: m_dummy, q_sorted, w_sel, z_dummy
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: q_win
      TYPE(nevanlinna_type), ALLOCATABLE, DIMENSION(:)   :: fits
      TYPE(nevanlinna_window_grid_type)                  :: window_grid

      CALL timeset(routineN, handle)

      n_mo = bs_env%n_ao
      n_w = bs_env%num_time_freq_points
      n_ranks = bs_env%para_env%num_pe

      ALLOCATE (order(n_w), window_size(n_w), w_sel(n_w))
      w_sel(:) = bs_env%time_frequency_grid%frequency(1:n_w)
      CALL sort(w_sel, n_w, order)

      n_window = 0
      DO j = nevanlinna_window_min_points, n_w
         v = w_sel(j)
         IF (v >= nevanlinna_window_freq_min .AND. v <= nevanlinna_window_freq_max) THEN
            n_window = n_window + 1
            window_size(n_window) = j
         END IF
      END DO

      IF (n_window == 0) THEN
         unstable(:) = .TRUE.
         CALL timestop(handle)
         RETURN
      END IF

      ! Every window takes a prefix of these samples.
      CALL nevanlinna_prepare_window_grid(window_grid, w_sel(1:window_size(n_window)))
      ALLOCATE (sig_sel(n_mo, window_size(n_window)))
      DO j = 1, SIZE(sig_sel, 2)
         sig_sel(:, j) = Sigma_c_ikp_n_freq(:, order(j))
      END DO
      ALLOCATE (q_win(n_mo, n_window), q_sorted(n_window), sort_index(n_window), multi_count(n_mo), &
                nev_count(n_mo), z_dummy(n_mo), m_dummy(n_mo), n_found(n_mo, n_window))
      q_win(:, :) = 0.0_dp
      n_found(:, :) = 0
      multi_count(:) = 0
      nev_count(:) = 0

      !$OMP PARALLEL DEFAULT(NONE) IF (n_mo - first_mo >= n_ranks) &
      !$OMP SHARED(bs_env, first_mo, n_mo, n_ranks, ispin, window_grid, n_window, window_size, w_sel, &
      !$OMP        z_dummy, m_dummy, sig_sel, Sigma_x_minus_vxc, eigenval_G, eigenval_scf, q_win, multi_count, &
      !$OMP        nev_count, n_found) &
      !$OMP PRIVATE(fits, i_win, k_w, multi_i, found_i)
      ! Construct each thread's fits locally so their allocatable components start unallocated.
      ALLOCATE (fits(n_window))
      !$OMP DO SCHEDULE(STATIC)
      DO i_mo = first_mo, n_mo, n_ranks
         CALL nevanlinna_create_windows(fits, window_grid, sig_sel(i_mo, :), i_mo <= bs_env%n_occ(ispin), window_size(1:n_window))
         nev_count(i_mo) = COUNT(fits(1:n_window)%solvable)
         DO i_win = 1, n_window
            k_w = window_size(i_win)
            CALL continuation_pade(q_win(:, i_win), w_sel(1:k_w), z_dummy, m_dummy, sig_sel(:, 1:k_w), &
                                   Sigma_x_minus_vxc, eigenval_G, eigenval_scf, &
                                   bs_env%do_hedin_shift, &
                                   i_mo, bs_env%n_occ(ispin), bs_env%n_vir(ispin), &
                                   k_w, k_w, &
                                   ri_rpa_g0w0_crossing_newton, bs_env%n_occ(ispin), &
                                   0.0_dp, .TRUE., .FALSE., 1, e_fermi_ext=bs_env%e_fermi(ispin), &
                                   ac_method=gw_ac_nevanlinna, qp_start_eigenval=.TRUE., &
                                   qp_newton_max_step=nevanlinna_qp_newton_max_step, &
                                   qp_maxz_radius=nevanlinna_qp_maxz_radius, qp_multi=multi_i, &
                                   qp_found=found_i, window_fit=fits(i_win), &
                                   qp_wide_below=nevanlinna_qp_wide_below, &
                                   qp_wide_above=nevanlinna_qp_wide_above)
            IF (multi_i) multi_count(i_mo) = multi_count(i_mo) + 1
            IF (found_i) n_found(i_mo, i_win) = 1
         END DO
      END DO
      !$OMP END DO NOWAIT
      DEALLOCATE (fits)
      !$OMP END PARALLEL

      CALL bs_env%para_env%sum(q_win)
      CALL bs_env%para_env%sum(multi_count)
      CALL bs_env%para_env%sum(nev_count)
      CALL bs_env%para_env%sum(n_found)
      multi(:) = (2*multi_count(:) > n_window)

      DO i_mo = 1, n_mo
         ! sort the valid window solutions; a window whose quasiparticle equation has no solution
         ! gives no value
         n_valid = 0
         DO i_win = 1, n_window
            IF (n_found(i_mo, i_win) == 0) CYCLE
            v = q_win(i_mo, i_win)
            IF (.NOT. (v == v) .OR. ABS(v) > max_abs_sigma) CYCLE
            n_valid = n_valid + 1
            q_sorted(n_valid) = v
         END DO
         CALL sort(q_sorted(1:n_valid), n_valid, sort_index(1:n_valid))
         ! a level without two valid window solutions has no error estimate
         IF (n_valid < 2) unstable(i_mo) = .TRUE.
         IF (n_valid == 0) CYCLE
         IF (MODULO(n_valid, 2) == 1) THEN
            Sigma_c_ikp_n_qp(i_mo) = q_sorted((n_valid + 1)/2)
         ELSE
            Sigma_c_ikp_n_qp(i_mo) = 0.5_dp*(q_sorted(n_valid/2) + q_sorted(n_valid/2 + 1))
         END IF
         IF (n_valid > 1) unstable(i_mo) = (q_sorted(n_valid) - q_sorted(1) > nevanlinna_window_spread)
         ! without two Nevanlinna interpolants, the Pade fallback of all windows can agree on a wrong solution
         IF (nev_count(i_mo) < 2) unstable(i_mo) = .TRUE.
      END DO

      CALL timestop(handle)

   END SUBROUTINE qp_median_over_windows

! **************************************************************************************************
!> \brief counted from the HOMO downwards and from the LUMO upwards, all levels beyond the first
!>        unstable or multi-solution level are marked unstable: the quasiparticle solution of a
!>        deeper level cannot be trusted once a closer level is not reliable
!> \param unstable ...
!> \param multi ...
!> \param homo ...
! **************************************************************************************************
   SUBROUTINE propagate_unstable_marks(unstable, multi, homo)

      LOGICAL, DIMENSION(:), INTENT(INOUT)               :: unstable
      LOGICAL, DIMENSION(:), INTENT(IN)                  :: multi
      INTEGER, INTENT(IN)                                :: homo

      INTEGER                                            :: i_mo
      LOGICAL                                            :: beyond_mark

      beyond_mark = .FALSE.
      DO i_mo = homo, 1, -1
         IF (beyond_mark) unstable(i_mo) = .TRUE.
         IF (unstable(i_mo) .OR. multi(i_mo)) beyond_mark = .TRUE.
      END DO

      beyond_mark = .FALSE.
      DO i_mo = homo + 1, SIZE(unstable)
         IF (beyond_mark) unstable(i_mo) = .TRUE.
         IF (unstable(i_mo) .OR. multi(i_mo)) beyond_mark = .TRUE.
      END DO

   END SUBROUTINE propagate_unstable_marks

! **************************************************************************************************
!> \brief Report progress over k-points and spins, then summarize the Nevanlinna diagnostics.
!> \param bs_env Band-structure environment.
!> \param summary Diagnostics accumulated over the current GW cycle.
!> \param unstable Levels marked unreliable at this k-point and spin.
!> \param multi Levels with a second quasiparticle solution of comparable weight.
!> \param n_window Number of fit windows.
!> \param n_pade Number of full-frequency fits that fell back to Padé.
!> \param ikp Current k-point index.
!> \param ispin Current spin index.
! **************************************************************************************************
   SUBROUTINE report_nevanlinna_progress(bs_env, summary, unstable, multi, n_window, n_pade, ikp, ispin)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(gw_qp_summary_type), INTENT(INOUT)            :: summary
      LOGICAL, DIMENSION(:), INTENT(IN)                  :: unstable, multi
      INTEGER, INTENT(IN)                                :: n_window, n_pade, ikp, ispin

      INTEGER, PARAMETER                                 :: n_progress_steps = 10

      CHARACTER(LEN=20)                                  :: count_text
      CHARACTER(LEN=64)                                  :: count_format, pade_format
      INTEGER                                            :: count_width, nkp, u
      INTEGER(KIND=int_8)                                :: done, n_levels, step, total

      nkp = summary%n_kpoints
      done = INT(ispin - 1, KIND=int_8)*nkp + ikp
      total = INT(nkp, KIND=int_8)*bs_env%n_spin
      u = bs_env%unit_nr

      IF (done == 1 .AND. n_window < 2) THEN
         CALL cp_warn(__LOCATION__, &
                      "Fewer than two Nevanlinna fit windows. All GW levels are marked unreliable. "// &
                      "Increase NUM_TIME_FREQ_POINTS to obtain an error estimate.")
      END IF

      summary%n_reliable = summary%n_reliable + COUNT(.NOT. (unstable .OR. multi))
      summary%n_unstable = summary%n_unstable + COUNT(unstable)
      summary%n_multi = summary%n_multi + COUNT(multi)
      summary%n_pade = summary%n_pade + n_pade

      IF (u > 0 .AND. total >= n_progress_steps) THEN
         step = (n_progress_steps*done)/total
         IF (step > (n_progress_steps*(done - 1))/total) THEN
            WRITE (u, '(T2,A,I3,A,I0,A,I0,A,T60,A,T71,F8.1,A)') 'GW analytic continuation: ', &
               (100*step)/n_progress_steps, ' % (', done, ' / ', total, ')', &
               'Total time:', m_walltime() - summary%start_time, ' s'
            CALL m_flush(u)
         END IF
      END IF

      IF (done /= total) RETURN

      IF (u > 0) THEN
         ! counts right-aligned at column 80; é of Padé takes one byte more than one column
         n_levels = total*SIZE(unstable)
         WRITE (count_text, '(I0)') n_levels
         count_width = LEN_TRIM(count_text)
         WRITE (count_format, '(A,I0,A,I0,A,I0,A)') '(T4,A,T', 68 - 2*count_width, ',I', count_width, &
            ',A,I', count_width, ',F8.1,A)'
         WRITE (pade_format, '(A,I0,A,I0,A,I0,A)') '(T4,A,T', 69 - 2*count_width, ',I', count_width, &
            ',A,I', count_width, ',F8.1,A)'
         WRITE (u, '(/,T2,A,I0,A)') 'GW Nevanlinna, accuracy for ', n_window, ' fit windows:'
         WRITE (u, count_format) 'Reliable levels', summary%n_reliable, ' / ', n_levels, &
            100.0_dp*REAL(summary%n_reliable, dp)/REAL(n_levels, dp), ' %'
         WRITE (u, count_format) 'Unreliable levels (*)', summary%n_unstable, ' / ', n_levels, &
            100.0_dp*REAL(summary%n_unstable, dp)/REAL(n_levels, dp), ' %'
         WRITE (u, count_format) 'Multi-solution levels (m)', summary%n_multi, ' / ', n_levels, &
            100.0_dp*REAL(summary%n_multi, dp)/REAL(n_levels, dp), ' %'
         WRITE (u, pade_format) 'Padé fallback of the full-frequency fit', summary%n_pade, ' / ', n_levels, &
            100.0_dp*REAL(summary%n_pade, dp)/REAL(n_levels, dp), ' %'
         CALL m_flush(u)
      END IF

   END SUBROUTINE report_nevanlinna_progress

! **************************************************************************************************
!> \brief ...
!> \param Sigma_c_ikp_n_qp ...
!> \param n_below number of states below the chemical potential
!> \param bs_env ...
! **************************************************************************************************
   SUBROUTINE correct_obvious_fitting_fails(Sigma_c_ikp_n_qp, n_below, bs_env)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: Sigma_c_ikp_n_qp
      INTEGER, INTENT(IN)                                :: n_below
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'correct_obvious_fitting_fails'

      INTEGER                                            :: handle, i_mo, j_mo, n_levels_scissor, &
                                                            n_mo
      LOGICAL                                            :: is_occ, is_vir
      REAL(KIND=dp)                                      :: sum_Sigma_c

      CALL timeset(routineN, handle)

      n_mo = bs_env%n_ao

      DO i_mo = 1, n_mo

         ! if |𝚺^c| > 13 eV, we use a scissors shift
         IF (ABS(Sigma_c_ikp_n_qp(i_mo)) > 13.0_dp/evolt) THEN

            is_occ = (i_mo <= n_below)
            is_vir = (i_mo > n_below)

            n_levels_scissor = 0
            sum_Sigma_c = 0.0_dp

            ! compute scissor
            DO j_mo = 1, n_mo

               ! only compute scissor from other GW levels close in energy
               IF (is_occ .AND. j_mo > n_below) CYCLE
               IF (is_vir .AND. j_mo <= n_below) CYCLE
               IF (ABS(i_mo - j_mo) > 10) CYCLE
               IF (i_mo == j_mo) CYCLE

               n_levels_scissor = n_levels_scissor + 1
               sum_Sigma_c = sum_Sigma_c + Sigma_c_ikp_n_qp(j_mo)

            END DO

            ! overwrite the self-energy with scissor shift; a level without neighbours on its side
            ! of μ (e.g. the only band below μ of a metal at one k point) keeps its value
            IF (n_levels_scissor > 0) THEN
               Sigma_c_ikp_n_qp(i_mo) = sum_Sigma_c/REAL(n_levels_scissor, KIND=dp)
            END IF

         END IF

      END DO ! i_mo

      CALL timestop(handle)

   END SUBROUTINE correct_obvious_fitting_fails

! **************************************************************************************************
!> \brief Build the real Γ-point occupied or virtual one-particle propagator.
!> \param bs_env MO coefficients, eigenvalues and reusable work matrix
!> \param tau imaginary time
!> \param fm_G_Gamma output AO propagator
!> \param ispin spin channel
!> \param occ select the occupied sector
!> \param vir select the virtual sector
! **************************************************************************************************
   SUBROUTINE G_occ_vir(bs_env, tau, fm_G_Gamma, ispin, occ, vir)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp)                                      :: tau
      TYPE(cp_fm_type)                                   :: fm_G_Gamma
      INTEGER                                            :: ispin
      LOGICAL                                            :: occ, vir

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'G_occ_vir'

      INTEGER                                            :: first_mo, handle
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: column_factors

      CALL timeset(routineN, handle)

      CPASSERT(occ .NEQV. vir)

      ! G = Σ_n C_µn f_n² C_νn,  f_n = e^{−|τ (ϵ_n − ϵ_F)|/2} over the sector
      CALL G_occ_vir_column_factors(bs_env, tau, ispin, occ, first_mo, column_factors)
      CALL build_ao_propagator(bs_env%fm_mo_coeff_Gamma(ispin), column_factors, first_mo, &
                               bs_env%fm_work_mo(1), fm_G_Gamma)
      DEALLOCATE (column_factors)

      CALL timestop(handle)

   END SUBROUTINE G_occ_vir

END MODULE gw_utils
