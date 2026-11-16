!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Utility routines for qs_scf
! **************************************************************************************************
MODULE qs_scf_loop_utils
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_p_type,&
                                              cp_cfm_release,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_to_fm,&
                                              cp_cfm_type,&
                                              cp_fm_to_cfm
   USE cp_control_types,                ONLY: dft_control_type,&
                                              hairy_probes_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_copy,&
                                              dbcsr_get_info,&
                                              dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_release_p,&
                                              dbcsr_scale,&
                                              dbcsr_set,&
                                              dbcsr_type
   USE cp_dbcsr_contrib,                ONLY: dbcsr_dot,&
                                              dbcsr_get_diag,&
                                              dbcsr_scale_by_vector
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr,&
                                              cp_dbcsr_sm_fm_multiply,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_external_control,             ONLY: external_control
   USE cp_fm_basic_linalg,              ONLY: cp_complex_fm_gemm,&
                                              cp_fm_column_scale,&
                                              cp_fm_scale_and_add
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_equivalent,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_p_type,&
                                              cp_fm_release,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_to_string
   USE dft_plus_u,                      ONLY: lowdin_kp_apply,&
                                              lowdin_kp_apply_mo,&
                                              lowdin_kp_kernel,&
                                              lowdin_kp_population
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE input_constants,                 ONLY: diag_update_method_adiis,&
                                              smear_fermi_dirac,&
                                              smear_gaussian,&
                                              smear_mp,&
                                              smear_mv
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE kpoint_methods,                  ONLY: kpoint_density_matrices,&
                                              kpoint_density_transform,&
                                              kpoint_set_mo_occupation
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_env_type,&
                                              kpoint_type
   USE local_gemm_api,                  ONLY: LOCAL_GEMM_PU_GPU,&
                                              local_gemm_ctxt_type
   USE message_passing,                 ONLY: mp_para_env_type
   USE physcon,                         ONLY: evolt
   USE qs_density_matrices,             ONLY: calculate_density_matrix
   USE qs_density_mixing_types,         ONLY: broyden_mixing_nr,&
                                              direct_mixing_nr,&
                                              gspace_mixing_nr,&
                                              modified_broyden_mixing_nr,&
                                              multisecant_mixing_nr,&
                                              new_pulay_mixing_nr,&
                                              no_mixing_nr,&
                                              pulay_mixing_nr
   USE qs_diis,                         ONLY: qs_diis_b_clear_kp
   USE qs_energy_types,                 ONLY: qs_energy_type,&
                                              sum_kTS_and_efermi_over_spins
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_fb_env_methods,               ONLY: fb_env_do_diag
   USE qs_gspace_mixing,                ONLY: gspace_mixing
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type,&
                                              set_qs_kind
   USE qs_kpoint_density_state,         ONLY: kpoint_density_state_accept,&
                                              kpoint_density_state_delta
   USE qs_kpoint_operators,             ONLY: kpoint_operator_context_create,&
                                              kpoint_operator_context_release,&
                                              kpoint_operator_context_type,&
                                              kpoint_operator_get,&
                                              kpoint_operator_get_local,&
                                              kpoint_operator_prepare,&
                                              kpoint_operator_store,&
                                              kpoint_slot_ks
   USE qs_kpp1_env_types,               ONLY: kpp1_release,&
                                              qs_kpp1_env_type
   USE qs_ks_types,                     ONLY: qs_ks_did_change,&
                                              qs_ks_env_type
   USE qs_linres_kernel,                ONLY: apply_hxc_kernel_kp
   USE qs_mixing_utils,                 ONLY: self_consistency_check
   USE qs_mo_occupation,                ONLY: set_mo_occupation
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_mom_methods,                  ONLY: do_mom_diag
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_ot_kp,                        ONLY: &
        qs_ot_antihermitian_spectral_norm, qs_ot_density_secant_orbital_overlaps, &
        qs_ot_density_secant_projected_hessian, qs_ot_density_tangent, &
        qs_ot_finite_rotation_response, qs_ot_fixed_n_energy_gradient, &
        qs_ot_fixed_n_multigroup_schur_block, qs_ot_get_orbitals_complex, &
        qs_ot_get_orbitals_local_batch, qs_ot_get_orbitals_ref_complex, &
        qs_ot_projected_response_update, qs_ot_symmetric_abs_solve
   USE qs_ot_minimizer,                 ONLY: ot_mermin_response_preparation_needed,&
                                              ot_mermin_secant_curvature,&
                                              ot_mini,&
                                              ot_mini_prepare,&
                                              ot_mini_prepare_gradient
   USE qs_ot_scf,                       ONLY: ot_scf_destroy,&
                                              ot_scf_mini
   USE qs_ot_types,                     ONLY: qs_ot_channel_index,&
                                              qs_ot_check_channel_context,&
                                              qs_ot_physical_secant_type,&
                                              qs_ot_type
   USE qs_outer_scf,                    ONLY: outer_loop_gradient
   USE qs_rho_methods,                  ONLY: qs_rho_update_rho
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_scf_diagonalization,          ONLY: &
        do_block_davidson_diag, do_block_davidson_diag_kp, do_block_krylov_diag, &
        do_block_krylov_diag_kp, do_general_diag, do_general_diag_kp, do_ot_diag, do_ot_diag_kp, &
        do_roks_diag, do_scf_diag_subspace, do_special_diag
   USE qs_scf_methods,                  ONLY: cp_sm_mix,&
                                              scf_env_density_mixing
   USE qs_scf_output,                   ONLY: qs_scf_print_summary
   USE qs_scf_types,                    ONLY: &
        block_davidson_diag_method_nr, block_krylov_diag_method_nr, filter_matrix_diag_method_nr, &
        general_diag_method_nr, ot_diag_method_nr, ot_method_nr, qs_scf_env_type, &
        scf_env_release_ot_operators, smeagol_method_nr, special_diag_method_nr
   USE scf_control_types,               ONLY: scf_control_type,&
                                              smear_type
   USE smeagol_interface,               ONLY: run_smeagol_emtrans
   USE smearing_utils,                  ONLY: Smearkp,&
                                              Smearkp2,&
                                              smearing_response_weight,&
                                              smearing_separate_spin,&
                                              smearing_spin_targets
   USE tblite_interface,                ONLY: tb_native_scc_mixer_active

!$ USE OMP_LIB, ONLY: omp_get_max_threads, omp_get_thread_num
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_scf_loop_utils'

   PUBLIC :: qs_scf_set_loop_flags, &
             qs_scf_new_mos, qs_scf_new_mos_kp, &
             qs_scf_kp_ref_refresh_ready, qs_scf_kp_search_endpoint, &
             qs_scf_candidate_density_delta, qs_scf_commit_density_candidate, &
             qs_scf_density_mixing, qs_scf_check_inner_exit, &
             qs_scf_check_outer_exit, qs_scf_inner_finalize, qs_scf_rho_update

CONTAINS

! **************************************************************************************************
!> \brief identify an accepted OT search endpoint from its iteration label
!> \param method OT iteration label
!> \return true for the primary endpoint of every supported minimizer
! **************************************************************************************************
   PURE FUNCTION qs_scf_kp_search_endpoint(method) RESULT(endpoint)

      CHARACTER(LEN=*), INTENT(IN)                       :: method
      LOGICAL                                            :: endpoint

      SELECT CASE (TRIM(method))
      CASE ("OT CG", "OT SD", "OT DIIS", "OT BROY", "OT LBFGS")
         endpoint = .TRUE.
      CASE DEFAULT
         endpoint = .FALSE.
      END SELECT

   END FUNCTION qs_scf_kp_search_endpoint

! **************************************************************************************************
!> \brief decide whether a mature variable-occupation REF chart should be rebuilt
!> \param accepted_searches accepted search directions in the current REF chart
!> \param residual current OT residual
!> \param eps_scf requested SCF threshold
!> \param base_state whether the current point can start a new search direction
!> \param allow_exit_window whether a prior physical REF rebuild permits an exit-only rebuild
!> \return true inside the asymptotic residual window after sufficient accepted history
! **************************************************************************************************
   PURE FUNCTION qs_scf_kp_ref_refresh_ready( &
      accepted_searches, residual, eps_scf, base_state, allow_exit_window) &
      RESULT(refresh)

      INTEGER, INTENT(IN)                                :: accepted_searches
      REAL(KIND=dp), INTENT(IN)                          :: residual, eps_scf
      LOGICAL, INTENT(IN)                                :: base_state
      LOGICAL, INTENT(IN), OPTIONAL                      :: allow_exit_window
      LOGICAL                                            :: refresh

      INTEGER, PARAMETER                                 :: min_accepted_searches = 12

      LOGICAL                                            :: exit_window
      REAL(KIND=dp)                                      :: eps

      eps = MAX(eps_scf, EPSILON(1.0_dp))
      exit_window = .FALSE.
      IF (PRESENT(allow_exit_window)) exit_window = allow_exit_window
      refresh = base_state .AND. accepted_searches >= min_accepted_searches .AND. &
                ((residual > 10.0_dp*eps .AND. residual <= 0.2_dp*SQRT(eps)) .OR. &
                 (exit_window .AND. residual > 0.25_dp*eps .AND. residual <= 10.0_dp*eps))

   END FUNCTION qs_scf_kp_ref_refresh_ready

! **************************************************************************************************
!> \brief computes properties for a given hamiltonian using the current wfn
!> \param scf_env ...
!> \param diis_step ...
!> \param energy_only ...
!> \param just_energy ...
!> \param exit_inner_loop ...
! **************************************************************************************************
   SUBROUTINE qs_scf_set_loop_flags(scf_env, diis_step, &
                                    energy_only, just_energy, exit_inner_loop)

      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      LOGICAL                                            :: diis_step, energy_only, just_energy, &
                                                            exit_inner_loop

! Some flags needed to be set at the beginning of the loop

      diis_step = .FALSE.
      energy_only = .FALSE.
      just_energy = .FALSE.

      ! SCF loop, optimisation of the wfn coefficients
      ! qs_env%rho%rho_r and qs_env%rho%rho_g should be up to date here

      scf_env%iter_count = 0
      scf_env%adiis_check_next = .FALSE.
      scf_env%adiis_validated = .FALSE.
      scf_env%step_norm = 0.0_dp
      scf_env%raw_map_delta = 0.0_dp
      scf_env%raw_map_delta_valid = .FALSE.
      exit_inner_loop = .FALSE.

   END SUBROUTINE qs_scf_set_loop_flags

! **************************************************************************************************
!> \brief takes known energy and derivatives and produces new wfns
!>        and or density matrix
!> \param qs_env ...
!> \param scf_env ...
!> \param scf_control ...
!> \param scf_section ...
!> \param diis_step ...
!> \param energy_only ...
!> \param probe ...
! **************************************************************************************************
   SUBROUTINE qs_scf_new_mos(qs_env, scf_env, scf_control, scf_section, diis_step, &
                             energy_only, probe)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control
      TYPE(section_vals_type), POINTER                   :: scf_section
      LOGICAL                                            :: diis_step, energy_only
      TYPE(hairy_probes_type), DIMENSION(:), OPTIONAL, &
         POINTER                                         :: probe

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'qs_scf_new_mos'

      INTEGER                                            :: handle
      LOGICAL                                            :: disable_diis, has_unit_metric, &
                                                            skip_diag_sub
      REAL(KIND=dp)                                      :: saved_eps_diis
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks, matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL timeset(routineN, handle)

      NULLIFY (energy, ks_env, matrix_ks, matrix_s, rho, mos, dft_control)

      CALL get_qs_env(qs_env=qs_env, &
                      matrix_metric=matrix_s, energy=energy, &
                      ks_env=ks_env, &
                      matrix_ks=matrix_ks, rho=rho, mos=mos, &
                      dft_control=dft_control, &
                      has_unit_metric=has_unit_metric)
      scf_env%iter_param = 0.0_dp

      disable_diis = dft_control%qs_control%xtb_control%do_tblite .AND. &
                     tb_native_scc_mixer_active(dft_control)
      IF (disable_diis) THEN
         saved_eps_diis = scf_control%eps_diis
         scf_control%eps_diis = 0.0_dp
      END IF

      ! transfer total_zeff_corr from qs_env to scf_env only if
      ! correct_el_density_dip is switched on [SGh]
      IF (dft_control%correct_el_density_dip) THEN
         scf_env%sum_zeff_corr = qs_env%total_zeff_corr
         IF (ABS(qs_env%total_zeff_corr) > 0.0_dp) THEN
            IF (scf_env%method /= general_diag_method_nr) THEN
               CALL cp_abort(__LOCATION__, &
                             "Please use ALGORITHM STANDARD in "// &
                             "SCF%DIAGONALIZATION if "// &
                             "CORE_CORRECTION /= 0.0 and "// &
                             "SURFACE_DIPOLE_CORRECTION TRUE ")
            ELSE IF (dft_control%roks) THEN
               CALL cp_abort(__LOCATION__, &
                             "Combination of "// &
                             "CORE_CORRECTION /= 0.0 and "// &
                             "SURFACE_DIPOLE_CORRECTION TRUE "// &
                             "is not implemented with ROKS")
            ELSE IF (scf_control%diagonalization%mom) THEN
               CALL cp_abort(__LOCATION__, &
                             "Combination of "// &
                             "CORE_CORRECTION /= 0.0 and "// &
                             "SURFACE_DIPOLE_CORRECTION TRUE "// &
                             "is not implemented with SCF%MOM")
            END IF
         END IF
      END IF

      SELECT CASE (scf_env%method)
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, &
                       "unknown scf method: "// &
                       cp_to_string(scf_env%method))

         ! *************************************************************************
         ! Filter matrix diagonalisation: ugly implementation at this point of time
         ! *************************************************************************
      CASE (filter_matrix_diag_method_nr)

         IF (ABS(qs_env%total_zeff_corr) > 0.0_dp) THEN
            CALL cp_abort(__LOCATION__, &
                          "CORE_CORRECTION /= 0.0 plus SURFACE_DIPOLE_CORRECTION TRUE "// &
                          "requires SCF%DIAGONALIZATION: ALGORITHM STANDARD")
         END IF
         CALL fb_env_do_diag(scf_env%filter_matrix_env, qs_env, &
                             matrix_ks, matrix_s, scf_section, diis_step)

         ! Diagonlization in non orthonormal case
      CASE (general_diag_method_nr)
         IF (dft_control%roks) THEN
            CALL do_roks_diag(scf_env, mos, matrix_ks, matrix_s, &
                              scf_control, scf_section, diis_step, &
                              has_unit_metric)
         ELSE
            IF (scf_control%diagonalization%mom) THEN
               CALL do_mom_diag(scf_env, mos, matrix_ks, &
                                matrix_s, scf_control, scf_section, &
                                diis_step)
            ELSE
               IF (dft_control%hairy_probes .EQV. .TRUE.) THEN
                  CALL do_general_diag(scf_env, mos, matrix_ks, &
                                       matrix_s, scf_control, scf_section, &
                                       diis_step, &
                                       probe)
               ELSE
                  CALL do_general_diag(scf_env, mos, matrix_ks, &
                                       matrix_s, scf_control, scf_section, &
                                       diis_step)
               END IF
            END IF
            IF (scf_control%do_diag_sub) THEN
               skip_diag_sub = (scf_env%subspace_env%eps_diag_sub > 0.0_dp) .AND. &
                               (scf_env%iter_count == 1 .OR. scf_env%iter_delta > scf_env%subspace_env%eps_diag_sub)
               IF (.NOT. skip_diag_sub) THEN
                  CALL do_scf_diag_subspace(qs_env, scf_env, scf_env%subspace_env, mos, rho, &
                                            ks_env, scf_section, scf_control)
               END IF
            END IF
         END IF
         ! Diagonlization in orthonormal case
      CASE (special_diag_method_nr)
         IF (dft_control%roks) THEN
            CALL do_roks_diag(scf_env, mos, matrix_ks, matrix_s, &
                              scf_control, scf_section, diis_step, &
                              has_unit_metric)
         ELSE
            CALL do_special_diag(scf_env, mos, matrix_ks, &
                                 scf_control, scf_section, &
                                 diis_step)
         END IF
         ! OT diagonalization
      CASE (ot_diag_method_nr)
         CALL do_ot_diag(scf_env, mos, matrix_ks, matrix_s, &
                         scf_control, scf_section, diis_step)
         ! Block Krylov diagonlization
      CASE (block_krylov_diag_method_nr)
         IF ((scf_env%krylov_settings%eps_std_diag > 0.0_dp) .AND. &
             (scf_env%iter_count == 1 .OR. scf_env%iter_delta > scf_env%krylov_settings%eps_std_diag)) THEN
            IF (scf_env%krylov_settings%always_check_conv) THEN
               CALL do_block_krylov_diag(scf_env, mos, matrix_ks, &
                                         scf_control, scf_section, check_moconv_only=.TRUE.)
            END IF
            CALL do_general_diag(scf_env, mos, matrix_ks, &
                                 matrix_s, scf_control, scf_section, diis_step)
         ELSE
            CALL do_block_krylov_diag(scf_env, mos, matrix_ks, &
                                      scf_control, scf_section)
         END IF
         IF (scf_control%do_diag_sub) THEN
            skip_diag_sub = (scf_env%subspace_env%eps_diag_sub > 0.0_dp) .AND. &
                            (scf_env%iter_count == 1 .OR. scf_env%iter_delta > scf_env%subspace_env%eps_diag_sub)
            IF (.NOT. skip_diag_sub) THEN
               CALL do_scf_diag_subspace(qs_env, scf_env, scf_env%subspace_env, mos, rho, &
                                         ks_env, scf_section, scf_control)
            END IF
         END IF
         ! Block Davidson diagonlization
      CASE (block_davidson_diag_method_nr)
         CALL do_block_davidson_diag(qs_env, scf_env, mos, matrix_ks, matrix_s, scf_control, &
                                     scf_section, .FALSE.)
         ! OT without diagonlization. Needs special treatment for SCP runs
      CASE (ot_method_nr)
         CALL qs_scf_loop_do_ot(qs_env, scf_env, scf_control%smear, mos, rho, &
                                qs_env%mo_derivs, energy%total, &
                                matrix_s, energy_only=energy_only, has_unit_metric=has_unit_metric)
      END SELECT
      IF (disable_diis) scf_control%eps_diis = saved_eps_diis

      CALL get_qs_env(qs_env, mos=mos)
      CALL sum_kTS_and_efermi_over_spins(energy, mos)

      CALL timestop(handle)

   END SUBROUTINE qs_scf_new_mos

! **************************************************************************************************
!> \brief Updates MOs and density matrix using diagonalization
!>        Kpoint code
!> \param qs_env ...
!> \param scf_env ...
!> \param scf_control ...
!> \param diis_step ...
!> \param probe ...
!> \param ot_kp_subspace_refresh ...
!> \param allow_ot_kp_subspace_refresh ...
!> \param allow_ot_kp_exit_refresh ...
!> \param accepted_ot_kp_searches ...
!> \param added_mos_auto_grow ...
!> \param energy_only ...
! **************************************************************************************************
   SUBROUTINE qs_scf_new_mos_kp(qs_env, scf_env, scf_control, diis_step, probe, &
                                ot_kp_subspace_refresh, allow_ot_kp_subspace_refresh, &
                                allow_ot_kp_exit_refresh, accepted_ot_kp_searches, &
                                added_mos_auto_grow, energy_only)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control
      LOGICAL                                            :: diis_step
      TYPE(hairy_probes_type), DIMENSION(:), OPTIONAL, &
         POINTER                                         :: probe
      LOGICAL, INTENT(OUT), OPTIONAL                     :: ot_kp_subspace_refresh
      LOGICAL, INTENT(IN), OPTIONAL                      :: allow_ot_kp_subspace_refresh, &
                                                            allow_ot_kp_exit_refresh
      INTEGER, INTENT(IN), OPTIONAL                      :: accepted_ot_kp_searches
      LOGICAL, INTENT(OUT), OPTIONAL                     :: added_mos_auto_grow, energy_only

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'qs_scf_new_mos_kp'

      INTEGER                                            :: accepted_searches, handle, refresh_count
      LOGICAL :: allow_exit_refresh, allow_refresh, base_state, disable_diis, has_unit_metric, &
         my_added_mos_auto_grow, native_diis_check, ot_energy_only, refresh
      REAL(dp)                                           :: diis_error, native_delta, residual, &
                                                            saved_eps_diis
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks, matrix_s, matrix_t
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_energy_type), POINTER                      :: energy

      CALL timeset(routineN, handle)

      allow_refresh = .FALSE.
      allow_exit_refresh = .FALSE.
      accepted_searches = 0
      my_added_mos_auto_grow = .FALSE.
      refresh = .FALSE.
      native_diis_check = .FALSE.
      IF (PRESENT(allow_ot_kp_subspace_refresh)) allow_refresh = allow_ot_kp_subspace_refresh
      IF (PRESENT(allow_ot_kp_exit_refresh)) allow_exit_refresh = allow_ot_kp_exit_refresh
      IF (PRESENT(accepted_ot_kp_searches)) accepted_searches = accepted_ot_kp_searches
      IF (PRESENT(ot_kp_subspace_refresh)) ot_kp_subspace_refresh = .FALSE.
      IF (PRESENT(added_mos_auto_grow)) added_mos_auto_grow = .FALSE.
      IF (PRESENT(energy_only)) energy_only = .FALSE.

      NULLIFY (dft_control, energy, kpoints, matrix_ks, matrix_s, matrix_t, para_env)

      CALL get_qs_env(qs_env=qs_env, dft_control=dft_control, energy=energy, kpoints=kpoints)
      CALL get_kpoint_info(kpoints, para_env=para_env)
      CPASSERT(ASSOCIATED(para_env))
      scf_env%iter_param = 0.0_dp
      disable_diis = dft_control%qs_control%xtb_control%do_tblite .AND. &
                     tb_native_scc_mixer_active(dft_control)
      IF (disable_diis) THEN
         saved_eps_diis = scf_control%eps_diis
         scf_control%eps_diis = 0.0_dp
      END IF

      IF (dft_control%roks .AND. scf_env%method /= ot_method_nr) THEN
         CPABORT("KP code: ROKS method not available: ")
      END IF

      SELECT CASE (scf_env%method)
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, &
                       "KP code: Unknown scf method: "// &
                       cp_to_string(scf_env%method))
      CASE (general_diag_method_nr)
         ! Diagonlization in non orthonormal case
         CALL get_qs_env(qs_env, matrix_ks_kp=matrix_ks, matrix_metric_kp=matrix_s)
         IF (scf_control%diagonalization%update_method == diag_update_method_adiis) THEN
            CPASSERT(ASSOCIATED(scf_env%scf_subspace_buffer))
            diis_error = scf_env%scf_subspace_buffer%last_old_fock_weight
         END IF
         IF (dft_control%hairy_probes .EQV. .TRUE.) THEN
            scf_control%smear%do_smear = .FALSE.
            CALL do_general_diag_kp(matrix_ks, matrix_s, kpoints, scf_env, scf_control, .TRUE., &
                                    diis_step, diis_error, qs_env, probe)
         ELSE
            CALL do_general_diag_kp(matrix_ks, matrix_s, kpoints, scf_env, scf_control, .TRUE., &
                                    diis_step, diis_error, qs_env, &
                                    added_mos_auto_grow=my_added_mos_auto_grow)
         END IF
         IF (.NOT. my_added_mos_auto_grow .AND. ALLOCATED(kpoints%native_density) .AND. &
             scf_control%diagonalization%update_method /= diag_update_method_adiis) THEN
            CALL kpoint_density_state_delta(kpoints, native_delta)
            IF (native_delta < scf_control%eps_scf) THEN
               IF (diis_step) THEN
                  ! A small extrapolated step need not be a fixed point of the unchanged H[P].
                  ! Omitting diis_error and qs_env requests one unaccelerated solve, within
                  ! this iteration. Retain its orbitals, occupations and raw candidate density.
                  native_diis_check = .TRUE.
                  diis_step = .FALSE.
                  CALL do_general_diag_kp(matrix_ks, matrix_s, kpoints, scf_env, scf_control, .TRUE., &
                                          diis_step, probe=probe, added_mos_auto_grow=my_added_mos_auto_grow)
                  IF (.NOT. my_added_mos_auto_grow) THEN
                     CALL kpoint_density_state_delta(kpoints, native_delta)
                     IF (native_delta >= scf_control%eps_scf .AND. ASSOCIATED(kpoints%scf_diis_buffer)) THEN
                        CALL qs_diis_b_clear_kp(kpoints%scf_diis_buffer)
                     END IF
                  END IF
               END IF
               IF (.NOT. my_added_mos_auto_grow) THEN
                  scf_env%raw_map_delta = native_delta
                  scf_env%raw_map_delta_valid = .TRUE.
               END IF
            END IF
         END IF
         IF (my_added_mos_auto_grow) THEN
            IF (PRESENT(added_mos_auto_grow)) added_mos_auto_grow = .TRUE.
            IF (disable_diis) scf_control%eps_diis = saved_eps_diis
            CALL timestop(handle)
            RETURN
         END IF
         IF (native_diis_check) THEN
            scf_env%iter_param = native_delta
            scf_env%iter_method = "DIIS/Chk."
            IF (native_delta >= scf_control%eps_scf) scf_env%iter_method = "DIIS/Rst."
         ELSE IF (scf_control%diagonalization%update_method == diag_update_method_adiis .AND. &
                  .NOT. diis_step) THEN
            scf_env%iter_param = diis_error
            IF (scf_env%scf_subspace_buffer%last_restart) THEN
               scf_env%iter_method = "ADIIS/Rst."
            ELSE
               scf_env%iter_method = "ADIIS/Diag."
            END IF
         ELSE IF (diis_step) THEN
            scf_env%iter_param = diis_error
            scf_env%iter_method = "DIIS/Diag."
         ELSE
            IF (scf_env%mixing_method == 0) THEN
               scf_env%iter_method = "NoMix/Diag."
            ELSE IF (scf_env%mixing_method == 1) THEN
               scf_env%iter_param = scf_env%p_mix_alpha
               scf_env%iter_method = "P_Mix/Diag."
            ELSE IF (scf_env%mixing_method > 1) THEN
               scf_env%iter_param = scf_env%mixing_store%alpha
               scf_env%iter_method = TRIM(scf_env%mixing_store%iter_method)//"/Diag."
            END IF
         END IF
      CASE (special_diag_method_nr)
         CALL get_qs_env(qs_env=qs_env, has_unit_metric=has_unit_metric)
         CPASSERT(has_unit_metric)
         ! Diagonlization in orthonormal case
         CALL cp_abort(__LOCATION__, &
                       "KP code: Scf method not available: "// &
                       cp_to_string(scf_env%method))
      CASE (ot_diag_method_nr)
         CALL get_qs_env(qs_env, matrix_ks_kp=matrix_ks, matrix_metric_kp=matrix_s, kinetic_kp=matrix_t)
         CALL do_ot_diag_kp(matrix_ks, matrix_s, matrix_t, kpoints, scf_env, scf_control, &
                            diis_step, my_added_mos_auto_grow)
         IF (my_added_mos_auto_grow) THEN
            IF (PRESENT(added_mos_auto_grow)) added_mos_auto_grow = .TRUE.
            IF (disable_diis) scf_control%eps_diis = saved_eps_diis
            CALL timestop(handle)
            RETURN
         END IF
      CASE (block_krylov_diag_method_nr)
         CALL get_qs_env(qs_env=qs_env, matrix_ks_kp=matrix_ks, matrix_s_kp=matrix_s)
         IF ((scf_env%krylov_settings%eps_std_diag > 0.0_dp) .AND. &
             (scf_env%iter_count == 1 .OR. scf_env%iter_delta > scf_env%krylov_settings%eps_std_diag)) THEN
            IF (scf_env%krylov_settings%always_check_conv) THEN
               CALL do_block_krylov_diag_kp(qs_env, scf_env, matrix_ks, matrix_s, kpoints, &
                                            scf_control, check_moconv_only=.TRUE.)
            END IF
            CALL do_general_diag_kp(matrix_ks, matrix_s, kpoints, scf_env, scf_control, .TRUE., &
                                    diis_step, diis_error, qs_env, &
                                    added_mos_auto_grow=my_added_mos_auto_grow)
            IF (my_added_mos_auto_grow) THEN
               IF (PRESENT(added_mos_auto_grow)) added_mos_auto_grow = .TRUE.
               IF (disable_diis) scf_control%eps_diis = saved_eps_diis
               CALL timestop(handle)
               RETURN
            END IF
         ELSE
            CALL do_block_krylov_diag_kp(qs_env, scf_env, matrix_ks, matrix_s, kpoints, &
                                         scf_control, added_mos_auto_grow=my_added_mos_auto_grow)
            IF (my_added_mos_auto_grow) THEN
               IF (PRESENT(added_mos_auto_grow)) added_mos_auto_grow = .TRUE.
               IF (disable_diis) scf_control%eps_diis = saved_eps_diis
               CALL timestop(handle)
               RETURN
            END IF
         END IF
      CASE (block_davidson_diag_method_nr)
         CALL get_qs_env(qs_env, matrix_ks_kp=matrix_ks, matrix_metric_kp=matrix_s)
         CALL do_block_davidson_diag_kp(qs_env, scf_env, matrix_ks, matrix_s, kpoints, &
                                        scf_control, added_mos_auto_grow=my_added_mos_auto_grow)
         IF (my_added_mos_auto_grow) THEN
            IF (PRESENT(added_mos_auto_grow)) added_mos_auto_grow = .TRUE.
            IF (disable_diis) scf_control%eps_diis = saved_eps_diis
            CALL timestop(handle)
            RETURN
         END IF
      CASE (ot_method_nr)
         CALL get_qs_env(qs_env, matrix_ks_kp=matrix_ks, matrix_metric_kp=matrix_s)
         base_state = .NOT. scf_env%qs_ot_env(1)%energy_only .AND. &
                      (scf_env%qs_ot_env(1)%line_search_count == 0 .OR. &
                       scf_env%qs_ot_env(1)%line_search_might_be_done)
         residual = MAX(scf_env%iter_delta, scf_env%qs_ot_env(1)%delta)
         refresh = (allow_refresh .OR. allow_exit_refresh) .AND. &
                   scf_env%qs_ot_env(1)%settings%do_ener .AND. &
                   (scf_env%qs_ot_env(1)%settings%occupation_preconditioner .OR. &
                    scf_control%smear%method == smear_fermi_dirac) .AND. &
                   (dft_control%smear .OR. scf_control%smear%do_smear) .AND. &
                   qs_scf_kp_ref_refresh_ready(accepted_searches, residual, &
                                               scf_control%eps_scf, base_state, allow_exit_refresh)
         refresh_count = MERGE(1, 0, refresh)
         CALL para_env%sum(refresh_count)
         refresh = refresh_count > 0
         IF (refresh) THEN
            IF (PRESENT(ot_kp_subspace_refresh)) ot_kp_subspace_refresh = .TRUE.
         ELSE
            CALL qs_scf_loop_do_ot_kp(qs_env, scf_env, matrix_ks, matrix_s, &
                                      my_added_mos_auto_grow, ot_energy_only)
            IF (PRESENT(energy_only)) energy_only = ot_energy_only
            IF (my_added_mos_auto_grow) THEN
               IF (PRESENT(added_mos_auto_grow)) added_mos_auto_grow = .TRUE.
               IF (disable_diis) scf_control%eps_diis = saved_eps_diis
               CALL timestop(handle)
               RETURN
            END IF
            IF (allow_exit_refresh .AND. scf_env%iter_delta <= scf_control%eps_scf) THEN
               base_state = qs_scf_kp_search_endpoint(scf_env%iter_method)
               refresh = qs_scf_kp_ref_refresh_ready( &
                         accepted_searches, scf_env%iter_delta, scf_control%eps_scf, &
                         base_state, allow_exit_window=.TRUE.)
               IF (refresh .AND. PRESENT(ot_kp_subspace_refresh)) THEN
                  ot_kp_subspace_refresh = .TRUE.
               END IF
            END IF
            refresh_count = MERGE(1, 0, refresh)
            CALL para_env%sum(refresh_count)
            refresh = refresh_count > 0
            IF (refresh .AND. PRESENT(ot_kp_subspace_refresh)) THEN
               ot_kp_subspace_refresh = .TRUE.
            END IF
         END IF
      CASE (smeagol_method_nr)
         ! SMEAGOL interface
         diis_step = .FALSE.
         IF (scf_env%mixing_method == 0) THEN
            scf_env%iter_method = "NoMix/SMGL"
         ELSE IF (scf_env%mixing_method == 1) THEN
            scf_env%iter_param = scf_env%p_mix_alpha
            scf_env%iter_method = "P_Mix/SMGL"
         ELSE IF (scf_env%mixing_method > 1) THEN
            scf_env%iter_param = scf_env%mixing_store%alpha
            scf_env%iter_method = TRIM(scf_env%mixing_store%iter_method)//"/SMGL"
         END IF
         CALL run_smeagol_emtrans(qs_env, last=.FALSE., iter=scf_env%iter_count, rho_ao_kp=scf_env%p_mix_new)
      END SELECT
      IF (disable_diis) scf_control%eps_diis = saved_eps_diis

      CALL get_qs_env(qs_env=qs_env, energy=energy)
      mos => kpoints%kp_env(1)%kpoint_env%mos
      CALL sum_kTS_and_efermi_over_spins(energy, mos)

      CALL timestop(handle)

   END SUBROUTINE qs_scf_new_mos_kp

! **************************************************************************************************
!> \brief K-point OT driver for local complex spin/k-point channels
!> \param qs_env ...
!> \param scf_env ...
!> \param matrix_ks ...
!> \param matrix_s ...
!> \param added_mos_auto_grow ...
!> \param energy_only ...
! **************************************************************************************************
   SUBROUTINE qs_scf_loop_do_ot_kp(qs_env, scf_env, matrix_ks, matrix_s, added_mos_auto_grow, energy_only)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks, matrix_s
      LOGICAL, INTENT(OUT)                               :: added_mos_auto_grow, energy_only

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_scf_loop_do_ot_kp'

      INTEGER :: energy_spin, energy_start, first_channel, handle, ikpoint, ispin, local_channel, &
         local_kpoint, nactive, nao, nkpoint, nlocal_channels, nmo, nocc, nspin_energy, nspin_ot
      INTEGER, DIMENSION(2)                              :: kp_range
      LOGICAL :: local_orbitals, need_gradient, need_mo_coeff, ot_gradient_prepared, &
         physical_base_state, restart_history, restricted_roks, unweighted_search, use_real_wfn
      REAL(KIND=dp)                                      :: trial_kTS
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: orbital_scaling_factor, roks_occupation, &
                                                            trial_mu
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: trial_eigenvalues, trial_occupation
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation_numbers, wkp
      TYPE(cp_cfm_p_type), ALLOCATABLE                   :: local_c(:)
      TYPE(cp_cfm_type)                                  :: active_mo_coeff_cfm, hc_cfm, physical_h
      TYPE(cp_fm_p_type), ALLOCATABLE                    :: local_s(:, :)
      TYPE(cp_fm_struct_type), POINTER                   :: active_mo_struct, chc_struct
      TYPE(cp_fm_type)                                   :: active_mo_coeff, active_mo_coeff_im, &
                                                            chc_im, chc_re, mo_coeff, mo_coeff_im
      TYPE(cp_fm_type), ALLOCATABLE, TARGET              :: local_hc(:, :, :)
      TYPE(cp_fm_type), DIMENSION(:), POINTER            :: fmwork
      TYPE(cp_fm_type), POINTER                          :: hc_im, hc_re, hc_roks_im, hc_roks_re
      TYPE(cp_fm_type), TARGET                           :: hc_roks_work(2), hc_work(2)
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_hc, matrix_hc_im, &
                                                            matrix_hc_physical, &
                                                            matrix_hc_physical_im
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: density_target, rho_ao_kp
      TYPE(dbcsr_type), POINTER                          :: matrix_k_im, matrix_k_re, matrix_s_im, &
                                                            matrix_s_re
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env_inter_kp
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_ot_type), DIMENSION(:), POINTER            :: local_ot_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL timeset(routineN, handle)
      added_mos_auto_grow = .FALSE.
      ot_gradient_prepared = .FALSE.

      NULLIFY (active_mo_struct, chc_struct, density_target, dft_control, energy, fmwork, kpoints, &
               local_ot_env, matrix_hc, matrix_hc_im, matrix_k_im, matrix_k_re, matrix_s_im, &
               matrix_hc_physical, matrix_hc_physical_im, matrix_s_re, &
               occupation_numbers, para_env_inter_kp, rho, &
               rho_ao_kp, sab_nl, scf_control, wkp)

      CPASSERT(ASSOCIATED(scf_env%qs_ot_env))
      CALL get_qs_env(qs_env=qs_env, dft_control=dft_control, energy=energy, kpoints=kpoints, rho=rho, &
                      scf_control=scf_control)
      CALL get_kpoint_info(kpoints, nkp=nkpoint, wkp=wkp, use_real_wfn=use_real_wfn, &
                           kp_range=kp_range, para_env_inter_kp=para_env_inter_kp, &
                           sab_nl=sab_nl)
      fmwork => scf_env%scf_work1
      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
      CPASSERT(ASSOCIATED(sab_nl))
      CPASSERT(ASSOCIATED(matrix_ks))
      CPASSERT(ASSOCIATED(matrix_s))

      IF (use_real_wfn) THEN
         CALL cp_abort(__LOCATION__, &
                       "K-point OT driver currently supports complex k-point wavefunctions only.")
      END IF
      IF (scf_env%qs_ot_env(1)%settings%ot_algorithm /= "TOD" .AND. &
          scf_env%qs_ot_env(1)%settings%ot_algorithm /= "REF") THEN
         CALL cp_abort(__LOCATION__, &
                       "K-point OT driver supports OT%ALGORITHM STRICT or IRAC.")
      END IF
      kp => kpoints%kp_env(1)%kpoint_env
      restricted_roks = dft_control%restricted
      nspin_ot = MERGE(1, SIZE(kp%mos), restricted_roks)
      nspin_energy = MERGE(SIZE(kp%mos), nspin_ot, restricted_roks)
      CALL qs_ot_check_channel_context(scf_env%qs_ot_env, nspin_ot, &
                                       nkpoint=nkpoint, &
                                       restricted=ANY(scf_env%qs_ot_env(:)%restricted), &
                                       require_kpoint=.TRUE., &
                                       kp_range=kp_range, &
                                       wkp=wkp, &
                                       require_local_state=.TRUE., &
                                       require_complex_state=.TRUE.)

      first_channel = qs_ot_channel_index(1, kp_range(1), nspin_ot)
      nlocal_channels = SIZE(kpoints%kp_env)*nspin_ot
      local_ot_env => scf_env%qs_ot_env(first_channel:first_channel + nlocal_channels - 1)
      local_ot_env(1)%etotal = energy%total
      physical_base_state = local_ot_env(1)%settings%do_ener .AND. &
                            .NOT. local_ot_env(1)%energy_only .AND. &
                            (local_ot_env(1)%line_search_count == 0 .OR. &
                             local_ot_env(1)%line_search_might_be_done)

      CALL ot_mini_prepare(local_ot_env, restart_history, para_env_inter_kp)
      need_gradient = .NOT. local_ot_env(1)%energy_only .OR. restart_history
      unweighted_search = local_ot_env(1)%settings%occupation_preconditioner .OR. local_ot_env(1)%optimize_virtuals

      ! All k-point groups read H(k) from the cache, including a single distributed group.
      ! Fixed-occupation energy-only trials need no H(k) and can reuse the stored S(k).
      ! Initialization already stored H(k); rebuild_ks_matrix invalidates it.
      IF (need_gradient .OR. local_ot_env(1)%settings%do_ener) THEN
         IF (.NOT. scf_env%ot_ks_valid) THEN
            CALL kpoint_operator_store(scf_env%ot_operator_ctx, matrix_ks, matrix_s)
            scf_env%ot_ks_valid = .TRUE.
         END IF
      END IF

      ALLOCATE (matrix_hc(nlocal_channels))
      ALLOCATE (matrix_hc_im(nlocal_channels))
      IF (need_gradient .AND. unweighted_search) THEN
         ALLOCATE (matrix_hc_physical(nlocal_channels))
         ALLOCATE (matrix_hc_physical_im(nlocal_channels))
      END IF
      DO local_channel = 1, nlocal_channels
         NULLIFY (matrix_hc(local_channel)%matrix)
         NULLIFY (matrix_hc_im(local_channel)%matrix)
         ALLOCATE (matrix_hc(local_channel)%matrix)
         ALLOCATE (matrix_hc_im(local_channel)%matrix)
         CALL dbcsr_copy(matrix_hc(local_channel)%matrix, local_ot_env(local_channel)%matrix_x, name="matrix_hc")
         CALL dbcsr_copy(matrix_hc_im(local_channel)%matrix, local_ot_env(local_channel)%matrix_x_im, &
                         name="matrix_hc_im")
         CALL dbcsr_set(matrix_hc(local_channel)%matrix, 0.0_dp)
         CALL dbcsr_set(matrix_hc_im(local_channel)%matrix, 0.0_dp)
         IF (ASSOCIATED(matrix_hc_physical)) THEN
            NULLIFY (matrix_hc_physical(local_channel)%matrix)
            NULLIFY (matrix_hc_physical_im(local_channel)%matrix)
            ALLOCATE (matrix_hc_physical(local_channel)%matrix)
            ALLOCATE (matrix_hc_physical_im(local_channel)%matrix)
            CALL dbcsr_copy(matrix_hc_physical(local_channel)%matrix, &
                            local_ot_env(local_channel)%matrix_x, name="matrix_hc_physical")
            CALL dbcsr_copy(matrix_hc_physical_im(local_channel)%matrix, &
                            local_ot_env(local_channel)%matrix_x_im, name="matrix_hc_physical_im")
            CALL dbcsr_set(matrix_hc_physical(local_channel)%matrix, 0.0_dp)
            CALL dbcsr_set(matrix_hc_physical_im(local_channel)%matrix, 0.0_dp)
         END IF
      END DO

      IF (kpoints%para_env_kp%num_pe == 1 .AND. (need_gradient .OR. local_ot_env(1)%settings%do_ener)) THEN
         CALL qs_scf_ot_kp_hc(kpoints, local_ot_env, restricted_roks, local_hc)
      END IF
      need_mo_coeff = .NOT. ALLOCATED(local_hc) .OR. local_ot_env(1)%settings%do_ener .OR. ALLOCATED(kpoints%lowdin_v)

      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         ! Mermin SD trials still use the auxiliary-energy gradient in take_step.
         IF (.NOT. need_gradient .AND. .NOT. local_ot_env(1)%settings%do_ener) CYCLE
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         CPASSERT(ASSOCIATED(kp%ot_hmat))
         CPASSERT(SIZE(kp%ot_hmat, 1) >= 2)
         DO ispin = 1, nspin_ot
            local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
            IF (.NOT. ALLOCATED(local_hc)) THEN
               CALL kpoint_operator_get_local( &
                  matrix_ks, kpoints, kp, MIN(ispin, SIZE(matrix_ks, 1)), &
                  kp%ot_hmat(1, MIN(ispin, SIZE(kp%ot_hmat, 2))), &
                  kp%ot_hmat(2, MIN(ispin, SIZE(kp%ot_hmat, 2))), matrix_k_re, matrix_k_im)
            END IF

            CALL get_mo_set(kp%mos(ispin), homo=nocc, nao=nao, nmo=nmo, &
                            occupation_numbers=occupation_numbers)
            CALL dbcsr_get_info(local_ot_env(local_channel)%matrix_x, nfullcols_total=nactive)
            CPASSERT(nactive >= 1 .AND. nactive <= nmo)
            IF (.NOT. local_ot_env(local_channel)%settings%do_ener) THEN
               CPASSERT(nocc >= 1 .AND. nocc <= nactive)
               IF (MAXVAL(ABS(occupation_numbers(1:nocc) - occupation_numbers(1))) > &
                   100.0_dp*EPSILON(1.0_dp)) THEN
                  CALL cp_abort(__LOCATION__, &
                                "Fixed-occupation K-point OT requires uniform occupations within each channel.")
               END IF
               IF (occupation_numbers(1) <= 100.0_dp*EPSILON(1.0_dp)) THEN
                  CALL cp_abort(__LOCATION__, &
                                "Fixed-occupation K-point OT encountered an empty active orbital block.")
               END IF
               IF (nocc < nmo) THEN
                  IF (MAXVAL(ABS(occupation_numbers(nocc + 1:nmo))) > 100.0_dp*EPSILON(1.0_dp)) THEN
                     CALL cp_abort(__LOCATION__, &
                                   "Fixed-occupation K-point OT requires zero occupations above HOMO.")
                  END IF
               END IF
            END IF
            IF (need_mo_coeff) THEN
               CALL cp_fm_struct_create(active_mo_struct, template_fmstruct=kp%mos(ispin)%cmo_coeff%matrix_struct, &
                                        ncol_global=nactive)
               CALL cp_fm_create(active_mo_coeff, active_mo_struct)
               CALL cp_fm_create(active_mo_coeff_im, active_mo_struct)
               IF (cp_fm_struct_equivalent(active_mo_struct, kp%mos(ispin)%cmo_coeff%matrix_struct)) THEN
                  CALL cp_cfm_to_fm(kp%mos(ispin)%cmo_coeff, active_mo_coeff, active_mo_coeff_im)
               ELSE
                  CALL cp_fm_create(mo_coeff, kp%mos(ispin)%cmo_coeff%matrix_struct)
                  CALL cp_fm_create(mo_coeff_im, kp%mos(ispin)%cmo_coeff%matrix_struct)
                  CALL cp_cfm_to_fm(kp%mos(ispin)%cmo_coeff, mo_coeff, mo_coeff_im)
                  CALL cp_fm_to_fm(mo_coeff, active_mo_coeff, nactive)
                  CALL cp_fm_to_fm(mo_coeff_im, active_mo_coeff_im, nactive)
                  CALL cp_fm_release(mo_coeff)
                  CALL cp_fm_release(mo_coeff_im)
               END IF
            END IF
            IF (ALLOCATED(local_hc)) THEN
               hc_re => local_hc(1, ispin, local_kpoint)
               hc_im => local_hc(2, ispin, local_kpoint)
            ELSE
               hc_re => hc_work(1)
               hc_im => hc_work(2)
               CALL cp_fm_create(hc_re, active_mo_struct)
               CALL cp_fm_create(hc_im, active_mo_struct)
               CALL cp_dbcsr_sm_fm_multiply(matrix_k_re, active_mo_coeff, hc_re, nactive)
               CALL cp_dbcsr_sm_fm_multiply(matrix_k_im, active_mo_coeff_im, hc_re, nactive, &
                                            alpha=-1.0_dp, beta=1.0_dp)
               CALL cp_dbcsr_sm_fm_multiply(matrix_k_re, active_mo_coeff_im, hc_im, nactive)
               CALL cp_dbcsr_sm_fm_multiply(matrix_k_im, active_mo_coeff, hc_im, nactive, &
                                            alpha=1.0_dp, beta=1.0_dp)
            END IF
            IF (ALLOCATED(kpoints%lowdin_v)) THEN
               IF (ANY(kpoints%lowdin_v(:, ispin) /= 0.0_dp)) THEN
                  CALL cp_cfm_create(active_mo_coeff_cfm, active_mo_struct)
                  CALL cp_cfm_create(hc_cfm, active_mo_struct)
                  CALL cp_cfm_to_cfm(kp%mos(ispin)%cmo_coeff, active_mo_coeff_cfm, nactive)
                  CALL cp_fm_to_cfm(hc_re, hc_im, hc_cfm)
                  CALL lowdin_kp_apply_mo(kp, kpoints%lowdin_v(:, ispin), active_mo_coeff_cfm, hc_cfm)
                  CALL cp_cfm_to_fm(hc_cfm, hc_re, hc_im)
                  CALL cp_cfm_release(hc_cfm)
                  CALL cp_cfm_release(active_mo_coeff_cfm)
               END IF
               IF (physical_base_state .AND. local_ot_env(local_channel)%settings%occupation_preconditioner) THEN
                  ! H*C already includes +U; the physical secant history needs the same full H.
                  CALL cp_cfm_create(physical_h, kp%ot_hmat(1, ispin)%matrix_struct)
                  CALL cp_fm_to_cfm(kp%ot_hmat(1, ispin), kp%ot_hmat(2, ispin), physical_h)
                  CALL lowdin_kp_apply(kp, kpoints%lowdin_v(:, ispin), cmat=physical_h)
                  CALL cp_cfm_to_fm(physical_h, kp%ot_hmat(1, ispin), kp%ot_hmat(2, ispin))
                  CALL cp_cfm_release(physical_h)
               END IF
            END IF

            IF (local_ot_env(local_channel)%settings%do_ener) THEN
               ! Reuse the projected-Hamiltonian workspace for both ROKS spin channels.
               CALL cp_fm_struct_create(chc_struct, template_fmstruct=active_mo_struct, &
                                        nrow_global=nactive, ncol_global=nactive)
               CALL cp_fm_create(chc_re, chc_struct)
               CALL cp_fm_create(chc_im, chc_struct)
            END IF
            IF (restricted_roks) THEN
               ! ROKS has one complex orbital variable but two spin densities. Form the exact
               ! shared-orbital derivative before handing it to the one-channel OT minimizer.
               IF (local_ot_env(local_channel)%settings%do_ener) THEN
                  CALL multiply_complex_fm_adjoint( &
                     active_mo_coeff, active_mo_coeff_im, hc_re, hc_im, &
                     chc_re, chc_im, 1.0_dp, 0.0_dp)
                  CALL copy_fm_to_dbcsr(chc_re, local_ot_env(local_channel)%rot_mat_chc)
                  CALL dbcsr_get_diag(local_ot_env(local_channel)%rot_mat_chc, &
                                      local_ot_env(local_channel)%ener_rayleigh(1:nactive))
                  CALL local_ot_env(local_channel)%para_env%sum( &
                     local_ot_env(local_channel)%ener_rayleigh(1:nactive))
               END IF
               CALL cp_fm_column_scale(hc_re, occupation_numbers(1:nactive))
               CALL cp_fm_column_scale(hc_im, occupation_numbers(1:nactive))
               IF (.NOT. ALLOCATED(local_hc)) THEN
                  CALL dbcsr_release_p(matrix_k_re)
                  CALL dbcsr_release_p(matrix_k_im)
                  CALL kpoint_operator_get_local( &
                     matrix_ks, kpoints, kp, 2, kp%ot_hmat(1, 2), kp%ot_hmat(2, 2), &
                     matrix_k_re, matrix_k_im)
               END IF
               CALL get_mo_set(kp%mos(2), occupation_numbers=occupation_numbers, nmo=nmo)
               ALLOCATE (roks_occupation(nactive))
               roks_occupation(:) = 0.0_dp
               roks_occupation(1:MIN(nactive, nmo)) = occupation_numbers(1:MIN(nactive, nmo))

               IF (ALLOCATED(local_hc)) THEN
                  hc_roks_re => local_hc(1, 2, local_kpoint)
                  hc_roks_im => local_hc(2, 2, local_kpoint)
               ELSE
                  hc_roks_re => hc_roks_work(1)
                  hc_roks_im => hc_roks_work(2)
                  CALL cp_fm_create(hc_roks_re, active_mo_struct)
                  CALL cp_fm_create(hc_roks_im, active_mo_struct)
                  CALL cp_dbcsr_sm_fm_multiply(matrix_k_re, active_mo_coeff, hc_roks_re, nactive)
                  CALL cp_dbcsr_sm_fm_multiply(matrix_k_im, active_mo_coeff_im, hc_roks_re, nactive, &
                                               alpha=-1.0_dp, beta=1.0_dp)
                  CALL cp_dbcsr_sm_fm_multiply(matrix_k_re, active_mo_coeff_im, hc_roks_im, nactive)
                  CALL cp_dbcsr_sm_fm_multiply(matrix_k_im, active_mo_coeff, hc_roks_im, nactive, &
                                               alpha=1.0_dp, beta=1.0_dp)
               END IF
               IF (local_ot_env(local_channel)%settings%do_ener) THEN
                  CALL multiply_complex_fm_adjoint( &
                     active_mo_coeff, active_mo_coeff_im, hc_roks_re, hc_roks_im, &
                     chc_re, chc_im, 1.0_dp, 0.0_dp)
                  CALL copy_fm_to_dbcsr(chc_re, local_ot_env(local_channel)%rot_mat_chc)
                  CALL dbcsr_get_diag(local_ot_env(local_channel)%rot_mat_chc, &
                                      local_ot_env(local_channel)%ener_rayleigh(nactive + 1:2*nactive))
                  CALL local_ot_env(local_channel)%para_env%sum( &
                     local_ot_env(local_channel)%ener_rayleigh(nactive + 1:2*nactive))
               END IF
               CALL cp_fm_column_scale(hc_roks_re, roks_occupation)
               CALL cp_fm_column_scale(hc_roks_im, roks_occupation)
               CALL cp_fm_scale_and_add(1.0_dp, hc_re, 1.0_dp, hc_roks_re)
               CALL cp_fm_scale_and_add(1.0_dp, hc_im, 1.0_dp, hc_roks_im)
               CALL cp_fm_release(hc_roks_re)
               CALL cp_fm_release(hc_roks_im)
               DEALLOCATE (roks_occupation)
            END IF

            IF (local_ot_env(local_channel)%settings%do_ener) THEN
               CALL multiply_complex_fm_adjoint( &
                  active_mo_coeff, active_mo_coeff_im, hc_re, hc_im, &
                  chc_re, chc_im, 1.0_dp, 0.0_dp)
               CALL copy_fm_to_dbcsr(chc_re, local_ot_env(local_channel)%rot_mat_chc)
               CPASSERT(ASSOCIATED(local_ot_env(local_channel)%rot_mat_chc_im))
               CALL copy_fm_to_dbcsr(chc_im, local_ot_env(local_channel)%rot_mat_chc_im)
               IF (.NOT. restricted_roks) THEN
                  CALL dbcsr_get_diag(local_ot_env(local_channel)%rot_mat_chc, &
                                      local_ot_env(local_channel)%ener_rayleigh)
                  CPASSERT(ASSOCIATED(local_ot_env(local_channel)%para_env))
                  CALL local_ot_env(local_channel)%para_env%sum( &
                     local_ot_env(local_channel)%ener_rayleigh)
               END IF
               CALL cp_fm_release(chc_im)
               CALL cp_fm_release(chc_re)
               CALL cp_fm_struct_release(chc_struct)
            END IF

            IF (need_gradient) THEN
               CALL copy_fm_to_dbcsr(hc_re, matrix_hc(local_channel)%matrix)
               CALL copy_fm_to_dbcsr(hc_im, matrix_hc_im(local_channel)%matrix)
            END IF

            IF (need_mo_coeff) THEN
               CALL cp_fm_release(active_mo_coeff)
               CALL cp_fm_release(active_mo_coeff_im)
               CALL cp_fm_struct_release(active_mo_struct)
            END IF
            CALL cp_fm_release(hc_re)
            CALL cp_fm_release(hc_im)
            IF (.NOT. ALLOCATED(local_hc)) THEN
               CALL dbcsr_release_p(matrix_k_re)
               CALL dbcsr_release_p(matrix_k_im)
            END IF
         END DO
      END DO
      ! Each result was released by its consuming channel above.
      IF (ALLOCATED(local_hc)) DEALLOCATE (local_hc)

      IF (local_ot_env(1)%settings%do_ener) THEN
         CALL qs_scf_loop_collect_ot_kp_trial_smearing( &
            kpoints, local_ot_env, first_channel, nspin_ot, nspin_energy, restricted_roks, &
            kp_range, wkp, para_env_inter_kp, scf_control%smear, &
            trial_eigenvalues, trial_occupation, trial_mu, trial_kTS)
      END IF

      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         IF (.NOT. need_gradient) CYCLE
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         DO ispin = 1, nspin_ot
            local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
            CALL get_mo_set(kp%mos(ispin), occupation_numbers=occupation_numbers)
            CALL dbcsr_get_info(local_ot_env(local_channel)%matrix_x, nfullcols_total=nactive)
            IF (physical_base_state .AND. &
                local_ot_env(local_channel)%settings%occupation_preconditioner) THEN
               CALL cp_fm_create(mo_coeff, kp%mos(ispin)%cmo_coeff%matrix_struct)
               CALL cp_fm_create(mo_coeff_im, kp%mos(ispin)%cmo_coeff%matrix_struct)
               CALL cp_cfm_to_fm(kp%mos(ispin)%cmo_coeff, mo_coeff, mo_coeff_im)
               IF (restricted_roks) THEN
                  IF (.NOT. (nspin_energy <= SIZE(local_ot_env(local_channel)%mermin_physical))) THEN
                     CALL cp_abort(__LOCATION__, "Missing Mermin physical spin state")
                  END IF
                  DO energy_spin = 1, nspin_energy
                     CALL qs_scf_kp_roll_physical_secant( &
                        local_ot_env(local_channel)%mermin_physical(energy_spin), &
                        mo_coeff, mo_coeff_im, kp%ot_hmat(1, energy_spin), &
                        kp%ot_hmat(2, energy_spin), &
                        trial_occupation(:, ikpoint, energy_spin))
                  END DO
               ELSE
                  CALL qs_scf_kp_roll_physical_secant( &
                     local_ot_env(local_channel)%mermin_physical(1), mo_coeff, mo_coeff_im, &
                     kp%ot_hmat(1, MIN(ispin, SIZE(kp%ot_hmat, 2))), &
                     kp%ot_hmat(2, MIN(ispin, SIZE(kp%ot_hmat, 2))), &
                     trial_occupation(:, ikpoint, ispin))
               END IF
               CALL cp_fm_release(mo_coeff)
               CALL cp_fm_release(mo_coeff_im)
            END IF
            ALLOCATE (orbital_scaling_factor(nactive))
            IF (unweighted_search) THEN
               CALL dbcsr_copy(matrix_hc_physical(local_channel)%matrix, &
                               matrix_hc(local_channel)%matrix)
               CALL dbcsr_copy(matrix_hc_physical_im(local_channel)%matrix, &
                               matrix_hc_im(local_channel)%matrix)
               IF (restricted_roks) THEN
                  orbital_scaling_factor(:) = 2.0_dp*wkp(ikpoint)
               ELSE IF (local_ot_env(local_channel)%settings%do_ener) THEN
                  orbital_scaling_factor(:) = 2.0_dp*wkp(ikpoint)* &
                                              trial_occupation(1:nactive, ikpoint, ispin)
               ELSE
                  orbital_scaling_factor(:) = 2.0_dp*wkp(ikpoint)*occupation_numbers(1:nactive)
               END IF
               CALL dbcsr_scale_by_vector(matrix_hc_physical(local_channel)%matrix, &
                                          alpha=orbital_scaling_factor, side='right')
               CALL dbcsr_scale_by_vector(matrix_hc_physical_im(local_channel)%matrix, &
                                          alpha=orbital_scaling_factor, side='right')
            END IF
            IF (unweighted_search) THEN
               orbital_scaling_factor(:) = 2.0_dp*wkp(ikpoint)
            ELSE IF (restricted_roks) THEN
               orbital_scaling_factor(:) = 2.0_dp*wkp(ikpoint)
            ELSE IF (local_ot_env(local_channel)%settings%do_ener) THEN
               orbital_scaling_factor(:) = 2.0_dp*wkp(ikpoint)* &
                                           trial_occupation(1:nactive, ikpoint, ispin)
            ELSE
               orbital_scaling_factor(:) = 2.0_dp*wkp(ikpoint)*occupation_numbers(1:nactive)
            END IF
            CALL dbcsr_scale_by_vector(matrix_hc(local_channel)%matrix, &
                                       alpha=orbital_scaling_factor, side='right')
            CALL dbcsr_scale_by_vector(matrix_hc_im(local_channel)%matrix, &
                                       alpha=orbital_scaling_factor, side='right')
            DEALLOCATE (orbital_scaling_factor)
         END DO
      END DO

      IF (local_ot_env(1)%settings%do_ener) THEN
         local_ot_env(1)%etotal = energy%total - energy%kTS + trial_kTS
         CALL qs_scf_loop_prepare_ot_kp_energy_gradient( &
            kpoints, local_ot_env, first_channel, nspin_ot, nspin_energy, restricted_roks, &
            wkp, para_env_inter_kp, scf_control%smear, &
            trial_eigenvalues, trial_occupation, trial_mu)
         IF (need_gradient) THEN
            IF (local_ot_env(1)%settings%occupation_preconditioner) THEN
               CALL ot_mini_prepare_gradient( &
                  local_ot_env, matrix_hc, matrix_hc_im=matrix_hc_im, &
                  matrix_hc_physical=matrix_hc_physical, &
                  matrix_hc_physical_im=matrix_hc_physical_im, &
                  para_env_inter_kp=para_env_inter_kp, restart_history=restart_history)
            ELSE
               CALL ot_mini_prepare_gradient( &
                  local_ot_env, matrix_hc, matrix_hc_im=matrix_hc_im, &
                  para_env_inter_kp=para_env_inter_kp, restart_history=restart_history)
            END IF
            ot_gradient_prepared = .TRUE.
            restart_history = .FALSE.
         END IF
         ! A coupled response direction is consumed only when the minimizer starts a new search.
         ! Other line-search points do not need the dense finite-rotation Hessian.
         IF (physical_base_state) THEN
            CALL qs_scf_loop_prepare_ot_kp_rotation_response( &
               qs_env, kpoints, local_ot_env, first_channel, nspin_ot, restricted_roks, &
               wkp, para_env_inter_kp, sab_nl, fmwork, rho_ao_kp, &
               scf_control%smear, trial_eigenvalues, trial_occupation, trial_mu)
         END IF
         IF (physical_base_state .AND. &
             local_ot_env(1)%settings%occupation_preconditioner .AND. &
             (local_ot_env(1)%settings%ot_method == "CG" .OR. &
              local_ot_env(1)%settings%ot_method == "LBFG")) THEN
            DO local_channel = 1, nlocal_channels
               CALL qs_scf_kp_store_mermin_gradient(local_ot_env(local_channel))
            END DO
         END IF
      END IF
      IF (ASSOCIATED(matrix_hc_physical)) THEN
         CALL ot_mini(local_ot_env, matrix_hc, matrix_hc_im=matrix_hc_im, &
                      matrix_hc_physical=matrix_hc_physical, &
                      matrix_hc_physical_im=matrix_hc_physical_im, &
                      para_env_inter_kp=para_env_inter_kp, &
                      gradient_prepared=ot_gradient_prepared, restart_history=restart_history)
      ELSE
         CALL ot_mini(local_ot_env, matrix_hc, matrix_hc_im=matrix_hc_im, &
                      para_env_inter_kp=para_env_inter_kp, &
                      gradient_prepared=ot_gradient_prepared, restart_history=restart_history)
      END IF
      scf_env%iter_delta = local_ot_env(1)%delta
      energy_only = local_ot_env(1)%energy_only

      ! Borrow cached overlaps and physical MO storage; no matrix ownership changes in workers.
      local_orbitals = kpoints%para_env_kp%num_pe == 1
      IF (local_orbitals) THEN
         ALLOCATE (local_s(2, nlocal_channels), local_c(nlocal_channels))
         DO local_kpoint = 1, SIZE(kpoints%kp_env)
            kp => kpoints%kp_env(local_kpoint)%kpoint_env
            CPASSERT(ASSOCIATED(kp%ot_smat))
            CPASSERT(SIZE(kp%ot_smat) >= 2)
            DO ispin = 1, nspin_ot
               local_channel = qs_ot_channel_index(ispin, kp%nkpoint, nspin_ot) - first_channel + 1
               local_s(1, local_channel)%matrix => kp%ot_smat(1)
               local_s(2, local_channel)%matrix => kp%ot_smat(2)
               local_c(local_channel)%matrix => kp%mos(ispin)%cmo_coeff
            END DO
         END DO
         CALL qs_ot_get_orbitals_local_batch(local_ot_env, local_s, local_c)
      END IF

      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         CPASSERT(ASSOCIATED(kp%ot_smat))
         CPASSERT(SIZE(kp%ot_smat) >= 2)
         IF (.NOT. local_orbitals) THEN
            CALL kpoint_operator_get_local(matrix_s, kpoints, kp, 1, &
                                           kp%ot_smat(1), kp%ot_smat(2), &
                                           matrix_s_re, matrix_s_im)
         END IF
         DO ispin = 1, nspin_ot
            local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
            CALL get_mo_set(kp%mos(ispin), eigenvalues=eigenvalues)
            CALL dbcsr_get_info(local_ot_env(local_channel)%matrix_x, nfullcols_total=nactive)
            IF (.NOT. local_orbitals) THEN
               SELECT CASE (local_ot_env(local_channel)%settings%ot_algorithm)
               CASE ("TOD")
                  CALL qs_ot_get_orbitals_complex(matrix_hc(local_channel)%matrix, &
                                                  matrix_hc_im(local_channel)%matrix, &
                                                  matrix_s_re, matrix_s_im, &
                                                  local_ot_env(local_channel))
               CASE ("REF")
                  CALL qs_ot_get_orbitals_ref_complex(matrix_hc(local_channel)%matrix, &
                                                      matrix_hc_im(local_channel)%matrix, &
                                                      matrix_s_re, matrix_s_im, &
                                                      local_ot_env(local_channel), local_ot_env(1))
               CASE DEFAULT
                  CPABORT("K-point OT orbital update requires ALGORITHM STRICT or IRAC")
               END SELECT
               CALL cp_fm_struct_create(active_mo_struct, template_fmstruct=kp%mos(ispin)%cmo_coeff%matrix_struct, &
                                        ncol_global=nactive)
               CALL cp_fm_create(active_mo_coeff, active_mo_struct)
               CALL cp_fm_create(active_mo_coeff_im, active_mo_struct)
               CALL copy_dbcsr_to_fm(matrix_hc(local_channel)%matrix, active_mo_coeff)
               CALL copy_dbcsr_to_fm(matrix_hc_im(local_channel)%matrix, active_mo_coeff_im)
               IF (cp_fm_struct_equivalent(active_mo_struct, kp%mos(ispin)%cmo_coeff%matrix_struct)) THEN
                  CALL cp_fm_to_cfm(active_mo_coeff, active_mo_coeff_im, kp%mos(ispin)%cmo_coeff)
               ELSE
                  ! Preserve padded MO columns and handle different active/full matrix layouts.
                  CALL cp_fm_create(mo_coeff, kp%mos(ispin)%cmo_coeff%matrix_struct)
                  CALL cp_fm_create(mo_coeff_im, kp%mos(ispin)%cmo_coeff%matrix_struct)
                  CALL cp_cfm_to_fm(kp%mos(ispin)%cmo_coeff, mo_coeff, mo_coeff_im)
                  CALL cp_fm_to_fm(active_mo_coeff, mo_coeff, nactive)
                  CALL cp_fm_to_fm(active_mo_coeff_im, mo_coeff_im, nactive)
                  CALL cp_fm_to_cfm(mo_coeff, mo_coeff_im, kp%mos(ispin)%cmo_coeff)
                  CALL cp_fm_release(mo_coeff)
                  CALL cp_fm_release(mo_coeff_im)
               END IF
               CALL cp_fm_release(active_mo_coeff)
               CALL cp_fm_release(active_mo_coeff_im)
               CALL cp_fm_struct_release(active_mo_struct)
            END IF
            IF (local_ot_env(local_channel)%settings%do_ener .AND. .NOT. restricted_roks) THEN
               eigenvalues(1:nactive) = local_ot_env(local_channel)%ener_x(:)
            END IF
         END DO
         IF (restricted_roks) THEN
            CPASSERT(SIZE(kp%mos) == 2)
            CALL cp_cfm_to_cfm(kp%mos(1)%cmo_coeff, kp%mos(2)%cmo_coeff)
            IF (local_ot_env(local_channel)%settings%do_ener) THEN
               DO energy_spin = 1, nspin_energy
                  energy_start = (energy_spin - 1)*nactive + 1
                  kp%mos(energy_spin)%eigenvalues(1:nactive) = &
                     local_ot_env(local_channel)%ener_x(energy_start:energy_start + nactive - 1)
               END DO
            END IF
         END IF
         IF (.NOT. local_orbitals) THEN
            CALL dbcsr_release_p(matrix_s_re)
            CALL dbcsr_release_p(matrix_s_im)
         END IF
      END DO

      IF (local_ot_env(1)%settings%do_ener) THEN
         CALL kpoint_set_mo_occupation(kpoints, scf_control%smear, &
                                       added_mos_auto=scf_control%added_mos_auto, &
                                       added_mos_auto_grow=added_mos_auto_grow, &
                                       separate_spin_occupations=restricted_roks)
      END IF

      IF (ALLOCATED(trial_eigenvalues)) DEALLOCATE (trial_eigenvalues)
      IF (ALLOCATED(trial_occupation)) DEALLOCATE (trial_occupation)
      IF (ALLOCATED(trial_mu)) DEALLOCATE (trial_mu)

      IF (.NOT. added_mos_auto_grow) THEN
         fmwork => scf_env%scf_work1
         IF (ASSOCIATED(scf_env%p_mix_new)) THEN
            density_target => scf_env%p_mix_new
         ELSE
            CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
            density_target => rho_ao_kp
         END IF
         CALL kpoint_density_matrices(kpoints)
         CALL kpoint_density_transform(kpoints, density_target, .FALSE., &
                                       matrix_s(1, 1)%matrix, sab_nl, fmwork, &
                                       overlap_rs=matrix_s)
      END IF
      scf_env%iter_method = scf_env%qs_ot_env(first_channel)%OT_METHOD_FULL
      scf_env%iter_param = scf_env%qs_ot_env(first_channel)%ds_min
      qs_env%broyden_adaptive_sigma = scf_env%qs_ot_env(first_channel)%broyden_adaptive_sigma

      DO local_channel = 1, nlocal_channels
         CALL dbcsr_release(matrix_hc(local_channel)%matrix)
         CALL dbcsr_release(matrix_hc_im(local_channel)%matrix)
         DEALLOCATE (matrix_hc(local_channel)%matrix)
         DEALLOCATE (matrix_hc_im(local_channel)%matrix)
         IF (ASSOCIATED(matrix_hc_physical)) THEN
            CALL dbcsr_release(matrix_hc_physical(local_channel)%matrix)
            CALL dbcsr_release(matrix_hc_physical_im(local_channel)%matrix)
            DEALLOCATE (matrix_hc_physical(local_channel)%matrix)
            DEALLOCATE (matrix_hc_physical_im(local_channel)%matrix)
         END IF
      END DO
      DEALLOCATE (matrix_hc, matrix_hc_im)
      IF (ASSOCIATED(matrix_hc_physical)) THEN
         DEALLOCATE (matrix_hc_physical, matrix_hc_physical_im)
      END IF

      CALL timestop(handle)

   END SUBROUTINE qs_scf_loop_do_ot_kp

! **************************************************************************************************
!> \brief Form H(k)C(k) for one-rank OT groups, without DBCSR conversions or communication.
!> \param kpoints prepared Hamiltonians and current complex orbitals
!> \param local_ot_env local OT channels defining the active orbital dimensions
!> \param restricted_roks use the shared spin-up orbitals for both ROKS Hamiltonians
!> \param hc real/imaginary products, released by the caller after each channel is consumed
! **************************************************************************************************
   SUBROUTINE qs_scf_ot_kp_hc(kpoints, local_ot_env, restricted_roks, hc)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_ot_type), DIMENSION(:), INTENT(IN)         :: local_ot_env
      LOGICAL, INTENT(IN)                                :: restricted_roks
      TYPE(cp_fm_type), ALLOCATABLE, INTENT(OUT), TARGET :: hc(:, :, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'qs_scf_ot_kp_hc'

      INTEGER                                            :: handle, ikp, ispin, kplocal, &
                                                            local_channel, max_nao, max_nmo, &
                                                            nactive, nao, nmo, nspin, nspin_ot, &
                                                            nworkers, spin, thread
      REAL(KIND=dp), ALLOCATABLE                         :: coeff(:, :, :, :)
      TYPE(cp_fm_struct_type), POINTER                   :: active_mo_struct
      TYPE(cp_fm_type), POINTER                          :: h_im, h_re, hc_im, hc_re
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(local_gemm_ctxt_type), ALLOCATABLE            :: gemm_ctx(:)

      CALL timeset(routineN, handle)
      CPASSERT(kpoints%para_env_kp%num_pe == 1)
      kplocal = SIZE(kpoints%kp_env)
      nspin = SIZE(kpoints%kp_env(1)%kpoint_env%mos)
      nspin_ot = MERGE(1, nspin, restricted_roks)
      nworkers = 1
!$    nworkers = MIN(omp_get_max_threads(), kplocal*nspin)
      ALLOCATE (hc(2, nspin, kplocal), gemm_ctx(nworkers))
      max_nao = 0
      max_nmo = 0
      ! Matrix structures retain communication contexts; create them before entering OpenMP.
      DO ikp = 1, kplocal
         kp => kpoints%kp_env(ikp)%kpoint_env
         DO ispin = 1, nspin
            spin = MERGE(1, ispin, restricted_roks)
            local_channel = qs_ot_channel_index(spin, ikp, nspin_ot)
            CALL get_mo_set(kp%mos(spin), nao=nao, nmo=nmo)
            CALL dbcsr_get_info(local_ot_env(local_channel)%matrix_x, nfullcols_total=nactive)
            CPASSERT(nactive >= 1 .AND. nactive <= nmo)
            CALL cp_fm_struct_create(active_mo_struct, template_fmstruct=kp%mos(spin)%cmo_coeff%matrix_struct, &
                                     ncol_global=nactive)
            CALL cp_fm_create(hc(1, ispin, ikp), active_mo_struct, set_zero=.TRUE.)
            CALL cp_fm_create(hc(2, ispin, ikp), active_mo_struct, set_zero=.TRUE.)
            CALL cp_fm_struct_release(active_mo_struct)
            max_nao = MAX(max_nao, nao)
            max_nmo = MAX(max_nmo, nactive)
         END DO
      END DO
      ALLOCATE (coeff(max_nao, max_nmo, 2, nworkers))
      DO thread = 1, nworkers
         CALL gemm_ctx(thread)%create(LOCAL_GEMM_PU_GPU, timing=.FALSE.)
      END DO

!$OMP PARALLEL DO COLLAPSE(2) DEFAULT(NONE) SCHEDULE(DYNAMIC, 1) NUM_THREADS(nworkers) IF(nworkers > 1) &
!$OMP SHARED(kpoints,hc,coeff,gemm_ctx,kplocal,nspin,nworkers,max_nao,restricted_roks) &
!$OMP PRIVATE(ikp,ispin,spin,thread,kp,nao,nactive,h_re,h_im,hc_re,hc_im)
      DO ikp = 1, kplocal
         DO ispin = 1, nspin
            thread = 1
!$          thread = omp_get_thread_num() + 1
            kp => kpoints%kp_env(ikp)%kpoint_env
            spin = MERGE(1, ispin, restricted_roks)
            hc_re => hc(1, ispin, ikp)
            hc_im => hc(2, ispin, ikp)
            nao = hc_re%matrix_struct%nrow_global
            nactive = hc_re%matrix_struct%ncol_global
            h_re => kp%ot_hmat(1, MIN(ispin, SIZE(kp%ot_hmat, 2)))
            h_im => kp%ot_hmat(2, MIN(ispin, SIZE(kp%ot_hmat, 2)))
            coeff(1:nao, 1:nactive, 1, thread) = REAL(kp%mos(spin)%cmo_coeff%local_data(1:nao, 1:nactive), KIND=dp)
            coeff(1:nao, 1:nactive, 2, thread) = AIMAG(kp%mos(spin)%cmo_coeff%local_data(1:nao, 1:nactive))
            ! Keep the four real products and their accumulation order.
            CALL gemm_ctx(thread)%gemm("N", "N", nao, nactive, nao, 1.0_dp, &
                                       h_re%local_data, SIZE(h_re%local_data, 1), &
                                       coeff(:, :, 1, thread), max_nao, 0.0_dp, &
                                       hc_re%local_data, SIZE(hc_re%local_data, 1))
            CALL gemm_ctx(thread)%gemm("N", "N", nao, nactive, nao, -1.0_dp, &
                                       h_im%local_data, SIZE(h_im%local_data, 1), &
                                       coeff(:, :, 2, thread), max_nao, 1.0_dp, &
                                       hc_re%local_data, SIZE(hc_re%local_data, 1))
            CALL gemm_ctx(thread)%gemm("N", "N", nao, nactive, nao, 1.0_dp, &
                                       h_re%local_data, SIZE(h_re%local_data, 1), &
                                       coeff(:, :, 2, thread), max_nao, 0.0_dp, &
                                       hc_im%local_data, SIZE(hc_im%local_data, 1))
            CALL gemm_ctx(thread)%gemm("N", "N", nao, nactive, nao, 1.0_dp, &
                                       h_im%local_data, SIZE(h_im%local_data, 1), &
                                       coeff(:, :, 1, thread), max_nao, 1.0_dp, &
                                       hc_im%local_data, SIZE(hc_im%local_data, 1))
         END DO
      END DO
!$OMP END PARALLEL DO
      DO thread = 1, nworkers
         CALL gemm_ctx(thread)%destroy()
      END DO
      CALL timestop(handle)
   END SUBROUTINE qs_scf_ot_kp_hc

! **************************************************************************************************
!> \brief roll one accepted physical K-point Mermin endpoint into a bounded response history
!> \param history physical history for one spin density
!> \param c_re current real orbital coefficients
!> \param c_im current imaginary orbital coefficients
!> \param h_re current real self-consistent Hamiltonian
!> \param h_im current imaginary self-consistent Hamiltonian
!> \param occupation current fixed-N occupations
! **************************************************************************************************
   SUBROUTINE qs_scf_kp_roll_physical_secant(history, c_re, c_im, h_re, h_im, occupation)
      TYPE(qs_ot_physical_secant_type), INTENT(INOUT)    :: history
      TYPE(cp_fm_type), INTENT(IN), TARGET               :: c_re, c_im, h_re, h_im
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: occupation

      INTEGER                                            :: nmo
      LOGICAL                                            :: previous_valid

      nmo = SIZE(occupation)
      CPASSERT(nmo > 0)
      previous_valid = history%reference_valid .AND. &
                       ASSOCIATED(history%c0) .AND. ASSOCIATED(history%c0_im) .AND. &
                       ASSOCIATED(history%h0) .AND. ASSOCIATED(history%h0_im) .AND. &
                       ALLOCATED(history%occupation0)
      IF (previous_valid) previous_valid = SIZE(history%occupation0) == nmo
      history%secant_valid = .FALSE.
      IF (previous_valid) THEN
         CALL store_physical_fm_matrix(history%c0, history%c_previous, "mermin_previous_c")
         CALL store_physical_fm_matrix(history%c0_im, history%c_previous_im, "mermin_previous_c_im")
         CALL store_physical_fm_matrix(h_re, history%y_previous, "mermin_previous_y")
         CALL store_physical_fm_matrix(h_im, history%y_previous_im, "mermin_previous_y_im")
         CALL cp_fm_scale_and_add( &
            1.0_dp, history%y_previous, -1.0_dp, history%h0)
         CALL cp_fm_scale_and_add( &
            1.0_dp, history%y_previous_im, -1.0_dp, history%h0_im)
         IF (ALLOCATED(history%occupation_previous)) THEN
            IF (SIZE(history%occupation_previous) /= nmo) THEN
               DEALLOCATE (history%occupation_previous)
            END IF
         END IF
         IF (.NOT. ALLOCATED(history%occupation_previous)) THEN
            ALLOCATE (history%occupation_previous(nmo))
         END IF
         history%occupation_previous(:) = history%occupation0(:)
         history%secant_valid = .TRUE.
      END IF

      CALL store_physical_fm_matrix(c_re, history%c0, "mermin_c0")
      CALL store_physical_fm_matrix(c_im, history%c0_im, "mermin_c0_im")
      CALL store_physical_fm_matrix(h_re, history%h0, "mermin_h0")
      CALL store_physical_fm_matrix(h_im, history%h0_im, "mermin_h0_im")
      IF (ALLOCATED(history%occupation0)) THEN
         IF (SIZE(history%occupation0) /= nmo) DEALLOCATE (history%occupation0)
      END IF
      IF (.NOT. ALLOCATED(history%occupation0)) ALLOCATE (history%occupation0(nmo))
      history%occupation0(:) = occupation(:)
      history%reference_valid = .TRUE.

   END SUBROUTINE qs_scf_kp_roll_physical_secant

! **************************************************************************************************
!> \brief store the raw physical Mermin gradient at one accepted K-point endpoint
!> \param qs_ot_env local spin/K-point OT channel
! **************************************************************************************************
   SUBROUTINE qs_scf_kp_store_mermin_gradient(qs_ot_env)
      TYPE(qs_ot_type)                                   :: qs_ot_env

      CPASSERT(ASSOCIATED(qs_ot_env%matrix_mermin_g0))
      CPASSERT(ASSOCIATED(qs_ot_env%matrix_mermin_g0_im))
      CPASSERT(ASSOCIATED(qs_ot_env%rot_mat_mermin_g0))
      CPASSERT(ASSOCIATED(qs_ot_env%rot_mat_mermin_g0_im))
      CPASSERT(ALLOCATED(qs_ot_env%ener_mermin_g0))
      CPASSERT(SIZE(qs_ot_env%ener_mermin_g0) == SIZE(qs_ot_env%ener_gx))

      CALL dbcsr_copy(qs_ot_env%matrix_mermin_g0, qs_ot_env%matrix_gx)
      CALL dbcsr_copy(qs_ot_env%matrix_mermin_g0_im, qs_ot_env%matrix_gx_im)
      CALL dbcsr_copy(qs_ot_env%rot_mat_mermin_g0, qs_ot_env%rot_mat_gx)
      CALL dbcsr_copy(qs_ot_env%rot_mat_mermin_g0_im, qs_ot_env%rot_mat_gx_im)
      qs_ot_env%ener_mermin_g0(:) = qs_ot_env%ener_gx(:)
      qs_ot_env%mermin_gradient_ref_valid = .TRUE.

   END SUBROUTINE qs_scf_kp_store_mermin_gradient

! **************************************************************************************************
!> \brief copy an owned physical full-matrix snapshot, reallocating on shape changes
!> \param source transient or persistent source matrix
!> \param snapshot owned response-history matrix
!> \param name matrix name
! **************************************************************************************************
   SUBROUTINE store_physical_fm_matrix(source, snapshot, name)
      TYPE(cp_fm_type), INTENT(IN), TARGET               :: source
      TYPE(cp_fm_type), INTENT(INOUT), POINTER           :: snapshot
      CHARACTER(LEN=*), INTENT(IN)                       :: name

      INTEGER                                            :: ncol_snapshot, ncol_source, &
                                                            nrow_snapshot, nrow_source
      LOGICAL                                            :: shape_changed

      CALL cp_fm_get_info(source, nrow_global=nrow_source, ncol_global=ncol_source)
      shape_changed = .FALSE.
      IF (ASSOCIATED(snapshot)) THEN
         CALL cp_fm_get_info(snapshot, nrow_global=nrow_snapshot, ncol_global=ncol_snapshot)
         shape_changed = nrow_snapshot /= nrow_source .OR. ncol_snapshot /= ncol_source
         IF (shape_changed) THEN
            CALL cp_fm_release(snapshot)
            DEALLOCATE (snapshot)
         END IF
      END IF
      IF (.NOT. ASSOCIATED(snapshot)) THEN
         ALLOCATE (snapshot)
         CALL cp_fm_create(snapshot, source%matrix_struct, name=name)
      END IF
      CALL cp_fm_to_fm(source, snapshot)

   END SUBROUTINE store_physical_fm_matrix

! **************************************************************************************************
!> \brief project one accepted physical Hxc secant onto current-orbital density tangents
!> \param history accepted endpoint snapshots for one physical spin density
!> \param overlap_re real part of the AO overlap matrix
!> \param overlap_im imaginary part of the AO overlap matrix
!> \param density_modes current-orbital density tangents including the K-point weight
!> \param kpoint_weight irreducible K-point weight
!> \param density_norm_sq physical density-step norm
!> \param response_work density/Hamiltonian response work
!> \param density_overlap projections of the density step onto density_modes
!> \param response_overlap projections of the Hamiltonian step onto density_modes
!> \param valid whether a finite accepted secant was available
! **************************************************************************************************
   SUBROUTINE qs_scf_kp_physical_secant_overlaps( &
      history, overlap_re, overlap_im, density_modes, kpoint_weight, density_norm_sq, &
      response_work, density_overlap, response_overlap, valid)

      TYPE(qs_ot_physical_secant_type), INTENT(IN)       :: history
      TYPE(cp_fm_type), INTENT(IN)                       :: overlap_re, overlap_im
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: density_modes
      REAL(KIND=dp), INTENT(IN)                          :: kpoint_weight
      REAL(KIND=dp), INTENT(OUT)                         :: density_norm_sq, response_work
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: density_overlap, response_overlap
      LOGICAL, INTENT(OUT)                               :: valid

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: hamiltonian_step_current, &
                                                            hamiltonian_step_previous, &
                                                            overlap_previous_current
      INTEGER                                            :: nmo
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dense_im, dense_re
      TYPE(cp_fm_type)                                   :: action_im, action_re, cross_im, cross_re, &
                                                            projection_im, projection_re

      nmo = SIZE(density_modes, 1)
      CPASSERT(nmo > 0)
      CPASSERT(SIZE(density_modes, 2) == nmo)
      CPASSERT(SIZE(density_overlap) == SIZE(density_modes, 3))
      CPASSERT(SIZE(response_overlap) == SIZE(density_modes, 3))
      valid = history%secant_valid .AND. &
              ASSOCIATED(history%c0) .AND. ASSOCIATED(history%c0_im) .AND. &
              ASSOCIATED(history%c_previous) .AND. ASSOCIATED(history%c_previous_im) .AND. &
              ASSOCIATED(history%y_previous) .AND. ASSOCIATED(history%y_previous_im) .AND. &
              ALLOCATED(history%occupation0) .AND. ALLOCATED(history%occupation_previous)
      density_norm_sq = 0.0_dp
      response_work = 0.0_dp
      density_overlap(:) = 0.0_dp
      response_overlap(:) = 0.0_dp
      IF (.NOT. valid) RETURN
      CPASSERT(SIZE(history%occupation0) == nmo)
      CPASSERT(SIZE(history%occupation_previous) == nmo)

      CALL cp_fm_create(action_re, history%c0%matrix_struct, &
                        name="mermin_hxc_action_re", set_zero=.TRUE.)
      CALL cp_fm_create(action_im, history%c0%matrix_struct, &
                        name="mermin_hxc_action_im", set_zero=.TRUE.)
      CALL cp_fm_create(cross_re, history%c0%matrix_struct, &
                        name="mermin_hxc_cross_re", nrow=nmo, ncol=nmo, set_zero=.TRUE.)
      CALL cp_fm_create(cross_im, history%c0%matrix_struct, &
                        name="mermin_hxc_cross_im", nrow=nmo, ncol=nmo, set_zero=.TRUE.)
      CALL cp_fm_create(projection_re, history%c0%matrix_struct, &
                        name="mermin_hxc_projection_re", nrow=nmo, ncol=nmo, set_zero=.TRUE.)
      CALL cp_fm_create(projection_im, history%c0%matrix_struct, &
                        name="mermin_hxc_projection_im", nrow=nmo, ncol=nmo, set_zero=.TRUE.)
      ALLOCATE (dense_re(nmo, nmo), dense_im(nmo, nmo), &
                hamiltonian_step_current(nmo, nmo), hamiltonian_step_previous(nmo, nmo), &
                overlap_previous_current(nmo, nmo))

      CALL multiply_complex_fm_nn( &
         overlap_re, overlap_im, history%c0, history%c0_im, &
         action_re, action_im, 1.0_dp, 0.0_dp)
      CALL multiply_complex_fm_adjoint( &
         history%c_previous, history%c_previous_im, &
         action_re, action_im, cross_re, cross_im, 1.0_dp, 0.0_dp)
      CALL cp_fm_get_submatrix(cross_re, dense_re)
      CALL cp_fm_get_submatrix(cross_im, dense_im)
      overlap_previous_current(:, :) = CMPLX(dense_re, dense_im, KIND=dp)

      CALL project_physical_response( &
         history, history%c0, history%c0_im, &
         action_re, action_im, projection_re, projection_im, hamiltonian_step_current)
      CALL project_physical_response( &
         history, history%c_previous, history%c_previous_im, &
         action_re, action_im, projection_re, projection_im, hamiltonian_step_previous)
      CALL qs_ot_density_secant_orbital_overlaps( &
         overlap_previous_current, history%occupation_previous, history%occupation0, &
         hamiltonian_step_previous, hamiltonian_step_current, &
         density_modes, kpoint_weight, density_norm_sq, response_work, density_overlap, &
         response_overlap, valid)

      DEALLOCATE (dense_re, dense_im, hamiltonian_step_current, &
                  hamiltonian_step_previous, overlap_previous_current)
      CALL cp_fm_release(action_re)
      CALL cp_fm_release(action_im)
      CALL cp_fm_release(cross_re)
      CALL cp_fm_release(cross_im)
      CALL cp_fm_release(projection_re)
      CALL cp_fm_release(projection_im)

   CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param env ...
!> \param c_re ...
!> \param c_im ...
!> \param action_re ...
!> \param action_im ...
!> \param projected_re ...
!> \param projected_im ...
!> \param projected ...
! **************************************************************************************************
      SUBROUTINE project_physical_response( &
         env, c_re, c_im, action_re, action_im, projected_re, projected_im, projected)
         TYPE(qs_ot_physical_secant_type), INTENT(IN)       :: env
         TYPE(cp_fm_type), INTENT(IN)                       :: c_re, c_im, action_re, action_im, &
                                                               projected_re, projected_im
         COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: projected

         CALL multiply_complex_fm_nn( &
            env%y_previous, env%y_previous_im, c_re, c_im, &
            action_re, action_im, 1.0_dp, 0.0_dp)
         CALL multiply_complex_fm_adjoint( &
            c_re, c_im, action_re, action_im, projected_re, projected_im, 1.0_dp, 0.0_dp)
         CALL cp_fm_get_submatrix(projected_re, dense_re)
         CALL cp_fm_get_submatrix(projected_im, dense_im)
         projected(:, :) = CMPLX(dense_re, dense_im, KIND=dp)
         projected(:, :) = 0.5_dp*(projected + CONJG(TRANSPOSE(projected)))
      END SUBROUTINE project_physical_response

   END SUBROUTINE qs_scf_kp_physical_secant_overlaps

! **************************************************************************************************
!> \brief accumulate C=beta*C+alpha*A*B for split-complex distributed full matrices
!> \param a_re ...
!> \param a_im ...
!> \param b_re ...
!> \param b_im ...
!> \param c_re ...
!> \param c_im ...
!> \param alpha ...
!> \param beta ...
! **************************************************************************************************
   SUBROUTINE multiply_complex_fm_nn(a_re, a_im, b_re, b_im, c_re, c_im, alpha, beta)
      TYPE(cp_fm_type), INTENT(IN)                       :: a_re, a_im, b_re, b_im, c_re, c_im
      REAL(KIND=dp), INTENT(IN)                          :: alpha, beta

      INTEGER                                            :: k, k_b, m, m_c, n, n_c

      CALL cp_fm_get_info(a_re, nrow_global=m, ncol_global=k)
      CALL cp_fm_get_info(b_re, nrow_global=k_b, ncol_global=n)
      CALL cp_fm_get_info(c_re, nrow_global=m_c, ncol_global=n_c)
      CPASSERT(k_b == k .AND. m_c == m .AND. n_c == n)
      CALL cp_complex_fm_gemm('N', 'N', m, n, k, alpha, a_re, a_im, b_re, b_im, beta, c_re, c_im)

   END SUBROUTINE multiply_complex_fm_nn

! **************************************************************************************************
!> \brief accumulate C=beta*C+alpha*A^H*B for split-complex distributed full matrices
!> \param a_re ...
!> \param a_im ...
!> \param b_re ...
!> \param b_im ...
!> \param c_re ...
!> \param c_im ...
!> \param alpha ...
!> \param beta ...
! **************************************************************************************************
   SUBROUTINE multiply_complex_fm_adjoint(a_re, a_im, b_re, b_im, c_re, c_im, alpha, beta)
      TYPE(cp_fm_type), INTENT(IN)                       :: a_re, a_im, b_re, b_im, c_re, c_im
      REAL(KIND=dp), INTENT(IN)                          :: alpha, beta

      INTEGER                                            :: k, k_b, m, m_c, n, n_c

      CALL cp_fm_get_info(a_re, nrow_global=k, ncol_global=m)
      CALL cp_fm_get_info(b_re, nrow_global=k_b, ncol_global=n)
      CALL cp_fm_get_info(c_re, nrow_global=m_c, ncol_global=n_c)
      CPASSERT(k_b == k .AND. m_c == m .AND. n_c == n)
      CALL cp_complex_fm_gemm('C', 'N', m, n, k, alpha, a_re, a_im, b_re, b_im, beta, c_re, c_im)

   END SUBROUTINE multiply_complex_fm_adjoint

! **************************************************************************************************
!> \brief accumulate C=beta*C+alpha*A*B^H for split-complex distributed full matrices
!> \param a_re real part of A
!> \param a_im imaginary part of A
!> \param b_re real part of B
!> \param b_im imaginary part of B
!> \param c_re real part of C
!> \param c_im imaginary part of C
!> \param alpha product scaling factor
!> \param beta initial C scaling factor
! **************************************************************************************************
   SUBROUTINE multiply_complex_fm_right_adjoint(a_re, a_im, b_re, b_im, c_re, c_im, alpha, beta)
      TYPE(cp_fm_type), INTENT(IN)                       :: a_re, a_im, b_re, b_im, c_re, c_im
      REAL(KIND=dp), INTENT(IN)                          :: alpha, beta

      INTEGER                                            :: k, k_b, m, m_c, n, n_c

      CALL cp_fm_get_info(a_re, nrow_global=m, ncol_global=k)
      CALL cp_fm_get_info(b_re, nrow_global=n, ncol_global=k_b)
      CALL cp_fm_get_info(c_re, nrow_global=m_c, ncol_global=n_c)
      CPASSERT(k_b == k .AND. m_c == m .AND. n_c == n)
      CALL cp_complex_fm_gemm('N', 'C', m, n, k, alpha, a_re, a_im, b_re, b_im, beta, c_re, c_im)

   END SUBROUTINE multiply_complex_fm_right_adjoint

! **************************************************************************************************
!> \brief Evaluate the GPW Hartree-XC and Lowdin +U curvature of a complex K-point density mode.
!> \param qs_env ground-state QS environment defining the current density and XC kernel
!> \param kpoints K-point environment and group distribution
!> \param local_ot_env local spin/K-point OT channels
!> \param first_channel global index of the first local channel
!> \param nspin_ot number of physical spin channels
!> \param wkp irreducible K-point weights
!> \param para_env_inter_kp communicator between distributed K-point groups
!> \param sab_nl real-space neighbor lists used by the K-point density transform
!> \param fmwork full-matrix workspaces on the global communicator
!> \param rho_ao_kp template AO density matrices for the real-space images
!> \param channel_density_modes weighted current-orbital density modes per local channel
!> \param number_of_modes number of populated modes to apply
!> \param projected_hxc projected Hartree-XC Hessian in the supplied density-mode basis
!> \param valid whether the projected block is finite and Hermitian within tolerance
! **************************************************************************************************
   SUBROUTINE qs_scf_kp_exact_hxc_projected( &
      qs_env, kpoints, local_ot_env, first_channel, nspin_ot, wkp, para_env_inter_kp, &
      sab_nl, fmwork, rho_ao_kp, channel_density_modes, number_of_modes, &
      projected_hxc, valid)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_ot_type), DIMENSION(:), POINTER            :: local_ot_env
      INTEGER, INTENT(IN)                                :: first_channel, nspin_ot
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp
      TYPE(mp_para_env_type), POINTER                    :: para_env_inter_kp
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(cp_fm_type), DIMENSION(:), POINTER            :: fmwork
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_kp
      COMPLEX(KIND=dp), DIMENSION(:, :, :, :), &
         INTENT(IN)                                      :: channel_density_modes
      INTEGER, INTENT(IN)                                :: number_of_modes
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: projected_hxc
      LOGICAL, INTENT(OUT)                               :: valid

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: projected
      INTEGER                                            :: ikpoint, ispin, local_channel, &
                                                            local_kpoint, nao, nimages, &
                                                            nlocal_kpoints, nmo, nmode, &
                                                            response_mode, test_mode
      LOGICAL                                            :: do_hfx
      REAL(KIND=dp)                                      :: symmetry_error, symmetry_scale
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dense_im, dense_re, lowdin_response
      TYPE(cp_cfm_type)                                  :: action_cfm, coeff_cfm
      TYPE(cp_fm_type)                                   :: action_im, action_re, density_im, &
                                                            density_re, inactive_im, inactive_re, &
                                                            projected_im, projected_re
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: operator_im, operator_re
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :, :)  :: density_kp
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: density_rs, potential_rs
      TYPE(dbcsr_type), POINTER                          :: matrix_k_im, matrix_k_re, template
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_operator_context_type)                 :: hxc_op_ctx
      TYPE(qs_kpp1_env_type)                             :: kernel_env
      TYPE(section_vals_type), POINTER                   :: hfx_section, input

      projected_hxc(:, :) = 0.0_dp
      symmetry_error = 0.0_dp
      valid = .FALSE.
      NULLIFY (density_rs, dft_control, hfx_section, input, matrix_k_im, matrix_k_re, &
               potential_rs, template)
      CALL get_qs_env(qs_env, dft_control=dft_control, input=input)
      IF (dft_control%qs_control%semi_empirical .OR. dft_control%qs_control%dftb .OR. &
          dft_control%qs_control%xtb .OR. dft_control%qs_control%gapw .OR. &
          dft_control%qs_control%gapw_xc .OR. dft_control%qs_control%lrigpw .OR. &
          dft_control%qs_control%rigpw .OR. dft_control%do_admm) RETURN
      hfx_section => section_vals_get_subs_vals(input, "DFT%XC%HF")
      CALL section_vals_get(hfx_section, explicit=do_hfx)
      IF (do_hfx) RETURN

      nlocal_kpoints = SIZE(kpoints%kp_env)
      nmo = SIZE(channel_density_modes, 1)
      nmode = number_of_modes
      nimages = SIZE(rho_ao_kp, 2)
      CPASSERT(nmo > 0)
      CPASSERT(nmode > 0 .AND. nmode <= SIZE(channel_density_modes, 3))
      CPASSERT(SIZE(channel_density_modes, 2) == nmo)
      CPASSERT(SIZE(channel_density_modes, 4) == SIZE(local_ot_env))
      IF (.NOT. (SIZE(projected_hxc, 1) >= nmode .AND. SIZE(projected_hxc, 2) >= nmode)) THEN
         CALL cp_abort(__LOCATION__, "Projected HXC matrix is too small")
      END IF
      CPASSERT(SIZE(rho_ao_kp, 1) == nspin_ot)
      CPASSERT(ASSOCIATED(fmwork))

      template => rho_ao_kp(1, 1)%matrix
      CALL cp_fm_get_info(local_ot_env(1)%mermin_physical(1)%c0, nrow_global=nao)
      ALLOCATE (operator_re(nlocal_kpoints, nspin_ot), operator_im(nlocal_kpoints, nspin_ot))
      DO local_kpoint = 1, nlocal_kpoints
         DO ispin = 1, nspin_ot
            local_channel = qs_ot_channel_index( &
                            ispin, kpoints%kp_env(local_kpoint)%kpoint_env%nkpoint, nspin_ot) - &
                            first_channel + 1
            CALL cp_fm_create(operator_re(local_kpoint, ispin), &
                              local_ot_env(local_channel)%mermin_physical(1)%c0%matrix_struct, &
                              name="hxc_operator_k_re", nrow=nao, ncol=nao, set_zero=.TRUE.)
            CALL cp_fm_create(operator_im(local_kpoint, ispin), &
                              local_ot_env(local_channel)%mermin_physical(1)%c0%matrix_struct, &
                              name="hxc_operator_k_im", nrow=nao, ncol=nao, set_zero=.TRUE.)
         END DO
      END DO
      ALLOCATE (dense_re(nmo, nmo), dense_im(nmo, nmo), projected(nmo, nmo))
      ! Prepare every response on the OT channel's group-local BLACS layout.
      ! Reuse the context across density modes, which share the same AO layout.
      CALL kpoint_operator_context_create(hxc_op_ctx, kpoints, fmwork(1), nspin_ot)
      DO response_mode = 1, nmode
         ALLOCATE (density_kp(nlocal_kpoints, 2, nspin_ot))
         DO local_kpoint = 1, nlocal_kpoints
            kp => kpoints%kp_env(local_kpoint)%kpoint_env
            ikpoint = kp%nkpoint
            DO ispin = 1, nspin_ot
               local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
               IF (.NOT. (ASSOCIATED(local_ot_env(local_channel)%mermin_physical(1)%c0))) THEN
                  CALL cp_abort(__LOCATION__, "Missing physical OT coefficients")
               END IF
               IF (.NOT. (ASSOCIATED(local_ot_env(local_channel)%mermin_physical(1)%c0_im))) THEN
                  CALL cp_abort(__LOCATION__, "Missing imaginary physical OT coefficients")
               END IF
               CALL cp_fm_create( &
                  density_re, local_ot_env(local_channel)%mermin_physical(1)%c0%matrix_struct, &
                  name="hxc_density_mode_re", nrow=nmo, ncol=nmo)
               CALL cp_fm_create( &
                  density_im, local_ot_env(local_channel)%mermin_physical(1)%c0%matrix_struct, &
                  name="hxc_density_mode_im", nrow=nmo, ncol=nmo)
               CALL cp_fm_set_submatrix( &
                  density_re, REAL(channel_density_modes(:, :, response_mode, local_channel), &
                                   KIND=dp)/wkp(ikpoint))
               CALL cp_fm_set_submatrix( &
                  density_im, AIMAG(channel_density_modes(:, :, response_mode, local_channel))/ &
                  wkp(ikpoint))
               CALL cp_fm_create( &
                  action_re, local_ot_env(local_channel)%mermin_physical(1)%c0%matrix_struct, &
                  name="hxc_density_action_re", set_zero=.TRUE.)
               CALL cp_fm_create( &
                  action_im, local_ot_env(local_channel)%mermin_physical(1)%c0%matrix_struct, &
                  name="hxc_density_action_im", set_zero=.TRUE.)
               CALL multiply_complex_fm_nn( &
                  local_ot_env(local_channel)%mermin_physical(1)%c0, &
                  local_ot_env(local_channel)%mermin_physical(1)%c0_im, density_re, density_im, &
                  action_re, action_im, 1.0_dp, 0.0_dp)
               ! The Lowdin response uses the AO density layout, not the rectangular MO layout.
               CALL cp_fm_create(density_kp(local_kpoint, 1, ispin), &
                                 kp%pmat(1, ispin)%matrix_struct, &
                                 name="hxc_density_k_re", set_zero=.TRUE.)
               CALL cp_fm_create(density_kp(local_kpoint, 2, ispin), &
                                 kp%pmat(1, ispin)%matrix_struct, &
                                 name="hxc_density_k_im", set_zero=.TRUE.)
               CALL multiply_complex_fm_right_adjoint( &
                  action_re, action_im, local_ot_env(local_channel)%mermin_physical(1)%c0, &
                  local_ot_env(local_channel)%mermin_physical(1)%c0_im, &
                  density_kp(local_kpoint, 1, ispin), density_kp(local_kpoint, 2, ispin), &
                  1.0_dp, 0.0_dp)
               CALL cp_fm_release(action_re)
               CALL cp_fm_release(action_im)
               CALL cp_fm_release(density_re)
               CALL cp_fm_release(density_im)
            END DO
         END DO

         CALL dbcsr_allocate_matrix_set(density_rs, nspin_ot, nimages)
         DO ispin = 1, nspin_ot
            DO local_kpoint = 1, nimages
               ALLOCATE (density_rs(ispin, local_kpoint)%matrix)
               CALL dbcsr_copy(density_rs(ispin, local_kpoint)%matrix, &
                               rho_ao_kp(ispin, local_kpoint)%matrix, name="Hxc density response")
               CALL dbcsr_set(density_rs(ispin, local_kpoint)%matrix, 0.0_dp)
            END DO
         END DO
         CALL kpoint_density_transform(kpoints, density_rs, .FALSE., template, sab_nl, fmwork, &
                                       pmat_ext=density_kp)
         IF (ALLOCATED(kpoints%lowdin_v)) CALL lowdin_kp_kernel(qs_env, density_kp, lowdin_response)
         DO local_kpoint = 1, nlocal_kpoints
            DO ispin = 1, nspin_ot
               CALL cp_fm_release(density_kp(local_kpoint, 1, ispin))
               CALL cp_fm_release(density_kp(local_kpoint, 2, ispin))
            END DO
         END DO
         DEALLOCATE (density_kp)

         CALL apply_hxc_kernel_kp(qs_env, kernel_env, density_rs, potential_rs)
         ! Refresh every response mode. The OT channel can use a different
         ! group-local BLACS layout from the default AO/AO pool.
         CALL kpoint_operator_prepare(hxc_op_ctx, potential_rs, kpoint_slot_ks, TARGET=operator_re(1, 1))
         DO local_kpoint = 1, MAXVAL(kpoints%kp_dist(2, :) - kpoints%kp_dist(1, :) + 1)
            DO ispin = 1, nspin_ot
               IF (local_kpoint <= nlocal_kpoints) THEN
                  CALL kpoint_operator_get(hxc_op_ctx, local_kpoint, ispin, potential_rs, &
                                           fm_re=operator_re(local_kpoint, ispin), &
                                           fm_im=operator_im(local_kpoint, ispin), matrix_row=ispin, slot=kpoint_slot_ks)
               ELSE
                  ! Participate in the global transfers without a local output in this round.
                  CALL kpoint_operator_get(hxc_op_ctx, local_kpoint, ispin, potential_rs, &
                                           fm_re=inactive_re, fm_im=inactive_im, matrix_row=ispin, slot=kpoint_slot_ks)
               END IF
            END DO
         END DO
         DO local_kpoint = 1, nlocal_kpoints
            kp => kpoints%kp_env(local_kpoint)%kpoint_env
            ikpoint = kp%nkpoint
            DO ispin = 1, nspin_ot
               local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
               CALL cp_fm_create( &
                  action_re, local_ot_env(local_channel)%mermin_physical(1)%c0%matrix_struct, &
                  name="hxc_potential_action_re", set_zero=.TRUE.)
               CALL cp_fm_create( &
                  action_im, local_ot_env(local_channel)%mermin_physical(1)%c0%matrix_struct, &
                  name="hxc_potential_action_im", set_zero=.TRUE.)
               CALL kpoint_operator_get_local( &
                  potential_rs, kpoints, kp, ispin, operator_re(local_kpoint, ispin), &
                  operator_im(local_kpoint, ispin), matrix_k_re, matrix_k_im)
               CALL cp_dbcsr_sm_fm_multiply( &
                  matrix_k_re, local_ot_env(local_channel)%mermin_physical(1)%c0, action_re, nmo)
               CALL cp_dbcsr_sm_fm_multiply( &
                  matrix_k_im, local_ot_env(local_channel)%mermin_physical(1)%c0_im, action_re, nmo, &
                  alpha=-1.0_dp, beta=1.0_dp)
               CALL cp_dbcsr_sm_fm_multiply( &
                  matrix_k_re, local_ot_env(local_channel)%mermin_physical(1)%c0_im, action_im, nmo)
               CALL cp_dbcsr_sm_fm_multiply( &
                  matrix_k_im, local_ot_env(local_channel)%mermin_physical(1)%c0, action_im, nmo, &
                  alpha=1.0_dp, beta=1.0_dp)
               IF (ALLOCATED(lowdin_response)) THEN
                  IF (ANY(lowdin_response(:, ispin) /= 0.0_dp)) THEN
                     CALL cp_cfm_create(coeff_cfm, local_ot_env(local_channel)%mermin_physical(1)%c0%matrix_struct)
                     CALL cp_cfm_create(action_cfm, action_re%matrix_struct)
                     CALL cp_fm_to_cfm(local_ot_env(local_channel)%mermin_physical(1)%c0, &
                                       local_ot_env(local_channel)%mermin_physical(1)%c0_im, coeff_cfm)
                     CALL cp_fm_to_cfm(action_re, action_im, action_cfm)
                     CALL lowdin_kp_apply_mo(kp, lowdin_response(:, ispin), coeff_cfm, action_cfm)
                     CALL cp_cfm_to_fm(action_cfm, action_re, action_im)
                     CALL cp_cfm_release(action_cfm)
                     CALL cp_cfm_release(coeff_cfm)
                  END IF
               END IF
               CALL cp_fm_create( &
                  projected_re, local_ot_env(local_channel)%mermin_physical(1)%c0%matrix_struct, &
                  name="hxc_projected_re", nrow=nmo, ncol=nmo, set_zero=.TRUE.)
               CALL cp_fm_create( &
                  projected_im, local_ot_env(local_channel)%mermin_physical(1)%c0%matrix_struct, &
                  name="hxc_projected_im", nrow=nmo, ncol=nmo, set_zero=.TRUE.)
               CALL multiply_complex_fm_adjoint( &
                  local_ot_env(local_channel)%mermin_physical(1)%c0, &
                  local_ot_env(local_channel)%mermin_physical(1)%c0_im, action_re, action_im, &
                  projected_re, projected_im, 1.0_dp, 0.0_dp)
               CALL cp_fm_get_submatrix(projected_re, dense_re)
               CALL cp_fm_get_submatrix(projected_im, dense_im)
               projected(:, :) = CMPLX(dense_re, dense_im, KIND=dp)
               DO test_mode = 1, nmode
                  projected_hxc(test_mode, response_mode) = &
                     projected_hxc(test_mode, response_mode) + REAL(SUM( &
                                                   CONJG(channel_density_modes(:, :, test_mode, local_channel))*projected), KIND=dp)
               END DO
               CALL cp_fm_release(projected_re)
               CALL cp_fm_release(projected_im)
               CALL cp_fm_release(action_re)
               CALL cp_fm_release(action_im)
               CALL dbcsr_release_p(matrix_k_re)
               CALL dbcsr_release_p(matrix_k_im)
            END DO
         END DO
         CALL dbcsr_deallocate_matrix_set(density_rs)
         CALL dbcsr_deallocate_matrix_set(potential_rs)
         NULLIFY (density_rs, potential_rs)
      END DO
      CALL kpoint_operator_context_release(hxc_op_ctx)

      CALL para_env_inter_kp%sum(projected_hxc)
      symmetry_error = MAXVAL(ABS( &
                              projected_hxc(1:nmode, 1:nmode) - &
                              TRANSPOSE(projected_hxc(1:nmode, 1:nmode))))
      symmetry_scale = MAX(SQRT(EPSILON(1.0_dp)), &
                           MAXVAL(ABS(projected_hxc(1:nmode, 1:nmode))))
      projected_hxc(1:nmode, 1:nmode) = 0.5_dp*( &
                                        projected_hxc(1:nmode, 1:nmode) + &
                                        TRANSPOSE(projected_hxc(1:nmode, 1:nmode)))
      valid = ALL(ieee_is_finite(projected_hxc(1:nmode, 1:nmode))) .AND. &
              ieee_is_finite(symmetry_error) .AND. &
              symmetry_error <= 1.0E-10_dp*symmetry_scale

      DEALLOCATE (dense_re, dense_im, projected)
      DO local_kpoint = 1, nlocal_kpoints
         DO ispin = 1, nspin_ot
            CALL cp_fm_release(operator_re(local_kpoint, ispin))
            CALL cp_fm_release(operator_im(local_kpoint, ispin))
         END DO
      END DO
      DEALLOCATE (operator_re, operator_im)
      CALL kpp1_release(kernel_env)

   END SUBROUTINE qs_scf_kp_exact_hxc_projected

! **************************************************************************************************
!> \brief project a split-complex Hamiltonian into a complex orbital basis
!> \param c_re real orbital coefficients
!> \param c_im imaginary orbital coefficients
!> \param h_re real Hamiltonian
!> \param h_im imaginary Hamiltonian
!> \param projected dense Hermitian projected Hamiltonian
! **************************************************************************************************
   SUBROUTINE qs_scf_kp_project_hamiltonian(c_re, c_im, h_re, h_im, projected)
      TYPE(cp_fm_type), INTENT(IN)                       :: c_re, c_im, h_re, h_im
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(OUT)     :: projected

      INTEGER                                            :: nmo
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dense_im, dense_re
      TYPE(cp_fm_type)                                   :: action_im, action_re, projection_im, &
                                                            projection_re

      nmo = SIZE(projected, 1)
      CPASSERT(nmo > 0 .AND. SIZE(projected, 2) == nmo)
      CALL cp_fm_create(action_re, c_re%matrix_struct, name="ot_response_hc_re", set_zero=.TRUE.)
      CALL cp_fm_create(action_im, c_re%matrix_struct, name="ot_response_hc_im", set_zero=.TRUE.)
      CALL cp_fm_create(projection_re, c_re%matrix_struct, name="ot_response_chc_re", &
                        nrow=nmo, ncol=nmo, set_zero=.TRUE.)
      CALL cp_fm_create(projection_im, c_re%matrix_struct, name="ot_response_chc_im", &
                        nrow=nmo, ncol=nmo, set_zero=.TRUE.)
      ALLOCATE (dense_re(nmo, nmo), dense_im(nmo, nmo))

      CALL multiply_complex_fm_nn( &
         h_re, h_im, c_re, c_im, action_re, action_im, 1.0_dp, 0.0_dp)
      CALL multiply_complex_fm_adjoint( &
         c_re, c_im, action_re, action_im, projection_re, projection_im, 1.0_dp, 0.0_dp)
      CALL cp_fm_get_submatrix(projection_re, dense_re)
      CALL cp_fm_get_submatrix(projection_im, dense_im)
      projected(:, :) = CMPLX(dense_re, dense_im, KIND=dp)
      projected(:, :) = 0.5_dp*(projected + CONJG(TRANSPOSE(projected)))

      DEALLOCATE (dense_re, dense_im)
      CALL cp_fm_release(action_re)
      CALL cp_fm_release(action_im)
      CALL cp_fm_release(projection_re)
      CALL cp_fm_release(projection_im)

   END SUBROUTINE qs_scf_kp_project_hamiltonian

! **************************************************************************************************
!> \brief collect the global fixed-N trial smearing state used by k-point OT
!> \param kpoints ...
!> \param local_ot_env ...
!> \param first_channel ...
!> \param nspin_ot ...
!> \param nspin_energy number of physical spin-resolved auxiliary-energy blocks
!> \param restricted_roks whether both energy blocks share one orbital channel
!> \param kp_range ...
!> \param wkp ...
!> \param para_env_inter_kp ...
!> \param smear ...
!> \param trial_eigenvalues ...
!> \param trial_occupation ...
!> \param trial_mu chemical potential for each spin channel
!> \param trial_kTS ...
! **************************************************************************************************
   SUBROUTINE qs_scf_loop_collect_ot_kp_trial_smearing( &
      kpoints, local_ot_env, first_channel, nspin_ot, nspin_energy, restricted_roks, &
      kp_range, wkp, para_env_inter_kp, smear, trial_eigenvalues, trial_occupation, trial_mu, trial_kTS)

      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_ot_type), DIMENSION(:), POINTER            :: local_ot_env
      INTEGER, INTENT(IN)                                :: first_channel, nspin_ot, nspin_energy
      LOGICAL, INTENT(IN)                                :: restricted_roks
      INTEGER, DIMENSION(2), INTENT(IN)                  :: kp_range
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp
      TYPE(mp_para_env_type), POINTER                    :: para_env_inter_kp
      TYPE(smear_type), INTENT(IN)                       :: smear
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: trial_eigenvalues, trial_occupation
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: trial_mu
      REAL(KIND=dp), INTENT(OUT)                         :: trial_kTS

      INTEGER                                            :: energy_start, ikpoint, ispin, &
                                                            local_channel, local_kpoint, ne_a, &
                                                            ne_b, nelectron, nkpoint, nmo
      REAL(KIND=dp)                                      :: kTS, mu, nel, sigma
      REAL(KIND=dp), DIMENSION(2)                        :: mus, spin_targets
      TYPE(kpoint_env_type), POINTER                     :: kp

      CPASSERT(smear%do_smear)
      SELECT CASE (smear%method)
      CASE (smear_fermi_dirac)
         sigma = smear%electronic_temperature
      CASE (smear_gaussian, smear_mp, smear_mv)
         sigma = smear%smearing_width
      CASE DEFAULT
         CPABORT("K-point Mermin OT does not support the selected smearing method")
      END SELECT
      CPASSERT(sigma > EPSILON(sigma))
      CPASSERT(ASSOCIATED(para_env_inter_kp))
      CALL get_kpoint_info(kpoints, nkp=nkpoint)
      kp => kpoints%kp_env(1)%kpoint_env
      CALL get_mo_set(kp%mos(1), nelectron=nelectron, nmo=nmo)
      ne_a = nelectron
      ne_b = 0
      IF (nspin_energy == 2) CALL get_mo_set(kp%mos(2), nelectron=ne_b)
      spin_targets(:) = smearing_spin_targets([ne_a, ne_b], smear%fixed_mag_mom)

      ALLOCATE (trial_eigenvalues(nmo, nkpoint, nspin_energy))
      ALLOCATE (trial_occupation(nmo, nkpoint, nspin_energy))
      ALLOCATE (trial_mu(nspin_energy))
      trial_eigenvalues(:, :, :) = 0.0_dp
      trial_occupation(:, :, :) = 0.0_dp
      mus(:) = 0.0_dp

      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         CPASSERT(ikpoint >= kp_range(1) .AND. ikpoint <= kp_range(2))
         DO ispin = 1, nspin_energy
            local_channel = qs_ot_channel_index(MERGE(1, ispin, restricted_roks), &
                                                ikpoint, nspin_ot) - first_channel + 1
            energy_start = 1
            IF (restricted_roks) energy_start = (ispin - 1)*nmo + 1
            trial_eigenvalues(1:nmo, ikpoint, ispin) = &
               local_ot_env(local_channel)%ener_x(energy_start:energy_start + nmo - 1)
         END DO
      END DO
      CALL para_env_inter_kp%sum(trial_eigenvalues)

      IF (nspin_energy == 1) THEN
         nel = REAL(nelectron, KIND=dp)
         CALL Smearkp(trial_occupation(:, :, 1), mus(1), trial_kTS, &
                      trial_eigenvalues(:, :, 1), nel, wkp, sigma, 2.0_dp, smear%method)
      ELSE IF (restricted_roks .OR. smearing_separate_spin(smear%fixed_mag_mom)) THEN
         nel = spin_targets(1)
         CALL Smearkp(trial_occupation(:, :, 1), mus(1), kTS, &
                      trial_eigenvalues(:, :, 1), nel, wkp, sigma, 1.0_dp, smear%method)
         trial_kTS = kTS
         nel = spin_targets(2)
         CALL Smearkp(trial_occupation(:, :, 2), mus(2), kTS, &
                      trial_eigenvalues(:, :, 2), nel, wkp, sigma, 1.0_dp, smear%method)
         trial_kTS = trial_kTS + kTS
      ELSE
         nel = REAL(ne_a + ne_b, KIND=dp)
         CALL Smearkp2(trial_occupation, mu, trial_kTS, trial_eigenvalues, nel, wkp, &
                       sigma, smear%method)
         mus(1:2) = mu
      END IF
      trial_mu(:) = mus(1:nspin_energy)
   END SUBROUTINE qs_scf_loop_collect_ot_kp_trial_smearing

! **************************************************************************************************
!> \brief construct auxiliary-energy gradients on the global fixed-N Mermin surface
!> \param kpoints ...
!> \param local_ot_env ...
!> \param first_channel ...
!> \param nspin_ot ...
!> \param nspin_energy ...
!> \param restricted_roks ...
!> \param wkp ...
!> \param para_env_inter_kp ...
!> \param smear ...
!> \param trial_eigenvalues ...
!> \param trial_occupation ...
!> \param trial_mu ...
! **************************************************************************************************
   SUBROUTINE qs_scf_loop_prepare_ot_kp_energy_gradient( &
      kpoints, local_ot_env, first_channel, nspin_ot, nspin_energy, restricted_roks, &
      wkp, para_env_inter_kp, smear, trial_eigenvalues, trial_occupation, trial_mu)

      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_ot_type), DIMENSION(:), POINTER            :: local_ot_env
      INTEGER, INTENT(IN)                                :: first_channel, nspin_ot, nspin_energy
      LOGICAL, INTENT(IN)                                :: restricted_roks
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp
      TYPE(mp_para_env_type), POINTER                    :: para_env_inter_kp
      TYPE(smear_type), INTENT(IN)                       :: smear
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: trial_eigenvalues, trial_occupation
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: trial_mu

      INTEGER                                            :: energy_start, group, ikpoint, imo, &
                                                            ispin, local_channel, local_kpoint, &
                                                            ngroups, nmo
      REAL(KIND=dp)                                      :: fixed_n_mean, maxocc, sigma
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: fixed_n_residual, fixed_n_weight, &
                                                            preconditioner_count, &
                                                            preconditioner_shift, response_weight
      TYPE(kpoint_env_type), POINTER                     :: kp

      IF (.NOT. local_ot_env(1)%settings%do_ener) RETURN

      CPASSERT(smear%do_smear)
      CPASSERT(ASSOCIATED(para_env_inter_kp))
      SELECT CASE (smear%method)
      CASE (smear_fermi_dirac)
         sigma = smear%electronic_temperature
      CASE (smear_gaussian, smear_mp, smear_mv)
         sigma = smear%smearing_width
      CASE DEFAULT
         CPABORT("K-point Mermin OT does not support the selected smearing method")
      END SELECT
      CPASSERT(sigma > EPSILON(sigma))

      ngroups = 1
      IF (restricted_roks .OR. &
          (nspin_energy == 2 .AND. smearing_separate_spin(smear%fixed_mag_mom))) ngroups = 2
      nmo = SIZE(trial_eigenvalues, 1)
      ALLOCATE (fixed_n_residual(ngroups), fixed_n_weight(ngroups), &
                preconditioner_count(ngroups), preconditioner_shift(ngroups), &
                response_weight(nmo))
      fixed_n_residual(:) = 0.0_dp
      fixed_n_weight(:) = 0.0_dp
      preconditioner_count(:) = 0.0_dp
      preconditioner_shift(:) = 0.0_dp

      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         DO ispin = 1, nspin_energy
            group = MERGE(ispin, 1, ngroups == nspin_energy)
            local_channel = qs_ot_channel_index(MERGE(1, ispin, restricted_roks), &
                                                ikpoint, nspin_ot) - first_channel + 1
            energy_start = 1
            IF (restricted_roks) energy_start = (ispin - 1)*nmo + 1
            CALL get_mo_set(kp%mos(ispin), maxocc=maxocc, nmo=nmo)
            CPASSERT(maxocc > EPSILON(maxocc))
            IF (.NOT. (energy_start + nmo - 1 <= SIZE(local_ot_env(local_channel)%ener_x))) THEN
               CALL cp_abort(__LOCATION__, "OT energy slice exceeds channel storage")
            END IF
            CALL smearing_response_weight( &
               response_weight, trial_occupation(:, ikpoint, ispin), &
               trial_eigenvalues(:, ikpoint, ispin), trial_mu(ispin), sigma, maxocc, nmo, &
               smear%method)
            response_weight(:) = wkp(ikpoint)*response_weight
            DO imo = 1, nmo
               fixed_n_weight(group) = fixed_n_weight(group) + &
                                       response_weight(imo)
               fixed_n_residual(group) = fixed_n_residual(group) + &
                                         response_weight(imo)* &
                                         (local_ot_env(local_channel)%ener_rayleigh(energy_start + imo - 1) - &
                                          trial_eigenvalues(imo, ikpoint, ispin))
            END DO
         END DO
      END DO
      CALL para_env_inter_kp%sum(fixed_n_weight)
      CALL para_env_inter_kp%sum(fixed_n_residual)

      IF (local_ot_env(1)%settings%occupation_preconditioner) THEN
         DO local_kpoint = 1, SIZE(kpoints%kp_env)
            kp => kpoints%kp_env(local_kpoint)%kpoint_env
            ikpoint = kp%nkpoint
            DO ispin = 1, nspin_energy
               group = MERGE(ispin, 1, ngroups == nspin_energy)
               local_channel = qs_ot_channel_index(MERGE(1, ispin, restricted_roks), &
                                                   ikpoint, nspin_ot) - first_channel + 1
               CALL get_mo_set(kp%mos(ispin), nmo=nmo)
               energy_start = 1
               IF (restricted_roks) energy_start = (ispin - 1)*nmo + 1
               fixed_n_mean = 0.0_dp
               IF (ABS(fixed_n_weight(group)) > EPSILON(fixed_n_weight(group))) THEN
                  fixed_n_mean = fixed_n_residual(group)/fixed_n_weight(group)
               END IF
               local_ot_env(local_channel)%ener_preconditioned_gx( &
                  energy_start:energy_start + nmo - 1) = fixed_n_mean - &
                                                      (local_ot_env(local_channel)%ener_rayleigh( &
                                                       energy_start:energy_start + nmo - 1) - &
                                                       trial_eigenvalues(:, ikpoint, ispin))
               preconditioner_shift(group) = preconditioner_shift(group) + &
                                             SUM(local_ot_env(local_channel)%ener_preconditioned_gx( &
                                                 energy_start:energy_start + nmo - 1))
               preconditioner_count(group) = preconditioner_count(group) + REAL(nmo, KIND=dp)
            END DO
         END DO
         CALL para_env_inter_kp%sum(preconditioner_shift)
         CALL para_env_inter_kp%sum(preconditioner_count)
      END IF

      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         DO ispin = 1, nspin_energy
            group = MERGE(ispin, 1, ngroups == nspin_energy)
            local_channel = qs_ot_channel_index(MERGE(1, ispin, restricted_roks), &
                                                ikpoint, nspin_ot) - first_channel + 1
            CALL get_mo_set(kp%mos(ispin), maxocc=maxocc, nmo=nmo)
            energy_start = 1
            IF (restricted_roks) energy_start = (ispin - 1)*nmo + 1
            IF (local_ot_env(local_channel)%settings%occupation_preconditioner .AND. &
                preconditioner_count(group) > 0.0_dp) THEN
               local_ot_env(local_channel)%ener_preconditioned_gx( &
                  energy_start:energy_start + nmo - 1) = &
                  local_ot_env(local_channel)%ener_preconditioned_gx( &
                  energy_start:energy_start + nmo - 1) - &
                  preconditioner_shift(group)/preconditioner_count(group)
            END IF
            CALL smearing_response_weight( &
               response_weight, trial_occupation(:, ikpoint, ispin), &
               trial_eigenvalues(:, ikpoint, ispin), trial_mu(ispin), sigma, maxocc, nmo, &
               smear%method)
            response_weight(:) = wkp(ikpoint)*response_weight
            CALL qs_ot_fixed_n_energy_gradient( &
               local_ot_env(local_channel)%ener_rayleigh(energy_start:energy_start + nmo - 1), &
               trial_eigenvalues(:, ikpoint, ispin), &
               response_weight, fixed_n_weight(group), fixed_n_residual(group), &
               local_ot_env(local_channel)%ener_gx(energy_start:energy_start + nmo - 1))
         END DO
      END DO

      DEALLOCATE (fixed_n_residual, fixed_n_weight, preconditioner_count, preconditioner_shift, &
                  response_weight)

   END SUBROUTINE qs_scf_loop_prepare_ot_kp_energy_gradient

! **************************************************************************************************
!> \brief build a coupled finite-complex rotation/energy preconditioner for K-point Mermin OT
!> \param qs_env ground-state QS environment defining the current density and XC kernel
!> \param kpoints K-point environment
!> \param local_ot_env local spin/K-point OT channels
!> \param first_channel global index of the first local channel
!> \param nspin_ot number of spin channels
!> \param restricted_roks whether two physical spin densities share each orbital channel
!> \param wkp irreducible K-point weights
!> \param para_env_inter_kp communicator between distributed K-point groups
!> \param sab_nl real-space neighbor lists used by the K-point density transform
!> \param fmwork full-matrix workspaces on the global communicator
!> \param rho_ao_kp template AO density matrices for the real-space images
!> \param smear smearing settings
!> \param trial_eigenvalues current auxiliary band energies
!> \param trial_occupation current fixed-N occupations
!> \param trial_mu chemical potential for each spin channel
! **************************************************************************************************
   SUBROUTINE qs_scf_loop_prepare_ot_kp_rotation_response( &
      qs_env, kpoints, local_ot_env, first_channel, nspin_ot, restricted_roks, &
      wkp, para_env_inter_kp, sab_nl, fmwork, rho_ao_kp, smear, &
      trial_eigenvalues, trial_occupation, trial_mu)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_ot_type), DIMENSION(:), POINTER            :: local_ot_env
      INTEGER, INTENT(IN)                                :: first_channel, nspin_ot
      LOGICAL, INTENT(IN)                                :: restricted_roks
      REAL(KIND=dp), DIMENSION(:), POINTER               :: wkp
      TYPE(mp_para_env_type), POINTER                    :: para_env_inter_kp
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(cp_fm_type), DIMENSION(:), POINTER            :: fmwork
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_kp
      TYPE(smear_type), INTENT(IN)                       :: smear
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: trial_eigenvalues, trial_occupation
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: trial_mu

      INTEGER, PARAMETER :: finite_response_max_rotation = 800
      REAL(KIND=dp), PARAMETER :: rotation_trust_rms = 0.25_dp, rotation_trust_spectral = 0.25_dp

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: chc, generator
      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: channel_generator, density_modes
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :)                           :: channel_density_modes
      INTEGER :: energy_spin, energy_start, energy_stop, failure, gradient_secant_failure, group, &
         i, ikpoint, ispin, j, local_channel, local_kpoint, nenergy, ngroups, nlocal_channels, &
         nmo, nrotation, nrotation_groups, nspin_energy, physical_spin, r, rotation_group
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: channel_response_group
      LOGICAL :: accepted_cross_valid, accepted_curvature_valid, exact_hxc_valid, &
         hxc_channel_valid, hxc_valid, projected_update_valid, shadow_pending, solve_valid
      REAL(KIND=dp) :: accepted_cross, accepted_curvature, denominator, hxc_density_norm_sq, &
         hxc_density_norm_sq_channel, hxc_response_work, hxc_response_work_channel, maxocc, &
         response_cross, response_curvature_total, response_scale, shadow_curvature_total, sigma, &
         tmp, unscaled_rotation_norm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:) :: curvature_sum, energy_count, energy_mean, &
         energy_metric_step, energy_shift, energy_weighted_sum, rayleigh_step, response_weight, &
         rotation_count, rotation_norm, rotation_scale, schur_rhs, shadow_energy_mean, &
         shadow_energy_metric_step, shadow_energy_weighted_sum, shadow_rayleigh_step, &
         spin_rotation_gradient, vy
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :) :: channel_response_weight, &
         channel_rotation_gradient, chc_im, chc_re, coupling, dense_im, dense_re, fixed_n_matrix, &
         fixed_n_rhs, fixed_n_solution, generator_im, generator_re, previous_rotation_step, &
         rayleigh_response, rhs, rotation_gradient, rotation_hessian, rotation_step, rotation_y, &
         schur_block, solution, spin_rayleigh_response, spin_rotation_hessian, vz
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: channel_rayleigh_response, &
                                                            channel_rotation_hessian, rotation_z
      REAL(KIND=dp), DIMENSION(2) :: hxc_density_overlap, hxc_density_overlap_channel, &
         hxc_response_overlap, hxc_response_overlap_channel, projected_coefficients, &
         projected_gradient
      REAL(KIND=dp), DIMENSION(2, 2)                     :: exact_hxc_correction, hxc_correction, &
                                                            projected_hessian
      TYPE(cp_fm_type)                                   :: mo_coeff, mo_coeff_im
      TYPE(kpoint_env_type), POINTER                     :: kp

      nlocal_channels = SIZE(local_ot_env)
      DO local_channel = 1, nlocal_channels
         local_ot_env(local_channel)%rotation_response_valid = .FALSE.
         IF (ASSOCIATED(local_ot_env(local_channel)%rot_mat_response_gx)) THEN
            CALL dbcsr_set(local_ot_env(local_channel)%rot_mat_response_gx, 0.0_dp)
         END IF
         IF (ASSOCIATED(local_ot_env(local_channel)%rot_mat_response_gx_im)) THEN
            CALL dbcsr_set(local_ot_env(local_channel)%rot_mat_response_gx_im, 0.0_dp)
         END IF
         IF (ASSOCIATED(local_ot_env(local_channel)%ener_response_gx)) THEN
            local_ot_env(local_channel)%ener_response_gx(:) = 0.0_dp
         END IF
         IF (ASSOCIATED(local_ot_env(local_channel)%matrix_response_gx)) THEN
            CALL dbcsr_set(local_ot_env(local_channel)%matrix_response_gx, 0.0_dp)
         END IF
         IF (ASSOCIATED(local_ot_env(local_channel)%matrix_response_gx_im)) THEN
            CALL dbcsr_set(local_ot_env(local_channel)%matrix_response_gx_im, 0.0_dp)
         END IF
      END DO
      local_ot_env(1)%response_model_curvature = 0.0_dp
      local_ot_env(1)%response_shadow_curvature = 0.0_dp
      local_ot_env(1)%response_hxc_direction_valid = .FALSE.
      IF (.NOT. local_ot_env(1)%settings%occupation_preconditioner .OR. &
          .NOT. local_ot_env(1)%settings%do_rotation .OR. &
          .NOT. local_ot_env(1)%settings%do_ener) RETURN
      ! The dense candidate is accepted through a physical line search. DIIS and Broyden use the
      ! cheaper fixed-N response in their history residuals, but have no comparable accepted-step
      ! model and therefore must not pay for an unused finite-response construction.
      IF (local_ot_env(1)%settings%ot_method /= "CG" .AND. &
          local_ot_env(1)%settings%ot_method /= "LBFG") RETURN
      ! ROKS has one orbital generator but two physical spin-density and fixed-N energy blocks.
      ! Keep those blocks separate until their response metrics have been accumulated.
      IF (.NOT. ot_mermin_response_preparation_needed( &
          local_ot_env(1)%delta, local_ot_env(1)%response_candidate_directions, &
          local_ot_env(1)%response_shadow_good_samples, &
          local_ot_env(1)%response_candidate_good_samples, &
          local_ot_env(1)%response_candidate_cooldown, &
          local_ot_env(1)%response_shadow_pending)) RETURN
      CPASSERT(smear%do_smear)
      CPASSERT(ASSOCIATED(para_env_inter_kp))
      SELECT CASE (smear%method)
      CASE (smear_fermi_dirac)
         sigma = smear%electronic_temperature
      CASE (smear_gaussian, smear_mp, smear_mv)
         sigma = smear%smearing_width
      CASE DEFAULT
         RETURN
      END SELECT
      CPASSERT(sigma > EPSILON(sigma))

      nmo = SIZE(trial_eigenvalues, 1)
      nspin_energy = SIZE(trial_eigenvalues, 3)
      nenergy = SIZE(local_ot_env(1)%ener_x)
      CPASSERT(SIZE(trial_occupation, 1) == nmo)
      CPASSERT(SIZE(trial_occupation, 3) == nspin_energy)
      CPASSERT(nenergy == nmo*nspin_energy/nspin_ot)
      nrotation = nmo*(nmo - 1)
      IF (nrotation <= 0 .OR. nrotation > finite_response_max_rotation) RETURN
      DO local_channel = 1, nlocal_channels
         CPASSERT(local_ot_env(local_channel)%has_complex_kpoint_state)
         CPASSERT(SIZE(local_ot_env(local_channel)%ener_x) == nenergy)
         CPASSERT(ASSOCIATED(local_ot_env(local_channel)%rot_mat_response_gx))
         CPASSERT(ASSOCIATED(local_ot_env(local_channel)%rot_mat_response_gx_im))
         CPASSERT(ASSOCIATED(local_ot_env(local_channel)%ener_response_gx))
      END DO

      ngroups = 1
      IF (restricted_roks) THEN
         ngroups = nspin_energy
      ELSE IF (nspin_ot == 2 .AND. smearing_separate_spin(smear%fixed_mag_mom)) THEN
         ngroups = 2
      END IF
      nrotation_groups = ngroups
      IF (restricted_roks) nrotation_groups = 1
      shadow_pending = local_ot_env(1)%response_shadow_pending
      ALLOCATE (coupling(nrotation, ngroups), curvature_sum(ngroups), energy_count(ngroups), &
                energy_mean(ngroups), energy_metric_step(nenergy), energy_shift(ngroups), &
                energy_weighted_sum(ngroups), rayleigh_step(nenergy), response_weight(nmo), &
                rotation_count(nrotation_groups), rotation_norm(nrotation_groups), &
                rotation_scale(nrotation_groups), schur_rhs(nrotation), &
                shadow_energy_mean(ngroups), shadow_energy_metric_step(nenergy), &
                shadow_energy_weighted_sum(ngroups), shadow_rayleigh_step(nenergy), &
                vy(ngroups), vz(ngroups, ngroups), rayleigh_response(nenergy, nrotation), &
                rhs(nrotation, ngroups + 1), rotation_gradient(nrotation, 1), &
                rotation_hessian(nrotation, nrotation), &
                spin_rotation_gradient(nrotation), &
                spin_rayleigh_response(nmo, nrotation), &
                spin_rotation_hessian(nrotation, nrotation), &
                previous_rotation_step(nrotation, nlocal_channels), &
                rotation_step(nrotation, nlocal_channels), &
                rotation_y(nrotation, nlocal_channels), rotation_z(nrotation, nlocal_channels, ngroups), &
                schur_block(nrotation, nrotation), solution(nrotation, ngroups + 1), &
                fixed_n_matrix(ngroups, ngroups), fixed_n_rhs(ngroups, 1), &
                fixed_n_solution(ngroups, 1), &
                channel_rayleigh_response(nenergy, nrotation, nlocal_channels), &
                channel_rotation_hessian(nrotation, nrotation, nlocal_channels), &
                channel_rotation_gradient(nrotation, nlocal_channels), &
                channel_response_weight(nenergy, nlocal_channels), &
                channel_response_group(nenergy, nlocal_channels), &
                channel_generator(nmo, nmo, nlocal_channels), density_modes(nmo, nmo, 2))
      ALLOCATE (channel_density_modes(nmo, nmo, 2, nlocal_channels))
      curvature_sum(:) = 0.0_dp
      vy(:) = 0.0_dp
      vz(:, :) = 0.0_dp
      rotation_y(:, :) = 0.0_dp
      rotation_z(:, :, :) = 0.0_dp
      previous_rotation_step(:, :) = 0.0_dp
      channel_rayleigh_response(:, :, :) = 0.0_dp
      channel_rotation_hessian(:, :, :) = 0.0_dp
      channel_rotation_gradient(:, :) = 0.0_dp
      channel_response_weight(:, :) = 0.0_dp
      channel_response_group(:, :) = 0
      channel_generator(:, :, :) = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
      channel_density_modes(:, :, :, :) = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
      failure = 0
      response_cross = 0.0_dp

      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         DO ispin = 1, nspin_ot
            group = MERGE(ispin, 1, ngroups == nspin_ot)
            local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
            CALL qs_scf_loop_ot_matrix_to_dense( &
               local_ot_env(local_channel)%rot_mat_x, local_ot_env(local_channel), generator_re)
            CALL qs_scf_loop_ot_matrix_to_dense( &
               local_ot_env(local_channel)%rot_mat_x_im, local_ot_env(local_channel), generator_im)
            ALLOCATE (generator(nmo, nmo))
            generator(:, :) = CMPLX(generator_re, generator_im, KIND=dp)
            channel_generator(:, :, local_channel) = generator
            rotation_gradient(:, 1) = 0.0_dp
            rotation_hessian(:, :) = 0.0_dp
            rayleigh_response(:, :) = 0.0_dp

            IF (restricted_roks) THEN
               IF (.NOT. (ASSOCIATED(kp%ot_hmat) .AND. SIZE(kp%ot_hmat, 2) >= nspin_energy)) THEN
                  CALL cp_abort(__LOCATION__, "Missing OT Hamiltonian spin cache")
               END IF
               CALL cp_fm_create(mo_coeff, kp%mos(1)%cmo_coeff%matrix_struct)
               CALL cp_fm_create(mo_coeff_im, kp%mos(1)%cmo_coeff%matrix_struct)
               CALL cp_cfm_to_fm(kp%mos(1)%cmo_coeff, mo_coeff, mo_coeff_im)
               DO energy_spin = 1, nspin_energy
                  energy_start = (energy_spin - 1)*nmo + 1
                  energy_stop = energy_start + nmo - 1
                  group = energy_spin
                  CALL get_mo_set(kp%mos(energy_spin), maxocc=maxocc)
                  CPASSERT(maxocc > EPSILON(maxocc))
                  CALL smearing_response_weight( &
                     response_weight, trial_occupation(:, ikpoint, energy_spin), &
                     trial_eigenvalues(:, ikpoint, energy_spin), trial_mu(energy_spin), &
                     sigma, maxocc, nmo, smear%method)
                  response_weight(:) = wkp(ikpoint)*response_weight
                  curvature_sum(group) = curvature_sum(group) + SUM(response_weight)
                  channel_response_weight(energy_start:energy_stop, local_channel) = response_weight
                  channel_response_group(energy_start:energy_stop, local_channel) = group

                  ALLOCATE (chc(nmo, nmo))
                  CALL qs_scf_kp_project_hamiltonian( &
                     mo_coeff, mo_coeff_im, kp%ot_hmat(1, energy_spin), &
                     kp%ot_hmat(2, energy_spin), chc)
                  CALL qs_ot_finite_rotation_response( &
                     chc, generator, trial_occupation(:, ikpoint, energy_spin), wkp(ikpoint), &
                     spin_rotation_gradient, spin_rotation_hessian, spin_rayleigh_response)
                  rotation_gradient(:, 1) = rotation_gradient(:, 1) + spin_rotation_gradient
                  rotation_hessian(:, :) = rotation_hessian + spin_rotation_hessian
                  rayleigh_response(energy_start:energy_stop, :) = spin_rayleigh_response
                  DEALLOCATE (chc)
               END DO
               CALL cp_fm_release(mo_coeff)
               CALL cp_fm_release(mo_coeff_im)
            ELSE
               CALL get_mo_set(kp%mos(ispin), maxocc=maxocc)
               CPASSERT(maxocc > EPSILON(maxocc))
               CALL smearing_response_weight( &
                  response_weight, trial_occupation(:, ikpoint, ispin), &
                  trial_eigenvalues(:, ikpoint, ispin), trial_mu(ispin), sigma, maxocc, nmo, &
                  smear%method)
               response_weight(:) = wkp(ikpoint)*response_weight
               curvature_sum(group) = curvature_sum(group) + SUM(response_weight)
               channel_response_weight(:, local_channel) = response_weight
               channel_response_group(:, local_channel) = group
               CALL qs_scf_loop_ot_matrix_to_dense( &
                  local_ot_env(local_channel)%rot_mat_chc, local_ot_env(local_channel), chc_re)
               CALL qs_scf_loop_ot_matrix_to_dense( &
                  local_ot_env(local_channel)%rot_mat_chc_im, local_ot_env(local_channel), chc_im)
               ALLOCATE (chc(nmo, nmo))
               chc(:, :) = CMPLX(chc_re, chc_im, KIND=dp)
               CALL qs_ot_finite_rotation_response( &
                  chc, generator, trial_occupation(:, ikpoint, ispin), wkp(ikpoint), &
                  rotation_gradient(:, 1), rotation_hessian, rayleigh_response)
               DEALLOCATE (chc, chc_im, chc_re)
            END IF
            channel_rotation_gradient(:, local_channel) = rotation_gradient(:, 1)
            channel_rotation_hessian(:, :, local_channel) = rotation_hessian
            CALL qs_ot_fixed_n_multigroup_schur_block( &
               rotation_hessian, rayleigh_response, channel_response_weight(:, local_channel), &
               channel_response_group(:, local_channel), rotation_gradient(:, 1), &
               local_ot_env(local_channel)%ener_gx, schur_block, coupling, schur_rhs)
            rhs(:, 1) = schur_rhs
            DO group = 1, ngroups
               rhs(:, group + 1) = coupling(:, group)
            END DO
            CALL qs_ot_symmetric_abs_solve( &
               schur_block, rhs, solution, solve_valid, relative_floor=1.0E-4_dp)
            IF (solve_valid) THEN
               rotation_y(:, local_channel) = solution(:, 1)
               DO group = 1, ngroups
                  rotation_z(:, local_channel, group) = solution(:, group + 1)
               END DO
               channel_rayleigh_response(:, :, local_channel) = rayleigh_response
               DO group = 1, ngroups
                  vy(group) = vy(group) + DOT_PRODUCT(coupling(:, group), solution(:, 1))
                  DO j = 1, ngroups
                     vz(group, j) = vz(group, j) + &
                                    DOT_PRODUCT(coupling(:, group), solution(:, j + 1))
                  END DO
               END DO
            ELSE
               failure = 1
            END IF
            IF (shadow_pending .AND. local_ot_env(local_channel)%use_dx) THEN
               CALL qs_scf_loop_ot_matrix_to_dense( &
                  local_ot_env(local_channel)%rot_mat_dx, local_ot_env(local_channel), dense_re)
               CALL qs_scf_loop_ot_matrix_to_dense( &
                  local_ot_env(local_channel)%rot_mat_dx_im, local_ot_env(local_channel), dense_im)
               r = 0
               DO i = 1, nmo - 1
                  DO j = i + 1, nmo
                     r = r + 1
                     previous_rotation_step(r, local_channel) = dense_re(i, j)
                     r = r + 1
                     previous_rotation_step(r, local_channel) = dense_im(i, j)
                  END DO
               END DO
               CPASSERT(r == nrotation)
               DEALLOCATE (dense_im, dense_re)
            END IF
            DEALLOCATE (generator, generator_im, generator_re)
         END DO
      END DO

      CALL para_env_inter_kp%sum(curvature_sum)
      CALL para_env_inter_kp%sum(vy)
      CALL para_env_inter_kp%sum(vz)
      CALL para_env_inter_kp%sum(failure)
      IF (failure /= 0) THEN
         DEALLOCATE (coupling, curvature_sum, energy_count, energy_mean, energy_metric_step, &
                     energy_shift, energy_weighted_sum, rayleigh_step, response_weight, &
                     shadow_energy_mean, &
                     shadow_energy_metric_step, shadow_energy_weighted_sum, shadow_rayleigh_step, &
                     rotation_count, rotation_norm, rotation_scale, schur_rhs, vy, vz, &
                     rayleigh_response, rhs, rotation_gradient, rotation_hessian, &
                     spin_rotation_gradient, spin_rotation_hessian, spin_rayleigh_response, &
                     previous_rotation_step, rotation_step, &
                     rotation_y, rotation_z, schur_block, solution, channel_rayleigh_response, &
                     channel_rotation_hessian, channel_rotation_gradient, channel_response_weight, &
                     channel_density_modes, channel_response_group, channel_generator, &
                     fixed_n_matrix, fixed_n_rhs, &
                     fixed_n_solution, &
                     density_modes)
         RETURN
      END IF

      fixed_n_matrix(:, :) = 0.5_dp*(vz + TRANSPOSE(vz))
      DO group = 1, ngroups
         fixed_n_matrix(group, group) = fixed_n_matrix(group, group) + curvature_sum(group)
      END DO
      fixed_n_rhs(:, 1) = vy
      fixed_n_solution(:, 1) = 0.0_dp
      solve_valid = .FALSE.
      IF (ngroups == 1) THEN
         denominator = fixed_n_matrix(1, 1)
         solve_valid = ABS(denominator) > EPSILON(denominator)
         IF (solve_valid) fixed_n_solution(1, 1) = fixed_n_rhs(1, 1)/denominator
      ELSE IF (ngroups == 2) THEN
         denominator = fixed_n_matrix(1, 1)*fixed_n_matrix(2, 2) - &
                       fixed_n_matrix(1, 2)*fixed_n_matrix(2, 1)
         solve_valid = ABS(denominator) > EPSILON(denominator)* &
                       MAX(1.0_dp, MAXVAL(ABS(fixed_n_matrix))**2)
         IF (solve_valid) THEN
            fixed_n_solution(1, 1) = (fixed_n_matrix(2, 2)*fixed_n_rhs(1, 1) - &
                                      fixed_n_matrix(1, 2)*fixed_n_rhs(2, 1))/denominator
            fixed_n_solution(2, 1) = (fixed_n_matrix(1, 1)*fixed_n_rhs(2, 1) - &
                                      fixed_n_matrix(2, 1)*fixed_n_rhs(1, 1))/denominator
         END IF
      END IF
      IF (.NOT. solve_valid .OR. .NOT. ALL(fixed_n_solution == fixed_n_solution)) THEN
         DEALLOCATE (coupling, curvature_sum, energy_count, energy_mean, energy_metric_step, &
                     energy_shift, energy_weighted_sum, rayleigh_step, response_weight, &
                     shadow_energy_mean, shadow_energy_metric_step, shadow_energy_weighted_sum, &
                     shadow_rayleigh_step, rotation_count, rotation_norm, rotation_scale, &
                     schur_rhs, vy, vz, rayleigh_response, rhs, rotation_gradient, rotation_hessian, &
                     spin_rotation_gradient, spin_rotation_hessian, spin_rayleigh_response, &
                     previous_rotation_step, rotation_step, rotation_y, rotation_z, schur_block, &
                     solution, channel_rayleigh_response, channel_rotation_hessian, &
                     channel_rotation_gradient, channel_response_weight, channel_response_group, &
                     channel_generator, fixed_n_matrix, fixed_n_rhs, fixed_n_solution, density_modes)
         RETURN
      END IF

      rotation_norm(:) = 0.0_dp
      rotation_count(:) = 0.0_dp
      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         DO ispin = 1, nspin_ot
            rotation_group = MERGE(ispin, 1, nrotation_groups == nspin_ot)
            local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
            rotation_step(:, local_channel) = rotation_y(:, local_channel)
            DO group = 1, ngroups
               rotation_step(:, local_channel) = rotation_step(:, local_channel) - &
                                                 rotation_z(:, local_channel, group)* &
                                                 fixed_n_solution(group, 1)
            END DO
            rotation_norm(rotation_group) = rotation_norm(rotation_group) + &
                                            DOT_PRODUCT(rotation_step(:, local_channel), &
                                                        rotation_step(:, local_channel))
            rotation_count(rotation_group) = rotation_count(rotation_group) + REAL(nrotation, KIND=dp)
         END DO
      END DO
      CALL para_env_inter_kp%sum(rotation_norm)
      CALL para_env_inter_kp%sum(rotation_count)
      rotation_scale(:) = 1.0_dp
      DO group = 1, nrotation_groups
         IF (rotation_norm(group) > EPSILON(rotation_norm(group))) THEN
            rotation_scale(group) = MIN( &
                                    1.0_dp, rotation_trust_rms*SQRT(rotation_count(group)/rotation_norm(group)))
         END IF
      END DO

      energy_shift(:) = 0.0_dp
      energy_count(:) = 0.0_dp
      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         DO ispin = 1, nspin_ot
            rotation_group = MERGE(ispin, 1, nrotation_groups == nspin_ot)
            local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
            rotation_step(:, local_channel) = &
               rotation_scale(rotation_group)*rotation_step(:, local_channel)
            local_ot_env(local_channel)%ener_response_gx(:) = &
               local_ot_env(local_channel)%ener_preconditioned_gx + &
               MATMUL(channel_rayleigh_response(:, :, local_channel), &
                      rotation_step(:, local_channel))
            DO i = 1, nenergy
               group = channel_response_group(i, local_channel)
               energy_shift(group) = energy_shift(group) + &
                                     local_ot_env(local_channel)%ener_response_gx(i)
               energy_count(group) = energy_count(group) + 1.0_dp
            END DO

            ALLOCATE (dense_re(nmo, nmo), dense_im(nmo, nmo))
            dense_re(:, :) = 0.0_dp
            dense_im(:, :) = 0.0_dp
            r = 0
            DO i = 1, nmo - 1
               DO j = i + 1, nmo
                  r = r + 1
                  dense_re(i, j) = rotation_step(r, local_channel)
                  dense_re(j, i) = -rotation_step(r, local_channel)
                  r = r + 1
                  dense_im(i, j) = rotation_step(r, local_channel)
                  dense_im(j, i) = rotation_step(r, local_channel)
               END DO
            END DO
            CPASSERT(r == nrotation)
            CALL qs_scf_loop_ot_dense_to_matrix( &
               dense_re, local_ot_env(local_channel), &
               local_ot_env(local_channel)%rot_mat_response_gx)
            CALL qs_scf_loop_ot_dense_to_matrix( &
               dense_im, local_ot_env(local_channel), &
               local_ot_env(local_channel)%rot_mat_response_gx_im)
            local_ot_env(local_channel)%rotation_response_valid = .TRUE.
            DEALLOCATE (dense_im, dense_re)
         END DO
      END DO
      CALL para_env_inter_kp%sum(energy_shift)
      CALL para_env_inter_kp%sum(energy_count)
      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         DO ispin = 1, nspin_ot
            local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
            DO i = 1, nenergy
               group = channel_response_group(i, local_channel)
               IF (energy_count(group) > 0.0_dp) THEN
                  local_ot_env(local_channel)%ener_response_gx(i) = &
                     local_ot_env(local_channel)%ener_response_gx(i) - &
                     energy_shift(group)/energy_count(group)
               END IF
            END DO
         END DO
      END DO

      ! The accepted gradient difference supplies the missing total cross curvature between the
      ! finite rotation/energy candidate and the preceding accepted product direction.  Keep the
      ! dedicated endpoint history separate from CG's preconditioned-gradient history.
      accepted_cross = 0.0_dp
      accepted_cross_valid = .FALSE.
      gradient_secant_failure = 0
      IF (shadow_pending .AND. ABS(local_ot_env(1)%ds_min) > SQRT(EPSILON(1.0_dp))) THEN
         DO local_kpoint = 1, SIZE(kpoints%kp_env)
            kp => kpoints%kp_env(local_kpoint)%kpoint_env
            ikpoint = kp%nkpoint
            DO ispin = 1, nspin_ot
               local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
               IF (local_ot_env(local_channel)%mermin_gradient_ref_valid .AND. &
                   ASSOCIATED(local_ot_env(local_channel)%rot_mat_mermin_g0) .AND. &
                   ASSOCIATED(local_ot_env(local_channel)%rot_mat_mermin_g0_im) .AND. &
                   ALLOCATED(local_ot_env(local_channel)%ener_mermin_g0)) THEN
                  CALL dbcsr_dot(local_ot_env(local_channel)%rot_mat_gx, &
                                 local_ot_env(local_channel)%rot_mat_response_gx, tmp)
                  accepted_cross = accepted_cross + 0.5_dp*tmp
                  CALL dbcsr_dot(local_ot_env(local_channel)%rot_mat_mermin_g0, &
                                 local_ot_env(local_channel)%rot_mat_response_gx, tmp)
                  accepted_cross = accepted_cross - 0.5_dp*tmp
                  CALL dbcsr_dot(local_ot_env(local_channel)%rot_mat_gx_im, &
                                 local_ot_env(local_channel)%rot_mat_response_gx_im, tmp)
                  accepted_cross = accepted_cross + 0.5_dp*tmp
                  CALL dbcsr_dot(local_ot_env(local_channel)%rot_mat_mermin_g0_im, &
                                 local_ot_env(local_channel)%rot_mat_response_gx_im, tmp)
                  accepted_cross = accepted_cross - 0.5_dp*tmp
                  accepted_cross = accepted_cross + &
                                   DOT_PRODUCT( &
                                   local_ot_env(local_channel)%ener_gx - &
                                   local_ot_env(local_channel)%ener_mermin_g0, &
                                   local_ot_env(local_channel)%ener_response_gx)
               ELSE
                  gradient_secant_failure = 1
               END IF
            END DO
         END DO
         CALL para_env_inter_kp%sum(accepted_cross)
         CALL para_env_inter_kp%sum(gradient_secant_failure)
         IF (gradient_secant_failure == 0) THEN
            accepted_cross = accepted_cross/local_ot_env(1)%ds_min
            accepted_cross_valid = ieee_is_finite(accepted_cross)
         END IF
      END IF
      ! Evaluate the signed finite response in the same fixed-N tangent used to build the Schur
      ! step. This is a prediction only; the minimizer calibrates it against accepted Mermin drops
      ! before the candidate can be reused.
      energy_weighted_sum(:) = 0.0_dp
      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         DO ispin = 1, nspin_ot
            local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
            DO i = 1, nenergy
               group = channel_response_group(i, local_channel)
               energy_weighted_sum(group) = energy_weighted_sum(group) + &
                                            channel_response_weight(i, local_channel)* &
                                            local_ot_env(local_channel)%ener_response_gx(i)
            END DO
         END DO
      END DO
      CALL para_env_inter_kp%sum(energy_weighted_sum)
      energy_mean(:) = 0.0_dp
      DO group = 1, ngroups
         IF (ABS(curvature_sum(group)) > EPSILON(curvature_sum(group))) THEN
            energy_mean(group) = energy_weighted_sum(group)/curvature_sum(group)
         END IF
      END DO

      response_curvature_total = 0.0_dp
      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         DO ispin = 1, nspin_ot
            local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
            DO i = 1, nenergy
               group = channel_response_group(i, local_channel)
               energy_metric_step(i) = channel_response_weight(i, local_channel)* &
                                       (local_ot_env(local_channel)%ener_response_gx(i) - &
                                        energy_mean(group))
            END DO
            rayleigh_step(:) = MATMUL(channel_rayleigh_response(:, :, local_channel), &
                                      rotation_step(:, local_channel))
            response_curvature_total = response_curvature_total + &
                                       DOT_PRODUCT(rotation_step(:, local_channel), &
                                                   MATMUL(channel_rotation_hessian(:, :, local_channel), &
                                                          rotation_step(:, local_channel))) - &
                                       2.0_dp*DOT_PRODUCT(rayleigh_step, energy_metric_step) + &
                                       DOT_PRODUCT(local_ot_env(local_channel)%ener_response_gx, energy_metric_step)
         END DO
      END DO
      CALL para_env_inter_kp%sum(response_curvature_total)
      local_ot_env(1)%response_model_curvature = response_curvature_total

      IF (shadow_pending) THEN
         shadow_energy_weighted_sum(:) = 0.0_dp
         DO local_kpoint = 1, SIZE(kpoints%kp_env)
            kp => kpoints%kp_env(local_kpoint)%kpoint_env
            ikpoint = kp%nkpoint
            DO ispin = 1, nspin_ot
               local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
               DO i = 1, nenergy
                  group = channel_response_group(i, local_channel)
                  shadow_energy_weighted_sum(group) = shadow_energy_weighted_sum(group) + &
                                                      channel_response_weight(i, local_channel)* &
                                                      local_ot_env(local_channel)%ener_dx(i)
               END DO
            END DO
         END DO
         CALL para_env_inter_kp%sum(shadow_energy_weighted_sum)
         shadow_energy_mean(:) = 0.0_dp
         DO group = 1, ngroups
            IF (ABS(curvature_sum(group)) > EPSILON(curvature_sum(group))) THEN
               shadow_energy_mean(group) = shadow_energy_weighted_sum(group)/curvature_sum(group)
            END IF
         END DO

         shadow_curvature_total = 0.0_dp
         projected_gradient(:) = 0.0_dp
         DO local_kpoint = 1, SIZE(kpoints%kp_env)
            kp => kpoints%kp_env(local_kpoint)%kpoint_env
            ikpoint = kp%nkpoint
            DO ispin = 1, nspin_ot
               local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
               DO i = 1, nenergy
                  group = channel_response_group(i, local_channel)
                  energy_metric_step(i) = channel_response_weight(i, local_channel)* &
                                          (local_ot_env(local_channel)%ener_response_gx(i) - &
                                           energy_mean(group))
                  shadow_energy_metric_step(i) = channel_response_weight(i, local_channel)* &
                                                 (local_ot_env(local_channel)%ener_dx(i) - &
                                                  shadow_energy_mean(group))
               END DO
               rayleigh_step(:) = MATMUL(channel_rayleigh_response(:, :, local_channel), &
                                         rotation_step(:, local_channel))
               shadow_rayleigh_step(:) = MATMUL( &
                                         channel_rayleigh_response(:, :, local_channel), &
                                         previous_rotation_step(:, local_channel))
               shadow_curvature_total = shadow_curvature_total + &
                                        DOT_PRODUCT(previous_rotation_step(:, local_channel), &
                                                    MATMUL(channel_rotation_hessian(:, :, local_channel), &
                                                           previous_rotation_step(:, local_channel))) - &
                                        2.0_dp*DOT_PRODUCT(shadow_rayleigh_step, &
                                                           shadow_energy_metric_step) + &
                                        DOT_PRODUCT(local_ot_env(local_channel)%ener_dx, &
                                                    shadow_energy_metric_step)
               response_cross = response_cross + &
                                DOT_PRODUCT(rotation_step(:, local_channel), &
                                            MATMUL(channel_rotation_hessian(:, :, local_channel), &
                                                   previous_rotation_step(:, local_channel))) - &
                                DOT_PRODUCT(rayleigh_step, shadow_energy_metric_step) - &
                                DOT_PRODUCT(shadow_rayleigh_step, energy_metric_step) + &
                                0.5_dp*( &
                                DOT_PRODUCT(local_ot_env(local_channel)%ener_response_gx, &
                                            shadow_energy_metric_step) + &
                                DOT_PRODUCT(local_ot_env(local_channel)%ener_dx, energy_metric_step))
               projected_gradient(1) = projected_gradient(1) + &
                                       DOT_PRODUCT(channel_rotation_gradient(:, local_channel), &
                                                   rotation_step(:, local_channel)) + &
                                       DOT_PRODUCT(local_ot_env(local_channel)%ener_gx, &
                                                   local_ot_env(local_channel)%ener_response_gx)
               CALL dbcsr_dot(local_ot_env(local_channel)%matrix_gx, &
                              local_ot_env(local_channel)%matrix_dx, tmp)
               projected_gradient(2) = projected_gradient(2) + tmp
               CALL dbcsr_dot(local_ot_env(local_channel)%matrix_gx_im, &
                              local_ot_env(local_channel)%matrix_dx_im, tmp)
               projected_gradient(2) = projected_gradient(2) + tmp
               projected_gradient(2) = projected_gradient(2) + &
                                       DOT_PRODUCT(channel_rotation_gradient(:, local_channel), &
                                                   previous_rotation_step(:, local_channel)) + &
                                       DOT_PRODUCT(local_ot_env(local_channel)%ener_gx, &
                                                   local_ot_env(local_channel)%ener_dx)
            END DO
         END DO
         CALL para_env_inter_kp%sum(shadow_curvature_total)
         CALL para_env_inter_kp%sum(response_cross)
         CALL para_env_inter_kp%sum(projected_gradient)
         local_ot_env(1)%response_shadow_curvature = shadow_curvature_total
      END IF

      ! The frozen-H finite response above omits the self-consistent Hxc density response. Project
      ! the most recent accepted physical density/Hamiltonian secant onto both the candidate and
      ! conventional accepted directions. All spin/K-point overlaps are accumulated before the
      ! minimum-Frobenius secant is formed: this is the direct-sum spin response, including the Hxc
      ! cross-spin coupling, and not a sum of independently fitted spin Hessians. The resulting
      ! sign-aware rank-two response is calibrated against accepted Mermin drops before it can replace
      ! the conventional search direction.
      hxc_density_norm_sq = 0.0_dp
      hxc_response_work = 0.0_dp
      hxc_density_overlap(:) = 0.0_dp
      hxc_response_overlap(:) = 0.0_dp
      failure = 0
      DO local_kpoint = 1, SIZE(kpoints%kp_env)
         kp => kpoints%kp_env(local_kpoint)%kpoint_env
         ikpoint = kp%nkpoint
         CPASSERT(ASSOCIATED(kp%ot_smat))
         CPASSERT(SIZE(kp%ot_smat) >= 2)
         DO ispin = 1, nspin_ot
            local_channel = qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
            DO energy_spin = 1, MERGE(nspin_energy, 1, restricted_roks)
               physical_spin = MERGE(energy_spin, ispin, restricted_roks)
               energy_start = MERGE((energy_spin - 1)*nmo + 1, 1, restricted_roks)
               energy_stop = energy_start + nmo - 1
               group = channel_response_group(energy_start, local_channel)
               energy_metric_step(energy_start:energy_stop) = &
                  -channel_response_weight(energy_start:energy_stop, local_channel)* &
                  (local_ot_env(local_channel)%ener_response_gx(energy_start:energy_stop) - &
                   energy_mean(group))
               CALL qs_ot_density_tangent( &
                  channel_generator(:, :, local_channel), &
                  trial_occupation(:, ikpoint, physical_spin), wkp(ikpoint), &
                  rotation_step(:, local_channel), &
                  energy_metric_step(energy_start:energy_stop), density_modes(:, :, 1))
               IF (.NOT. restricted_roks) THEN
                  channel_density_modes(:, :, 1, local_channel) = density_modes(:, :, 1)
               END IF
               density_modes(:, :, 2) = CMPLX(0.0_dp, 0.0_dp, KIND=dp)
               IF (shadow_pending) THEN
                  energy_metric_step(energy_start:energy_stop) = &
                     -channel_response_weight(energy_start:energy_stop, local_channel)* &
                     (local_ot_env(local_channel)%ener_dx(energy_start:energy_stop) - &
                      shadow_energy_mean(group))
                  CALL qs_ot_density_tangent( &
                     channel_generator(:, :, local_channel), &
                     trial_occupation(:, ikpoint, physical_spin), wkp(ikpoint), &
                     previous_rotation_step(:, local_channel), &
                     energy_metric_step(energy_start:energy_stop), density_modes(:, :, 2))
                  IF (.NOT. restricted_roks) THEN
                     channel_density_modes(:, :, 2, local_channel) = density_modes(:, :, 2)
                  END IF
               END IF
               CALL qs_scf_kp_physical_secant_overlaps( &
                  local_ot_env(local_channel)%mermin_physical(energy_spin), &
                  kp%ot_smat(1), kp%ot_smat(2), density_modes, wkp(ikpoint), &
                  hxc_density_norm_sq_channel, hxc_response_work_channel, &
                  hxc_density_overlap_channel, hxc_response_overlap_channel, hxc_channel_valid)
               IF (hxc_channel_valid) THEN
                  hxc_density_norm_sq = hxc_density_norm_sq + hxc_density_norm_sq_channel
                  hxc_response_work = hxc_response_work + hxc_response_work_channel
                  hxc_density_overlap(:) = hxc_density_overlap + hxc_density_overlap_channel
                  hxc_response_overlap(:) = hxc_response_overlap + hxc_response_overlap_channel
               ELSE
                  failure = 1
               END IF
            END DO
         END DO
      END DO
      exact_hxc_correction(:, :) = 0.0_dp
      exact_hxc_valid = .FALSE.
      IF (local_ot_env(1)%settings%ot_method == "CG" .AND. .NOT. restricted_roks) THEN
         CALL qs_scf_kp_exact_hxc_projected( &
            qs_env, kpoints, local_ot_env, first_channel, nspin_ot, wkp, para_env_inter_kp, &
            sab_nl, fmwork, rho_ao_kp, channel_density_modes, MERGE(2, 1, shadow_pending), &
            exact_hxc_correction, exact_hxc_valid)
      END IF
      CALL para_env_inter_kp%sum(failure)
      CALL para_env_inter_kp%sum(hxc_density_norm_sq)
      CALL para_env_inter_kp%sum(hxc_response_work)
      CALL para_env_inter_kp%sum(hxc_density_overlap)
      CALL para_env_inter_kp%sum(hxc_response_overlap)
      hxc_correction(:, :) = 0.0_dp
      hxc_valid = .FALSE.
      IF (failure == 0) THEN
         IF (shadow_pending .AND. &
             ABS(local_ot_env(1)%ds_min) > SQRT(EPSILON(1.0_dp))) THEN
            CALL qs_ot_density_secant_projected_hessian( &
               hxc_density_norm_sq, hxc_response_work, hxc_density_overlap, &
               hxc_response_overlap, hxc_correction, hxc_valid, &
               secant_mode=2, secant_position=local_ot_env(1)%ds_min)
         ELSE
            CALL qs_ot_density_secant_projected_hessian( &
               hxc_density_norm_sq, hxc_response_work, hxc_density_overlap, &
               hxc_response_overlap, hxc_correction, hxc_valid)
         END IF
      END IF
      IF (exact_hxc_valid) THEN
         hxc_correction(:, :) = exact_hxc_correction
         hxc_valid = .TRUE.
      END IF
      IF (hxc_valid) THEN
         local_ot_env(1)%response_model_curvature = &
            local_ot_env(1)%response_model_curvature + hxc_correction(1, 1)
         IF (shadow_pending) THEN
            local_ot_env(1)%response_shadow_curvature = &
               local_ot_env(1)%response_shadow_curvature + hxc_correction(2, 2)
         END IF
         IF (shadow_pending) THEN
            CALL ot_mermin_secant_curvature( &
               local_ot_env(1)%response_reference_energy, local_ot_env(1)%etotal, &
               local_ot_env(1)%response_predicted_slope, local_ot_env(1)%ds_min, &
               accepted_curvature, accepted_curvature_valid)
            projected_hessian(1, 1) = response_curvature_total
            projected_hessian(1, 2) = response_cross
            projected_hessian(2, 1) = response_cross
            projected_hessian(2, 2) = shadow_curvature_total
            IF (accepted_cross_valid) THEN
               projected_hessian(1, 2) = accepted_cross - hxc_correction(1, 2)
               projected_hessian(2, 1) = projected_hessian(1, 2)
            END IF
            IF (accepted_curvature_valid) THEN
               projected_hessian(2, 2) = accepted_curvature - hxc_correction(2, 2)
               local_ot_env(1)%response_shadow_curvature = accepted_curvature
            END IF
            CALL qs_ot_projected_response_update( &
               projected_hessian, hxc_correction, projected_coefficients, projected_update_valid, &
               projected_gradient=projected_gradient)
            IF (projected_update_valid) THEN
               rotation_norm(:) = 0.0_dp
               rotation_count(:) = 0.0_dp
               DO local_kpoint = 1, SIZE(kpoints%kp_env)
                  kp => kpoints%kp_env(local_kpoint)%kpoint_env
                  ikpoint = kp%nkpoint
                  DO ispin = 1, nspin_ot
                     rotation_group = MERGE(ispin, 1, nrotation_groups == nspin_ot)
                     local_channel = &
                        qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
                     rotation_step(:, local_channel) = &
                        projected_coefficients(1)*rotation_step(:, local_channel) + &
                        projected_coefficients(2)*previous_rotation_step(:, local_channel)
                     local_ot_env(local_channel)%ener_response_gx(:) = &
                        projected_coefficients(1)* &
                        local_ot_env(local_channel)%ener_response_gx + &
                        projected_coefficients(2)*local_ot_env(local_channel)%ener_dx
                     rotation_norm(rotation_group) = rotation_norm(rotation_group) + &
                                                     DOT_PRODUCT(rotation_step(:, local_channel), &
                                                                 rotation_step(:, local_channel))
                     rotation_count(rotation_group) = &
                        rotation_count(rotation_group) + REAL(nrotation, KIND=dp)
                  END DO
               END DO
               CALL para_env_inter_kp%sum(rotation_norm)
               CALL para_env_inter_kp%sum(rotation_count)
               response_scale = 1.0_dp
               IF (SUM(rotation_norm) > EPSILON(SUM(rotation_norm))) THEN
                  response_scale = MIN( &
                                   1.0_dp, rotation_trust_rms* &
                                   SQRT(SUM(rotation_count)/SUM(rotation_norm)))
               END IF
               unscaled_rotation_norm = 0.0_dp
               DO local_channel = 1, nlocal_channels
                  ALLOCATE (dense_re(nmo, nmo), dense_im(nmo, nmo))
                  dense_re(:, :) = 0.0_dp
                  dense_im(:, :) = 0.0_dp
                  r = 0
                  DO i = 1, nmo - 1
                     DO j = i + 1, nmo
                        r = r + 1
                        dense_re(i, j) = rotation_step(r, local_channel)
                        dense_re(j, i) = -rotation_step(r, local_channel)
                        r = r + 1
                        dense_im(i, j) = rotation_step(r, local_channel)
                        dense_im(j, i) = rotation_step(r, local_channel)
                     END DO
                  END DO
                  CPASSERT(r == nrotation)
                  unscaled_rotation_norm = MAX( &
                                           unscaled_rotation_norm, qs_ot_antihermitian_spectral_norm( &
                                           CMPLX(dense_re, dense_im, KIND=dp)))
                  DEALLOCATE (dense_im, dense_re)
               END DO
               CALL para_env_inter_kp%max(unscaled_rotation_norm)
               IF (unscaled_rotation_norm > EPSILON(unscaled_rotation_norm)) THEN
                  response_scale = MIN( &
                                   response_scale, &
                                   rotation_trust_spectral/unscaled_rotation_norm)
               END IF
               DO local_kpoint = 1, SIZE(kpoints%kp_env)
                  kp => kpoints%kp_env(local_kpoint)%kpoint_env
                  ikpoint = kp%nkpoint
                  DO ispin = 1, nspin_ot
                     local_channel = &
                        qs_ot_channel_index(ispin, ikpoint, nspin_ot) - first_channel + 1
                     rotation_step(:, local_channel) = &
                        response_scale*rotation_step(:, local_channel)
                     local_ot_env(local_channel)%ener_response_gx(:) = &
                        response_scale*local_ot_env(local_channel)%ener_response_gx
                     IF (.NOT. (ASSOCIATED(local_ot_env(local_channel)%matrix_response_gx))) THEN
                        CALL cp_abort(__LOCATION__, "Missing OT response gradient")
                     END IF
                     IF (.NOT. (ASSOCIATED(local_ot_env(local_channel)%matrix_response_gx_im))) THEN
                        CALL cp_abort(__LOCATION__, "Missing imaginary OT response gradient")
                     END IF
                     CALL dbcsr_copy(local_ot_env(local_channel)%matrix_response_gx, &
                                     local_ot_env(local_channel)%matrix_dx)
                     CALL dbcsr_scale(local_ot_env(local_channel)%matrix_response_gx, &
                                      response_scale*projected_coefficients(2))
                     CALL dbcsr_copy(local_ot_env(local_channel)%matrix_response_gx_im, &
                                     local_ot_env(local_channel)%matrix_dx_im)
                     CALL dbcsr_scale(local_ot_env(local_channel)%matrix_response_gx_im, &
                                      response_scale*projected_coefficients(2))
                     ALLOCATE (dense_re(nmo, nmo), dense_im(nmo, nmo))
                     dense_re(:, :) = 0.0_dp
                     dense_im(:, :) = 0.0_dp
                     r = 0
                     DO i = 1, nmo - 1
                        DO j = i + 1, nmo
                           r = r + 1
                           dense_re(i, j) = rotation_step(r, local_channel)
                           dense_re(j, i) = -rotation_step(r, local_channel)
                           r = r + 1
                           dense_im(i, j) = rotation_step(r, local_channel)
                           dense_im(j, i) = rotation_step(r, local_channel)
                        END DO
                     END DO
                     CPASSERT(r == nrotation)
                     CALL qs_scf_loop_ot_dense_to_matrix( &
                        dense_re, local_ot_env(local_channel), &
                        local_ot_env(local_channel)%rot_mat_response_gx)
                     CALL qs_scf_loop_ot_dense_to_matrix( &
                        dense_im, local_ot_env(local_channel), &
                        local_ot_env(local_channel)%rot_mat_response_gx_im)
                     DEALLOCATE (dense_im, dense_re)
                  END DO
               END DO
               local_ot_env(1)%response_hxc_direction_valid = .TRUE.
               local_ot_env(1)%response_model_curvature = response_scale**2* &
                                                          DOT_PRODUCT(projected_coefficients, &
                                                                      MATMUL(projected_hessian + hxc_correction, &
                                                                             projected_coefficients))
            END IF
         END IF
      END IF

      DEALLOCATE (coupling, curvature_sum, energy_count, energy_mean, energy_metric_step, &
                  energy_shift, energy_weighted_sum, rayleigh_step, response_weight, shadow_energy_mean, &
                  shadow_energy_metric_step, shadow_energy_weighted_sum, shadow_rayleigh_step, &
                  rotation_count, rotation_norm, rotation_scale, schur_rhs, vy, vz, &
                  rayleigh_response, rhs, rotation_gradient, rotation_hessian, &
                  spin_rotation_gradient, spin_rotation_hessian, spin_rayleigh_response, &
                  previous_rotation_step, rotation_step, &
                  rotation_y, rotation_z, schur_block, solution, channel_rayleigh_response, &
                  channel_rotation_hessian, channel_rotation_gradient, channel_response_weight, &
                  channel_density_modes, channel_response_group, channel_generator, &
                  fixed_n_matrix, fixed_n_rhs, &
                  fixed_n_solution, &
                  density_modes)

   END SUBROUTINE qs_scf_loop_prepare_ot_kp_rotation_response

! **************************************************************************************************
!> \brief copy a distributed OT matrix to a replicated dense matrix
!> \param matrix distributed matrix
!> \param ot_env channel owning the matrix distribution
!> \param dense replicated result
! **************************************************************************************************
   SUBROUTINE qs_scf_loop_ot_matrix_to_dense(matrix, ot_env, dense)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      TYPE(qs_ot_type), INTENT(IN)                       :: ot_env
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: dense

      INTEGER                                            :: ncol, nrow
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type)                                   :: fm

      NULLIFY (fm_struct)
      CPASSERT(ASSOCIATED(ot_env%blacs_env))
      CPASSERT(ASSOCIATED(ot_env%para_env))
      CALL dbcsr_get_info(matrix, nfullrows_total=nrow, nfullcols_total=ncol)
      ALLOCATE (dense(nrow, ncol))
      CALL cp_fm_struct_create(fm_struct, context=ot_env%blacs_env, para_env=ot_env%para_env, &
                               nrow_global=nrow, ncol_global=ncol)
      CALL cp_fm_create(fm, fm_struct)
      CALL copy_dbcsr_to_fm(matrix, fm)
      CALL cp_fm_get_submatrix(fm, dense, n_rows=nrow, n_cols=ncol)
      CALL cp_fm_release(fm)
      CALL cp_fm_struct_release(fm_struct)

   END SUBROUTINE qs_scf_loop_ot_matrix_to_dense

! **************************************************************************************************
!> \brief copy a replicated dense matrix into a distributed OT matrix
!> \param dense replicated source
!> \param ot_env channel owning the matrix distribution
!> \param matrix distributed result
! **************************************************************************************************
   SUBROUTINE qs_scf_loop_ot_dense_to_matrix(dense, ot_env, matrix)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: dense
      TYPE(qs_ot_type), INTENT(IN)                       :: ot_env
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type)                                   :: fm

      NULLIFY (fm_struct)
      CPASSERT(ASSOCIATED(ot_env%blacs_env))
      CPASSERT(ASSOCIATED(ot_env%para_env))
      CALL cp_fm_struct_create(fm_struct, context=ot_env%blacs_env, para_env=ot_env%para_env, &
                               nrow_global=SIZE(dense, 1), ncol_global=SIZE(dense, 2))
      CALL cp_fm_create(fm, fm_struct)
      CALL cp_fm_set_submatrix(fm, dense)
      CALL copy_fm_to_dbcsr(fm, matrix)
      CALL cp_fm_release(fm)
      CALL cp_fm_struct_release(fm_struct)

   END SUBROUTINE qs_scf_loop_ot_dense_to_matrix

! **************************************************************************************************
!> \brief the inner loop of scf, specific to using to the orbital transformation method
!>       basically, in goes the ks matrix out goes a new p matrix
!> \param qs_env ...
!> \param scf_env ...
!> \param smear ...
!> \param mos ...
!> \param rho ...
!> \param mo_derivs ...
!> \param total_energy ...
!> \param matrix_s ...
!> \param energy_only ...
!> \param has_unit_metric ...
!> \par History
!>      03.2006 created [Joost VandeVondele]
!>      2013    moved from qs_scf [Florian Schiffmann]
! **************************************************************************************************
   SUBROUTINE qs_scf_loop_do_ot(qs_env, scf_env, smear, mos, rho, mo_derivs, total_energy, &
                                matrix_s, energy_only, has_unit_metric)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(smear_type), POINTER                          :: smear
      TYPE(mo_set_type), DIMENSION(:), INTENT(INOUT)     :: mos
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mo_derivs
      REAL(KIND=dp), INTENT(IN)                          :: total_energy
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      LOGICAL, INTENT(INOUT)                             :: energy_only
      LOGICAL, INTENT(IN)                                :: has_unit_metric

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'qs_scf_loop_do_ot'

      INTEGER                                            :: handle, ispin
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: rho_ao
      TYPE(dbcsr_type), POINTER                          :: orthogonality_metric

      CALL timeset(routineN, handle)
      NULLIFY (rho_ao)

      CALL qs_rho_get(rho, rho_ao=rho_ao)

      IF (has_unit_metric) THEN
         NULLIFY (orthogonality_metric)
      ELSE
         orthogonality_metric => matrix_s(1)%matrix
      END IF

      ! in case of LSD the first spin qs_ot_env will drive the minimization
      ! in the case of a restricted calculation, it will make sure the spin orbitals are equal

      CALL ot_scf_mini(mos, mo_derivs, smear, orthogonality_metric, &
                       total_energy, energy_only, scf_env%iter_delta, &
                       scf_env%qs_ot_env)

      DO ispin = 1, SIZE(mos)
         CALL set_mo_occupation(mo_set=mos(ispin), smear=smear)
      END DO

      DO ispin = 1, SIZE(mos)
         CALL calculate_density_matrix(mos(ispin), &
                                       rho_ao(ispin)%matrix, &
                                       use_dbcsr=.TRUE.)
      END DO

      scf_env%iter_method = scf_env%qs_ot_env(1)%OT_METHOD_FULL
      scf_env%iter_param = scf_env%qs_ot_env(1)%ds_min
      qs_env%broyden_adaptive_sigma = scf_env%qs_ot_env(1)%broyden_adaptive_sigma

      CALL timestop(handle)

   END SUBROUTINE qs_scf_loop_do_ot

! **************************************************************************************************
!> \brief Measure the distance between the diagonalized candidate density and the current density.
!> \param scf_env Holds SCF environment information.
!> \param rho Current electron density.
!> \param para_env Parallel environment.
!> \param delta Maximum change of the density and any separately stored density coordinates.
!> \param kpoints Optional Bloch densities for the Lowdin convergence check.
! **************************************************************************************************
   SUBROUTINE qs_scf_candidate_density_delta(scf_env, rho, para_env, delta, kpoints)
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(mp_para_env_type), POINTER                    :: para_env
      REAL(KIND=dp), INTENT(OUT)                         :: delta
      TYPE(kpoint_type), OPTIONAL, POINTER               :: kpoints

      INTEGER                                            :: ic, ispin
      REAL(KIND=dp)                                      :: tmp
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_kp

      IF (PRESENT(kpoints)) THEN
         IF (ASSOCIATED(kpoints)) THEN
            IF (ALLOCATED(kpoints%native_density)) THEN
               CALL kpoint_density_state_delta(kpoints, delta)
               RETURN
            END IF
         END IF
      END IF

      NULLIFY (rho_ao_kp)
      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)

      CPASSERT(ASSOCIATED(scf_env%p_mix_new))
      delta = 0.0_dp
      DO ic = 1, SIZE(scf_env%p_mix_new, 2)
         DO ispin = 1, SIZE(scf_env%p_mix_new, 1)
            ! p_mix=1 leaves the candidate unchanged while cp_sm_mix evaluates
            ! the same max-element density difference used by direct mixing.
            CALL cp_sm_mix(m1=scf_env%p_mix_new(ispin, ic)%matrix, &
                           m2=rho_ao_kp(ispin, ic)%matrix, p_mix=1.0_dp, &
                           delta=tmp, para_env=para_env)
            delta = MAX(delta, tmp)
         END DO
      END DO

      CALL lowdin_kp_population(kpoints, delta=delta)
   END SUBROUTINE qs_scf_candidate_density_delta

! **************************************************************************************************
!> \brief Commit the diagonalized candidate density without numerical mixing.
!> \param scf_env Holds SCF environment information.
!> \param rho Electron density to update.
! **************************************************************************************************
   SUBROUTINE qs_scf_commit_density_candidate(scf_env, rho)
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(qs_rho_type), POINTER                         :: rho

      CHARACTER(LEN=default_string_length)               :: name
      INTEGER                                            :: ic, ispin
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_kp

      NULLIFY (rho_ao_kp)
      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)

      CPASSERT(ASSOCIATED(scf_env%p_mix_new))
      DO ic = 1, SIZE(scf_env%p_mix_new, 2)
         DO ispin = 1, SIZE(scf_env%p_mix_new, 1)
            CALL dbcsr_get_info(rho_ao_kp(ispin, ic)%matrix, name=name)
            CALL dbcsr_copy(rho_ao_kp(ispin, ic)%matrix, scf_env%p_mix_new(ispin, ic)%matrix, name=name)
         END DO
      END DO

   END SUBROUTINE qs_scf_commit_density_candidate

! **************************************************************************************************
!> \brief Performs the requested density mixing if any needed
!> \param scf_env   Holds SCF environment information
!> \param rho       All data for the electron density
!> \param para_env  Parallel environment
!> \param diis_step Did we do a DIIS step?
!> \param kpoints Optional Bloch state with separate Lowdin density coordinates.
! **************************************************************************************************
   SUBROUTINE qs_scf_density_mixing(scf_env, rho, para_env, diis_step, kpoints)
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(mp_para_env_type), POINTER                    :: para_env
      LOGICAL                                            :: diis_step
      TYPE(kpoint_type), OPTIONAL, POINTER               :: kpoints

      REAL(KIND=dp)                                      :: alpha
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_kp

      IF (PRESENT(kpoints)) THEN
         IF (ASSOCIATED(kpoints)) THEN
            IF (ALLOCATED(kpoints%native_density)) THEN
               IF (scf_env%mixing_method /= direct_mixing_nr .AND. scf_env%mixing_method /= no_mixing_nr) THEN
                  CPABORT("Native k-point densities require direct or no mixing")
               END IF
               alpha = 1.0_dp
               IF (scf_env%mixing_method == direct_mixing_nr) THEN
                  IF (.NOT. diis_step .AND. scf_env%iter_count >= scf_env%mixing_store%nskip_mixing) THEN
                     alpha = scf_env%mixing_store%alpha
                  END IF
               END IF
               CALL kpoint_density_state_delta(kpoints, scf_env%iter_delta)
               CALL kpoint_density_state_accept(kpoints, alpha)
               RETURN
            END IF
         END IF
      END IF

      NULLIFY (rho_ao_kp)

      CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)

      SELECT CASE (scf_env%mixing_method)
      CASE (direct_mixing_nr)
         CALL scf_env_density_mixing(scf_env%p_mix_new, &
                                     scf_env%mixing_store, rho_ao_kp, para_env, scf_env%iter_delta, scf_env%iter_count, &
                                     diis=diis_step)
      CASE (gspace_mixing_nr, pulay_mixing_nr, broyden_mixing_nr, modified_broyden_mixing_nr, &
            multisecant_mixing_nr, new_pulay_mixing_nr)
         ! Compute the difference p_out-p_in
         CALL self_consistency_check(rho_ao_kp, scf_env%p_delta, para_env, scf_env%p_mix_new, &
                                     delta=scf_env%iter_delta)
      CASE (no_mixing_nr)
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, &
                       "unknown scf mixing method: "// &
                       cp_to_string(scf_env%mixing_method))
      END SELECT

      ! Reciprocal-space mixing accepts the occupations later, together with the grid density.
      alpha = 0.0_dp
      IF (scf_env%mixing_method <= direct_mixing_nr) alpha = 1.0_dp
      IF (scf_env%mixing_method == direct_mixing_nr) THEN
         IF (.NOT. diis_step .AND. scf_env%iter_count >= scf_env%mixing_store%nskip_mixing) THEN
            alpha = scf_env%mixing_store%alpha
         END IF
      END IF
      CALL lowdin_kp_population(kpoints, delta=scf_env%iter_delta, alpha=alpha)

   END SUBROUTINE qs_scf_density_mixing

! **************************************************************************************************
!> \brief checks whether exit conditions for outer loop are satisfied
!> \param qs_env ...
!> \param scf_env ...
!> \param scf_control ...
!> \param should_stop ...
!> \param outer_loop_converged ...
!> \param exit_outer_loop ...
! **************************************************************************************************
   SUBROUTINE qs_scf_check_outer_exit(qs_env, scf_env, scf_control, should_stop, &
                                      outer_loop_converged, exit_outer_loop)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control
      LOGICAL                                            :: should_stop, outer_loop_converged, &
                                                            exit_outer_loop

      REAL(KIND=dp)                                      :: outer_loop_eps

      outer_loop_converged = .TRUE.
      IF (scf_control%outer_scf%have_scf) THEN
         ! We have an outer SCF loop...
         scf_env%outer_scf%iter_count = scf_env%outer_scf%iter_count + 1
         outer_loop_converged = .FALSE.

         CALL outer_loop_gradient(qs_env, scf_env)
         ! Multiple constraints: get largest deviation
         outer_loop_eps = SQRT(MAXVAL(scf_env%outer_scf%gradient(:, scf_env%outer_scf%iter_count)**2))

         IF (outer_loop_eps < scf_control%outer_scf%eps_scf) outer_loop_converged = .TRUE.
      END IF

      exit_outer_loop = should_stop .OR. outer_loop_converged .OR. &
                        scf_env%outer_scf%iter_count > scf_control%outer_scf%max_scf

   END SUBROUTINE qs_scf_check_outer_exit

! **************************************************************************************************
!> \brief checks whether exit conditions for inner loop are satisfied
!> \param qs_env ...
!> \param scf_env ...
!> \param scf_control ...
!> \param should_stop ...
!> \param just_energy ...
!> \param exit_inner_loop ...
!> \param inner_loop_converged ...
!> \param output_unit ...
!> \param u_changed Whether a Lowdin k-point U step requires restarting the SCF history.
! **************************************************************************************************
   SUBROUTINE qs_scf_check_inner_exit(qs_env, scf_env, scf_control, should_stop, just_energy, &
                                      exit_inner_loop, inner_loop_converged, output_unit, u_changed)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control
      LOGICAL                                            :: should_stop, just_energy, &
                                                            exit_inner_loop, inner_loop_converged
      INTEGER                                            :: output_unit
      LOGICAL, INTENT(OUT)                               :: u_changed

      INTEGER                                            :: ikind
      LOGICAL                                            :: davidson_tightening, u_pending, &
                                                            update_validated
      REAL(KIND=dp)                                      :: eps_u, ramp, target_u, u
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(qs_kind_type), POINTER                        :: qs_kinds(:)

      inner_loop_converged = .FALSE.
      exit_inner_loop = .FALSE.
      u_changed = .FALSE.
      u_pending = .FALSE.
      update_validated = scf_control%diagonalization%update_method /= diag_update_method_adiis
      IF (.NOT. update_validated) THEN
         CPASSERT(ASSOCIATED(scf_env%scf_subspace_buffer))
         update_validated = scf_env%adiis_validated .OR. &
                            scf_env%scf_subspace_buffer%diis_weight >= 1.0_dp
      END IF

      CALL external_control(should_stop, "SCF", target_time=qs_env%target_time, &
                            start_time=qs_env%start_time)
      CALL get_qs_env(qs_env, kpoints=kpoints, qs_kind_set=qs_kinds)
      IF (ASSOCIATED(kpoints)) THEN
         IF (ALLOCATED(kpoints%lowdin_q)) THEN
            DO ikind = 1, SIZE(qs_kinds)
               CALL get_qs_kind(qs_kinds(ikind), u_minus_j=u, u_minus_j_target=target_u, &
                                u_ramping=ramp, eps_u_ramping=eps_u)
               IF (ramp <= 0.0_dp .OR. u == target_u) CYCLE
               u_pending = .TRUE.
               IF (should_stop .OR. just_energy .OR. scf_env%iter_count >= scf_control%max_scf) CYCLE
               IF (scf_control%use_ot .AND. .NOT. qs_scf_kp_search_endpoint(scf_env%iter_method)) CYCLE
               IF (scf_env%iter_delta > eps_u .OR. .NOT. update_validated) CYCLE
               ! Keep U fixed throughout trial energies and force evaluations.
               u = MIN(u + ramp, target_u)
               CALL set_qs_kind(qs_kinds(ikind), u_minus_j=u)
               u_changed = .TRUE.
               IF (output_unit > 0) WRITE (output_unit, '(T3,A,I0,A,F10.6,A)') &
                  "DFT+U ramping: kind ", ikind, ", U(eff) = ", u*evolt, " eV"
            END DO
         END IF
      END IF
      IF (u_changed) RETURN
      IF (scf_env%iter_delta < scf_control%eps_scf .AND. update_validated .AND. .NOT. u_pending) THEN
         ! nested IFs on purpose: a .AND. chain leaves the evaluation order
         ! unspecified. On non-Davidson runs the env array has size zero
         ! while the tightening test below indexes its first channel
         davidson_tightening = .FALSE.
         IF (scf_env%method == block_davidson_diag_method_nr) THEN
            IF (SIZE(scf_env%block_davidson_env) > 0) THEN
               davidson_tightening = scf_env%block_davidson_env(1)%eps_iter_used > &
                                     scf_env%block_davidson_env(1)%eps_iter .AND. &
                                     scf_env%iter_delta < scf_env%block_davidson_env(1)%eps_iter_used
            END IF
         END IF
         IF (davidson_tightening) THEN
            ! the adaptive inner tolerance of the Davidson solve that produced
            ! this mixing delta was looser than the delta itself. The apparent
            ! convergence may be nothing but the noise floor of the loose
            ! solve. Tighten the ratchet one decade below what that solve used
            ! and keep iterating until the delta survives a tighter solve.
            IF (output_unit > 0) THEN
               WRITE (UNIT=output_unit, FMT="(T3,A,ES9.2,A)") &
                  "*** SCF delta below the loose Davidson tolerance ", &
                  scf_env%block_davidson_env(1)%eps_iter_used, " - tightening and continuing ***"
            END IF
            scf_env%block_davidson_env(1)%eps_iter_prev = &
               MIN(scf_env%block_davidson_env(1)%eps_iter_prev, &
                   MAX(scf_env%block_davidson_env(1)%eps_iter, &
                       0.1_dp*scf_env%block_davidson_env(1)%eps_iter_used))
         ELSE
            IF (output_unit > 0) THEN
               WRITE (UNIT=output_unit, FMT="(/,T3,A,I5,A/)") &
                  "*** SCF run converged in ", scf_env%iter_count, " steps ***"
            END IF
            inner_loop_converged = .TRUE.
            exit_inner_loop = .TRUE.
         END IF
      ELSE IF (should_stop .OR. scf_env%iter_count >= scf_control%max_scf) THEN
         inner_loop_converged = .FALSE.
         IF (just_energy) THEN
            exit_inner_loop = .FALSE.
         ELSE
            exit_inner_loop = .TRUE.
            IF (output_unit > 0) THEN
               WRITE (UNIT=output_unit, FMT="(/,T3,A,I5,A/)") &
                  "Leaving inner SCF loop after reaching ", scf_env%iter_count, " steps."
            END IF
         END IF
      END IF

   END SUBROUTINE qs_scf_check_inner_exit

! **************************************************************************************************
!> \brief undoing density mixing. Important upon convergence
!> \param scf_env ...
!> \param rho ...
!> \param dft_control ...
!> \param para_env ...
!> \param diis_step ...
!> \param kpoints ...
! **************************************************************************************************
   SUBROUTINE qs_scf_undo_mixing(scf_env, rho, dft_control, para_env, diis_step, kpoints)
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      LOGICAL                                            :: diis_step
      TYPE(kpoint_type), OPTIONAL, POINTER               :: kpoints

      CHARACTER(LEN=default_string_length)               :: name
      INTEGER                                            :: ic, ispin, nc
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao_kp

      IF (PRESENT(kpoints)) THEN
         IF (ASSOCIATED(kpoints)) THEN
            IF (ALLOCATED(kpoints%native_density)) THEN
               CALL kpoint_density_state_accept(kpoints, 1.0_dp)
               RETURN
            END IF
         END IF
      END IF

      NULLIFY (rho_ao_kp)

      IF (scf_env%mixing_method > 0) THEN
         CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
         nc = SIZE(scf_env%p_mix_new, 2)
         SELECT CASE (scf_env%mixing_method)
         CASE (direct_mixing_nr)
            CALL scf_env_density_mixing(scf_env%p_mix_new, scf_env%mixing_store, &
                                        rho_ao_kp, para_env, scf_env%iter_delta, &
                                        scf_env%iter_count, diis=diis_step, &
                                        invert=.TRUE.)
            DO ic = 1, nc
               DO ispin = 1, dft_control%nspins
                  CALL dbcsr_get_info(rho_ao_kp(ispin, ic)%matrix, name=name) ! keep the name
                  CALL dbcsr_copy(rho_ao_kp(ispin, ic)%matrix, scf_env%p_mix_new(ispin, ic)%matrix, name=name)
               END DO
            END DO
         CASE (gspace_mixing_nr, pulay_mixing_nr, broyden_mixing_nr, modified_broyden_mixing_nr, &
               multisecant_mixing_nr, new_pulay_mixing_nr)
            DO ic = 1, nc
               DO ispin = 1, dft_control%nspins
                  CALL dbcsr_get_info(rho_ao_kp(ispin, ic)%matrix, name=name) ! keep the name
                  CALL dbcsr_copy(rho_ao_kp(ispin, ic)%matrix, scf_env%p_mix_new(ispin, ic)%matrix, name=name)
               END DO
            END DO
         END SELECT
      END IF
   END SUBROUTINE qs_scf_undo_mixing

! **************************************************************************************************
!> \brief Performs the updates rho (takes care of mixing as well)
!> \param rho ...
!> \param qs_env ...
!> \param scf_env ...
!> \param ks_env ...
!> \param mix_rho ...
! **************************************************************************************************
   SUBROUTINE qs_scf_rho_update(rho, qs_env, scf_env, ks_env, mix_rho)
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      LOGICAL, INTENT(IN)                                :: mix_rho

      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: auxiliary(:, :)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env

      NULLIFY (para_env, auxiliary)
      CALL get_qs_env(qs_env, para_env=para_env, kpoints=kpoints)
      ! ** update qs_env%rho
      CALL qs_rho_update_rho(rho, qs_env=qs_env)
      ! ** Density mixing through density matrix or on the reciprocal space grid (exclusive)
      IF (mix_rho) THEN
         IF (ASSOCIATED(kpoints)) THEN
            IF (ALLOCATED(kpoints%lowdin_q)) THEN
               CALL lowdin_kp_population(kpoints, alpha=1.0_dp)
               auxiliary => kpoints%lowdin_q
            END IF
         END IF
         CALL gspace_mixing(qs_env, scf_env%mixing_method, scf_env%mixing_store, rho, &
                            para_env, scf_env%iter_count, auxiliary=auxiliary)

      END IF
      CALL qs_ks_did_change(ks_env, rho_changed=.TRUE.)

   END SUBROUTINE qs_scf_rho_update

! **************************************************************************************************
!> \brief Performs the necessary steps before leaving innner scf loop
!> \param scf_env ...
!> \param qs_env ...
!> \param diis_step ...
!> \param output_unit ...
! **************************************************************************************************
   SUBROUTINE qs_scf_inner_finalize(scf_env, qs_env, diis_step, output_unit)
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL                                            :: diis_step
      INTEGER, INTENT(IN)                                :: output_unit

      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho

      NULLIFY (energy, rho, dft_control, ks_env)

      CALL get_qs_env(qs_env=qs_env, energy=energy, ks_env=ks_env, &
                      rho=rho, dft_control=dft_control, para_env=para_env, &
                      kpoints=kpoints)

      CALL cleanup_scf_loop(scf_env)

      ! now, print out energies and charges corresponding to the obtained wfn
      ! (this actually is not 100% consistent at this point)!
      CALL qs_scf_print_summary(output_unit, qs_env)

      CALL qs_scf_undo_mixing(scf_env, rho, dft_control, para_env, diis_step, kpoints)
      CALL lowdin_kp_population(kpoints, alpha=1.0_dp)

      !   *** update rspace rho since the mo changed
      !   *** this might not always be needed (i.e. no post calculation / no forces )
      !   *** but guarantees that rho and wfn are consistent at this point
      CALL qs_scf_rho_update(rho, qs_env, scf_env, ks_env, mix_rho=.FALSE.)

   END SUBROUTINE qs_scf_inner_finalize

! **************************************************************************************************
!> \brief perform cleanup operations at the end of an scf loop
!> \param scf_env ...
!> \par History
!>      03.2006 created [Joost VandeVondele]
! **************************************************************************************************
   SUBROUTINE cleanup_scf_loop(scf_env)
      TYPE(qs_scf_env_type), INTENT(INOUT)               :: scf_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cleanup_scf_loop'

      INTEGER                                            :: handle, ispin

      CALL timeset(routineN, handle)

      CALL scf_env_release_ot_operators(scf_env)
      SELECT CASE (scf_env%method)
      CASE (ot_method_nr)
         DO ispin = 1, SIZE(scf_env%qs_ot_env)
            CALL ot_scf_destroy(scf_env%qs_ot_env(ispin))
         END DO
         DEALLOCATE (scf_env%qs_ot_env)
      CASE (ot_diag_method_nr)
         !
      CASE (general_diag_method_nr)
         !
      CASE (special_diag_method_nr)
         !
      CASE (block_krylov_diag_method_nr, block_davidson_diag_method_nr)
         !
      CASE (filter_matrix_diag_method_nr)
         !
      CASE (smeagol_method_nr)
         !
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, &
                       "unknown scf method method:"// &
                       cp_to_string(scf_env%method))
      END SELECT

      CALL timestop(handle)

   END SUBROUTINE cleanup_scf_loop

END MODULE qs_scf_loop_utils
