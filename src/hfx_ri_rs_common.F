!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Routines shared by the RI-RS Hartree-Fock exchange with k-points (hfx_ri_rs_kp) and
!>        without k-points (hfx_ri_rs_gamma)
! **************************************************************************************************
MODULE hfx_ri_rs_common
   USE admm_types,                      ONLY: get_admm_env
   USE auto_ri_basis_optimization,      ONLY: create_auto_ri_reference_pool
   USE auto_ri_types,                   ONLY: read_auto_ri_input
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit
   USE hfx_ri_rs_types,                 ONLY: hfx_ri_rs_base_type
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_scf_types,                    ONLY: qs_scf_env_type
   USE qs_upf_inverse_scf,              ONLY: qs_upf_inverse_scf_active
   USE ri_rs_api,                       ONLY: discard_auto_ri_basis_of_first_geometry,&
                                              ri_rs_first_geometry_type,&
                                              ri_rs_set_basis_and_parallel_environment
   USE scf_control_types,               ONLY: scf_control_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_common'

   PUBLIC :: read_hfx_ri_rs_input, ao_basis_overlap, setup_hfx_ri_rs_basis, &
             start_second_auto_ri_optimization

   ! The density of the SCF is good enough for the final AUTO_RI basis after this number of SCF steps, if the
   ! convergence measure of the SCF (Convergence in the output) is smaller than this value
   INTEGER, PARAMETER, PRIVATE :: min_scf_steps_for_auto_ri_basis = 4
   REAL(KIND=dp), PARAMETER, PRIVATE :: scf_convergence_for_auto_ri_basis = 0.1_dp

CONTAINS

! **************************************************************************************************
!> \brief HFX options common to the two RI-RS implementations, before applying method defaults
!> \param ri_rs_section DFT%XC%HF%RI_RS
!> \param hfx exchange settings, including the optional AUTO_RI section
! **************************************************************************************************
   SUBROUTINE read_hfx_ri_rs_input(ri_rs_section, hfx)
      TYPE(section_vals_type), POINTER                   :: ri_rs_section
      CLASS(hfx_ri_rs_base_type), INTENT(INOUT)          :: hfx

      LOGICAL                                            :: explicit
      TYPE(section_vals_type), POINTER                   :: auto_ri_section

      CALL section_vals_val_get(ri_rs_section, "CUTOFF_RADIUS_RL_W", explicit=explicit)
      IF (explicit) CALL cp_abort(__LOCATION__, &
                                  "DFT%XC%HF%RI_RS%CUTOFF_RADIUS_RL_W has no effect in RI-RS "// &
                                  "Hartree-Fock exchange; remove it")
      CALL section_vals_val_get(ri_rs_section, "EPS_FILTER", r_val=hfx%ri_rs%eps_filter)
      CALL section_vals_val_get(ri_rs_section, "REGULARIZATION_RI", r_val=hfx%regularization_RI)
      auto_ri_section => section_vals_get_subs_vals(ri_rs_section, "AUTO_RI")
      CALL read_auto_ri_input(hfx%auto_ri, auto_ri_section)
   END SUBROUTINE read_hfx_ri_rs_input

! **************************************************************************************************
!> \brief AO basis and overlap used for exchange, including ADMM
!> \param qs_env SCF environment
!> \param matrix_s overlap images S(R), indexed (1, image)
!> \param ao_basis_type "ORB" or "AUX_FIT"
!> \param sab_ao neighbour list of S(R)
! **************************************************************************************************
   SUBROUTINE ao_basis_overlap(qs_env, matrix_s, ao_basis_type, sab_ao)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      CHARACTER(LEN=7), INTENT(OUT), OPTIONAL            :: ao_basis_type
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         OPTIONAL, POINTER                               :: sab_ao

      TYPE(dft_control_type), POINTER                    :: dft_control

      CALL get_qs_env(qs_env, dft_control=dft_control)
      IF (dft_control%do_admm) THEN
         IF (PRESENT(ao_basis_type)) ao_basis_type = "AUX_FIT"
         CALL get_admm_env(qs_env%admm_env, matrix_s_aux_fit_kp=matrix_s, sab_aux_fit=sab_ao)
      ELSE
         IF (PRESENT(ao_basis_type)) ao_basis_type = "ORB"
         CALL get_qs_env(qs_env, matrix_metric_kp=matrix_s, sab_orb=sab_ao)
      END IF
   END SUBROUTINE ao_basis_overlap

! **************************************************************************************************
!> \brief The AUTO_RI basis of the first Kohn-Sham matrix is optimized for the density matrix of SCF_GUESS,
!>        which can differ much from the converged one. As soon as the SCF of the first geometry has a good
!>        density matrix, the RI basis is therefore optimized a second time. This basis is final: all later
!>        steps and geometries use it. If the SCF ends before, the first basis is final.
!> \param qs_env SCF environment
!> \param first_geometry AUTO_RI basis of the first geometry, removed here if it is optimized again
!> \param full_scf_step no energy-only step (line search) and no calculation of forces
!> \param rebuild whether to repeat the setup of the exchange for this geometry
! **************************************************************************************************
   SUBROUTINE start_second_auto_ri_optimization(qs_env, first_geometry, full_scf_step, rebuild)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      LOGICAL, INTENT(IN)                                :: full_scf_step
      LOGICAL, INTENT(OUT)                               :: rebuild

      INTEGER                                            :: unit_nr
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control

      rebuild = .FALSE.
      ! without AUTO_RI no contraction U_Pp is stored
      IF (first_geometry%auto_ri_basis_is_final .OR. .NOT. ALLOCATED(first_geometry%U_Pp_atom)) RETURN
      IF (.NOT. full_scf_step .OR. qs_env%run_rtp) RETURN
      CALL get_qs_env(qs_env, scf_env=scf_env, scf_control=scf_control)
      IF (.NOT. ASSOCIATED(scf_env)) RETURN
      ! below EPS_SCF the SCF has ended: its energy belongs to the present RI basis
      rebuild = scf_env%iter_count > min_scf_steps_for_auto_ri_basis .AND. &
                scf_env%iter_delta < scf_convergence_for_auto_ri_basis .AND. &
                scf_env%iter_delta >= scf_control%eps_scf
      IF (.NOT. rebuild) RETURN

      first_geometry%auto_ri_basis_is_final = .TRUE.
      CALL discard_auto_ri_basis_of_first_geometry(first_geometry)
      unit_nr = cp_logger_get_default_io_unit(cp_get_default_logger())
      IF (unit_nr > 0) WRITE (unit_nr, '(/,T2,A,T69,ES12.2)') &
         "AUTO_RI| RI basis optimized a second time, SCF convergence:", scf_env%iter_delta

   END SUBROUTINE start_second_auto_ri_optimization

! **************************************************************************************************
!> \brief Set up the AO and RI bases, geometry and parallel environment for exchange
!> \param qs_env SCF environment
!> \param hfx exchange data for this geometry
!> \param ri_metric RI metric
!> \param with_kpoints use the basis-specific grid size defaults
!> \param matrix_s overlap of the AO basis used in exchange
!> \param sab_ao neighbour list of S(R) for k-point calculations
! **************************************************************************************************
   SUBROUTINE setup_hfx_ri_rs_basis(qs_env, hfx, ri_metric, with_kpoints, matrix_s, sab_ao)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CLASS(hfx_ri_rs_base_type), INTENT(INOUT)          :: hfx
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      LOGICAL, INTENT(IN)                                :: with_kpoints
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         OPTIONAL, POINTER                               :: sab_ao

      CHARACTER(LEN=7)                                   :: ao_basis_type
      INTEGER                                            :: ikind, nkind, unit_nr
      LOGICAL                                            :: gw_after_scf, rpa_after_scf
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_AO_of_pool
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(section_vals_type), POINTER                   :: gw_section, rpa_section

      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set, para_env=para_env, nkind=nkind, &
                      atomic_kind_set=hfx%ri_rs%atomic_kind_set, cell=hfx%ri_rs%cell, &
                      particle_set=hfx%ri_rs%particle_set)
      unit_nr = cp_logger_get_default_io_unit(cp_get_default_logger())
      CALL ao_basis_overlap(qs_env, matrix_s, ao_basis_type, sab_ao)
      hfx%ri_rs%use_upf_augmentation = qs_upf_inverse_scf_active(qs_env%ks_env)
      ALLOCATE (hfx%basis_set_AO(nkind), hfx%basis_set_RI(nkind))
      CALL basis_set_list_setup(hfx%basis_set_AO, TRIM(ao_basis_type), qs_kind_set)
      IF (hfx%auto_ri%enabled) THEN
         ! A GW or RPA calculation after the SCF uses the same reference RI pool, but the orbital basis also with ADMM
         gw_section => section_vals_get_subs_vals(qs_env%input, "PROPERTIES%BANDSTRUCTURE%GW")
         rpa_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%WF_CORRELATION%RI_RS_RPA")
         CALL section_vals_get(gw_section, explicit=gw_after_scf)
         CALL section_vals_get(rpa_section, explicit=rpa_after_scf)
         ALLOCATE (basis_set_AO_of_pool(nkind))
         CALL basis_set_list_setup(basis_set_AO_of_pool, &
                                   TRIM(MERGE("ORB    ", ao_basis_type, gw_after_scf .OR. rpa_after_scf)), qs_kind_set)
         CALL create_auto_ri_reference_pool(qs_env, basis_set_AO_of_pool, hfx%auto_ri, ri_metric, unit_nr)
         DEALLOCATE (basis_set_AO_of_pool)
      END IF
      CALL basis_set_list_setup(hfx%basis_set_RI, "RI_AUX", qs_kind_set)
      DO ikind = 1, nkind
         IF (.NOT. ASSOCIATED(hfx%basis_set_RI(ikind)%gto_basis_set)) THEN
            CALL cp_abort(__LOCATION__, &
                          "DFT%XC%HF%RI_RS needs an RI basis: BASIS_SET RI_AUX in every KIND")
         END IF
         ! radii of the RI functions for the screening of the RI integrals
         CALL init_interaction_radii_orb_basis(hfx%basis_set_RI(ikind)%gto_basis_set, hfx%ri_rs%eps_filter)
      END DO
      CALL ri_rs_set_basis_and_parallel_environment(hfx%ri_rs, para_env, unit_nr, hfx%basis_set_AO, &
                                                    hfx%basis_set_RI, ri_metric, with_kpoints)

   END SUBROUTINE setup_hfx_ri_rs_basis

END MODULE hfx_ri_rs_common
