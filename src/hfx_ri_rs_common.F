!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Routines shared by the RI-RS Hartree-Fock exchange with k-points (hfx_ri_rs_kp) and
!>        without k-points (hfx_ri_rs_gamma)
! **************************************************************************************************
MODULE hfx_ri_rs_common
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_scf_types,                    ONLY: qs_scf_env_type
   USE ri_rs_api,                       ONLY: ri_rs_env,&
                                              ri_rs_set_basis_and_parallel_environment
   USE scf_control_types,               ONLY: scf_control_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_common'

   PUBLIC :: auto_ri_rebuild_is_due, hfx_ri_rs_basis_and_parallel_environment

CONTAINS

! **************************************************************************************************
!> \brief Whether the AUTO_RI basis is fitted again to the current density matrix: every N =
!>        REBUILD_INTERVAL Kohn-Sham builds while the SCF error exceeds REBUILD_EPS_SCF_FACTOR*EPS_SCF
!> \param qs_env SCF error and EPS_SCF
!> \param n_ks_builds number of Kohn-Sham builds of the geometry done so far
!> \param rebuild_interval AUTO_RI%REBUILD_INTERVAL
!> \param rebuild_eps_scf_factor AUTO_RI%REBUILD_EPS_SCF_FACTOR
!> \param use_auto_ri_of_first_geometry the basis is the one of the first geometry
!> \param calculate_forces the build of the forces after the SCF
!> \return the basis is built again
! **************************************************************************************************
   FUNCTION auto_ri_rebuild_is_due(qs_env, n_ks_builds, rebuild_interval, rebuild_eps_scf_factor, &
                                   use_auto_ri_of_first_geometry, calculate_forces) RESULT(is_due)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: n_ks_builds, rebuild_interval
      REAL(KIND=dp), INTENT(IN)                          :: rebuild_eps_scf_factor
      LOGICAL, INTENT(IN)                                :: use_auto_ri_of_first_geometry, &
                                                            calculate_forces
      LOGICAL                                            :: is_due

      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control

      is_due = .FALSE.
      IF (rebuild_interval == 0 .OR. n_ks_builds == 0 .OR. calculate_forces) RETURN
      IF (use_auto_ri_of_first_geometry) RETURN
      IF (MODULO(n_ks_builds, rebuild_interval) /= 0) RETURN
      CALL get_qs_env(qs_env, scf_env=scf_env, scf_control=scf_control)
      is_due = scf_env%iter_delta > rebuild_eps_scf_factor*scf_control%eps_scf

   END FUNCTION auto_ri_rebuild_is_due

! **************************************************************************************************
!> \brief Sets the AO basis ϕ_µ (ORB or AUX_FIT), the RI basis φ_P (RI_AUX), the cell, atoms and
!>        ranks of the RI-RS HFX in ri_rs
!> \param qs_env basis sets of the elements, cell, atoms and ranks
!> \param ao_basis_type "ORB", or "AUX_FIT" with ADMM
!> \param ri_metric RI metric
!> \param eps_filter screening threshold of the RI integrals
!> \param basis_specific_rs_ao_ratio default RS_AO_RATIO of k-point RI-RS (rs_ao_ratio_of_kind)
!> \param basis_set_AO AO basis sets of the kinds, allocated here
!> \param basis_set_RI RI basis sets of the kinds, allocated here
!> \param ri_rs RI-RS settings; cell, atoms, basis sets, ranks and output unit on exit
!> \param local_pool reference functions generated for HFX only
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_basis_and_parallel_environment(qs_env, ao_basis_type, ri_metric, eps_filter, &
                                                       basis_specific_rs_ao_ratio, basis_set_AO, &
                                                       basis_set_RI, ri_rs, local_pool)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: ao_basis_type
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter
      LOGICAL, INTENT(IN)                                :: basis_specific_rs_ao_ratio
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_AO, basis_set_RI
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      TYPE(gto_basis_set_p_type), INTENT(IN), OPTIONAL   :: local_pool(:)

      INTEGER                                            :: ikind, nkind, unit_nr
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set, para_env=para_env, nkind=nkind, &
                      atomic_kind_set=ri_rs%atomic_kind_set, cell=ri_rs%cell, &
                      particle_set=ri_rs%particle_set)
      unit_nr = cp_logger_get_default_io_unit(cp_get_default_logger())
      ALLOCATE (basis_set_AO(nkind), basis_set_RI(nkind))
      CALL basis_set_list_setup(basis_set_AO, ao_basis_type, qs_kind_set)
      CALL basis_set_list_setup(basis_set_RI, "RI_AUX", qs_kind_set)
      DO ikind = 1, nkind
         IF (PRESENT(local_pool)) THEN
            IF (ASSOCIATED(local_pool(ikind)%gto_basis_set)) basis_set_RI(ikind) = local_pool(ikind)
         END IF
         IF (.NOT. ASSOCIATED(basis_set_RI(ikind)%gto_basis_set)) THEN
            CALL cp_abort(__LOCATION__, &
                          "DFT%XC%HF%RI_RS needs an RI basis: BASIS_SET RI_AUX in every KIND")
         END IF
         ! radii of the RI functions for the screening of the RI integrals
         CALL init_interaction_radii_orb_basis(basis_set_RI(ikind)%gto_basis_set, eps_filter)
      END DO
      CALL ri_rs_set_basis_and_parallel_environment(ri_rs, para_env, unit_nr, basis_set_AO, &
                                                    basis_set_RI, ri_metric, &
                                                    basis_specific_rs_ao_ratio)

   END SUBROUTINE hfx_ri_rs_basis_and_parallel_environment

END MODULE hfx_ri_rs_common
