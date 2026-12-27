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
   USE admm_types,                      ONLY: get_admm_env
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE auto_ri_basis_optimization,      ONLY: auto_ri_basis_of_first_geometry,&
                                              create_auto_ri_reference_pool
   USE auto_ri_integrals,               ONLY: compute_M_pq_inv_and_V_pq_molecular
   USE auto_ri_types,                   ONLY: read_auto_ri_input
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit
   USE hfx_ri_rs_types,                 ONLY: hfx_ri_rs_base_type
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_interactions,                 ONLY: init_interaction_radii_orb_basis
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_scf_types,                    ONLY: qs_scf_env_type
   USE ri_rs_api,                       ONLY: discard_auto_ri_basis_of_first_geometry,&
                                              ri_rs_first_geometry_type,&
                                              ri_rs_set_basis_and_parallel_environment
   USE scf_control_types,               ONLY: scf_control_type
   USE virial_types,                    ONLY: virial_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_common'

   PUBLIC :: add_hfx_forces_and_virial_to_fock_4c, prepare_auto_ri_fit, read_hfx_ri_rs_input, &
             ao_basis_overlap, check_auto_ri_rebuild, setup_hfx_ri_rs_basis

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
      CALL read_auto_ri_input(hfx%auto_ri, auto_ri_section, .TRUE.)
      IF (.NOT. hfx%auto_ri%enabled) RETURN
      CALL section_vals_val_get(auto_ri_section, "REBUILD_INTERVAL", i_val=hfx%rebuild_interval)
      CALL section_vals_val_get(auto_ri_section, "REBUILD_EPS_SCF_FACTOR", r_val=hfx%rebuild_eps_scf_factor)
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
         CALL get_qs_env(qs_env, matrix_s_kp=matrix_s, sab_orb=sab_ao)
      END IF
   END SUBROUTINE ao_basis_overlap

! **************************************************************************************************
!> \brief Refit the basis on the first geometry while the SCF error is large. Keep the grid.
!> \param qs_env SCF error and tolerance
!> \param hfx current basis and KS build count
!> \param first_geometry discard its contraction when a new fit is due
!> \param rebuild whether to repeat the setup for this geometry
! **************************************************************************************************
   SUBROUTINE check_auto_ri_rebuild(qs_env, hfx, first_geometry, rebuild)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CLASS(hfx_ri_rs_base_type), INTENT(IN)             :: hfx
      TYPE(ri_rs_first_geometry_type), INTENT(INOUT)     :: first_geometry
      LOGICAL, INTENT(OUT)                               :: rebuild

      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control

      rebuild = .FALSE.
      IF (hfx%rebuild_interval == 0 .OR. hfx%n_ks_builds == 0) RETURN
      IF (hfx%ri_rs%use_auto_ri_of_first_geometry) RETURN
      IF (MODULO(hfx%n_ks_builds, hfx%rebuild_interval) /= 0) RETURN
      CALL get_qs_env(qs_env, scf_env=scf_env, scf_control=scf_control)
      rebuild = scf_env%iter_delta > hfx%rebuild_eps_scf_factor*scf_control%eps_scf
      IF (.NOT. rebuild) RETURN
      IF (hfx%ri_rs%unit_nr > 0) WRITE (hfx%ri_rs%unit_nr, '(T2,A,T71,I10)') &
         "AUTO_RI| RI basis built again after Kohn-Sham builds", hfx%n_ks_builds
      CALL discard_auto_ri_basis_of_first_geometry(first_geometry)
   END SUBROUTINE check_auto_ri_rebuild

! **************************************************************************************************
!> \brief Set up the AO and RI bases, geometry and parallel environment for exchange
!> \param qs_env SCF environment
!> \param hfx exchange data for this geometry
!> \param ri_metric RI metric
!> \param with_kpoints use the basis-specific grid size defaults
!> \param matrix_s overlap of the AO basis used in exchange
!> \param sab_ao neighbour list of S(R) for k-point calculations
!> \param basis_set_AO_valence all-electron basis sets: diffuse parts of the AOs, which the RI-RS
!>        grid gets in place of the AOs
! **************************************************************************************************
   SUBROUTINE setup_hfx_ri_rs_basis(qs_env, hfx, ri_metric, with_kpoints, matrix_s, sab_ao, &
                                    basis_set_AO_valence)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CLASS(hfx_ri_rs_base_type), INTENT(INOUT)          :: hfx
      TYPE(coulomb_operator_type), INTENT(IN)            :: ri_metric
      LOGICAL, INTENT(IN)                                :: with_kpoints
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         OPTIONAL, POINTER                               :: sab_ao
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN), OPTIONAL, TARGET                    :: basis_set_AO_valence

      CHARACTER(LEN=7)                                   :: ao_basis_type
      INTEGER                                            :: ikind, nkind, unit_nr
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set_on_grid
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set, para_env=para_env, nkind=nkind, &
                      atomic_kind_set=hfx%ri_rs%atomic_kind_set, cell=hfx%ri_rs%cell, &
                      particle_set=hfx%ri_rs%particle_set)
      unit_nr = cp_logger_get_default_io_unit(cp_get_default_logger())
      CALL ao_basis_overlap(qs_env, matrix_s, ao_basis_type, sab_ao)
      IF (hfx%auto_ri%enabled) THEN
         CALL create_auto_ri_reference_pool(qs_env, TRIM(ao_basis_type), hfx%auto_ri, ri_metric, &
                                            para_env, unit_nr, ao_basis_set=basis_set_AO_valence, &
                                            up_to_steepest_product=PRESENT(basis_set_AO_valence))
      END IF
      ALLOCATE (hfx%basis_set_AO(nkind), hfx%basis_set_RI(nkind))
      CALL basis_set_list_setup(hfx%basis_set_AO, TRIM(ao_basis_type), qs_kind_set)
      CALL basis_set_list_setup(hfx%basis_set_RI, "RI_AUX", qs_kind_set)
      DO ikind = 1, nkind
         IF (.NOT. ASSOCIATED(hfx%basis_set_RI(ikind)%gto_basis_set)) THEN
            CALL cp_abort(__LOCATION__, &
                          "DFT%XC%HF%RI_RS needs an RI basis: BASIS_SET RI_AUX in every KIND")
         END IF
         ! radii of the RI functions for the screening of the RI integrals
         CALL init_interaction_radii_orb_basis(hfx%basis_set_RI(ikind)%gto_basis_set, hfx%ri_rs%eps_filter)
      END DO
      basis_set_on_grid => hfx%basis_set_AO
      IF (PRESENT(basis_set_AO_valence)) basis_set_on_grid => basis_set_AO_valence
      CALL ri_rs_set_basis_and_parallel_environment(hfx%ri_rs, para_env, unit_nr, basis_set_on_grid, &
                                                    hfx%basis_set_RI, ri_metric, with_kpoints)

   END SUBROUTINE setup_hfx_ri_rs_basis

! **************************************************************************************************
!> \brief Reuse the first contraction if available, otherwise select the occupied natural orbitals
!> \param qs_env electron counts
!> \param hfx grid and basis sizes
!> \param n_occ number of occupied orbitals per spin, used only for a new fit
! **************************************************************************************************
   SUBROUTINE prepare_auto_ri_fit(qs_env, hfx, n_occ)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CLASS(hfx_ri_rs_base_type), INTENT(INOUT)          :: hfx
      INTEGER, INTENT(OUT)                               :: n_occ(:)

      INTEGER                                            :: iatom, ispin, n_ao, nelectron
      REAL(KIND=dp)                                      :: maxocc
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos

      IF (hfx%ri_rs%use_auto_ri_of_first_geometry) THEN
         CALL auto_ri_basis_of_first_geometry(hfx%auto_ri, hfx%ri_rs)
         ! Only the contraction is reusable. The molecular two-centre matrices depend on geometry.
         IF (ALL(hfx%ri_rs%cell%perd == 0)) CALL compute_M_pq_inv_and_V_pq_molecular(qs_env, hfx%auto_ri, hfx%ri_rs)
         RETURN
      END IF
      IF (hfx%ri_rs%unit_nr > 0) THEN
         WRITE (hfx%ri_rs%unit_nr, '(T2,A)') "AUTO_RI| RI basis from the natural orbitals of the density matrix"
      END IF
      CALL get_qs_env(qs_env, mos=mos)
      ! all atomic orbitals; ri_rs%sizes_AO has only the ones with a diffuse part
      n_ao = 0
      DO iatom = 1, hfx%ri_rs%n_atom
         n_ao = n_ao + hfx%basis_set_AO(hfx%ri_rs%particle_set(iatom)%atomic_kind%kind_number)%gto_basis_set%nsgf
      END DO
      DO ispin = 1, SIZE(n_occ)
         CALL get_mo_set(mos(ispin), nelectron=nelectron, maxocc=maxocc)
         n_occ(ispin) = MIN(NINT(REAL(nelectron, dp)/maxocc), n_ao - 1)
      END DO
   END SUBROUTINE prepare_auto_ri_fit

! **************************************************************************************************
!> \brief Adds dE_x/dR_A to the forces of the Fock matrix and the virial of E_x to the virial of
!>        the Fock matrix, as the four-centre HFX with k-points: the force arrays hold dE/dR_A, and
!>        the virial of hfx_ks_matrix_kp is -pv_fock_4c
!> \param qs_env forces, virial and atoms
!> \param dE_dR dE_x/dR_A, indexed (Cartesian direction, atom)
!> \param virial -dE_x/dε (CP2K convention of pv_virial)
!> \param use_virial the stress tensor is computed
!> \param summed_over_ranks dE_dR and virial are complete on every rank, else the part of this rank
! **************************************************************************************************
   SUBROUTINE add_hfx_forces_and_virial_to_fock_4c(qs_env, dE_dR, virial, use_virial, &
                                                   summed_over_ranks)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(IN)                          :: dE_dR(:, :), virial(3, 3)
      LOGICAL, INTENT(IN)                                :: use_virial, summed_over_ranks

      INTEGER                                            :: iatom, natom
      INTEGER, ALLOCATABLE                               :: atom_of_kind(:), kind_of(:)
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(virial_type), POINTER                         :: cp2k_virial

      CALL get_qs_env(qs_env, force=force, virial=cp2k_virial, atomic_kind_set=atomic_kind_set, &
                      natom=natom, para_env=para_env)
      IF (summed_over_ranks .AND. para_env%mepos /= 0) RETURN
      CALL get_atomic_kind_set(atomic_kind_set, atom_of_kind=atom_of_kind, kind_of=kind_of)
      DO iatom = 1, natom
         force(kind_of(iatom))%fock_4c(:, atom_of_kind(iatom)) = &
            force(kind_of(iatom))%fock_4c(:, atom_of_kind(iatom)) + dE_dR(:, iatom)
      END DO
      IF (use_virial) cp2k_virial%pv_fock_4c(:, :) = cp2k_virial%pv_fock_4c - virial

   END SUBROUTINE add_hfx_forces_and_virial_to_fock_4c

END MODULE hfx_ri_rs_common
