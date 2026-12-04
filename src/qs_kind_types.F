!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief   Define the quickstep kind type and their sub types
!> \author  Ole Schuett
!>
!> <b>Modification history:</b>
!> - 01.2002 creation [MK]
!> - 04.2002 added pao [fawzi]
!> - 09.2002 adapted for POL/KG use [GT]
!> - 02.2004 flexible normalization of basis sets [jgh]
!> - 03.2004 attach/detach routines [jgh]
!> - 10.2004 removed pao [fawzi]
!> - 08.2014 separated qs-related stuff from atomic_kind_types.F [Ole Schuett]
!> - 07.2015 new container for basis sets [jgh]
!> - 04.2021 init dft_plus_u_type [MK]
! **************************************************************************************************
MODULE qs_kind_types
   USE atom_sgp,                        ONLY: atom_sgp_potential_type,&
                                              atom_sgp_release,&
                                              sgp_construction
   USE atom_types,                      ONLY: atom_ecppot_type,&
                                              lmat,&
                                              read_ecp_potential
   USE atom_upf,                        ONLY: atom_read_upf,&
                                              atom_release_upf,&
                                              atom_upfpot_type
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind
   USE basis_set_container_types,       ONLY: add_basis_set_to_container,&
                                              basis_set_container_type,&
                                              get_basis_from_container,&
                                              remove_basis_from_container,&
                                              remove_basis_set_container
   USE basis_set_types,                 ONLY: &
        allocate_gto_basis_set, allocate_sto_basis_set, combine_basis_sets, &
        create_gto_from_sto_basis, deallocate_sto_basis_set, get_gto_basis_set, &
        gto_basis_set_type, init_aux_basis_set, init_orb_basis_set, read_gto_basis_set, &
        read_sto_basis_set, sto_basis_set_type, write_gto_basis_set, write_orb_basis_set
   USE cp_control_types,                ONLY: dft_control_type,&
                                              qs_control_type,&
                                              xtb_control_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr
   USE external_potential_types,        ONLY: &
        all_potential_type, allocate_potential, deallocate_potential, get_potential, &
        gth_potential_type, init_potential, local_potential_type, read_potential, &
        set_default_all_potential, set_potential, sgp_potential_type, write_potential
   USE gapw_1c_basis_set,               ONLY: create_1c_basis
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE input_constants,                 ONLY: &
        do_method_am1, do_method_dftb, do_method_mndo, do_method_mndod, do_method_pdg, &
        do_method_pm3, do_method_pm6, do_method_pm6fm, do_method_pnnl, do_method_pw, &
        do_method_rm1, do_method_xtb, do_qs, do_sirius, gapw_1c_large, gapw_1c_medium, &
        gapw_1c_orb, gapw_1c_small, gapw_1c_very_large, plus_u_lowdin, plus_u_tensorial
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_get_subs_vals2,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_path_length,&
                                              default_string_length,&
                                              dp
   USE mathconstants,                   ONLY: pi
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: init_orbital_pointers,&
                                              nco,&
                                              ncoset
   USE paw_proj_set_types,              ONLY: allocate_paw_proj_set,&
                                              deallocate_paw_proj_set,&
                                              get_paw_proj_set,&
                                              paw_proj_set_type,&
                                              projectors
   USE periodic_table,                  ONLY: get_ptable_info,&
                                              ptable
   USE physcon,                         ONLY: angstrom,&
                                              bohr,&
                                              evolt
   USE qs_cneo_types,                   ONLY: allocate_cneo_potential,&
                                              cneo_potential_type,&
                                              deallocate_cneo_potential,&
                                              get_cneo_potential,&
                                              set_cneo_potential,&
                                              write_cneo_potential
   USE qs_dftb_types,                   ONLY: qs_dftb_atom_type
   USE qs_dftb_utils,                   ONLY: deallocate_dftb_atom_param,&
                                              get_dftb_atom_param,&
                                              write_dftb_atom_param
   USE qs_dispersion_types,             ONLY: qs_atom_dispersion_type
   USE qs_grid_atom,                    ONLY: allocate_grid_atom,&
                                              deallocate_grid_atom,&
                                              grid_atom_type
   USE qs_harmonics_atom,               ONLY: allocate_harmonics_atom,&
                                              deallocate_harmonics_atom,&
                                              harmonics_atom_type
   USE semi_empirical_types,            ONLY: get_se_param,&
                                              semi_empirical_create,&
                                              semi_empirical_release,&
                                              semi_empirical_type,&
                                              write_se_param
   USE semi_empirical_utils,            ONLY: init_se_param,&
                                              se_param_set_default
   USE soft_basis_set,                  ONLY: create_soft_basis
   USE string_utilities,                ONLY: uppercase
   USE xc_input_constants,              ONLY: skala_gapw_cp2k_default,&
                                              skala_gapw_direct_valence,&
                                              skala_gapw_paw_one_center,&
                                              skala_gapw_paw_one_center_split
   USE xtb_parameters,                  ONLY: xtb_set_kab
   USE xtb_types,                       ONLY: deallocate_xtb_atom_param,&
                                              get_xtb_atom_param,&
                                              write_xtb_atom_param,&
                                              xtb_atom_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   ! Global parameters (only in this module)

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_kind_types'

! **************************************************************************************************
!> \brief Input parameters for the DFT+U method
! **************************************************************************************************
   TYPE dft_plus_u_type
      INTEGER                                :: l = -1
      INTEGER                                :: n = -1
      INTEGER                                :: max_scf = -1
      INTEGER                                :: lr_atom = -1
      REAL(KIND=dp)                          :: eps_u_ramping = 0.0_dp
      REAL(KIND=dp)                          :: eps_scf = HUGE(0.0_dp)
      REAL(KIND=dp)                          :: u_minus_j_target = 0.0_dp
      REAL(KIND=dp)                          :: u_minus_j = 0.0_dp
      REAL(KIND=dp)                          :: hund_j = 0.0_dp
      REAL(KIND=dp)                          :: u_ramping = 0.0_dp
      REAL(KIND=dp)                          :: U = 0.0_dp
      REAL(KIND=dp)                          :: J = 0.0_dp
      REAL(KIND=dp)                          :: alpha = 0.0_dp
      REAL(KIND=dp)                          :: beta = 0.0_dp
      REAL(KIND=dp)                          :: J0 = 0.0_dp
      REAL(KIND=dp)                          :: occupation = -1.0_dp
      REAL(KIND=dp)                          :: proj_shell_charge(4) = 0.0_dp
      REAL(KIND=dp), DIMENSION(:), &
         ALLOCATABLE                         :: perturbation_strength
      REAL(KIND=dp), DIMENSION(:), POINTER   :: ao_coef => Null()
      INTEGER, DIMENSION(:), POINTER         :: orbitals => Null()
      LOGICAL                                :: init_u_ramping_each_scf = .FALSE.
      LOGICAL                                :: smear = .FALSE.
      LOGICAL                                :: do_mtlr = .FALSE.
      LOGICAL                                :: u_j_loop = .FALSE.
      REAL(KIND=dp), DIMENSION(:), POINTER   :: nelec => Null()
   END TYPE dft_plus_u_type

! **************************************************************************************************
!> \brief Holds information about a PAO potential
! **************************************************************************************************
   TYPE pao_potential_type
      INTEGER                                :: maxl = -1
      REAL(KIND=dp)                          :: beta = 0.0_dp
      REAL(KIND=dp)                          :: weight = 0.0_dp
      INTEGER                                :: max_projector = -1
      REAL(KIND=dp)                          :: beta_radius = HUGE(dp)
   END TYPE pao_potential_type

! **************************************************************************************************
!> \brief Holds information about a PAO descriptor
! **************************************************************************************************
   TYPE pao_descriptor_type
      REAL(KIND=dp)                          :: beta = 0.0_dp
      REAL(KIND=dp)                          :: beta_radius = HUGE(dp)
      REAL(KIND=dp)                          :: weight = 0.0_dp
      REAL(KIND=dp)                          :: screening = 0.0_dp
      REAL(KIND=dp)                          :: screening_radius = HUGE(dp)
   END TYPE pao_descriptor_type

! **************************************************************************************************
!> \brief Provides all information about a quickstep kind
! **************************************************************************************************
   TYPE qs_kind_type
      CHARACTER(LEN=default_string_length)   :: name = ""
      CHARACTER(LEN=2)                       :: element_symbol = ""
      CHARACTER(LEN=default_path_length)     :: sirius_atom_file = ""
      INTEGER                                :: natom = -1
      TYPE(all_potential_type), POINTER      :: all_potential => Null()
      TYPE(local_potential_type), POINTER    :: tnadd_potential => Null()
      TYPE(gth_potential_type), POINTER      :: gth_potential => Null()
      TYPE(sgp_potential_type), POINTER      :: sgp_potential => Null()
      TYPE(semi_empirical_type), POINTER     :: se_parameter => Null()
      TYPE(qs_dftb_atom_type), POINTER       :: dftb_parameter => Null()
      TYPE(xtb_atom_type), POINTER           :: xtb_parameter => Null()
      !
      TYPE(atom_upfpot_type), POINTER        :: upf_potential => Null()
      TYPE(cneo_potential_type), POINTER     :: cneo_potential => Null()
      !
      TYPE(basis_set_container_type), &
         DIMENSION(20)                       :: basis_sets = basis_set_container_type()
      ! Atomic radii
      REAL(KIND=dp)                          :: covalent_radius = 0.0_dp
      REAL(KIND=dp)                          :: vdw_radius = 0.0_dp
      ! GAPW specific data
      TYPE(paw_proj_set_type), POINTER       :: paw_proj_set => Null()
      REAL(KIND=dp)                          :: hard_radius = 0.8_dp*bohr ! for hard and soft exp
      REAL(KIND=dp)                          :: hard0_radius = 0.8_dp*bohr ! for hard exp of rho0
      REAL(KIND=dp)                          :: max_rad_local = 13.2_dp*bohr ! max GTO radius used in GAPW
      LOGICAL                                :: paw_atom = .FALSE. ! needs atomic rho1
      LOGICAL                                :: gpw_type_forced = .FALSE. ! gpw atom even if with hard exponents
      !
      LOGICAL                                :: ghost = .FALSE.
      LOGICAL                                :: monovalent = .FALSE.
      LOGICAL                                :: floating = .FALSE.
      INTEGER                                :: lmax_dftb = -1
      REAL(KIND=dp)                          :: dudq_dftb3 = 0.0_dp
      REAL(KIND=dp)                          :: magnetization = 0.0_dp
      REAL(KIND=dp)                          :: sirius_magnetization_vector(3) = 0.0_dp
      INTEGER, DIMENSION(:, :), POINTER      :: addel => Null()
      INTEGER, DIMENSION(:, :), POINTER      :: laddel => Null()
      INTEGER, DIMENSION(:, :), POINTER      :: naddel => Null()
      TYPE(harmonics_atom_type), POINTER     :: harmonics => Null()
      TYPE(grid_atom_type), POINTER          :: grid_atom => Null()
      INTEGER                                :: ngrid_rad = 50
      INTEGER                                :: ngrid_ang = 50
      INTEGER                                :: lmax_rho0 = 0
      INTEGER                                :: mao = -1
      INTEGER, DIMENSION(:), POINTER         :: elec_conf => Null() ! used to set up the initial atomic guess
      LOGICAL                                :: bs_occupation = .FALSE.
      TYPE(dft_plus_u_type), POINTER         :: dft_plus_u => Null()
      LOGICAL                                :: no_optimize = .TRUE.
      !
      REAL(KIND=dp), DIMENSION(:, :), POINTER :: nlcc_pot => Null()
      !
      TYPE(qs_atom_dispersion_type), POINTER :: dispersion => Null()
      REAL(KIND=dp), DIMENSION(:, :), POINTER :: reltmat => Null()
      INTEGER                                :: pao_basis_size = -1
      CHARACTER(LEN=default_path_length)     :: pao_model_file = ""
      TYPE(pao_potential_type), DIMENSION(:), POINTER :: pao_potentials => Null()
      TYPE(pao_descriptor_type), DIMENSION(:), POINTER :: pao_descriptors => Null()
   END TYPE qs_kind_type

   ! Public subroutines

   PUBLIC :: check_qs_kind_set, &
             deallocate_qs_kind_set, &
             get_qs_kind, &
             get_qs_kind_set, &
             has_nlcc, has_uspp, &
             init_qs_kind_set, &
             init_gapw_basis_set, &
             init_gapw_nlcc, &
             create_qs_kind_set, &
             set_qs_kind, &
             write_qs_kind_set, &
             write_gto_basis_sets, &
             init_atom_electronic_state, set_pseudo_state, &
             init_cneo_basis_set

   ! Public data types
   PUBLIC :: qs_kind_type, pao_potential_type, pao_descriptor_type

CONTAINS

! **************************************************************************************************
!> \brief   Destructor routine for a set of qs kinds
!> \param qs_kind_set ...
!> \date    02.01.2002
!> \author  Matthias Krack (MK)
!> \version 2.0
! **************************************************************************************************
   SUBROUTINE deallocate_qs_kind_set(qs_kind_set)

      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      INTEGER                                            :: ikind, nkind

      IF (ASSOCIATED(qs_kind_set)) THEN

         nkind = SIZE(qs_kind_set)

         DO ikind = 1, nkind
            IF (ASSOCIATED(qs_kind_set(ikind)%all_potential)) THEN
               CALL deallocate_potential(qs_kind_set(ikind)%all_potential)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%tnadd_potential)) THEN
               CALL deallocate_potential(qs_kind_set(ikind)%tnadd_potential)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%gth_potential)) THEN
               CALL deallocate_potential(qs_kind_set(ikind)%gth_potential)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%sgp_potential)) THEN
               CALL deallocate_potential(qs_kind_set(ikind)%sgp_potential)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%upf_potential)) THEN
               CALL atom_release_upf(qs_kind_set(ikind)%upf_potential)
               DEALLOCATE (qs_kind_set(ikind)%upf_potential)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%cneo_potential)) THEN
               CALL deallocate_cneo_potential(qs_kind_set(ikind)%cneo_potential)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%se_parameter)) THEN
               CALL semi_empirical_release(qs_kind_set(ikind)%se_parameter)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%dftb_parameter)) THEN
               CALL deallocate_dftb_atom_param(qs_kind_set(ikind)%dftb_parameter)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%xtb_parameter)) THEN
               CALL deallocate_xtb_atom_param(qs_kind_set(ikind)%xtb_parameter)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%paw_proj_set)) THEN
               CALL deallocate_paw_proj_set(qs_kind_set(ikind)%paw_proj_set)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%harmonics)) THEN
               CALL deallocate_harmonics_atom(qs_kind_set(ikind)%harmonics)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%grid_atom)) THEN
               CALL deallocate_grid_atom(qs_kind_set(ikind)%grid_atom)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%elec_conf)) THEN
               DEALLOCATE (qs_kind_set(ikind)%elec_conf)
            END IF

            IF (ASSOCIATED(qs_kind_set(ikind)%dft_plus_u)) THEN
               IF (ASSOCIATED(qs_kind_set(ikind)%dft_plus_u%orbitals)) THEN
                  DEALLOCATE (qs_kind_set(ikind)%dft_plus_u%orbitals)
               END IF
               IF (ASSOCIATED(qs_kind_set(ikind)%dft_plus_u%nelec)) THEN
                  DEALLOCATE (qs_kind_set(ikind)%dft_plus_u%nelec)
               END IF
               IF (ASSOCIATED(qs_kind_set(ikind)%dft_plus_u%ao_coef)) THEN
                  DEALLOCATE (qs_kind_set(ikind)%dft_plus_u%ao_coef)
               END IF
               DEALLOCATE (qs_kind_set(ikind)%dft_plus_u)
            END IF

            IF (ASSOCIATED(qs_kind_set(ikind)%nlcc_pot)) THEN
               DEALLOCATE (qs_kind_set(ikind)%nlcc_pot)
            END IF

            IF (ASSOCIATED(qs_kind_set(ikind)%dispersion)) THEN
               DEALLOCATE (qs_kind_set(ikind)%dispersion)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%addel)) THEN
               DEALLOCATE (qs_kind_set(ikind)%addel)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%naddel)) THEN
               DEALLOCATE (qs_kind_set(ikind)%naddel)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%laddel)) THEN
               DEALLOCATE (qs_kind_set(ikind)%laddel)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%reltmat)) THEN
               DEALLOCATE (qs_kind_set(ikind)%reltmat)
            END IF

            IF (ASSOCIATED(qs_kind_set(ikind)%pao_potentials)) THEN
               DEALLOCATE (qs_kind_set(ikind)%pao_potentials)
            END IF
            IF (ASSOCIATED(qs_kind_set(ikind)%pao_descriptors)) THEN
               DEALLOCATE (qs_kind_set(ikind)%pao_descriptors)
            END IF

            CALL remove_basis_set_container(qs_kind_set(ikind)%basis_sets)

         END DO
         DEALLOCATE (qs_kind_set)
      ELSE
         CALL cp_abort(__LOCATION__, &
                       "The pointer qs_kind_set is not associated and "// &
                       "cannot be deallocated")
      END IF

   END SUBROUTINE deallocate_qs_kind_set

! **************************************************************************************************
!> \brief Get attributes of an atomic kind.
!> \param qs_kind ...
!> \param basis_set ...
!> \param basis_type ...
!> \param ncgf ...
!> \param nsgf ...
!> \param all_potential ...
!> \param tnadd_potential ...
!> \param gth_potential ...
!> \param sgp_potential ...
!> \param upf_potential ...
!> \param cneo_potential ...
!> \param se_parameter ...
!> \param dftb_parameter ...
!> \param xtb_parameter ...
!> \param dftb3_param ...
!> \param zatom ...
!> \param zeff ...
!> \param elec_conf ...
!> \param mao ...
!> \param lmax_dftb ...
!> \param alpha_core_charge ...
!> \param ccore_charge ...
!> \param core_charge ...
!> \param core_charge_radius ...
!> \param paw_proj_set ...
!> \param paw_atom ...
!> \param hard_radius ...
!> \param hard0_radius ...
!> \param max_rad_local ...
!> \param covalent_radius ...
!> \param vdw_radius ...
!> \param gpw_type_forced ...
!> \param harmonics ...
!> \param max_iso_not0 ...
!> \param max_s_harm ...
!> \param grid_atom ...
!> \param ngrid_ang ...
!> \param ngrid_rad ...
!> \param lmax_rho0 ...
!> \param dft_plus_u_atom ...
!> \param l_of_dft_plus_u ...
!> \param n_of_dft_plus_u ...
!> \param u_minus_j ...
!> \param hund_j ...
!> \param U_of_dft_plus_u ...
!> \param J_of_dft_plus_u ...
!> \param alpha_of_dft_plus_u ...
!> \param beta_of_dft_plus_u ...
!> \param J0_of_dft_plus_u ...
!> \param occupation_of_dft_plus_u ...
!> \param dispersion ...
!> \param bs_occupation ...
!> \param magnetization ...
!> \param no_optimize ...
!> \param addel ...
!> \param laddel ...
!> \param naddel ...
!> \param orbitals ...
!> \param max_scf ...
!> \param eps_scf ...
!> \param smear ...
!> \param u_ramping ...
!> \param u_minus_j_target ...
!> \param eps_u_ramping ...
!> \param proj_shell_charge ...
!> \param lr_atom ...
!> \param do_mtlr ...
!> \param u_j_loop ...
!> \param ao_coef ...
!> \param init_u_ramping_each_scf ...
!> \param reltmat ...
!> \param ghost ...
!> \param monovalent ...
!> \param floating ...
!> \param name ...
!> \param element_symbol ...
!> \param pao_basis_size ...
!> \param pao_model_file ...
!> \param pao_potentials ...
!> \param pao_descriptors ...
!> \param nelec ...
!> \param sirius_atom_file Full-potential SIRIUS atom data file.
!> \param sirius_magnetization_vector Cartesian initial magnetization for SIRIUS.
! **************************************************************************************************
   SUBROUTINE get_qs_kind(qs_kind, &
                          basis_set, basis_type, ncgf, nsgf, &
                          all_potential, tnadd_potential, gth_potential, sgp_potential, upf_potential, &
                          cneo_potential, se_parameter, dftb_parameter, xtb_parameter, &
                          dftb3_param, zatom, zeff, elec_conf, mao, lmax_dftb, &
                          alpha_core_charge, ccore_charge, core_charge, core_charge_radius, &
                          paw_proj_set, paw_atom, hard_radius, hard0_radius, max_rad_local, &
                          covalent_radius, vdw_radius, &
                          gpw_type_forced, harmonics, max_iso_not0, max_s_harm, grid_atom, &
                          ngrid_ang, ngrid_rad, lmax_rho0, &
                          dft_plus_u_atom, l_of_dft_plus_u, n_of_dft_plus_u, &
                          u_minus_j, hund_j, U_of_dft_plus_u, J_of_dft_plus_u, &
                          alpha_of_dft_plus_u, beta_of_dft_plus_u, J0_of_dft_plus_u, occupation_of_dft_plus_u, dispersion, &
                          bs_occupation, magnetization, no_optimize, addel, laddel, naddel, orbitals, &
                          max_scf, eps_scf, smear, u_ramping, u_minus_j_target, eps_u_ramping, proj_shell_charge, &
                          lr_atom, do_mtlr, u_j_loop, ao_coef, &
                          init_u_ramping_each_scf, reltmat, ghost, monovalent, floating, name, element_symbol, &
                          pao_basis_size, pao_model_file, pao_potentials, pao_descriptors, nelec, sirius_atom_file, &
                          sirius_magnetization_vector)

      TYPE(qs_kind_type)                                 :: qs_kind
      TYPE(gto_basis_set_type), OPTIONAL, POINTER        :: basis_set
      CHARACTER(LEN=*), OPTIONAL                         :: basis_type
      INTEGER, INTENT(OUT), OPTIONAL                     :: ncgf, nsgf
      TYPE(all_potential_type), OPTIONAL, POINTER        :: all_potential
      TYPE(local_potential_type), OPTIONAL, POINTER      :: tnadd_potential
      TYPE(gth_potential_type), OPTIONAL, POINTER        :: gth_potential
      TYPE(sgp_potential_type), OPTIONAL, POINTER        :: sgp_potential
      TYPE(atom_upfpot_type), OPTIONAL, POINTER          :: upf_potential
      TYPE(cneo_potential_type), OPTIONAL, POINTER       :: cneo_potential
      TYPE(semi_empirical_type), OPTIONAL, POINTER       :: se_parameter
      TYPE(qs_dftb_atom_type), OPTIONAL, POINTER         :: dftb_parameter
      TYPE(xtb_atom_type), OPTIONAL, POINTER             :: xtb_parameter
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: dftb3_param
      INTEGER, INTENT(OUT), OPTIONAL                     :: zatom
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: zeff
      INTEGER, DIMENSION(:), OPTIONAL, POINTER           :: elec_conf
      INTEGER, INTENT(OUT), OPTIONAL                     :: mao, lmax_dftb
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: alpha_core_charge, ccore_charge, &
                                                            core_charge, core_charge_radius
      TYPE(paw_proj_set_type), OPTIONAL, POINTER         :: paw_proj_set
      LOGICAL, INTENT(OUT), OPTIONAL                     :: paw_atom
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: hard_radius, hard0_radius, &
                                                            max_rad_local, covalent_radius, &
                                                            vdw_radius
      LOGICAL, INTENT(OUT), OPTIONAL                     :: gpw_type_forced
      TYPE(harmonics_atom_type), OPTIONAL, POINTER       :: harmonics
      INTEGER, INTENT(OUT), OPTIONAL                     :: max_iso_not0, max_s_harm
      TYPE(grid_atom_type), OPTIONAL, POINTER            :: grid_atom
      INTEGER, INTENT(OUT), OPTIONAL                     :: ngrid_ang, ngrid_rad, lmax_rho0
      LOGICAL, INTENT(OUT), OPTIONAL                     :: dft_plus_u_atom
      INTEGER, INTENT(OUT), OPTIONAL                     :: l_of_dft_plus_u, n_of_dft_plus_u
      REAL(KIND=dp), INTENT(OUT), OPTIONAL :: u_minus_j, hund_j, U_of_dft_plus_u, J_of_dft_plus_u, &
         alpha_of_dft_plus_u, beta_of_dft_plus_u, J0_of_dft_plus_u, occupation_of_dft_plus_u
      TYPE(qs_atom_dispersion_type), OPTIONAL, POINTER   :: dispersion
      LOGICAL, INTENT(OUT), OPTIONAL                     :: bs_occupation
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: magnetization
      LOGICAL, INTENT(OUT), OPTIONAL                     :: no_optimize
      INTEGER, DIMENSION(:, :), OPTIONAL, POINTER        :: addel, laddel, naddel
      INTEGER, DIMENSION(:), OPTIONAL, POINTER           :: orbitals
      INTEGER, OPTIONAL                                  :: max_scf
      REAL(KIND=dp), OPTIONAL                            :: eps_scf
      LOGICAL, OPTIONAL                                  :: smear
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: u_ramping, u_minus_j_target, &
                                                            eps_u_ramping, proj_shell_charge(4)
      INTEGER, OPTIONAL                                  :: lr_atom
      LOGICAL, INTENT(OUT), OPTIONAL                     :: do_mtlr, u_j_loop
      REAL(KIND=dp), DIMENSION(:), OPTIONAL, POINTER     :: ao_coef
      LOGICAL, OPTIONAL                                  :: init_u_ramping_each_scf
      REAL(KIND=dp), DIMENSION(:, :), OPTIONAL, POINTER  :: reltmat
      LOGICAL, OPTIONAL                                  :: ghost
      LOGICAL, INTENT(OUT), OPTIONAL                     :: monovalent
      LOGICAL, OPTIONAL                                  :: floating
      CHARACTER(LEN=default_string_length), &
         INTENT(OUT), OPTIONAL                           :: name
      CHARACTER(LEN=2), INTENT(OUT), OPTIONAL            :: element_symbol
      INTEGER, INTENT(OUT), OPTIONAL                     :: pao_basis_size
      CHARACTER(LEN=default_path_length), INTENT(OUT), &
         OPTIONAL                                        :: pao_model_file
      TYPE(pao_potential_type), DIMENSION(:), OPTIONAL, &
         POINTER                                         :: pao_potentials
      TYPE(pao_descriptor_type), DIMENSION(:), &
         OPTIONAL, POINTER                               :: pao_descriptors
      REAL(KIND=dp), DIMENSION(:), OPTIONAL, POINTER     :: nelec
      CHARACTER(LEN=*), INTENT(OUT), OPTIONAL            :: sirius_atom_file
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: sirius_magnetization_vector(3)

      CHARACTER(LEN=default_string_length)               :: my_basis_type
      INTEGER                                            :: l
      LOGICAL                                            :: found
      TYPE(gto_basis_set_type), POINTER                  :: tmp_basis_set

      ! Retrieve basis set from the kind container
      IF (PRESENT(basis_type)) THEN
         my_basis_type = basis_type
      ELSE
         my_basis_type = "ORB"
      END IF

      IF (PRESENT(basis_set)) THEN
         CALL get_basis_from_container(qs_kind%basis_sets, basis_set=basis_set, &
                                       basis_type=my_basis_type)
      END IF

      IF (PRESENT(ncgf)) THEN
         CALL get_basis_from_container(qs_kind%basis_sets, basis_set=tmp_basis_set, &
                                       basis_type=my_basis_type)
         IF (ASSOCIATED(tmp_basis_set)) THEN
            CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, ncgf=ncgf)
         ELSE IF (ASSOCIATED(qs_kind%dftb_parameter)) THEN
            l = qs_kind%dftb_parameter%lmax
            ncgf = ((l + 1)*(l + 2)*(l + 3))/6
         ELSE
            ncgf = 0
         END IF
      END IF

      IF (PRESENT(nsgf)) THEN
         CALL get_basis_from_container(qs_kind%basis_sets, basis_set=tmp_basis_set, &
                                       basis_type=my_basis_type)
         IF (ASSOCIATED(tmp_basis_set)) THEN
            CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, nsgf=nsgf)
         ELSE IF (ASSOCIATED(qs_kind%dftb_parameter)) THEN
            nsgf = qs_kind%dftb_parameter%natorb
         ELSE
            nsgf = 0
         END IF
      END IF

      IF (PRESENT(all_potential)) all_potential => qs_kind%all_potential
      IF (PRESENT(tnadd_potential)) tnadd_potential => qs_kind%tnadd_potential
      IF (PRESENT(gth_potential)) gth_potential => qs_kind%gth_potential
      IF (PRESENT(sgp_potential)) sgp_potential => qs_kind%sgp_potential
      IF (PRESENT(upf_potential)) upf_potential => qs_kind%upf_potential
      IF (PRESENT(cneo_potential)) cneo_potential => qs_kind%cneo_potential
      IF (PRESENT(se_parameter)) se_parameter => qs_kind%se_parameter
      IF (PRESENT(dftb_parameter)) dftb_parameter => qs_kind%dftb_parameter
      IF (PRESENT(xtb_parameter)) xtb_parameter => qs_kind%xtb_parameter
      IF (PRESENT(element_symbol)) element_symbol = qs_kind%element_symbol
      IF (PRESENT(name)) name = qs_kind%name
      IF (PRESENT(sirius_atom_file)) sirius_atom_file = qs_kind%sirius_atom_file
      IF (PRESENT(dftb3_param)) dftb3_param = qs_kind%dudq_dftb3
      IF (PRESENT(elec_conf)) elec_conf => qs_kind%elec_conf
      IF (PRESENT(alpha_core_charge)) THEN
         IF (ASSOCIATED(qs_kind%all_potential)) THEN
            CALL get_potential(potential=qs_kind%all_potential, &
                               alpha_core_charge=alpha_core_charge)
         ELSE IF (ASSOCIATED(qs_kind%gth_potential)) THEN
            CALL get_potential(potential=qs_kind%gth_potential, &
                               alpha_core_charge=alpha_core_charge)
         ELSE IF (ASSOCIATED(qs_kind%sgp_potential)) THEN
            CALL get_potential(potential=qs_kind%sgp_potential, &
                               alpha_core_charge=alpha_core_charge)
         ELSE IF (ASSOCIATED(qs_kind%cneo_potential)) THEN
            CPABORT("CNEO ALPHA CORE CHARGE NOT AVAILABLE")
         ELSE
            alpha_core_charge = 1.0_dp
         END IF
      END IF
      IF (PRESENT(ccore_charge)) THEN
         IF (ASSOCIATED(qs_kind%all_potential)) THEN
            CALL get_potential(potential=qs_kind%all_potential, &
                               ccore_charge=ccore_charge)
         ELSE IF (ASSOCIATED(qs_kind%gth_potential)) THEN
            CALL get_potential(potential=qs_kind%gth_potential, &
                               ccore_charge=ccore_charge)
         ELSE IF (ASSOCIATED(qs_kind%sgp_potential)) THEN
            CALL get_potential(potential=qs_kind%sgp_potential, &
                               ccore_charge=ccore_charge)
         ELSE IF (ASSOCIATED(qs_kind%upf_potential)) THEN
            CPABORT("UPF CCORE CHARGE NOT AVAILABLE")
         ELSE IF (ASSOCIATED(qs_kind%cneo_potential)) THEN
            CPABORT("CNEO CCORE CHARGE NOT AVAILABLE")
         ELSE
            ccore_charge = 0.0_dp
         END IF
      END IF
      IF (PRESENT(core_charge_radius)) THEN
         IF (ASSOCIATED(qs_kind%all_potential)) THEN
            CALL get_potential(potential=qs_kind%all_potential, &
                               core_charge_radius=core_charge_radius)
         ELSE IF (ASSOCIATED(qs_kind%gth_potential)) THEN
            CALL get_potential(potential=qs_kind%gth_potential, &
                               core_charge_radius=core_charge_radius)
         ELSE IF (ASSOCIATED(qs_kind%sgp_potential)) THEN
            CALL get_potential(potential=qs_kind%sgp_potential, &
                               core_charge_radius=core_charge_radius)
         ELSE IF (ASSOCIATED(qs_kind%upf_potential)) THEN
            CPABORT("UPF CORE CHARGE RADIUS NOT AVAILABLE")
         ELSE IF (ASSOCIATED(qs_kind%cneo_potential)) THEN
            CPABORT("CNEO CORE CHARGE RADIUS NOT AVAILABLE")
         ELSE
            core_charge_radius = 0.0_dp
         END IF
      END IF
      IF (PRESENT(core_charge)) THEN
         IF (ASSOCIATED(qs_kind%all_potential)) THEN
            CALL get_potential(potential=qs_kind%all_potential, &
                               zeff=core_charge)
         ELSE IF (ASSOCIATED(qs_kind%gth_potential)) THEN
            CALL get_potential(potential=qs_kind%gth_potential, &
                               zeff=core_charge)
         ELSE IF (ASSOCIATED(qs_kind%sgp_potential)) THEN
            CALL get_potential(potential=qs_kind%sgp_potential, &
                               zeff=core_charge)
         ELSE IF (ASSOCIATED(qs_kind%upf_potential)) THEN
            CPABORT("UPF CORE CHARGE NOT AVAILABLE")
         ELSE IF (ASSOCIATED(qs_kind%cneo_potential)) THEN
            CALL get_cneo_potential(potential=qs_kind%cneo_potential, &
                                    zeff=core_charge)
         ELSE
            core_charge = 0.0_dp
         END IF
      END IF

      IF (PRESENT(zatom)) THEN
         ! Retrieve information on element
         CALL get_ptable_info(qs_kind%element_symbol, ielement=zatom, found=found)
         CPASSERT(found)
      END IF

      IF (PRESENT(zeff)) THEN
         IF (ASSOCIATED(qs_kind%all_potential)) THEN
            CALL get_potential(potential=qs_kind%all_potential, zeff=zeff)
         ELSE IF (ASSOCIATED(qs_kind%gth_potential)) THEN
            CALL get_potential(potential=qs_kind%gth_potential, zeff=zeff)
         ELSE IF (ASSOCIATED(qs_kind%sgp_potential)) THEN
            CALL get_potential(potential=qs_kind%sgp_potential, zeff=zeff)
         ELSE IF (ASSOCIATED(qs_kind%upf_potential)) THEN
            zeff = qs_kind%upf_potential%zion
         ELSE IF (ASSOCIATED(qs_kind%cneo_potential)) THEN
            CALL get_cneo_potential(potential=qs_kind%cneo_potential, zeff=zeff)
         ELSE
            zeff = 0.0_dp
         END IF
      END IF

      IF (PRESENT(covalent_radius)) covalent_radius = qs_kind%covalent_radius
      IF (PRESENT(vdw_radius)) vdw_radius = qs_kind%vdw_radius

      IF (PRESENT(paw_proj_set)) paw_proj_set => qs_kind%paw_proj_set
      IF (PRESENT(paw_atom)) paw_atom = qs_kind%paw_atom
      IF (PRESENT(gpw_type_forced)) gpw_type_forced = qs_kind%gpw_type_forced
      IF (PRESENT(hard_radius)) hard_radius = qs_kind%hard_radius
      IF (PRESENT(hard0_radius)) hard0_radius = qs_kind%hard0_radius
      IF (PRESENT(max_rad_local)) max_rad_local = qs_kind%max_rad_local
      IF (PRESENT(harmonics)) harmonics => qs_kind%harmonics
      IF (PRESENT(max_s_harm)) THEN
         IF (ASSOCIATED(qs_kind%harmonics)) THEN
            max_s_harm = qs_kind%harmonics%max_s_harm
         ELSE
            max_s_harm = 0
         END IF
      END IF
      IF (PRESENT(max_iso_not0)) THEN
         IF (ASSOCIATED(qs_kind%harmonics)) THEN
            max_iso_not0 = qs_kind%harmonics%max_iso_not0
         ELSE
            max_iso_not0 = 0
         END IF
      END IF
      IF (PRESENT(grid_atom)) grid_atom => qs_kind%grid_atom
      IF (PRESENT(ngrid_ang)) ngrid_ang = qs_kind%ngrid_ang
      IF (PRESENT(ngrid_rad)) ngrid_rad = qs_kind%ngrid_rad
      IF (PRESENT(lmax_rho0)) lmax_rho0 = qs_kind%lmax_rho0
      IF (PRESENT(ghost)) ghost = qs_kind%ghost
      IF (PRESENT(monovalent)) monovalent = qs_kind%monovalent
      IF (PRESENT(floating)) floating = qs_kind%floating
      IF (PRESENT(dft_plus_u_atom)) dft_plus_u_atom = ASSOCIATED(qs_kind%dft_plus_u)
      IF (PRESENT(do_mtlr)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            do_mtlr = qs_kind%dft_plus_u%do_mtlr
         ELSE
            do_mtlr = .FALSE.
         END IF
      END IF
      IF (PRESENT(l_of_dft_plus_u)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            l_of_dft_plus_u = qs_kind%dft_plus_u%l
         ELSE
            l_of_dft_plus_u = -1
         END IF
      END IF
      IF (PRESENT(n_of_dft_plus_u)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            n_of_dft_plus_u = qs_kind%dft_plus_u%n
         ELSE
            n_of_dft_plus_u = -1
         END IF
      END IF
      IF (PRESENT(u_minus_j)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            u_minus_j = qs_kind%dft_plus_u%u_minus_j
         ELSE
            u_minus_j = 0.0_dp
         END IF
      END IF
      IF (PRESENT(u_minus_j_target)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            u_minus_j_target = qs_kind%dft_plus_u%u_minus_j_target
         ELSE
            u_minus_j_target = 0.0_dp
         END IF
      END IF
      IF (PRESENT(hund_j)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            hund_j = qs_kind%dft_plus_u%hund_j
         ELSE
            hund_j = 0.0_dp
         END IF
      END IF
      IF (PRESENT(U_of_dft_plus_u)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            U_of_dft_plus_u = qs_kind%dft_plus_u%U
         ELSE
            U_of_dft_plus_u = 0.0_dp
         END IF
      END IF
      IF (PRESENT(J_of_dft_plus_u)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            J_of_dft_plus_u = qs_kind%dft_plus_u%J
         ELSE
            J_of_dft_plus_u = 0.0_dp
         END IF
      END IF
      IF (PRESENT(alpha_of_dft_plus_u)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            alpha_of_dft_plus_u = qs_kind%dft_plus_u%alpha
         ELSE
            alpha_of_dft_plus_u = 0.0_dp
         END IF
      END IF
      IF (PRESENT(beta_of_dft_plus_u)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            beta_of_dft_plus_u = qs_kind%dft_plus_u%beta
         ELSE
            beta_of_dft_plus_u = 0.0_dp
         END IF
      END IF
      IF (PRESENT(J0_of_dft_plus_u)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            J0_of_dft_plus_u = qs_kind%dft_plus_u%J0
         ELSE
            J0_of_dft_plus_u = 0.0_dp
         END IF
      END IF
      IF (PRESENT(occupation_of_dft_plus_u)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            occupation_of_dft_plus_u = qs_kind%dft_plus_u%occupation
         ELSE
            occupation_of_dft_plus_u = -1.0_dp
         END IF
      END IF

      IF (PRESENT(init_u_ramping_each_scf)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            init_u_ramping_each_scf = qs_kind%dft_plus_u%init_u_ramping_each_scf
         ELSE
            init_u_ramping_each_scf = .FALSE.
         END IF
      END IF
      IF (PRESENT(u_ramping)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            u_ramping = qs_kind%dft_plus_u%u_ramping
         ELSE
            u_ramping = 0.0_dp
         END IF
      END IF
      IF (PRESENT(eps_u_ramping)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            eps_u_ramping = qs_kind%dft_plus_u%eps_u_ramping
         ELSE
            eps_u_ramping = 1.0E-5_dp
         END IF
      END IF
      IF (PRESENT(lr_atom)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            lr_atom = qs_kind%dft_plus_u%lr_atom
         ELSE
            lr_atom = -1
         END IF
      END IF
      IF (PRESENT(u_j_loop)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            u_j_loop = qs_kind%dft_plus_u%u_j_loop
         ELSE
            u_j_loop = .FALSE.
         END IF
      END IF
      IF (PRESENT(proj_shell_charge)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            proj_shell_charge = qs_kind%dft_plus_u%proj_shell_charge
         ELSE
            proj_shell_charge = 0.0_dp
         END IF
      END IF
      IF (PRESENT(nelec)) THEN
         NULLIFY (nelec)
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            IF (ASSOCIATED(qs_kind%dft_plus_u%nelec)) THEN
               nelec => qs_kind%dft_plus_u%nelec
            END IF
         END IF
      END IF
      IF (PRESENT(orbitals)) THEN
         NULLIFY (orbitals)
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            IF (ASSOCIATED(qs_kind%dft_plus_u%orbitals)) THEN
               orbitals => qs_kind%dft_plus_u%orbitals
            END IF
         END IF
      END IF
      IF (PRESENT(eps_scf)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            eps_scf = qs_kind%dft_plus_u%eps_scf
         ELSE
            eps_scf = 1.0E30_dp
         END IF
      END IF
      IF (PRESENT(max_scf)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            max_scf = qs_kind%dft_plus_u%max_scf
         ELSE
            max_scf = -1
         END IF
      END IF
      IF (PRESENT(smear)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            smear = qs_kind%dft_plus_u%smear
         ELSE
            smear = .FALSE.
         END IF
      END IF
      IF (PRESENT(dispersion)) dispersion => qs_kind%dispersion
      IF (PRESENT(bs_occupation)) bs_occupation = qs_kind%bs_occupation
      IF (PRESENT(addel)) addel => qs_kind%addel
      IF (PRESENT(laddel)) laddel => qs_kind%laddel
      IF (PRESENT(naddel)) naddel => qs_kind%naddel

      IF (PRESENT(magnetization)) magnetization = qs_kind%magnetization
      IF (PRESENT(sirius_magnetization_vector)) sirius_magnetization_vector = qs_kind%sirius_magnetization_vector

      IF (PRESENT(no_optimize)) no_optimize = qs_kind%no_optimize

      IF (PRESENT(reltmat)) reltmat => qs_kind%reltmat

      IF (PRESENT(ao_coef)) THEN
         NULLIFY (ao_coef)
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            IF (ASSOCIATED(qs_kind%dft_plus_u%ao_coef)) THEN
               ao_coef => qs_kind%dft_plus_u%ao_coef
            END IF
         END IF
      END IF

      IF (PRESENT(mao)) mao = qs_kind%mao

      IF (PRESENT(lmax_dftb)) lmax_dftb = qs_kind%lmax_dftb

      IF (PRESENT(pao_basis_size)) pao_basis_size = qs_kind%pao_basis_size
      IF (PRESENT(pao_model_file)) pao_model_file = qs_kind%pao_model_file
      IF (PRESENT(pao_potentials)) pao_potentials => qs_kind%pao_potentials
      IF (PRESENT(pao_descriptors)) pao_descriptors => qs_kind%pao_descriptors
   END SUBROUTINE get_qs_kind

! **************************************************************************************************
!> \brief Get attributes of an atomic kind set.
!> \param qs_kind_set ...
!> \param all_potential_present ...
!> \param tnadd_potential_present ...
!> \param gth_potential_present ...
!> \param sgp_potential_present ...
!> \param paw_atom_present ...
!> \param dft_plus_u_atom_present ...
!> \param maxcgf ...
!> \param maxsgf ...
!> \param maxco ...
!> \param maxco_proj ...
!> \param maxgtops ...
!> \param maxlgto ...
!> \param maxlprj ...
!> \param maxnset ...
!> \param maxsgf_set ...
!> \param ncgf ...
!> \param npgf ...
!> \param nset ...
!> \param nsgf ...
!> \param nshell ...
!> \param maxpol ...
!> \param maxlppl ...
!> \param maxlppnl ...
!> \param maxppnl ...
!> \param nelectron ...
!> \param maxder ...
!> \param max_ngrid_rad ...
!> \param max_sph_harm ...
!> \param maxg_iso_not0 ...
!> \param lmax_rho0 ...
!> \param basis_rcut ...
!> \param do_mtlr_present ...
!> \param basis_type ...
!> \param total_zeff_corr ... [SGh]
!> \param npgf_seg total number of primitive GTOs in "segmented contraction format"
!> \param cneo_potential_present ...
!> \param nkind_q ...
!> \param natom_q ...
! **************************************************************************************************
   SUBROUTINE get_qs_kind_set(qs_kind_set, &
                              all_potential_present, tnadd_potential_present, gth_potential_present, &
                              sgp_potential_present, paw_atom_present, dft_plus_u_atom_present, &
                              maxcgf, maxsgf, maxco, maxco_proj, maxgtops, maxlgto, maxlprj, maxnset, maxsgf_set, &
                              ncgf, npgf, nset, nsgf, nshell, maxpol, maxlppl, maxlppnl, maxppnl, &
                              nelectron, maxder, max_ngrid_rad, max_sph_harm, maxg_iso_not0, lmax_rho0, &
                              basis_rcut, do_mtlr_present, &
                              basis_type, total_zeff_corr, npgf_seg, &
                              cneo_potential_present, nkind_q, natom_q)

      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      LOGICAL, INTENT(OUT), OPTIONAL :: all_potential_present, tnadd_potential_present, &
         gth_potential_present, sgp_potential_present, paw_atom_present, dft_plus_u_atom_present
      INTEGER, INTENT(OUT), OPTIONAL :: maxcgf, maxsgf, maxco, maxco_proj, maxgtops, maxlgto, &
         maxlprj, maxnset, maxsgf_set, ncgf, npgf, nset, nsgf, nshell, maxpol, maxlppl, maxlppnl, &
         maxppnl, nelectron
      INTEGER, INTENT(IN), OPTIONAL                      :: maxder
      INTEGER, INTENT(OUT), OPTIONAL                     :: max_ngrid_rad, max_sph_harm, &
                                                            maxg_iso_not0, lmax_rho0
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: basis_rcut
      LOGICAL, INTENT(OUT), OPTIONAL                     :: do_mtlr_present
      CHARACTER(LEN=*), OPTIONAL                         :: basis_type
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: total_zeff_corr
      INTEGER, INTENT(OUT), OPTIONAL                     :: npgf_seg
      LOGICAL, INTENT(OUT), OPTIONAL                     :: cneo_potential_present
      INTEGER, INTENT(OUT), OPTIONAL                     :: nkind_q, natom_q

      CHARACTER(LEN=default_string_length)               :: my_basis_type
      INTEGER                                            :: ikind, imax, lmax_rho0_kind, &
                                                            max_iso_not0, max_s_harm, n, &
                                                            ngrid_rad, nkind, nrloc(10), &
                                                            nrpot(1:15, 0:10)
      LOGICAL                                            :: dft_plus_u_atom, do_mtlr, &
                                                            ecp_semi_local, paw_atom
      REAL(KIND=dp)                                      :: brcut, zeff, zeff_correction
      TYPE(all_potential_type), POINTER                  :: all_potential
      TYPE(cneo_potential_type), POINTER                 :: cneo_potential
      TYPE(gth_potential_type), POINTER                  :: gth_potential
      TYPE(gto_basis_set_type), POINTER                  :: tmp_basis_set
      TYPE(local_potential_type), POINTER                :: tnadd_potential
      TYPE(paw_proj_set_type), POINTER                   :: paw_proj_set
      TYPE(qs_dftb_atom_type), POINTER                   :: dftb_parameter
      TYPE(qs_kind_type), POINTER                        :: qs_kind
      TYPE(sgp_potential_type), POINTER                  :: sgp_potential

      IF (PRESENT(basis_type)) THEN
         my_basis_type = basis_type
      ELSE
         my_basis_type = "ORB"
      END IF

      IF (ASSOCIATED(qs_kind_set)) THEN

         IF (PRESENT(maxcgf)) maxcgf = 0
         IF (PRESENT(maxco)) maxco = 0
         IF (PRESENT(maxco_proj)) maxco_proj = 0
         IF (PRESENT(maxg_iso_not0)) maxg_iso_not0 = 0
         IF (PRESENT(maxgtops)) maxgtops = 0
         IF (PRESENT(maxlgto)) maxlgto = -1
         IF (PRESENT(maxlppl)) maxlppl = -1
         IF (PRESENT(maxlppnl)) maxlppnl = -1
         IF (PRESENT(maxpol)) maxpol = -1
         IF (PRESENT(maxlprj)) maxlprj = -1
         IF (PRESENT(maxnset)) maxnset = 0
         IF (PRESENT(maxppnl)) maxppnl = 0
         IF (PRESENT(maxsgf)) maxsgf = 0
         IF (PRESENT(maxsgf_set)) maxsgf_set = 0
         IF (PRESENT(ncgf)) ncgf = 0
         IF (PRESENT(nelectron)) nelectron = 0
         IF (PRESENT(npgf)) npgf = 0
         IF (PRESENT(nset)) nset = 0
         IF (PRESENT(nsgf)) nsgf = 0
         IF (PRESENT(nshell)) nshell = 0
         IF (PRESENT(all_potential_present)) all_potential_present = .FALSE.
         IF (PRESENT(tnadd_potential_present)) tnadd_potential_present = .FALSE.
         IF (PRESENT(gth_potential_present)) gth_potential_present = .FALSE.
         IF (PRESENT(sgp_potential_present)) sgp_potential_present = .FALSE.
         IF (PRESENT(cneo_potential_present)) cneo_potential_present = .FALSE.
         IF (PRESENT(nkind_q)) nkind_q = 0
         IF (PRESENT(natom_q)) natom_q = 0
         IF (PRESENT(paw_atom_present)) paw_atom_present = .FALSE.
         IF (PRESENT(max_ngrid_rad)) max_ngrid_rad = 0
         IF (PRESENT(max_sph_harm)) max_sph_harm = 0
         IF (PRESENT(lmax_rho0)) lmax_rho0 = 0
         IF (PRESENT(basis_rcut)) basis_rcut = 0.0_dp
         IF (PRESENT(total_zeff_corr)) total_zeff_corr = 0.0_dp
         IF (PRESENT(npgf_seg)) npgf_seg = 0
         IF (PRESENT(do_mtlr_present)) do_mtlr_present = .FALSE.

         nkind = SIZE(qs_kind_set)
         DO ikind = 1, nkind
            qs_kind => qs_kind_set(ikind)
            CALL get_qs_kind(qs_kind=qs_kind, &
                             all_potential=all_potential, &
                             tnadd_potential=tnadd_potential, &
                             gth_potential=gth_potential, &
                             sgp_potential=sgp_potential, &
                             cneo_potential=cneo_potential, &
                             paw_proj_set=paw_proj_set, &
                             dftb_parameter=dftb_parameter, &
                             ngrid_rad=ngrid_rad, &
                             max_s_harm=max_s_harm, &
                             max_iso_not0=max_iso_not0, &
                             paw_atom=paw_atom, &
                             dft_plus_u_atom=dft_plus_u_atom, &
                             do_mtlr=do_mtlr, &
                             lmax_rho0=lmax_rho0_kind)

            IF (PRESENT(maxlppl) .AND. ASSOCIATED(gth_potential)) THEN
               CALL get_potential(potential=gth_potential, nexp_ppl=n)
               maxlppl = MAX(maxlppl, 2*(n - 1))
            ELSE IF (PRESENT(maxlppl) .AND. ASSOCIATED(sgp_potential)) THEN
               CALL get_potential(potential=sgp_potential, nrloc=nrloc, ecp_semi_local=ecp_semi_local)
               n = MAXVAL(nrloc) - 2
               maxlppl = MAX(maxlppl, 2*(n - 1))
               IF (ecp_semi_local) THEN
                  CALL get_potential(potential=sgp_potential, sl_lmax=imax, nrpot=nrpot)
                  n = MAXVAL(nrpot) - 2
                  n = 2*(n - 1) + imax
                  maxlppl = MAX(maxlppl, n)
               END IF
            END IF

            IF (PRESENT(maxlppnl) .AND. ASSOCIATED(gth_potential)) THEN
               CALL get_potential(potential=gth_potential, lprj_ppnl_max=imax)
               maxlppnl = MAX(maxlppnl, imax)
            ELSE IF (PRESENT(maxlppnl) .AND. ASSOCIATED(sgp_potential)) THEN
               CALL get_potential(potential=sgp_potential, lmax=imax)
               maxlppnl = MAX(maxlppnl, imax)
            END IF

            IF (PRESENT(maxpol) .AND. ASSOCIATED(tnadd_potential)) THEN
               CALL get_potential(potential=tnadd_potential, npol=n)
               maxpol = MAX(maxpol, 2*(n - 1))
            END IF

            IF (PRESENT(maxco_proj) .AND. ASSOCIATED(paw_proj_set)) THEN
               CALL get_paw_proj_set(paw_proj_set=paw_proj_set, ncgauprj=imax)
               maxco_proj = MAX(maxco_proj, imax)
            END IF

            IF (PRESENT(maxlprj) .AND. ASSOCIATED(paw_proj_set)) THEN
               CALL get_paw_proj_set(paw_proj_set=paw_proj_set, maxl=imax)
               maxlprj = MAX(maxlprj, imax)
            END IF

            IF (PRESENT(maxppnl) .AND. ASSOCIATED(gth_potential)) THEN
               CALL get_potential(potential=gth_potential, nppnl=imax)
               maxppnl = MAX(maxppnl, imax)
            ELSE IF (PRESENT(maxppnl) .AND. ASSOCIATED(sgp_potential)) THEN
               CALL get_potential(potential=sgp_potential, nppnl=imax)
               maxppnl = MAX(maxppnl, imax)
            END IF

            IF (my_basis_type(1:3) == "NUC" .AND. .NOT. ASSOCIATED(cneo_potential)) THEN
               NULLIFY (tmp_basis_set)
            ELSE
               CALL get_basis_from_container(qs_kind%basis_sets, basis_set=tmp_basis_set, &
                                             basis_type=my_basis_type)
            END IF

            IF (PRESENT(maxcgf)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, ncgf=imax)
                  maxcgf = MAX(maxcgf, imax)
               ELSE IF (ASSOCIATED(qs_kind%dftb_parameter)) THEN
                  CALL get_dftb_atom_param(dftb_parameter=dftb_parameter, lmax=imax)
                  imax = ((imax + 1)*(imax + 2)*(imax + 3))/6
                  maxcgf = MAX(maxcgf, imax)
               END IF
            END IF

            IF (PRESENT(maxco)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  IF (PRESENT(maxder)) THEN
                     CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, &
                                            maxco=imax, maxder=maxder)
                  ELSE
                     CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, maxco=imax)
                  END IF
                  maxco = MAX(maxco, imax)
               END IF
               IF (ASSOCIATED(gth_potential)) THEN
                  CALL get_potential(potential=gth_potential, lprj_ppnl_max=imax)
                  maxco = MAX(maxco, ncoset(imax))
               END IF
               IF (ASSOCIATED(sgp_potential)) THEN
                  CALL get_potential(potential=sgp_potential, lmax=imax)
                  maxco = MAX(maxco, ncoset(imax))
                  CALL get_potential(potential=sgp_potential, sl_lmax=imax)
                  maxco = MAX(maxco, ncoset(imax))
               END IF
            END IF

            IF (PRESENT(maxgtops)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, maxso=imax, nset=n)
                  maxgtops = MAX(maxgtops, n*imax)
               END IF
            END IF

            IF (PRESENT(maxlgto)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, maxl=imax)
                  maxlgto = MAX(maxlgto, imax)
               ELSE IF (ASSOCIATED(qs_kind%dftb_parameter)) THEN
                  CALL get_dftb_atom_param(dftb_parameter=dftb_parameter, lmax=imax)
                  maxlgto = MAX(maxlgto, imax)
               END IF
            END IF

            IF (PRESENT(maxnset)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, nset=n)
                  maxnset = MAX(maxnset, n)
               END IF
            END IF

            IF (PRESENT(maxsgf)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, nsgf=imax)
                  maxsgf = MAX(maxsgf, imax)
               END IF
            END IF

            IF (PRESENT(maxsgf_set)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, maxsgf_set=imax)
                  maxsgf_set = MAX(maxsgf_set, imax)
               END IF
            END IF

            IF (PRESENT(ncgf)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, ncgf=n)
                  ncgf = ncgf + n*qs_kind_set(ikind)%natom
               ELSE IF (ASSOCIATED(qs_kind%dftb_parameter)) THEN
                  CALL get_dftb_atom_param(dftb_parameter=dftb_parameter, lmax=imax)
                  n = ((imax + 1)*(imax + 2)*(imax + 3))/6
                  ncgf = ncgf + n*qs_kind_set(ikind)%natom
               END IF
            END IF

            IF (PRESENT(npgf)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, npgf_sum=n)
                  npgf = npgf + n*qs_kind_set(ikind)%natom
               END IF
            END IF

            IF (PRESENT(nset)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, nset=n)
                  nset = nset + n*qs_kind_set(ikind)%natom
               END IF
            END IF

            IF (PRESENT(nsgf)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, nsgf=n)
                  nsgf = nsgf + n*qs_kind_set(ikind)%natom
               ELSE IF (ASSOCIATED(qs_kind%dftb_parameter)) THEN
                  CALL get_dftb_atom_param(dftb_parameter=dftb_parameter, natorb=n)
                  nsgf = nsgf + n*qs_kind_set(ikind)%natom
               END IF
            END IF

            IF (PRESENT(nshell)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, nshell_sum=n)
                  nshell = nshell + n*qs_kind_set(ikind)%natom
               ELSE IF (ASSOCIATED(qs_kind%dftb_parameter)) THEN
                  CALL get_dftb_atom_param(dftb_parameter=dftb_parameter, lmax=n)
                  nshell = nshell + (n + 1)*qs_kind_set(ikind)%natom
               END IF
            END IF

            IF (PRESENT(nelectron)) THEN
               IF (ASSOCIATED(qs_kind%all_potential)) THEN
                  CALL get_potential(potential=qs_kind%all_potential, &
                                     zeff=zeff, zeff_correction=zeff_correction)
               ELSE IF (ASSOCIATED(qs_kind%gth_potential)) THEN
                  CALL get_potential(potential=qs_kind%gth_potential, &
                                     zeff=zeff, zeff_correction=zeff_correction)
               ELSE IF (ASSOCIATED(qs_kind%sgp_potential)) THEN
                  CALL get_potential(potential=qs_kind%sgp_potential, &
                                     zeff=zeff, zeff_correction=zeff_correction)
               ELSE IF (ASSOCIATED(qs_kind%cneo_potential)) THEN
                  CALL get_cneo_potential(potential=qs_kind%cneo_potential, &
                                          zeff=zeff)
                  zeff_correction = 0.0_dp
               ELSE
                  zeff = 0.0_dp
                  zeff_correction = 0.0_dp
               END IF
               nelectron = nelectron + qs_kind_set(ikind)%natom*NINT(zeff - zeff_correction)
            END IF

            IF (PRESENT(basis_rcut)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, kind_radius=brcut)
                  basis_rcut = MAX(basis_rcut, brcut)
               ELSE IF (ASSOCIATED(qs_kind%dftb_parameter)) THEN
                  CALL get_dftb_atom_param(dftb_parameter=dftb_parameter, cutoff=brcut)
                  basis_rcut = MAX(basis_rcut, brcut)
               END IF
            END IF

            IF (PRESENT(total_zeff_corr)) THEN
               IF (ASSOCIATED(qs_kind%all_potential)) THEN
                  CALL get_potential(potential=qs_kind%all_potential, &
                                     zeff=zeff, zeff_correction=zeff_correction)
               ELSE IF (ASSOCIATED(qs_kind%gth_potential)) THEN
                  CALL get_potential(potential=qs_kind%gth_potential, &
                                     zeff=zeff, zeff_correction=zeff_correction)
               ELSE IF (ASSOCIATED(qs_kind%sgp_potential)) THEN
                  CALL get_potential(potential=qs_kind%sgp_potential, &
                                     zeff=zeff, zeff_correction=zeff_correction)
               ELSE
                  zeff = 0.0_dp
                  zeff_correction = 0.0_dp
               END IF
               total_zeff_corr = total_zeff_corr + qs_kind_set(ikind)%natom*zeff_correction
            END IF

            IF (PRESENT(all_potential_present)) THEN
               IF (ASSOCIATED(all_potential)) THEN
                  all_potential_present = .TRUE.
               END IF
            END IF

            IF (PRESENT(tnadd_potential_present)) THEN
               IF (ASSOCIATED(tnadd_potential)) THEN
                  tnadd_potential_present = .TRUE.
               END IF
            END IF

            IF (PRESENT(gth_potential_present)) THEN
               IF (ASSOCIATED(gth_potential)) THEN
                  gth_potential_present = .TRUE.
               END IF
            END IF

            IF (PRESENT(sgp_potential_present)) THEN
               IF (ASSOCIATED(sgp_potential)) THEN
                  sgp_potential_present = .TRUE.
               END IF
            END IF

            IF (PRESENT(cneo_potential_present)) THEN
               IF (ASSOCIATED(cneo_potential)) THEN
                  cneo_potential_present = .TRUE.
               END IF
            END IF

            IF (PRESENT(nkind_q)) THEN
               IF (ASSOCIATED(cneo_potential)) THEN
                  nkind_q = nkind_q + 1
               END IF
            END IF

            IF (PRESENT(natom_q)) THEN
               IF (ASSOCIATED(cneo_potential)) THEN
                  natom_q = natom_q + qs_kind_set(ikind)%natom
               END IF
            END IF

            IF (PRESENT(paw_atom_present)) THEN
               IF (paw_atom) THEN
                  paw_atom_present = .TRUE.
               END IF
            END IF

            IF (PRESENT(dft_plus_u_atom_present)) THEN
               IF (dft_plus_u_atom) THEN
                  dft_plus_u_atom_present = .TRUE.
               END IF
            END IF

            IF (PRESENT(do_mtlr_present)) THEN
               IF (do_mtlr) THEN
                  do_mtlr_present = .TRUE.
               END IF
            END IF

            IF (PRESENT(max_ngrid_rad)) THEN
               max_ngrid_rad = MAX(max_ngrid_rad, ngrid_rad)
            END IF

            IF (PRESENT(max_sph_harm)) THEN
               max_sph_harm = MAX(max_sph_harm, max_s_harm)
            END IF

            IF (PRESENT(maxg_iso_not0)) THEN
               maxg_iso_not0 = MAX(maxg_iso_not0, max_iso_not0)
            END IF

            IF (PRESENT(lmax_rho0)) THEN
               lmax_rho0 = MAX(lmax_rho0, lmax_rho0_kind)
            END IF

            IF (PRESENT(npgf_seg)) THEN
               IF (ASSOCIATED(tmp_basis_set)) THEN
                  CALL get_gto_basis_set(gto_basis_set=tmp_basis_set, npgf_seg_sum=n)
                  npgf_seg = npgf_seg + n*qs_kind_set(ikind)%natom
               END IF
            END IF

         END DO
      ELSE
         CPABORT("The pointer qs_kind_set is not associated")
      END IF

   END SUBROUTINE get_qs_kind_set

! **************************************************************************************************
!> \brief Initialise an atomic kind data set.
!> \param qs_kind ...
!> \author Creation (11.01.2002,MK)
!>                20.09.2002 adapted for pol/kg use, gtb
! **************************************************************************************************
   SUBROUTINE init_qs_kind(qs_kind)
      TYPE(qs_kind_type), POINTER                        :: qs_kind

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'init_qs_kind'

      CHARACTER(LEN=default_string_length)               :: basis_type
      INTEGER                                            :: handle, i
      TYPE(gto_basis_set_type), POINTER                  :: tmp_basis_set

      CALL timeset(routineN, handle)

      CPASSERT(ASSOCIATED(qs_kind))

      IF (ASSOCIATED(qs_kind%gth_potential)) THEN
         CALL init_potential(qs_kind%gth_potential)
      ELSE IF (ASSOCIATED(qs_kind%sgp_potential)) THEN
         CALL init_potential(qs_kind%sgp_potential)
      END IF

      DO i = 1, SIZE(qs_kind%basis_sets, 1)
         NULLIFY (tmp_basis_set)
         CALL get_basis_from_container(qs_kind%basis_sets, basis_set=tmp_basis_set, &
                                       inumbas=i, basis_type=basis_type)
         IF (basis_type == "") CYCLE
         IF (basis_type == "AUX") THEN
            IF (tmp_basis_set%norm_type < 0) tmp_basis_set%norm_type = 1
            CALL init_aux_basis_set(tmp_basis_set)
         ELSE
            IF (tmp_basis_set%norm_type < 0) tmp_basis_set%norm_type = 2
            CALL init_orb_basis_set(tmp_basis_set)
         END IF
      END DO

      CALL timestop(handle)

   END SUBROUTINE init_qs_kind

! **************************************************************************************************
!> \brief Initialise an atomic kind set data set.
!> \param qs_kind_set ...
!> \author - Creation (17.01.2002,MK)
!>      - 20.09.2002 para_env passed (gt)
! **************************************************************************************************
   SUBROUTINE init_qs_kind_set(qs_kind_set)

      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'init_qs_kind_set'

      INTEGER                                            :: handle, ikind
      TYPE(qs_kind_type), POINTER                        :: qs_kind

      CALL timeset(routineN, handle)

      IF (.NOT. ASSOCIATED(qs_kind_set)) THEN
         CPABORT("init_qs_kind_set: The pointer qs_kind_set is not associated")
      END IF

      DO ikind = 1, SIZE(qs_kind_set)
         qs_kind => qs_kind_set(ikind)
         CALL init_qs_kind(qs_kind)
      END DO

      CALL timestop(handle)

   END SUBROUTINE init_qs_kind_set

! **************************************************************************************************
!> \brief Resolve the active model's pseudopotential GAPW representation.
!> \param force_env_section ...
!> \return CP2K default when no GauXC model replaces the XC functional
! **************************************************************************************************
   FUNCTION skala_gapw_representation_from_input(force_env_section) RESULT(representation)
      TYPE(section_vals_type), POINTER                   :: force_env_section
      INTEGER                                            :: representation

      CHARACTER(LEN=default_path_length)                 :: model_key, model_name
      CHARACTER(LEN=default_string_length)               :: functional_key, functional_name
      INTEGER                                            :: ifun
      TYPE(section_vals_type), POINTER                   :: functional, functionals

      representation = skala_gapw_cp2k_default
      functionals => section_vals_get_subs_vals(force_env_section, "DFT%XC%XC_FUNCTIONAL")
      IF (.NOT. ASSOCIATED(functionals)) RETURN

      ifun = 0
      DO
         ifun = ifun + 1
         functional => section_vals_get_subs_vals2(functionals, i_section=ifun)
         IF (.NOT. ASSOCIATED(functional)) EXIT

         IF (functional%section%name == "SKALA_NATIVE") THEN
            CALL section_vals_val_get(functional, "PSEUDOPOTENTIAL_GAPW_REPRESENTATION", &
                                      i_val=representation)
            RETURN
         END IF
         IF (functional%section%name /= "GAUXC") CYCLE

         CALL section_vals_val_get(functional, "MODEL", c_val=model_name)
         CALL section_vals_val_get(functional, "FUNCTIONAL", c_val=functional_name)
         model_key = ADJUSTL(model_name)
         functional_key = ADJUSTL(functional_name)
         CALL uppercase(model_key)
         CALL uppercase(functional_key)
         IF (TRIM(model_key) /= "" .AND. TRIM(model_key) /= "NONE" .AND. &
             TRIM(model_key) /= TRIM(functional_key)) THEN
            CALL section_vals_val_get(functional, "PSEUDOPOTENTIAL_GAPW_REPRESENTATION", &
                                      i_val=representation)
         END IF
         RETURN
      END DO

   END FUNCTION skala_gapw_representation_from_input

! **************************************************************************************************
!> \brief ...
!> \param qs_kind_set ...
!> \param qs_control ...
!> \param force_env_section ...
!> \param modify_qs_control  whether the qs_control should be modified
! **************************************************************************************************
   SUBROUTINE init_gapw_basis_set(qs_kind_set, qs_control, force_env_section, modify_qs_control)

      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_control_type), POINTER                     :: qs_control
      TYPE(section_vals_type), POINTER                   :: force_env_section
      LOGICAL, OPTIONAL                                  :: modify_qs_control

      CHARACTER(LEN=default_string_length)               :: bsname
      INTEGER                                            :: bas1c, ikind, ilevel, nkind, &
                                                            representation
      LOGICAL                                            :: effective_force_paw, effective_gpw, gpw, &
                                                            has_pseudopotential, my_mod_control, &
                                                            paw_atom
      REAL(dp)                                           :: max_rad_local_type, rc
      TYPE(gth_potential_type), POINTER                  :: gth_potential
      TYPE(gto_basis_set_type), POINTER                  :: basis_1c, orb_basis, soft_basis
      TYPE(paw_proj_set_type), POINTER                   :: paw_proj
      TYPE(qs_kind_type), POINTER                        :: qs_kind
      TYPE(sgp_potential_type), POINTER                  :: sgp_potential

      my_mod_control = .TRUE.
      IF (PRESENT(modify_qs_control)) THEN
         my_mod_control = modify_qs_control
      END IF
      representation = skala_gapw_representation_from_input(force_env_section)

      IF (ASSOCIATED(qs_kind_set)) THEN

         IF (my_mod_control) qs_control%gapw_control%non_paw_atoms = .FALSE.
         nkind = SIZE(qs_kind_set)

         DO ikind = 1, nkind

            qs_kind => qs_kind_set(ikind)

            CALL get_qs_kind(qs_kind=qs_kind, basis_set=orb_basis)
            NULLIFY (gth_potential, sgp_potential)
            CALL get_qs_kind(qs_kind=qs_kind, hard_radius=rc, &
                             max_rad_local=max_rad_local_type, gpw_type_forced=gpw, &
                             gth_potential=gth_potential, sgp_potential=sgp_potential)

            has_pseudopotential = ASSOCIATED(gth_potential) .OR. ASSOCIATED(sgp_potential)
            effective_gpw = gpw
            effective_force_paw = qs_control%gapw_control%force_paw .OR. &
                                  ASSOCIATED(qs_kind%cneo_potential)
            IF (has_pseudopotential) THEN
               SELECT CASE (representation)
               CASE (skala_gapw_direct_valence)
                  effective_gpw = .TRUE.
                  effective_force_paw = .FALSE.
               CASE (skala_gapw_paw_one_center, skala_gapw_paw_one_center_split)
                  effective_gpw = .FALSE.
                  effective_force_paw = .TRUE.
               CASE (skala_gapw_cp2k_default)
                  CONTINUE
               CASE DEFAULT
                  CPABORT("Unknown GAUXC PSEUDOPOTENTIAL_GAPW_REPRESENTATION value")
               END SELECT
               IF (ASSOCIATED(qs_kind%cneo_potential)) THEN
                  effective_gpw = .FALSE.
                  effective_force_paw = .TRUE.
               END IF
               qs_kind%gpw_type_forced = effective_gpw
            END IF

            NULLIFY (soft_basis)
            CALL allocate_gto_basis_set(soft_basis)
            ! Quantum nuclear wave functions are very localized. Even if soft
            ! electronic basis is used, the atomic kind needs PAW treatment
            ! because the local Hartree potential is needed.
            CALL create_soft_basis(orb_basis, soft_basis, &
                                   qs_control%gapw_control%eps_fit, rc, paw_atom, &
                                   effective_force_paw, effective_gpw)
            CALL add_basis_set_to_container(qs_kind%basis_sets, soft_basis, "ORB_SOFT")
            CALL set_qs_kind(qs_kind=qs_kind, paw_atom=paw_atom)

            bas1c = qs_control%gapw_control%basis_1c
            NULLIFY (basis_1c)
            SELECT CASE (bas1c)
            CASE (gapw_1c_orb)
               ilevel = 0
            CASE (gapw_1c_small)
               ilevel = 1
            CASE (gapw_1c_medium)
               ilevel = 2
            CASE (gapw_1c_large)
               ilevel = 3
            CASE (gapw_1c_very_large)
               ilevel = 4
            CASE DEFAULT
               CPABORT("basis_1c type")
            END SELECT
            CALL remove_basis_from_container(qs_kind%basis_sets, basis_type="GAPW_1C")
            CALL create_1c_basis(orb_basis, soft_basis, basis_1c, ilevel)
            CALL get_gto_basis_set(gto_basis_set=orb_basis, name=bsname)
            basis_1c%name = TRIM(bsname)//"_1c"
            CALL add_basis_set_to_container(qs_kind%basis_sets, basis_1c, "GAPW_1C")
            IF (paw_atom) THEN
               CALL allocate_paw_proj_set(qs_kind%paw_proj_set)
               CALL get_qs_kind(qs_kind=qs_kind, paw_proj_set=paw_proj)
               CALL projectors(paw_proj, basis_1c, orb_basis, rc, qs_control, &
                               max_rad_local_type, force_env_section)
            ELSE
               IF (my_mod_control) qs_control%gapw_control%non_paw_atoms = .TRUE.
            END IF

            ! grid_atom and harmonics are allocated even if NOT PAW_ATOM
            NULLIFY (qs_kind%grid_atom, qs_kind%harmonics)
            CALL allocate_grid_atom(qs_kind%grid_atom)
            CALL allocate_harmonics_atom(qs_kind%harmonics)

         END DO

         IF (my_mod_control) THEN
            IF (qs_control%gapw_control%non_paw_atoms) THEN
               qs_control%gapw_control%nopaw_as_gpw = .TRUE.
            ELSE
               qs_control%gapw_control%nopaw_as_gpw = .FALSE.
            END IF
         END IF
      ELSE
         CPABORT("The pointer qs_kind_set is not associated")
      END IF

   END SUBROUTINE init_gapw_basis_set
! **************************************************************************************************
!> \brief ...
!> \param qs_kind_set ...
! **************************************************************************************************
   SUBROUTINE init_gapw_nlcc(qs_kind_set)

      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      INTEGER                                            :: i, ic, ikind, n_nlcc, nc, nexp_nlcc, &
                                                            nkind, nr
      INTEGER, DIMENSION(:), POINTER                     :: nct_nlcc
      LOGICAL                                            :: nlcc, nlcc_type, paw_atom
      REAL(dp)                                           :: alpha, coa, cval
      REAL(KIND=dp), DIMENSION(:), POINTER               :: a_nlcc, alpha_nlcc, c_nlcc, fe, rc, rr
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: cval_nlcc, den
      TYPE(gth_potential_type), POINTER                  :: gth_potential
      TYPE(qs_kind_type), POINTER                        :: qs_kind
      TYPE(sgp_potential_type), POINTER                  :: sgp_potential

      IF (ASSOCIATED(qs_kind_set)) THEN
         nlcc = has_nlcc(qs_kind_set)
         IF (nlcc) THEN
            nkind = SIZE(qs_kind_set)
            DO ikind = 1, nkind
               qs_kind => qs_kind_set(ikind)
               CALL get_qs_kind(qs_kind, paw_atom=paw_atom)
               IF (paw_atom) THEN
                  CALL get_qs_kind(qs_kind, gth_potential=gth_potential)
                  CALL get_qs_kind(qs_kind, sgp_potential=sgp_potential)
                  IF (ASSOCIATED(gth_potential)) THEN
                     CALL get_potential(potential=gth_potential, nlcc_present=nlcc_type, &
                                        nexp_nlcc=nexp_nlcc, alpha_nlcc=alpha_nlcc, nct_nlcc=nct_nlcc, cval_nlcc=cval_nlcc)
                     IF (nlcc_type) THEN
                        nr = qs_kind%grid_atom%nr
                        rr => qs_kind%grid_atom%rad
                        ALLOCATE (qs_kind%nlcc_pot(nr, 2), rc(nr), fe(nr))
                        den => qs_kind%nlcc_pot
                        den = 0.0_dp
                        DO i = 1, nexp_nlcc
                           alpha = alpha_nlcc(i)
                           rc(:) = rr(:)/alpha
                           fe(:) = EXP(-0.5_dp*rc(:)*rc(:))
                           nc = nct_nlcc(i)
                           DO ic = 1, nc
                              cval = cval_nlcc(ic, i)
                              coa = cval/alpha
                              den(:, 1) = den(:, 1) + fe(:)*rc**(2*ic - 2)*cval
                              den(:, 2) = den(:, 2) - fe(:)*rc**(2*ic - 1)*coa
                              IF (ic > 1) THEN
                                 den(:, 2) = den(:, 2) + REAL(2*ic - 2, dp)*fe(:)*rc**(2*ic - 3)*coa
                              END IF
                           END DO
                        END DO
                        DEALLOCATE (rc, fe)
                     END IF
                  ELSE IF (ASSOCIATED(sgp_potential)) THEN
                     CALL get_potential(potential=sgp_potential, has_nlcc=nlcc_type, &
                                        n_nlcc=n_nlcc, a_nlcc=a_nlcc, c_nlcc=c_nlcc)
                     IF (nlcc_type) THEN
                        nr = qs_kind%grid_atom%nr
                        rr => qs_kind%grid_atom%rad
                        ALLOCATE (qs_kind%nlcc_pot(nr, 2), rc(nr), fe(nr))
                        den => qs_kind%nlcc_pot
                        den = 0.0_dp
                        DO i = 1, n_nlcc
                           alpha = a_nlcc(i)
                           fe(:) = EXP(-alpha*rr(:)*rr(:))
                           cval = c_nlcc(i)
                           den(:, 1) = den(:, 1) + cval*fe(:)
                           den(:, 2) = den(:, 2) - 2.0_dp*alpha*cval*rr(:)*fe(:)
                        END DO
                        DEALLOCATE (rc, fe)
                     END IF
                  ELSE
                     ! skip
                  END IF
               END IF
            END DO
         END IF
      ELSE
         CPABORT("The pointer qs_kind_set is not associated")
      END IF

   END SUBROUTINE init_gapw_nlcc

! **************************************************************************************************
!> \brief ...
!> \param qs_kind_set ...
!> \param qs_control ...
! **************************************************************************************************
   SUBROUTINE init_cneo_basis_set(qs_kind_set, qs_control)

      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_control_type), POINTER                     :: qs_control

      INTEGER                                            :: ikind, nkind
      LOGICAL                                            :: paw_atom
      REAL(dp)                                           :: rc
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis, soft_basis
      TYPE(qs_kind_type), POINTER                        :: qs_kind

      IF (ASSOCIATED(qs_kind_set)) THEN

         nkind = SIZE(qs_kind_set)

         DO ikind = 1, nkind

            qs_kind => qs_kind_set(ikind)

            IF (ASSOCIATED(qs_kind%cneo_potential)) THEN
               CALL get_qs_kind(qs_kind=qs_kind, basis_set=orb_basis, basis_type="NUC", &
                                hard_radius=rc)

               NULLIFY (soft_basis)
               CALL allocate_gto_basis_set(soft_basis)
               CALL create_soft_basis(orb_basis, soft_basis, &
                                      qs_control%gapw_control%eps_fit/ &
                                      SQRT(qs_kind%cneo_potential%zeff), &
                                      rc, paw_atom, .TRUE., .FALSE.)
               CALL add_basis_set_to_container(qs_kind%basis_sets, soft_basis, "NUC_SOFT")
            END IF

         END DO

      ELSE
         CPABORT("The pointer qs_kind_set is not associated")
      END IF

   END SUBROUTINE init_cneo_basis_set

! **************************************************************************************************
!> \brief Select the DFT potential-file list or a per-kind override.
!> \param potential_file_names ...
!> \param dft_potential_file_names ...
!> \param kind_potential_file_name ...
! **************************************************************************************************
   SUBROUTINE set_potential_file_names(potential_file_names, dft_potential_file_names, &
                                       kind_potential_file_name)

      CHARACTER(LEN=default_path_length), DIMENSION(:), &
         INTENT(INOUT), POINTER                          :: potential_file_names
      CHARACTER(LEN=default_path_length), DIMENSION(:), &
         INTENT(IN)                                      :: dft_potential_file_names
      CHARACTER(LEN=*), INTENT(IN)                       :: kind_potential_file_name

      IF (ASSOCIATED(potential_file_names)) DEALLOCATE (potential_file_names)
      IF (kind_potential_file_name == "-") THEN
         ALLOCATE (potential_file_names(SIZE(dft_potential_file_names)))
         potential_file_names(:) = dft_potential_file_names(:)
      ELSE
         ALLOCATE (potential_file_names(1))
         potential_file_names(1) = kind_potential_file_name
      END IF

   END SUBROUTINE set_potential_file_names

! **************************************************************************************************
!> \brief Read an atomic kind data set from the input file.
!> \param qs_kind ...
!> \param kind_section ...
!> \param para_env ...
!> \param force_env_section ...
!> \param no_fail ...
!> \param method_id ...
!> \param silent ...
!> \par History
!>      - Creation (09.02.2002,MK)
!>      - 20.09.2002,gt: adapted for POL/KG use (elp_potential)
!>      - 05.03.2010: split elp_potential into fist_potential and kg_potential
! **************************************************************************************************
   SUBROUTINE read_qs_kind(qs_kind, kind_section, para_env, force_env_section, &
                           no_fail, method_id, silent)

      TYPE(qs_kind_type), INTENT(INOUT)                  :: qs_kind
      TYPE(section_vals_type), POINTER                   :: kind_section
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(section_vals_type), POINTER                   :: force_env_section
      LOGICAL, INTENT(IN)                                :: no_fail
      INTEGER, INTENT(IN)                                :: method_id
      LOGICAL, INTENT(IN)                                :: silent

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'read_qs_kind'
      INTEGER, PARAMETER                                 :: maxbas = 20

      CHARACTER(LEN=2)                                   :: element_symbol
      CHARACTER(LEN=default_path_length)                 :: kg_potential_fn_kind, potential_fn_kind
      CHARACTER(LEN=default_path_length), DIMENSION(:), &
         POINTER                                         :: dft_potential_file_names, &
                                                            potential_file_names
      CHARACTER(LEN=default_string_length)               :: akind_name, basis_type, keyword, &
                                                            kgpot_name, kgpot_type, &
                                                            potential_name, potential_type, tmp
      CHARACTER(LEN=default_string_length), DIMENSION(4) :: description
      CHARACTER(LEN=default_string_length), &
         DIMENSION(:), POINTER                           :: tmpstringlist
      CHARACTER(LEN=default_string_length), &
         DIMENSION(maxbas)                               :: basis_set_form, basis_set_name, &
                                                            basis_set_type
      INTEGER :: handle, i, i_rep, iounit, ipaodesc, ipaopot, ipos, j, jj, k_rep, l, m, &
         n_potential_files, n_rep, nb_rep, nexp, ngauss, nlcc, nloc, nnl, norbitals, npaodesc, &
         npaopot, nppnl, nspin, nu, plus_u_method_id, z
      INTEGER, DIMENSION(:), POINTER                     :: add_el, elec_conf, orbitals
      LOGICAL :: check, ecp_semi_local, explicit, explicit_basis, explicit_J, explicit_kgpot, &
         explicit_potential, explicit_U, explicit_u_m_j, l_explicit, n_explicit, nobasis, &
         nobasis_nuc, section_enabled, subsection_enabled, update_input
      REAL(KIND=dp)                                      :: alpha, ccore, mass, r, rc, &
                                                            zeff_correction
      REAL(KIND=dp), DIMENSION(6)                        :: error
      REAL(KIND=dp), DIMENSION(:), POINTER               :: a_nl, aloc, anlcc, cloc, cnlcc, nelec, &
                                                            proj_shell_charge, &
                                                            sirius_magnetization, &
                                                            tmp_perturbation_strength
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: h_nl
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: c_nl
      TYPE(atom_ecppot_type)                             :: ecppot
      TYPE(atom_sgp_potential_type)                      :: sgppot
      TYPE(atom_upfpot_type)                             :: upfpot
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set, sup_basis_set, &
                                                            tmp_basis_set
      TYPE(section_vals_type), POINTER :: basis_section, bs_section, dft_plus_u_section, &
         dft_section, enforce_occupation_section, kgpot_section, &
         minimum_tracking_linear_response_section, pao_desc_section, pao_pot_section, &
         potential_section, spin_section, tensorial_projector_section
      TYPE(sto_basis_set_type), POINTER                  :: sto_basis_set

      CALL timeset(routineN, handle)

      NULLIFY (logger)
      logger => cp_get_default_logger()
      iounit = cp_logger_get_default_io_unit(logger)

      NULLIFY (dft_potential_file_names, elec_conf, potential_file_names)

      update_input = .TRUE.
      basis_set_name(:) = ""
      basis_set_type(:) = ""
      basis_set_form(:) = ""
      potential_name = ""
      potential_type = ""
      kgpot_name = ""
      kgpot_type = ""
      kg_potential_fn_kind = "-"
      potential_fn_kind = "-"
      z = -1
      zeff_correction = 0.0_dp
      explicit = .FALSE.
      explicit_basis = .FALSE.
      explicit_J = .FALSE.
      explicit_kgpot = .FALSE.
      explicit_potential = .FALSE.
      explicit_U = .FALSE.
      explicit_u_m_j = .FALSE.

      dft_section => section_vals_get_subs_vals(force_env_section, "DFT")
      CALL section_vals_val_get(dft_section, "POTENTIAL_FILE_NAME", n_rep_val=n_potential_files)
      CPASSERT(n_potential_files > 0)
      ALLOCATE (dft_potential_file_names(n_potential_files))
      DO i = 1, n_potential_files
         CALL section_vals_val_get(dft_section, "POTENTIAL_FILE_NAME", i_rep_val=i, &
                                   c_val=dft_potential_file_names(i))
      END DO
      CALL section_vals_get(kind_section, n_repetition=n_rep)
      k_rep = -1
      akind_name = qs_kind%name
      CALL uppercase(akind_name)
      ! First we use the atom_name to find out the proper KIND section
      DO i_rep = 1, n_rep
         CALL section_vals_val_get(kind_section, "_SECTION_PARAMETERS_", &
                                   c_val=keyword, i_rep_section=i_rep)
         CALL uppercase(keyword)
         IF (keyword == akind_name) THEN
            k_rep = i_rep
            EXIT
         END IF
      END DO
      ! The search for the KIND section failed.. check for a QM/MM link atom
      IF (k_rep < 1) THEN
         ipos = INDEX(qs_kind%name, "_")
         IF (((ipos == 2) .OR. (ipos == 3)) .AND. (INDEX(qs_kind%name, "_ghost") == 0)) THEN
            ! If the atm_name could not match any KIND section it maybe be a QM/MM link atom.
            ! ghost atoms will be treated differently.
            akind_name = qs_kind%name(1:ipos - 1)
            CALL uppercase(akind_name)
            DO i_rep = 1, n_rep
               CALL section_vals_val_get(kind_section, "_SECTION_PARAMETERS_", &
                                         c_val=keyword, i_rep_section=i_rep)
               CALL uppercase(keyword)
               IF (keyword == akind_name) THEN
                  k_rep = i_rep
                  EXIT
               END IF
            END DO
         END IF
      END IF
      ! The search for the KIND section failed.. check element_symbol
      IF (k_rep < 1) THEN
         ! If it's not a link atom let's check for the element and map
         ! the KIND section to the element.
         element_symbol = qs_kind%element_symbol(1:2)
         CALL uppercase(element_symbol)
         DO i_rep = 1, n_rep
            CALL section_vals_val_get(kind_section, "_SECTION_PARAMETERS_", &
                                      c_val=keyword, i_rep_section=i_rep)
            CALL uppercase(keyword)
            IF (keyword == element_symbol) THEN
               k_rep = i_rep
               EXIT
            END IF
         END DO
      END IF
      ! In case it should not really match any possible KIND section
      ! let's look if a default one is defined..
      IF (k_rep < 1) THEN
         DO i_rep = 1, n_rep
            CALL section_vals_val_get(kind_section, "_SECTION_PARAMETERS_", &
                                      c_val=keyword, i_rep_section=i_rep)
            CALL uppercase(keyword)
            IF (keyword == "DEFAULT") THEN
               update_input = .FALSE.
               k_rep = i_rep
               EXIT
            END IF
         END DO
      END IF
      IF (k_rep < 0 .AND. (.NOT. no_fail)) THEN
         CALL cp_abort(__LOCATION__, &
                       "No &KIND section was possible to associate to the atomic kind <"// &
                       TRIM(akind_name)//">. The KIND section were also scanned for the"// &
                       " corresponding element <"//TRIM(qs_kind%element_symbol)//">"// &
                       " and for the DEFAULT section but no match was found. Check your input file!")
      END IF
      ! Retrieve information on element
      CALL get_ptable_info(qs_kind%element_symbol, ielement=z)

      ! Normal parsing of the KIND section
      IF (k_rep > 0) THEN
         ! new style basis set input
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="BASIS_SET", &
                                   explicit=explicit, &
                                   n_rep_val=nb_rep)
         IF (.NOT. explicit) nb_rep = 0
         CPASSERT(nb_rep <= maxbas)
         DO i = 1, nb_rep
            CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                      keyword_name="BASIS_SET", i_rep_val=i, c_vals=tmpstringlist)
            IF (SIZE(tmpstringlist) == 1) THEN
               ! default is orbital type and GTO
               basis_set_type(i) = "ORB"
               basis_set_form(i) = "GTO"
               basis_set_name(i) = tmpstringlist(1)
            ELSE IF (SIZE(tmpstringlist) == 2) THEN
               ! default is GTO
               basis_set_type(i) = tmpstringlist(1)
               basis_set_form(i) = "GTO"
               basis_set_name(i) = tmpstringlist(2)
            ELSE IF (SIZE(tmpstringlist) == 3) THEN
               basis_set_type(i) = tmpstringlist(1)
               basis_set_form(i) = tmpstringlist(2)
               basis_set_name(i) = tmpstringlist(3)
            ELSE
               CALL cp_abort(__LOCATION__, &
                             "invalid number of BASIS_SET keyword parameters: BASIS_SET [<TYPE>] [<FORM>] <NAME>")
            END IF
            ! check that we have a valid basis set form
            IF (basis_set_form(i) /= "GTO" .AND. basis_set_form(i) /= "STO") THEN
               CPABORT("invalid BASIS_SET FORM parameter")
            END IF
         END DO

         ! parse PAO keywords
         CALL section_vals_val_get(kind_section, keyword_name="PAO_BASIS_SIZE", i_rep_section=k_rep, &
                                   i_val=qs_kind%pao_basis_size)
         CALL section_vals_val_get(kind_section, keyword_name="PAO_MODEL_FILE", i_rep_section=k_rep, &
                                   explicit=explicit)
         IF (explicit) THEN
            CALL section_vals_val_get(kind_section, keyword_name="PAO_MODEL_FILE", i_rep_section=k_rep, &
                                      c_val=qs_kind%pao_model_file)
         END IF

         ! parse PAO_POTENTIAL sections
         pao_pot_section => section_vals_get_subs_vals(kind_section, "PAO_POTENTIAL", i_rep_section=k_rep)
         CALL section_vals_get(pao_pot_section, n_repetition=npaopot)
         ALLOCATE (qs_kind%pao_potentials(npaopot))
         DO ipaopot = 1, npaopot
            CALL section_vals_val_get(pao_pot_section, keyword_name="MAXL", i_rep_section=ipaopot, &
                                      i_val=qs_kind%pao_potentials(ipaopot)%maxl)
            CALL section_vals_val_get(pao_pot_section, keyword_name="MAX_PROJECTOR", i_rep_section=ipaopot, &
                                      i_val=qs_kind%pao_potentials(ipaopot)%max_projector)
            CALL section_vals_val_get(pao_pot_section, keyword_name="BETA", i_rep_section=ipaopot, &
                                      r_val=qs_kind%pao_potentials(ipaopot)%beta)
            CALL section_vals_val_get(pao_pot_section, keyword_name="WEIGHT", i_rep_section=ipaopot, &
                                      r_val=qs_kind%pao_potentials(ipaopot)%weight)
         END DO

         ! parse PAO_DESCRIPTOR sections
         pao_desc_section => section_vals_get_subs_vals(kind_section, "PAO_DESCRIPTOR", i_rep_section=k_rep)
         CALL section_vals_get(pao_desc_section, n_repetition=npaodesc)
         ALLOCATE (qs_kind%pao_descriptors(npaodesc))
         DO ipaodesc = 1, npaodesc
            CALL section_vals_val_get(pao_desc_section, keyword_name="BETA", i_rep_section=ipaodesc, &
                                      r_val=qs_kind%pao_descriptors(ipaodesc)%beta)
            CALL section_vals_val_get(pao_desc_section, keyword_name="SCREENING", i_rep_section=ipaodesc, &
                                      r_val=qs_kind%pao_descriptors(ipaodesc)%screening)
            CALL section_vals_val_get(pao_desc_section, keyword_name="WEIGHT", i_rep_section=ipaodesc, &
                                      r_val=qs_kind%pao_descriptors(ipaodesc)%weight)
         END DO

         ! parse ELEC_CONF
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="ELEC_CONF", n_rep_val=i)
         IF (i > 0) THEN
            CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                      keyword_name="ELEC_CONF", i_vals=elec_conf)
            CALL set_qs_kind(qs_kind, elec_conf=elec_conf)
         END IF
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="CORE_CORRECTION", r_val=zeff_correction)
         ! parse POTENTIAL
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="POTENTIAL_FILE_NAME", c_val=potential_fn_kind)
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="POTENTIAL_TYPE", c_val=potential_type)
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   explicit=explicit, keyword_name="POTENTIAL", c_vals=tmpstringlist)
         IF (explicit) THEN
            IF (SIZE(tmpstringlist) == 1) THEN
               ! old type of input: start of name defines type
               potential_name = tmpstringlist(1)
               IF (potential_type == "") THEN
                  ipos = INDEX(potential_name, "-")
                  IF (ipos > 1) THEN
                     potential_type = potential_name(:ipos - 1)
                  ELSE
                     potential_type = potential_name
                  END IF
               END IF
            ELSE IF (SIZE(tmpstringlist) == 2) THEN
               potential_type = tmpstringlist(1)
               potential_name = tmpstringlist(2)
            ELSE
               CPABORT("POTENTIAL input list is not correct")
            END IF
         END IF
         CALL uppercase(potential_type)
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="SIRIUS_ATOM_FILE", c_val=qs_kind%sirius_atom_file)
         IF (LEN_TRIM(qs_kind%sirius_atom_file) > 0 .AND. method_id /= do_method_pw) THEN
            CPABORT("SIRIUS_ATOM_FILE requires FORCE_EVAL/METHOD SIRIUS")
         END IF

         ! Parse KG POTENTIAL
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="KG_POTENTIAL_FILE_NAME", c_val=kg_potential_fn_kind)
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="KG_POTENTIAL", c_val=kgpot_name)

         ! Semi-local vs. full nonlocal form of ECPs
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="ECP_SEMI_LOCAL", l_val=ecp_semi_local)

         ! Assign atomic covalent radius
         qs_kind%covalent_radius = ptable(z)%covalent_radius*bohr
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="COVALENT_RADIUS", r_val=r)
         IF (r > 0.0_dp) qs_kind%covalent_radius = r

         ! Assign atomic van der Waals radius
         qs_kind%vdw_radius = ptable(z)%vdw_radius*bohr
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="VDW_RADIUS", r_val=r)
         IF (r > 0.0_dp) qs_kind%vdw_radius = r

         ! Assign atom dependent defaults, only H special case
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, n_rep_val=i, &
                                   keyword_name="HARD_EXP_RADIUS")
         IF (i == 0) THEN
            IF (z == 1) THEN
               qs_kind%hard_radius = 1.2_dp
            ELSE
               qs_kind%hard_radius = 0.8_dp*bohr
            END IF
         ELSE
            CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                      keyword_name="HARD_EXP_RADIUS", r_val=qs_kind%hard_radius)
         END IF

         ! assign atom dependent defaults, only H special case
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, n_rep_val=i, &
                                   keyword_name="RHO0_EXP_RADIUS")
         IF (i == 0) THEN
            qs_kind%hard0_radius = qs_kind%hard_radius
         ELSE
            CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                      keyword_name="RHO0_EXP_RADIUS", r_val=qs_kind%hard0_radius)
         END IF
         IF (qs_kind%hard_radius < qs_kind%hard0_radius) THEN
            CPABORT("rc0 should be <= rc")
         END IF

         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="MAX_RAD_LOCAL", r_val=qs_kind%max_rad_local)
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="LEBEDEV_GRID", i_val=qs_kind%ngrid_ang)
         IF (qs_kind%ngrid_ang <= 0) THEN
            CPABORT("# point lebedev grid < 0")
         END IF
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="RADIAL_GRID", i_val=qs_kind%ngrid_rad)
         IF (qs_kind%ngrid_rad <= 0) THEN
            CPABORT("# point radial grid < 0")
         END IF
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="GPW_TYPE", l_val=qs_kind%gpw_type_forced)
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="GHOST", l_val=qs_kind%ghost)
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="FLOATING_BASIS_CENTER", l_val=qs_kind%floating)
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="NO_OPTIMIZE", l_val=qs_kind%no_optimize)

         ! Magnetization
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="MAGNETIZATION", r_val=qs_kind%magnetization)
         qs_kind%sirius_magnetization_vector = [0.0_dp, 0.0_dp, qs_kind%magnetization]
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="SIRIUS_MAGNETIZATION_VECTOR", explicit=explicit)
         IF (explicit) THEN
            CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                      keyword_name="SIRIUS_MAGNETIZATION_VECTOR", r_vals=sirius_magnetization)
            IF (method_id /= do_method_pw) THEN
               CPABORT("SIRIUS_MAGNETIZATION_VECTOR requires METHOD SIRIUS")
            END IF
            CALL section_vals_val_get(force_env_section, "PW_DFT%PARAMETERS%NUM_MAG_DIMS", i_val=nspin)
            IF (nspin /= 3) THEN
               CPABORT("SIRIUS_MAGNETIZATION_VECTOR requires NUM_MAG_DIMS 3")
            END IF
            IF (.NOT. ALL(ieee_is_finite(sirius_magnetization))) THEN
               CPABORT("Nonfinite SIRIUS magnetization vector")
            END IF
            qs_kind%sirius_magnetization_vector = sirius_magnetization
         END IF
         ! DFTB3 param
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="DFTB3_PARAM", r_val=qs_kind%dudq_dftb3)
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="LMAX_DFTB", i_val=qs_kind%lmax_dftb)

         ! MAOS
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="MAO", i_val=qs_kind%mao)

         ! Use monovalent pseudopotential
         CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                   keyword_name="MONOVALENT", l_val=qs_kind%monovalent)
         IF (qs_kind%monovalent .AND. TRIM(potential_type) /= 'GTH') THEN
            CPABORT("Monovalent pseudopotentials currently implemented for GTH only!")
         END IF

         ! Read the BS subsection of the current atomic kind, if enabled
         NULLIFY (bs_section)
         bs_section => section_vals_get_subs_vals(kind_section, "BS", &
                                                  i_rep_section=k_rep)
         section_enabled = .FALSE.
         CALL section_vals_val_get(bs_section, "_SECTION_PARAMETERS_", &
                                   l_val=section_enabled)
         IF (section_enabled) THEN
            ! test for conflict with magnetization
            IF (qs_kind%magnetization /= 0.0_dp) THEN
               CALL cp_abort(__LOCATION__, "BS Section is in conflict with non-zero magnetization "// &
                             "for this atom kind.")
            END IF
            qs_kind%bs_occupation = .TRUE.
            !Alpha spin
            NULLIFY (spin_section)
            spin_section => section_vals_get_subs_vals(bs_section, "ALPHA")
            CALL section_vals_get(spin_section, explicit=explicit)
            IF (explicit) THEN
               NULLIFY (add_el)
               CALL section_vals_val_get(spin_section, &
                                         keyword_name="NEL", i_vals=add_el)
               CPASSERT(ASSOCIATED(add_el))
               ALLOCATE (qs_kind%addel(SIZE(add_el), 2))
               qs_kind%addel = 0
               qs_kind%addel(1:SIZE(add_el), 1) = add_el(1:SIZE(add_el))
               NULLIFY (add_el)
               CALL section_vals_val_get(spin_section, &
                                         keyword_name="L", i_vals=add_el)
               CPASSERT(ASSOCIATED(add_el))
               CPASSERT(SIZE(add_el) == SIZE(qs_kind%addel, 1))
               ALLOCATE (qs_kind%laddel(SIZE(add_el), 2))
               qs_kind%laddel = 0
               qs_kind%laddel(1:SIZE(add_el), 1) = add_el(1:SIZE(add_el))
               ALLOCATE (qs_kind%naddel(SIZE(add_el), 2))
               qs_kind%naddel = 0
               NULLIFY (add_el)
               CALL section_vals_val_get(spin_section, &
                                         keyword_name="N", n_rep_val=i)
               IF (i > 0) THEN
                  CALL section_vals_val_get(spin_section, &
                                            keyword_name="N", i_vals=add_el)
                  IF (SIZE(add_el) == SIZE(qs_kind%addel, 1)) THEN
                     qs_kind%naddel(1:SIZE(add_el), 1) = add_el(1:SIZE(add_el))
                  END IF
               END IF
            END IF
            ! Beta spin
            NULLIFY (spin_section)
            spin_section => section_vals_get_subs_vals(bs_section, "BETA")
            CALL section_vals_get(spin_section, explicit=explicit)
            IF (explicit) THEN
               NULLIFY (add_el)
               CALL section_vals_val_get(spin_section, &
                                         keyword_name="NEL", i_vals=add_el)
               CPASSERT(SIZE(add_el) == SIZE(qs_kind%addel, 1))
               qs_kind%addel(1:SIZE(add_el), 2) = add_el(1:SIZE(add_el))
               qs_kind%addel(:, :) = qs_kind%addel(:, :)
               NULLIFY (add_el)
               CALL section_vals_val_get(spin_section, &
                                         keyword_name="L", i_vals=add_el)
               CPASSERT(SIZE(add_el) == SIZE(qs_kind%addel, 1))
               qs_kind%laddel(1:SIZE(add_el), 2) = add_el(1:SIZE(add_el))

               CALL section_vals_val_get(spin_section, &
                                         keyword_name="N", n_rep_val=i)
               IF (i > 0) THEN
                  NULLIFY (add_el)
                  CALL section_vals_val_get(spin_section, &
                                            keyword_name="N", i_vals=add_el)
                  IF (SIZE(add_el) == SIZE(qs_kind%addel, 1)) THEN
                     qs_kind%naddel(1:SIZE(add_el), 2) = add_el(1:SIZE(add_el))
                  END IF
               END IF
            END IF
         END IF

         ! Read the DFT+U subsection of the current atomic kind, if enabled

         NULLIFY (dft_plus_u_section)
         dft_plus_u_section => section_vals_get_subs_vals(kind_section, &
                                                          subsection_name="DFT_PLUS_U", &
                                                          i_rep_section=k_rep)
         section_enabled = .FALSE.
         CALL section_vals_val_get(dft_plus_u_section, &
                                   keyword_name="_SECTION_PARAMETERS_", &
                                   l_val=section_enabled)
         IF (section_enabled) THEN
            ALLOCATE (qs_kind%dft_plus_u)
            NULLIFY (qs_kind%dft_plus_u%nelec)
            NULLIFY (qs_kind%dft_plus_u%orbitals)
            CALL section_vals_val_get(dft_plus_u_section, &
                                      keyword_name="L", &
                                      i_val=l)
            qs_kind%dft_plus_u%l = l
#if defined(__SIRIUS)
            CALL section_vals_val_get(dft_plus_u_section, &
                                      keyword_name="N", &
                                      i_val=nu)
            qs_kind%dft_plus_u%n = nu

            CALL section_vals_val_get(dft_plus_u_section, &
                                      keyword_name="U", &
                                      r_val=qs_kind%dft_plus_u%U, &
                                      explicit=explicit_U)

            CALL section_vals_val_get(dft_plus_u_section, &
                                      keyword_name="J", &
                                      r_val=qs_kind%dft_plus_u%J, &
                                      explicit=explicit_J)

            CALL section_vals_val_get(dft_plus_u_section, &
                                      keyword_name="alpha", &
                                      r_val=qs_kind%dft_plus_u%alpha)

            CALL section_vals_val_get(dft_plus_u_section, &
                                      keyword_name="beta", &
                                      r_val=qs_kind%dft_plus_u%beta)

            CALL section_vals_val_get(dft_plus_u_section, &
                                      keyword_name="J0", &
                                      r_val=qs_kind%dft_plus_u%J0)

            CALL section_vals_val_get(dft_plus_u_section, &
                                      keyword_name="occupation", &
                                      r_val=qs_kind%dft_plus_u%occupation)
#else
            nu = 0
#endif

            CALL section_vals_val_get(dft_plus_u_section, &
                                      keyword_name="U_MINUS_J", &
                                      r_val=qs_kind%dft_plus_u%u_minus_j_target, &
                                      explicit=explicit_u_m_j)

            CALL section_vals_val_get(dft_section, &
                                      keyword_name="PLUS_U_METHOD", &
                                      i_val=plus_u_method_id)

            IF (plus_u_method_id == plus_u_tensorial .OR. plus_u_method_id == plus_u_lowdin) THEN
               IF (explicit_U) THEN
                  CALL cp_abort(__LOCATION__, "Lowdin and tensorial DFT+U+J do not allow U "// &
                                "to be specified. Use U_MINUS_J and J.")
               END IF
            ELSE
               IF ((explicit_U .OR. explicit_J) .AND. explicit_u_m_j) THEN
                  CPABORT("DFT+U| specifying U or J and U_MINUS_J parameters are mutually exclusive.")
               END IF
            END IF

            ! Tensorial DFT+U+J needs N, L, J, and U_MINUS_J. Here, N, L, and J are read.
            l_explicit = .FALSE.
            n_explicit = .FALSE.
            explicit_J = .FALSE.

            IF (plus_u_method_id == plus_u_tensorial) THEN
               CALL section_vals_val_get(dft_plus_u_section, &
                                         keyword_name="L", &
                                         i_val=qs_kind%dft_plus_u%l, &
                                         explicit=l_explicit)
               CALL section_vals_val_get(dft_plus_u_section, &
                                         keyword_name="N", &
                                         i_val=qs_kind%dft_plus_u%n, &
                                         explicit=n_explicit)
               CALL section_vals_val_get(dft_plus_u_section, &
                                         keyword_name="J", &
                                         r_val=qs_kind%dft_plus_u%J, &
                                         explicit=explicit_J)
               qs_kind%dft_plus_u%hund_j = qs_kind%dft_plus_u%J
               IF (.NOT. l_explicit .OR. .NOT. n_explicit) THEN
                  CALL cp_abort(__LOCATION__, "DFT PLUS_U_METHOD TENSORIAL requires explicit L "// &
                                "and N keywords in every active DFT_PLUS_U section.")
               END IF
            END IF

            IF (plus_u_method_id == plus_u_lowdin) THEN
               CALL section_vals_val_get(dft_plus_u_section, &
                                         keyword_name="J", &
                                         r_val=qs_kind%dft_plus_u%J, &
                                         explicit=explicit_J)
               qs_kind%dft_plus_u%hund_j = qs_kind%dft_plus_u%J
            END IF

            CALL section_vals_val_get(dft_plus_u_section, &
                                      keyword_name="U_RAMPING", &
                                      r_val=qs_kind%dft_plus_u%u_ramping)
            CALL section_vals_val_get(dft_plus_u_section, &
                                      keyword_name="INIT_U_RAMPING_EACH_SCF", &
                                      l_val=qs_kind%dft_plus_u%init_u_ramping_each_scf)
            IF (qs_kind%dft_plus_u%u_ramping > 0.0_dp) THEN
               qs_kind%dft_plus_u%u_minus_j = 0.0_dp
            ELSE
               qs_kind%dft_plus_u%u_minus_j = qs_kind%dft_plus_u%u_minus_j_target
            END IF
            CALL section_vals_val_get(dft_plus_u_section, &
                                      keyword_name="EPS_U_RAMPING", &
                                      r_val=qs_kind%dft_plus_u%eps_u_ramping)

            NULLIFY (enforce_occupation_section)
            enforce_occupation_section => section_vals_get_subs_vals(dft_plus_u_section, &
                                                                     subsection_name="ENFORCE_OCCUPATION")
            subsection_enabled = .FALSE.
            CALL section_vals_val_get(enforce_occupation_section, &
                                      keyword_name="_SECTION_PARAMETERS_", &
                                      l_val=subsection_enabled)
            IF (subsection_enabled) THEN
               NULLIFY (nelec)
               CALL section_vals_val_get(enforce_occupation_section, &
                                         keyword_name="NELEC", &
                                         r_vals=nelec)
               nspin = SIZE(nelec)
               ALLOCATE (qs_kind%dft_plus_u%nelec(nspin))
               qs_kind%dft_plus_u%nelec(:) = nelec(:)
               NULLIFY (orbitals)
               CALL section_vals_val_get(enforce_occupation_section, &
                                         keyword_name="ORBITALS", &
                                         i_vals=orbitals)
               norbitals = SIZE(orbitals)
               IF (norbitals <= 0 .OR. norbitals > 2*l + 1) THEN
                  CALL cp_abort(__LOCATION__, "DFT+U| Invalid number of ORBITALS specified: "// &
                                "1 to 2*L+1 integer numbers are expected")
               END IF
               ALLOCATE (qs_kind%dft_plus_u%orbitals(norbitals))
               qs_kind%dft_plus_u%orbitals(:) = orbitals(:)
               NULLIFY (orbitals)
               DO m = 1, norbitals
                  IF (qs_kind%dft_plus_u%orbitals(m) > l) THEN
                     CPABORT("DFT+U| Invalid orbital magnetic quantum number specified: m > l")
                  END IF
                  IF (qs_kind%dft_plus_u%orbitals(m) < -l) THEN
                     CPABORT("DFT+U| Invalid orbital magnetic quantum number specified: m < -l")
                  END IF
                  DO j = 1, norbitals
                     IF (j /= m) THEN
                        IF (qs_kind%dft_plus_u%orbitals(j) == qs_kind%dft_plus_u%orbitals(m)) THEN
                           CPABORT("DFT+U| An orbital magnetic quantum number was specified twice")
                        END IF
                     END IF
                  END DO
               END DO
               CALL section_vals_val_get(enforce_occupation_section, &
                                         keyword_name="EPS_SCF", &
                                         r_val=qs_kind%dft_plus_u%eps_scf)
               CALL section_vals_val_get(enforce_occupation_section, &
                                         keyword_name="MAX_SCF", &
                                         i_val=i)
               qs_kind%dft_plus_u%max_scf = MAX(-1, i)
               CALL section_vals_val_get(enforce_occupation_section, &
                                         keyword_name="SMEAR", &
                                         l_val=qs_kind%dft_plus_u%smear)
            END IF ! subsection enabled

            NULLIFY (tensorial_projector_section)
            tensorial_projector_section => section_vals_get_subs_vals(dft_plus_u_section, &
                                                                      subsection_name="ATOMIC_PROJECTOR_TENSORIAL")
            subsection_enabled = .FALSE.
            CALL section_vals_val_get(tensorial_projector_section, &
                                      keyword_name="_SECTION_PARAMETERS_", &
                                      l_val=subsection_enabled)
            IF (subsection_enabled) THEN
               CALL section_vals_val_get(tensorial_projector_section, &
                                         keyword_name="SHELL_CHARGE", &
                                         r_vals=proj_shell_charge)
               qs_kind%dft_plus_u%proj_shell_charge = proj_shell_charge
            END IF

            NULLIFY (minimum_tracking_linear_response_section)
            minimum_tracking_linear_response_section => section_vals_get_subs_vals(dft_plus_u_section, &
                                                                                 subsection_name="MINIMUM_TRACKING_LINEAR_RESPONSE")
            subsection_enabled = .FALSE.
            CALL section_vals_val_get(minimum_tracking_linear_response_section, &
                                      keyword_name="_SECTION_PARAMETERS_", &
                                      l_val=subsection_enabled)
            IF (subsection_enabled) THEN
               qs_kind%dft_plus_u%do_mtlr = .TRUE.
               CALL section_vals_val_get(minimum_tracking_linear_response_section, &
                                         keyword_name="INDEX_PERTURBED_ATOM", &
                                         i_val=qs_kind%dft_plus_u%lr_atom)
               IF (qs_kind%dft_plus_u%lr_atom < 1) THEN
                  CPABORT("MTLR requires an explicit positive INDEX_PERTURBED_ATOM.")
               END IF
               NULLIFY (tmp_perturbation_strength)
               CALL section_vals_val_get(minimum_tracking_linear_response_section, &
                                         keyword_name="PERTURBATION_STRENGTH", &
                                         r_vals=tmp_perturbation_strength)
               IF (.NOT. ASSOCIATED(tmp_perturbation_strength)) THEN
                  CPABORT("MTLR perturbation strengths could not be read.")
               END IF
               IF (SIZE(tmp_perturbation_strength) < 3 .OR. SIZE(tmp_perturbation_strength) > 9) THEN
                  CALL cp_abort(__LOCATION__, &
                                "PERTURBATION_STRENGTH must contain between 3 and 9 values.")
               END IF
               IF (MAXVAL(tmp_perturbation_strength) - MINVAL(tmp_perturbation_strength) <= &
                   100.0_dp*EPSILON(1.0_dp)) THEN
                  CPABORT("MTLR perturbation strengths must contain distinct values.")
               END IF
               IF (ALLOCATED(qs_kind%dft_plus_u%perturbation_strength)) THEN
                  DEALLOCATE (qs_kind%dft_plus_u%perturbation_strength)
               END IF
               ALLOCATE (qs_kind%dft_plus_u%perturbation_strength(SIZE(tmp_perturbation_strength)))
               qs_kind%dft_plus_u%perturbation_strength(:) = tmp_perturbation_strength(:)
               ! section_vals_val_get returns a pointer to storage owned by the
               ! input tree. Only the copied component above is owned here.
               NULLIFY (tmp_perturbation_strength)
            END IF
         END IF ! section enabled

      END IF

      ! Allocate and initialise the orbital basis set data set structure
      CALL init_orbital_pointers(5) ! debug the SUN optimizer

      ! BASIS  and POTENTIAL read only when strictly necessary otherwise, even if not used
      ! we just print misleading informations
      explicit_basis = .FALSE.
      IF (k_rep > 0) THEN
         basis_section => section_vals_get_subs_vals(kind_section, "BASIS", i_rep_section=k_rep, &
                                                     can_return_null=.TRUE.)
         CALL section_vals_get(basis_section, explicit=explicit_basis)
      END IF

      explicit_potential = .FALSE.
      IF (k_rep > 0) THEN
         potential_section => section_vals_get_subs_vals(kind_section, "POTENTIAL", &
                                                         i_rep_section=k_rep, can_return_null=.TRUE.)
         CALL section_vals_get(potential_section, explicit=explicit_potential)
      END IF

      explicit_kgpot = .FALSE.
      IF (k_rep > 0) THEN
         kgpot_section => section_vals_get_subs_vals(kind_section, "KG_POTENTIAL", &
                                                     i_rep_section=k_rep, can_return_null=.TRUE.)
         CALL section_vals_get(kgpot_section, explicit=explicit_kgpot)
      END IF

      CALL set_potential_file_names(potential_file_names, dft_potential_file_names, potential_fn_kind)

      SELECT CASE (method_id)
      CASE (do_method_rm1, do_method_am1, do_method_mndo, do_method_pdg, do_method_pm3, do_method_pm6, &
            do_method_pm6fm, do_method_mndod, do_method_pnnl)
         ! Allocate all_potential
         CALL allocate_potential(qs_kind%all_potential)
         CALL set_default_all_potential(qs_kind%all_potential, z, zeff_correction)
         CALL get_qs_kind(qs_kind, elec_conf=elec_conf)
         IF (.NOT. ASSOCIATED(elec_conf)) THEN
            CALL get_potential(potential=qs_kind%all_potential, elec_conf=elec_conf)
            CALL set_qs_kind(qs_kind, elec_conf=elec_conf)
         END IF
         CPASSERT(.NOT. qs_kind%floating)
         IF (qs_kind%ghost) THEN
            CALL get_qs_kind(qs_kind=qs_kind, elec_conf=elec_conf)
            elec_conf(:) = 0
            CALL get_potential(potential=qs_kind%all_potential, &
                               elec_conf=elec_conf)
            elec_conf(:) = 0
            CALL set_potential(potential=qs_kind%all_potential, &
                               zeff=0.0_dp, &
                               zeff_correction=0.0_dp)
         END IF

         ! Basis set (Parameters)
         ! Setup proper semiempirical parameters
         check = .NOT. ASSOCIATED(qs_kind%se_parameter)
         CPASSERT(check)
         CALL semi_empirical_create(qs_kind%se_parameter)
         ! Check if we allow p-orbitals on H
         SELECT CASE (z)
         CASE (1)
            IF (k_rep > 0) THEN
               CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                         keyword_name="SE_P_ORBITALS_ON_H", l_val=qs_kind%se_parameter%p_orbitals_on_h)
            END IF
         CASE DEFAULT
            ! No special cases for other elements..
         END SELECT
         ! Set default parameters
         CALL section_vals_val_get(dft_section, "QS%SE%STO_NG", i_val=ngauss)
         CALL se_param_set_default(qs_kind%se_parameter, z, method_id)
         NULLIFY (tmp_basis_set)
         CALL init_se_param(qs_kind%se_parameter, tmp_basis_set, ngauss)
         CALL add_basis_set_to_container(qs_kind%basis_sets, tmp_basis_set, "ORB")
         CALL init_potential(qs_kind%all_potential, itype="BARE", &
                             zeff=qs_kind%se_parameter%zeff, zeff_correction=zeff_correction)
         qs_kind%se_parameter%zeff = qs_kind%se_parameter%zeff - zeff_correction

         check = ((potential_name /= '') .OR. explicit_potential) .AND. .NOT. silent
         IF (check) THEN
            CALL cp_warn(__LOCATION__, &
                         "Information provided in the input file regarding POTENTIAL for KIND <"// &
                         TRIM(qs_kind%name)//"> will be ignored!")
         END IF

         check = ((k_rep > 0) .OR. explicit_basis) .AND. .NOT. silent
         IF (check) THEN
            CALL cp_warn(__LOCATION__, &
                         "Information provided in the input file regarding BASIS for KIND <"// &
                         TRIM(qs_kind%name)//"> will be ignored!")
         END IF

      CASE (do_method_dftb)
         ! Allocate all_potential
         CALL allocate_potential(qs_kind%all_potential)
         CALL set_default_all_potential(qs_kind%all_potential, z, zeff_correction)
         CALL get_qs_kind(qs_kind, elec_conf=elec_conf)
         IF (.NOT. ASSOCIATED(elec_conf)) THEN
            CALL get_potential(potential=qs_kind%all_potential, elec_conf=elec_conf)
            CALL set_qs_kind(qs_kind, elec_conf=elec_conf)
         END IF
         CPASSERT(.NOT. qs_kind%floating)
         IF (qs_kind%ghost) THEN
            CALL get_qs_kind(qs_kind=qs_kind, elec_conf=elec_conf)
            elec_conf(:) = 0
            CALL get_potential(potential=qs_kind%all_potential, &
                               elec_conf=elec_conf)
            elec_conf(:) = 0
            CALL set_potential(potential=qs_kind%all_potential, &
                               zeff=0.0_dp, &
                               zeff_correction=0.0_dp)
         END IF

         check = ((potential_name /= '') .OR. explicit_potential) .AND. .NOT. silent
         IF (check) THEN
            CALL cp_warn(__LOCATION__, &
                         "Information provided in the input file regarding POTENTIAL for KIND <"// &
                         TRIM(qs_kind%name)//"> will be ignored!")
         END IF

         check = ((k_rep > 0) .OR. explicit_basis) .AND. .NOT. silent
         IF (check) THEN
            CALL cp_warn(__LOCATION__, &
                         "Information provided in the input file regarding BASIS for KIND <"// &
                         TRIM(qs_kind%name)//"> will be ignored!")
         END IF

      CASE (do_method_xtb)
         ! Allocate all_potential
         CALL allocate_potential(qs_kind%all_potential)
         CALL set_default_all_potential(qs_kind%all_potential, z, zeff_correction)
         CALL get_qs_kind(qs_kind, elec_conf=elec_conf)
         IF (.NOT. ASSOCIATED(elec_conf)) THEN
            CALL get_potential(potential=qs_kind%all_potential, elec_conf=elec_conf)
            CALL set_qs_kind(qs_kind, elec_conf=elec_conf)
         END IF
         CPASSERT(.NOT. qs_kind%floating)
         IF (qs_kind%ghost) THEN
            CALL get_qs_kind(qs_kind=qs_kind, elec_conf=elec_conf)
            elec_conf(:) = 0
            CALL get_potential(potential=qs_kind%all_potential, &
                               elec_conf=elec_conf)
            elec_conf(:) = 0
            CALL set_potential(potential=qs_kind%all_potential, &
                               zeff=0.0_dp, &
                               zeff_correction=0.0_dp)
         END IF

         check = ((potential_name /= '') .OR. explicit_potential) .AND. .NOT. silent
         IF (check) THEN
            CALL cp_warn(__LOCATION__, &
                         "Information provided in the input file regarding POTENTIAL for KIND <"// &
                         TRIM(qs_kind%name)//"> will be ignored!")
         END IF

         check = ((k_rep > 0) .OR. explicit_basis) .AND. .NOT. silent
         IF (check) THEN
            CALL cp_warn(__LOCATION__, &
                         "Information provided in the input file regarding BASIS for KIND <"// &
                         TRIM(qs_kind%name)//"> will be ignored!")
         END IF

      CASE (do_method_pw)
         ! PW DFT
         CALL section_vals_val_get(force_env_section, "PW_DFT%PARAMETERS%ELECTRONIC_STRUCTURE_METHOD", c_val=tmp)
         CALL uppercase(tmp)
         IF (TRIM(tmp) == "FULL_POTENTIAL_LAPWLO") THEN
            ! Older FP-LAPW inputs give the all-electron atom file as POTENTIAL UPF.
            IF (potential_type == "UPF" .AND. potential_name /= "" .AND. qs_kind%sirius_atom_file == "") THEN
               qs_kind%sirius_atom_file = potential_name
               potential_type = "ALL"
            END IF
            IF (LEN_TRIM(qs_kind%sirius_atom_file) == 0) THEN
               CPABORT("SIRIUS FP-LAPW requires SIRIUS_ATOM_FILE for KIND "//TRIM(qs_kind%name))
            END IF
            IF ((potential_type /= "" .AND. potential_type /= "ALL") .OR. explicit_potential) THEN
               CALL cp_abort(__LOCATION__, &
                             "SIRIUS FP-LAPW uses SIRIUS_ATOM_FILE, not a pseudopotential or POTENTIAL subsection")
            END IF
            IF (nb_rep > 0 .OR. explicit_basis) THEN
               CALL cp_abort(__LOCATION__, &
                             "SIRIUS FP-LAPW reads its orbital basis from SIRIUS_ATOM_FILE, not BASIS_SET or BASIS")
            END IF
            IF (qs_kind%ghost .OR. qs_kind%floating .OR. ABS(zeff_correction) > 0.0_dp) THEN
               CPABORT("SIRIUS FP-LAPW requires physical nuclei without KIND charge corrections")
            END IF
            CALL allocate_potential(qs_kind%all_potential)
            CALL set_default_all_potential(qs_kind%all_potential, z, zeff_correction)
            CALL get_potential(potential=qs_kind%all_potential, elec_conf=elec_conf)
            CALL set_qs_kind(qs_kind, elec_conf=elec_conf)
         ELSE
            IF (LEN_TRIM(qs_kind%sirius_atom_file) > 0) THEN
               CPABORT("SIRIUS_ATOM_FILE requires ELECTRONIC_STRUCTURE_METHOD full_potential_lapwlo")
            END IF
            ! Allocate and initialise the potential data set structure
            IF (potential_name /= '') THEN
               SELECT CASE (TRIM(potential_type))
               CASE ("ALL", "ECP", "CNEO")
                  CALL cp_abort(__LOCATION__, &
                                "PW DFT calculations only with potential type UPF or GTH possible."// &
                                " <"//TRIM(potential_type)//"> was specified "// &
                                "for the atomic kind <"//TRIM(qs_kind%name))
               CASE ("GTH")
                  CALL allocate_potential(qs_kind%gth_potential)
                  CALL read_potential(qs_kind%element_symbol, potential_name, &
                                      qs_kind%gth_potential, zeff_correction, para_env, &
                                      potential_file_names, potential_section, update_input, &
                                      monovalent=qs_kind%monovalent)
                  CALL set_potential(qs_kind%gth_potential, z=z)
                  CALL get_qs_kind(qs_kind, elec_conf=elec_conf)
                  IF (.NOT. ASSOCIATED(elec_conf)) THEN
                     CALL get_potential(potential=qs_kind%gth_potential, elec_conf=elec_conf)
                     CALL set_qs_kind(qs_kind, elec_conf=elec_conf)
                  ELSE
                     CALL set_potential(potential=qs_kind%gth_potential, elec_conf=elec_conf)
                  END IF
               CASE ("UPF")
                  ALLOCATE (qs_kind%upf_potential)
                  qs_kind%upf_potential%zion = 0
                  qs_kind%upf_potential%filename = ADJUSTL(TRIM(potential_name))
                  CALL get_qs_kind(qs_kind, elec_conf=elec_conf)
                  IF (.NOT. ASSOCIATED(elec_conf)) THEN
                     CALL set_qs_kind(qs_kind, elec_conf=qs_kind%upf_potential%econf)
                  END IF
               CASE DEFAULT
                  CALL cp_abort(__LOCATION__, &
                                "An invalid potential type <"// &
                                TRIM(potential_type)//"> was specified "// &
                                "for the atomic kind <"// &
                                TRIM(qs_kind%name))
               END SELECT
            ELSE
               CALL cp_abort(__LOCATION__, &
                             "No potential type was defined for the "// &
                             "atomic kind <"//TRIM(qs_kind%name)//">")
            END IF
         END IF

      CASE DEFAULT

         ! set ngauss for STO expansion
         CALL section_vals_val_get(dft_section, "QS%STO_NG", i_val=ngauss)
         ! Allocate and initialise the basis set data set structure
         ! first external basis sets
         DO i = 1, nb_rep
            SELECT CASE (basis_set_form(i))
            CASE ("GTO")
               NULLIFY (tmp_basis_set)
               CALL allocate_gto_basis_set(tmp_basis_set)
               CALL read_gto_basis_set(qs_kind%element_symbol, basis_set_name(i), &
                                       tmp_basis_set, para_env, dft_section)
            CASE ("STO")
               NULLIFY (sto_basis_set)
               CALL allocate_sto_basis_set(sto_basis_set)
               CALL read_sto_basis_set(qs_kind%element_symbol, basis_set_name(i), &
                                       sto_basis_set, para_env, dft_section)
               NULLIFY (tmp_basis_set)
               CALL create_gto_from_sto_basis(sto_basis_set, tmp_basis_set, ngauss)
               CALL deallocate_sto_basis_set(sto_basis_set)
            CASE DEFAULT
               CALL cp_abort(__LOCATION__, &
                             "Invalid basis set form "//TRIM(basis_set_form(i))// &
                             "for atomic kind <"//TRIM(qs_kind%name)//">")
            END SELECT
            tmp = basis_set_type(i)
            CALL uppercase(tmp)
            CALL add_basis_set_to_container(qs_kind%basis_sets, tmp_basis_set, tmp)
         END DO
         ! now explicit basis sets
         IF (explicit_basis) THEN
            CALL section_vals_get(basis_section, n_repetition=nexp)
            DO i = 1, nexp
               NULLIFY (tmp_basis_set)
               CALL allocate_gto_basis_set(tmp_basis_set)
               CALL read_gto_basis_set(qs_kind%element_symbol, basis_type, &
                                       tmp_basis_set, basis_section, i, dft_section)
               tmp = basis_type
               CALL uppercase(tmp)
               CALL add_basis_set_to_container(qs_kind%basis_sets, tmp_basis_set, tmp)
            END DO
         END IF
         ! combine multiple basis sets
         DO i = 1, SIZE(qs_kind%basis_sets)
            NULLIFY (tmp_basis_set)
            CALL get_basis_from_container(qs_kind%basis_sets, basis_set=tmp_basis_set, &
                                          inumbas=i, basis_type=basis_type)
            IF (basis_type == "") CYCLE
            jj = i
            DO j = i + 1, SIZE(qs_kind%basis_sets)
               jj = jj + 1
               NULLIFY (sup_basis_set)
               CALL get_basis_from_container(qs_kind%basis_sets, basis_set=sup_basis_set, &
                                             inumbas=jj, basis_type=tmp)
               IF (basis_type == tmp) THEN
                  ! we found a match, combine the basis sets and delete the second
                  CALL combine_basis_sets(tmp_basis_set, sup_basis_set)
                  CALL remove_basis_from_container(qs_kind%basis_sets, jj)
                  jj = jj - 1
               END IF
            END DO
            NULLIFY (sup_basis_set)
         END DO

         ! check that we have an orbital basis set
         nobasis = .TRUE.
         DO i = 1, SIZE(qs_kind%basis_sets)
            NULLIFY (tmp_basis_set)
            CALL get_basis_from_container(qs_kind%basis_sets, basis_set=tmp_basis_set, &
                                          inumbas=i, basis_type=basis_type)
            IF (basis_type == "ORB") nobasis = .FALSE.
         END DO
         IF (nobasis) THEN
            CALL cp_abort(__LOCATION__, &
                          "No basis set type was defined for the "// &
                          "atomic kind <"//TRIM(qs_kind%name)//">")
         END IF

         ! If Ghost atom we don't need to allocate/initialize anything connected to POTENTIAL
         IF (qs_kind%ghost .OR. qs_kind%floating) THEN
            IF (ASSOCIATED(qs_kind%elec_conf)) qs_kind%elec_conf = 0
         ELSE
            ! Allocate and initialise the potential data set structure
            IF ((potential_name /= '') .OR. explicit_potential) THEN
               SELECT CASE (TRIM(potential_type))
               CASE ("ALL")
                  CALL allocate_potential(qs_kind%all_potential)
                  CALL read_potential(qs_kind%element_symbol, potential_name, &
                                      qs_kind%all_potential, zeff_correction, para_env, &
                                      potential_file_names, potential_section, update_input)
                  CALL set_potential(qs_kind%all_potential, z=z)
                  CALL get_qs_kind(qs_kind, elec_conf=elec_conf)
                  IF (.NOT. ASSOCIATED(elec_conf)) THEN
                     CALL get_potential(potential=qs_kind%all_potential, elec_conf=elec_conf)
                     CALL set_qs_kind(qs_kind, elec_conf=elec_conf)
                  ELSE
                     CALL set_potential(potential=qs_kind%all_potential, elec_conf=elec_conf)
                  END IF
               CASE ("GTH")
                  CALL allocate_potential(qs_kind%gth_potential)
                  CALL read_potential(qs_kind%element_symbol, potential_name, &
                                      qs_kind%gth_potential, zeff_correction, para_env, &
                                      potential_file_names, potential_section, update_input, &
                                      monovalent=qs_kind%monovalent)
                  CALL set_potential(qs_kind%gth_potential, z=z)
                  CALL get_qs_kind(qs_kind, elec_conf=elec_conf)
                  IF (.NOT. ASSOCIATED(elec_conf)) THEN
                     CALL get_potential(potential=qs_kind%gth_potential, elec_conf=elec_conf)
                     CALL set_qs_kind(qs_kind, elec_conf=elec_conf)
                  ELSE
                     CALL set_potential(potential=qs_kind%gth_potential, elec_conf=elec_conf)
                  END IF
               CASE ("ECP")
                  CALL allocate_potential(qs_kind%sgp_potential)
                  CALL get_potential(qs_kind%sgp_potential, description=description)
                  CALL read_ecp_potential(ptable(z)%symbol, ecppot, &
                                          potential_name, potential_file_names, potential_section)
                  IF (ecp_semi_local) THEN
                     description(1) = "Semi-local Gaussian pseudopotential                     "
                     description(2) = "ECP "//TRIM(potential_name)
                     description(3) = "LIBGRPP: A. V. Oleynichenko et al., Symmetry 15 197 2023"
                     description(4) = "                                                        "
                  ELSE
                     description(4) = "ECP "//TRIM(potential_name)
                  END IF
                  CALL set_potential(qs_kind%sgp_potential, name=ecppot%pname, description=description, &
                                     zeff=ecppot%zion, z=z, ecp_local=.TRUE., ecp_semi_local=ecp_semi_local, &
                                     nloc=ecppot%nloc, nrloc=ecppot%nrloc, aloc=ecppot%aloc, bloc=ecppot%bloc, &
                                     has_nlcc=.FALSE.)
                  CALL set_potential(qs_kind%sgp_potential, sl_lmax=ecppot%lmax, &
                                     npot=ecppot%npot, nrpot=ecppot%nrpot, apot=ecppot%apot, bpot=ecppot%bpot)
                  ! convert PP
                  IF (.NOT. ecp_semi_local) THEN
                     CPABORT("ECPs are only well tested in their semi-local form")
                     CALL get_qs_kind(qs_kind, basis_set=orb_basis_set)
                     CALL sgp_construction(sgp_pot=sgppot, ecp_pot=ecppot, orb_basis=orb_basis_set, error=error)
                     IF (iounit > 0 .AND. .NOT. silent) THEN
                        WRITE (iounit, "(/,T2,'PP Transformation for ',A)") TRIM(ecppot%pname)
                        IF (sgppot%has_local) THEN
                           WRITE (iounit, "(T8,'Accuracy for local part:',T41,F10.3,'%',T61,F20.12)") error(4), error(1)
                        END IF
                        IF (sgppot%has_nonlocal) THEN
                           WRITE (iounit, "(T8,'Accuracy for nonlocal part:',T41,F10.3,'%',T61,F20.12)") error(5), error(2)
                        END IF
                        IF (sgppot%has_nlcc) THEN
                           WRITE (iounit, "(T8,'Accuracy for NLCC density:',T61,F20.12)") error(3)
                        END IF
                     END IF
                  END IF
                  IF (sgppot%has_nonlocal) THEN
                     CALL set_potential(qs_kind%sgp_potential, n_nonlocal=sgppot%n_nonlocal, lmax=sgppot%lmax, &
                                        is_nonlocal=sgppot%is_nonlocal)
                     nnl = sgppot%n_nonlocal
                     nppnl = 0
                     DO l = 0, sgppot%lmax
                        nppnl = nppnl + nnl*nco(l)
                     END DO
                     l = sgppot%lmax
                     ALLOCATE (a_nl(nnl), h_nl(nnl, 0:l), c_nl(nnl, nnl, 0:l))
                     a_nl(:) = sgppot%a_nonlocal(:)
                     h_nl(:, :) = sgppot%h_nonlocal(:, :)
                     c_nl(:, :, :) = sgppot%c_nonlocal(:, :, :)
                     CALL set_potential(qs_kind%sgp_potential, nppnl=nppnl, a_nonlocal=a_nl, h_nonlocal=h_nl, c_nonlocal=c_nl)
                  ELSE
                     CALL set_potential(qs_kind%sgp_potential, n_nonlocal=0, lmax=-1, is_nonlocal=sgppot%is_nonlocal)
                     CALL set_potential(qs_kind%sgp_potential, nppnl=0)
                  END IF
                  !
                  CPASSERT(.NOT. sgppot%has_local)
                  CPASSERT(.NOT. sgppot%has_nlcc)
                  ! core
                  rc = 0.5_dp*qs_kind%covalent_radius*angstrom
                  rc = MAX(rc, 0.2_dp)
                  rc = MIN(rc, 1.0_dp)
                  alpha = 1.0_dp/(2.0_dp*rc**2)
                  ccore = ecppot%zion*SQRT((alpha/pi)**3)
                  CALL set_potential(qs_kind%sgp_potential, alpha_core_charge=alpha, ccore_charge=ccore, &
                                     core_charge_radius=rc)
                  CALL atom_sgp_release(sgppot)
                  CALL get_qs_kind(qs_kind, elec_conf=elec_conf)
                  IF (.NOT. ASSOCIATED(elec_conf)) THEN
                     CALL set_qs_kind(qs_kind, elec_conf=ecppot%econf)
                  END IF
                  CALL get_qs_kind(qs_kind, elec_conf=elec_conf)
                  CALL set_potential(qs_kind%sgp_potential, elec_conf=elec_conf)
               CASE ("UPF")
                  CALL allocate_potential(qs_kind%sgp_potential)
                  CALL get_potential(qs_kind%sgp_potential, description=description)
                  description(4) = "UPF "//TRIM(potential_name)
                  CALL atom_read_upf(upfpot, potential_name, read_paw=.TRUE.)
                  IF (TRIM(upfpot%pseudo_type) == "NC" .OR. upfpot%is_ultrasoft .OR. upfpot%is_paw) THEN
                     ALLOCATE (qs_kind%sgp_potential%upf_data, SOURCE=upfpot)
                  END IF
                  CALL set_potential(qs_kind%sgp_potential, name=upfpot%pname, description=description, &
                                     zeff=upfpot%zion, z=z, has_nlcc=upfpot%core_correction)
                  ! convert pp
                  CALL sgp_construction(sgp_pot=sgppot, upf_pot=upfpot, error=error)
                  IF (iounit > 0 .AND. .NOT. silent) THEN
                     WRITE (iounit, "(/,T2,'PP Transformation for ',A)") TRIM(upfpot%pname)
                     IF (sgppot%has_local) THEN
                        WRITE (iounit, "(T8,'Auxiliary local Gaussian fit error:',T61,F20.12)") error(1)
                     END IF
                     IF (sgppot%has_nonlocal) THEN
                        IF (ALLOCATED(qs_kind%sgp_potential%upf_data)) THEN
                           WRITE (iounit, "(T8,'Unused nonlocal Gaussian fit error:',T61,F20.12)") error(2)
                        ELSE
                           WRITE (iounit, "(T8,'Accuracy for nonlocal part:',T61,F20.12)") error(2)
                        END IF
                     END IF
                     IF (sgppot%has_nlcc) THEN
                        WRITE (iounit, "(T8,'Accuracy for NLCC density:',T61,F20.12)") error(3)
                     END IF
                  END IF
                  IF (sgppot%has_nonlocal) THEN
                     CALL set_potential(qs_kind%sgp_potential, n_nonlocal=sgppot%n_nonlocal, lmax=sgppot%lmax, &
                                        is_nonlocal=sgppot%is_nonlocal)
                     nnl = sgppot%n_nonlocal
                     nppnl = 0
                     DO l = 0, sgppot%lmax
                        nppnl = nppnl + nnl*nco(l)
                     END DO
                     l = sgppot%lmax
                     ALLOCATE (a_nl(nnl), h_nl(nnl, 0:l), c_nl(nnl, nnl, 0:l))
                     a_nl(:) = sgppot%a_nonlocal(:)
                     h_nl(:, :) = sgppot%h_nonlocal(:, :)
                     c_nl(:, :, :) = sgppot%c_nonlocal(:, :, :)
                     CALL set_potential(qs_kind%sgp_potential, nppnl=nppnl, a_nonlocal=a_nl, h_nonlocal=h_nl, c_nonlocal=c_nl)
                  ELSE
                     CALL set_potential(qs_kind%sgp_potential, n_nonlocal=0, lmax=-1, is_nonlocal=sgppot%is_nonlocal)
                     CALL set_potential(qs_kind%sgp_potential, nppnl=0)
                  END IF
                  CPASSERT(sgppot%has_local)
                  ! core
                  rc = sgppot%ac_local
                  alpha = 1.0_dp/(2.0_dp*rc**2)
                  ccore = upfpot%zion*SQRT((alpha/pi)**3)
                  CALL set_potential(qs_kind%sgp_potential, alpha_core_charge=alpha, ccore_charge=ccore, &
                                     core_charge_radius=rc)
                  ! local potential
                  nloc = sgppot%n_local
                  ALLOCATE (aloc(nloc), cloc(nloc))
                  aloc(1:nloc) = sgppot%a_local(1:nloc)
                  cloc(1:nloc) = sgppot%c_local(1:nloc)
                  CALL set_potential(qs_kind%sgp_potential, n_local=nloc, a_local=aloc, c_local=cloc)
                  IF (sgppot%has_nlcc) THEN
                     nlcc = sgppot%n_nlcc
                     ALLOCATE (anlcc(nlcc), cnlcc(nlcc))
                     anlcc(1:nlcc) = sgppot%a_nlcc(1:nlcc)
                     cnlcc(1:nlcc) = sgppot%c_nlcc(1:nlcc)
                     CALL set_potential(qs_kind%sgp_potential, has_nlcc=.TRUE., n_nlcc=nlcc, a_nlcc=anlcc, c_nlcc=cnlcc)
                  END IF
                  CALL set_potential(qs_kind%sgp_potential, z=z)
                  CALL get_qs_kind(qs_kind, elec_conf=elec_conf)
                  IF (.NOT. ASSOCIATED(elec_conf)) THEN
                     CALL set_qs_kind(qs_kind, elec_conf=upfpot%econf)
                  END IF
                  CALL get_qs_kind(qs_kind, elec_conf=elec_conf)
                  CALL set_potential(qs_kind%sgp_potential, elec_conf=elec_conf)
                  CALL atom_release_upf(upfpot)
                  CALL atom_sgp_release(sgppot)
               CASE ("CNEO")
                  IF (zeff_correction /= 0.0_dp) THEN
                     CPABORT("CORE_CORRECTION is not compatible with CNEO")
                  END IF
                  CALL allocate_cneo_potential(qs_kind%cneo_potential)
                  CALL set_cneo_potential(qs_kind%cneo_potential, z=z)
                  mass = 0.0_dp
                  ! Input mass is the mass of the neutral atom, not the nucleus.
                  ! The mass of electrons will get subtracted later.
                  ! In principle, the most abundant pure isotope mass should be used.
                  IF (k_rep > 0) THEN
                     CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                               keyword_name="MASS", n_rep_val=i)
                     IF (i > 0) CALL section_vals_val_get(kind_section, i_rep_section=k_rep, &
                                                          keyword_name="MASS", r_val=mass)
                  END IF
                  ! Remove electron mass from atomic mass to get nuclear mass
                  IF (mass - REAL(z, dp)*0.000548579909_dp > 0.0_dp) THEN
                     mass = mass - REAL(z, dp)*0.000548579909_dp
                     CALL set_cneo_potential(qs_kind%cneo_potential, mass=mass)
                  END IF
                  ! In case the mass is not set by user, get the default mass from z
                  CALL get_cneo_potential(qs_kind%cneo_potential, mass=mass)
                  ! Warn if the mass is from ptable
                  IF (ABS(mass + REAL(z, dp)*0.000548579909_dp - ptable(z)%amass) < 1.e-4_dp) THEN
                     CALL cp_warn(__LOCATION__, &
                                  "Atomic mass of the atomic kind <"//TRIM(qs_kind%name)// &
                                  "> is very close to its average mass. Is it a pure isotope? "// &
                                  "Pure isotopes are preferable for CNEO. "// &
                                  "(e.g., mass of 1H is 1.007825, not 1.00794)")
                  END IF
                  CALL get_qs_kind(qs_kind, elec_conf=elec_conf)
                  IF (.NOT. ASSOCIATED(elec_conf)) THEN
                     CALL get_cneo_potential(potential=qs_kind%cneo_potential, elec_conf=elec_conf)
                     CALL set_qs_kind(qs_kind, elec_conf=elec_conf)
                  ELSE
                     CALL set_cneo_potential(potential=qs_kind%cneo_potential, elec_conf=elec_conf)
                  END IF
               CASE DEFAULT
                  CALL cp_abort(__LOCATION__, &
                                "An invalid potential type <"// &
                                TRIM(potential_name)//"> was specified "// &
                                "for the atomic kind <"// &
                                TRIM(qs_kind%name))
               END SELECT
            ELSE
               CALL cp_abort(__LOCATION__, &
                             "No potential type was defined for the "// &
                             "atomic kind <"//TRIM(qs_kind%name)//">")
            END IF

            CALL check_potential_basis_compatibility(qs_kind)

            ! Allocate and initialise the potential data set structure
            IF ((kgpot_name /= '') .OR. explicit_kgpot) THEN
               ipos = INDEX(kgpot_name, "-")
               IF (ipos > 1) THEN
                  kgpot_type = kgpot_name(:ipos - 1)
               ELSE
                  kgpot_type = kgpot_name
               END IF
               CALL uppercase(kgpot_type)

               SELECT CASE (TRIM(kgpot_type))
               CASE ("TNADD")
                  CALL set_potential_file_names(potential_file_names, dft_potential_file_names, &
                                                kg_potential_fn_kind)
                  CALL allocate_potential(qs_kind%tnadd_potential)
                  CALL read_potential(qs_kind%element_symbol, kgpot_name, &
                                      qs_kind%tnadd_potential, para_env, &
                                      potential_file_names, kgpot_section, update_input)
               CASE ("NONE")
                  NULLIFY (qs_kind%tnadd_potential)
               CASE DEFAULT
                  CALL cp_abort(__LOCATION__, &
                                "An invalid kg_potential type <"// &
                                TRIM(potential_name)//"> was specified "// &
                                "for the atomic kind <"// &
                                TRIM(qs_kind%name))
               END SELECT
            END IF
         END IF

         ! check that we have a nuclear orbital basis set if CNEO is requested
         nobasis_nuc = ASSOCIATED(qs_kind%cneo_potential)
         DO i = 1, SIZE(qs_kind%basis_sets)
            NULLIFY (tmp_basis_set)
            CALL get_basis_from_container(qs_kind%basis_sets, basis_set=tmp_basis_set, &
                                          inumbas=i, basis_type=basis_type)
            IF (basis_type == "NUC") THEN
               nobasis_nuc = .FALSE.
               IF (.NOT. ASSOCIATED(qs_kind%cneo_potential)) THEN
                  CALL cp_warn(__LOCATION__, &
                               "POTENTIAL is not set to CNEO, NUC type basis set for KIND <"// &
                               TRIM(qs_kind%name)//"> will be ignored!")
               END IF
            END IF
         END DO
         IF (nobasis_nuc) THEN
            CALL cp_abort(__LOCATION__, &
                          "No NUC type basis set was defined for the "// &
                          "atomic kind <"//TRIM(qs_kind%name)//">, which is required by "// &
                          "POTENTIAL CNEO.")
         END IF
      END SELECT

      DEALLOCATE (dft_potential_file_names, potential_file_names)
      CALL timestop(handle)

   END SUBROUTINE read_qs_kind

! **************************************************************************************************
!> \brief Ensure pseudo-potential and basis set were optimized for same number of valence electrons
!> \param qs_kind ...
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE check_potential_basis_compatibility(qs_kind)
      TYPE(qs_kind_type), INTENT(INOUT)                  :: qs_kind

      CHARACTER(LEN=default_string_length)               :: name
      INTEGER                                            :: nbs, npp
      TYPE(gth_potential_type), POINTER                  :: gth_potential
      TYPE(gto_basis_set_type), POINTER                  :: basis_set

      CALL get_qs_kind(qs_kind, name=name, gth_potential=gth_potential, basis_set=basis_set)

      npp = -1; nbs = -1
      IF (ASSOCIATED(gth_potential)) THEN
         npp = parse_valence_electrons(gth_potential%aliases)
      END IF
      IF (ASSOCIATED(basis_set)) THEN
         nbs = parse_valence_electrons(basis_set%aliases)
      END IF

      IF (npp >= 0 .AND. nbs >= 0 .AND. npp /= nbs) THEN
         CALL cp_abort(__LOCATION__, "Basis-set and pseudo-potential of atomic kind '"//TRIM(name)//"'"// &
                       " were optimized for different valence electron numbers.")
      END IF

   END SUBROUTINE check_potential_basis_compatibility

! **************************************************************************************************
!> \brief Tries to parse valence eletron number using "-QXXX" notation, returns -1 if not found.
!> \param string ...
!> \return ...
!> \author Ole Schuett
! **************************************************************************************************
   FUNCTION parse_valence_electrons(string) RESULT(n)
      CHARACTER(*)                                       :: string
      INTEGER                                            :: n

      INTEGER                                            :: i, istat, j

      i = INDEX(string, "-Q", .TRUE.)
      IF (i == 0) THEN
         n = -1
      ELSE
         j = SCAN(string(i + 2:), "- ")
         READ (string(i + 2:i + j), '(I3)', iostat=istat) n
         IF (istat /= 0) n = -1
      END IF

   END FUNCTION parse_valence_electrons

! **************************************************************************************************
!> \brief Read an atomic kind set data set from the input file.
!> \param qs_kind_set ...
!> \param atomic_kind_set ...
!> \param kind_section ...
!> \param para_env ...
!> \param force_env_section ...
!> \param silent ...
! **************************************************************************************************
   SUBROUTINE create_qs_kind_set(qs_kind_set, atomic_kind_set, kind_section, para_env, &
                                 force_env_section, silent)

      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(section_vals_type), POINTER                   :: kind_section
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(section_vals_type), POINTER                   :: force_env_section
      LOGICAL, INTENT(IN)                                :: silent

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_qs_kind_set'

      INTEGER                                            :: handle, ikind, method, nkind, qs_method
      LOGICAL                                            :: no_fail

      CALL timeset(routineN, handle)

      IF (ASSOCIATED(qs_kind_set)) CPABORT("create_qs_kind_set: qs_kind_set already associated")
      IF (.NOT. ASSOCIATED(atomic_kind_set)) CPABORT("create_qs_kind_set: atomic_kind_set not associated")

      no_fail = .FALSE.

      ! Between all methods only SE and DFTB/xTB may not need a KIND section.
      CALL section_vals_val_get(force_env_section, "METHOD", i_val=method)
      IF (method == do_qs) THEN
         CALL section_vals_val_get(force_env_section, "DFT%QS%METHOD", i_val=qs_method)
         SELECT CASE (qs_method)
         CASE (do_method_mndo, do_method_am1, do_method_pm3, do_method_pm6fm, do_method_pm6, &
               do_method_pdg, do_method_rm1, do_method_mndod, do_method_pnnl)
            no_fail = .TRUE.
         CASE (do_method_dftb)
            no_fail = .TRUE.
         CASE (do_method_xtb)
            no_fail = .TRUE.
         END SELECT
      ELSE IF (method == do_sirius) THEN
         qs_method = do_method_pw
      ELSE
         qs_method = method
      END IF

      nkind = SIZE(atomic_kind_set)
      ALLOCATE (qs_kind_set(nkind))

      DO ikind = 1, nkind
         qs_kind_set(ikind)%name = atomic_kind_set(ikind)%name
         qs_kind_set(ikind)%element_symbol = atomic_kind_set(ikind)%element_symbol
         qs_kind_set(ikind)%natom = atomic_kind_set(ikind)%natom
         CALL read_qs_kind(qs_kind_set(ikind), kind_section, para_env, force_env_section, &
                           no_fail, qs_method, silent)
      END DO

      CALL timestop(handle)

   END SUBROUTINE create_qs_kind_set

! **************************************************************************************************
!> \brief This routines should perform only checks. no settings are allowed at
!>     this level anymore..
!> \param qs_kind ...
!> \param dft_control ...
!> \param subsys_section ...
! **************************************************************************************************
   SUBROUTINE check_qs_kind(qs_kind, dft_control, subsys_section)

      TYPE(qs_kind_type), POINTER                        :: qs_kind
      TYPE(dft_control_type), INTENT(IN)                 :: dft_control
      TYPE(section_vals_type), POINTER                   :: subsys_section

      INTEGER                                            :: gfn_type
      LOGICAL                                            :: defined
      TYPE(qs_dftb_atom_type), POINTER                   :: dftb_parameter
      TYPE(semi_empirical_type), POINTER                 :: se_parameter
      TYPE(xtb_atom_type), POINTER                       :: xtb_parameter

      IF (dft_control%qs_control%semi_empirical) THEN
         CALL get_qs_kind(qs_kind, se_parameter=se_parameter)
         CPASSERT(ASSOCIATED(se_parameter))
         CALL get_se_param(se_parameter, defined=defined)
         CPASSERT(defined)
         CALL write_se_param(se_parameter, subsys_section)
      ELSE IF (dft_control%qs_control%dftb) THEN
         CALL get_qs_kind(qs_kind, dftb_parameter=dftb_parameter)
         CPASSERT(ASSOCIATED(dftb_parameter))
         CALL get_dftb_atom_param(dftb_parameter, defined=defined)
         CPASSERT(defined)
         CALL write_dftb_atom_param(dftb_parameter, subsys_section)
      ELSE IF (dft_control%qs_control%xtb) THEN
         IF (.NOT. (dft_control%qs_control%xtb_control%do_tblite)) THEN
            CALL get_qs_kind(qs_kind, xtb_parameter=xtb_parameter)
            CPASSERT(ASSOCIATED(xtb_parameter))
            gfn_type = dft_control%qs_control%xtb_control%gfn_type
            CALL write_xtb_atom_param(xtb_parameter, gfn_type, subsys_section)
         END IF
      END IF

   END SUBROUTINE check_qs_kind

! **************************************************************************************************
!> \brief ...
!> \param qs_kind_set ...
!> \param dft_control ...
!> \param subsys_section ...
! **************************************************************************************************
   SUBROUTINE check_qs_kind_set(qs_kind_set, dft_control, subsys_section)

      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(dft_control_type), INTENT(IN)                 :: dft_control
      TYPE(section_vals_type), POINTER                   :: subsys_section

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'check_qs_kind_set'

      INTEGER                                            :: handle, ikind, nkind
      TYPE(qs_kind_type), POINTER                        :: qs_kind

      CALL timeset(routineN, handle)
      IF (ASSOCIATED(qs_kind_set)) THEN
         nkind = SIZE(qs_kind_set)
         DO ikind = 1, nkind
            qs_kind => qs_kind_set(ikind)
            CALL check_qs_kind(qs_kind, dft_control, subsys_section)
         END DO
         IF (dft_control%qs_control%xtb) THEN
            CALL write_xtb_kab_param(qs_kind_set, subsys_section, &
                                     dft_control%qs_control%xtb_control)
         END IF
      ELSE
         CPABORT("The pointer qs_kind_set is not associated")
      END IF
      CALL timestop(handle)
   END SUBROUTINE check_qs_kind_set

! **************************************************************************************************
!> \brief ...
!> \param qs_kind_set ...
!> \param subsys_section ...
!> \param xtb_control ...
! **************************************************************************************************
   SUBROUTINE write_xtb_kab_param(qs_kind_set, subsys_section, xtb_control)

      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(section_vals_type), POINTER                   :: subsys_section
      TYPE(xtb_control_type), POINTER                    :: xtb_control

      CHARACTER(LEN=default_string_length)               :: aname, bname
      INTEGER                                            :: ikind, io_unit, jkind, nkind, za, zb
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(qs_kind_type), POINTER                        :: qs_kinda, qs_kindb
      TYPE(xtb_atom_type), POINTER                       :: xtb_parameter_a, xtb_parameter_b

      NULLIFY (logger)
      logger => cp_get_default_logger()
      IF (BTEST(cp_print_key_should_output(logger%iter_info, subsys_section, &
                                           "PRINT%KINDS/POTENTIAL"), cp_p_file)) THEN

         io_unit = cp_print_key_unit_nr(logger, subsys_section, "PRINT%KINDS", extension=".Log")
         IF (io_unit > 0) THEN

            WRITE (io_unit, "(/,T2,A)") "xTB| Kab parameters"
            nkind = SIZE(qs_kind_set)
            DO ikind = 1, nkind
               qs_kinda => qs_kind_set(ikind)
               CALL get_qs_kind(qs_kinda, xtb_parameter=xtb_parameter_a)
               CALL get_xtb_atom_param(xtb_parameter_a, aname=aname, z=za)
               DO jkind = ikind, nkind
                  qs_kindb => qs_kind_set(jkind)
                  CALL get_qs_kind(qs_kindb, xtb_parameter=xtb_parameter_b)
                  CALL get_xtb_atom_param(xtb_parameter_b, aname=bname, z=zb)
                  WRITE (io_unit, "(A,T10,A15,T25,A15,T71,F10.3)") &
                     "    Kab:", TRIM(aname), TRIM(bname), xtb_set_kab(za, zb, xtb_control)
               END DO
            END DO
            WRITE (io_unit, *)

         END IF

         CALL cp_print_key_finished_output(io_unit, logger, subsys_section, "PRINT%KINDS")
      END IF

   END SUBROUTINE write_xtb_kab_param

! **************************************************************************************************
!> \brief Set the components of an atomic kind data set.
!> \param qs_kind ...
!> \param paw_atom ...
!> \param ghost ...
!> \param floating ...
!> \param hard_radius ...
!> \param hard0_radius ...
!> \param covalent_radius ...
!> \param vdw_radius ...
!> \param lmax_rho0 ...
!> \param zeff ...
!> \param no_optimize ...
!> \param dispersion ...
!> \param u_minus_j ...
!> \param hund_j ...
!> \param reltmat ...
!> \param dftb_parameter ...
!> \param xtb_parameter ...
!> \param elec_conf ...
!> \param pao_basis_size ...
! **************************************************************************************************
   SUBROUTINE set_qs_kind(qs_kind, paw_atom, ghost, floating, hard_radius, hard0_radius, &
                          covalent_radius, vdw_radius, lmax_rho0, zeff, &
                          no_optimize, dispersion, u_minus_j, hund_j, reltmat, &
                          dftb_parameter, xtb_parameter, &
                          elec_conf, pao_basis_size)

      TYPE(qs_kind_type), INTENT(INOUT)                  :: qs_kind
      LOGICAL, INTENT(IN), OPTIONAL                      :: paw_atom, ghost, floating
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: hard_radius, hard0_radius, &
                                                            covalent_radius, vdw_radius
      INTEGER, INTENT(IN), OPTIONAL                      :: lmax_rho0
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: zeff
      LOGICAL, INTENT(IN), OPTIONAL                      :: no_optimize
      TYPE(qs_atom_dispersion_type), OPTIONAL, POINTER   :: dispersion
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: u_minus_j, hund_j
      REAL(KIND=dp), DIMENSION(:, :), OPTIONAL, POINTER  :: reltmat
      TYPE(qs_dftb_atom_type), OPTIONAL, POINTER         :: dftb_parameter
      TYPE(xtb_atom_type), OPTIONAL, POINTER             :: xtb_parameter
      INTEGER, DIMENSION(:), INTENT(IN), OPTIONAL        :: elec_conf
      INTEGER, INTENT(IN), OPTIONAL                      :: pao_basis_size

      IF (PRESENT(dftb_parameter)) qs_kind%dftb_parameter => dftb_parameter
      IF (PRESENT(xtb_parameter)) qs_kind%xtb_parameter => xtb_parameter
      IF (PRESENT(elec_conf)) THEN
         IF (ASSOCIATED(qs_kind%elec_conf)) THEN
            DEALLOCATE (qs_kind%elec_conf)
         END IF
         ALLOCATE (qs_kind%elec_conf(0:SIZE(elec_conf) - 1))
         qs_kind%elec_conf(:) = elec_conf(:)
      END IF
      IF (PRESENT(paw_atom)) qs_kind%paw_atom = paw_atom
      IF (PRESENT(hard_radius)) qs_kind%hard_radius = hard_radius
      IF (PRESENT(hard0_radius)) qs_kind%hard0_radius = hard0_radius
      IF (PRESENT(covalent_radius)) qs_kind%covalent_radius = covalent_radius
      IF (PRESENT(vdw_radius)) qs_kind%vdw_radius = vdw_radius
      IF (PRESENT(lmax_rho0)) qs_kind%lmax_rho0 = lmax_rho0
      IF (PRESENT(zeff)) THEN
         IF (ASSOCIATED(qs_kind%all_potential)) THEN
            CALL set_potential(potential=qs_kind%all_potential, zeff=zeff)
         ELSE IF (ASSOCIATED(qs_kind%gth_potential)) THEN
            CALL set_potential(potential=qs_kind%gth_potential, zeff=zeff)
         ELSE IF (ASSOCIATED(qs_kind%sgp_potential)) THEN
            CALL set_potential(potential=qs_kind%sgp_potential, zeff=zeff)
         ELSE IF (ASSOCIATED(qs_kind%cneo_potential)) THEN
            CPABORT("CNEO potential ZEFF should not be manually set")
         END IF
      END IF
      IF (PRESENT(ghost)) qs_kind%ghost = ghost

      IF (PRESENT(floating)) qs_kind%floating = floating

      IF (PRESENT(no_optimize)) qs_kind%no_optimize = no_optimize

      IF (PRESENT(dispersion)) qs_kind%dispersion => dispersion

      IF (PRESENT(u_minus_j)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            qs_kind%dft_plus_u%u_minus_j = u_minus_j
         END IF
      END IF

      IF (PRESENT(hund_j)) THEN
         IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
            qs_kind%dft_plus_u%hund_j = hund_j
         END IF
      END IF

      IF (PRESENT(reltmat)) qs_kind%reltmat => reltmat

      IF (PRESENT(pao_basis_size)) qs_kind%pao_basis_size = pao_basis_size

   END SUBROUTINE set_qs_kind

! **************************************************************************************************
!> \brief Write an atomic kind data set to the output unit.
!> \param qs_kind ...
!> \param kind_number ...
!> \param output_unit ...
!> \par History
!>      Creation (09.02.2002,MK)
! **************************************************************************************************
   SUBROUTINE write_qs_kind(qs_kind, kind_number, output_unit)

      TYPE(qs_kind_type), POINTER                        :: qs_kind
      INTEGER, INTENT(IN)                                :: kind_number, output_unit

      CHARACTER(LEN=3)                                   :: yon
      CHARACTER(LEN=default_string_length)               :: basis_type, bstring
      INTEGER                                            :: ibas
      LOGICAL                                            :: do_print
      TYPE(gto_basis_set_type), POINTER                  :: tmp_basis

      IF (output_unit > 0) THEN

         IF (ASSOCIATED(qs_kind)) THEN
            WRITE (UNIT=output_unit, FMT="(/,T2,I2,A,T57,A,T75,I6)") &
               kind_number, ". Atomic kind: "//TRIM(qs_kind%name), &
               "Number of atoms: ", qs_kind%natom

            DO ibas = 1, SIZE(qs_kind%basis_sets, 1)
               NULLIFY (tmp_basis)
               CALL get_basis_from_container(qs_kind%basis_sets, basis_set=tmp_basis, &
                                             inumbas=ibas, basis_type=basis_type)
               do_print = .TRUE.
               SELECT CASE (basis_type)
               CASE DEFAULT
                  bstring = "Basis Set"
                  do_print = .FALSE.
               CASE ("ORB")
                  bstring = "Orbital Basis Set"
               CASE ("ORB_SOFT")
                  bstring = "GAPW Soft Basis Set"
                  do_print = .FALSE.
               CASE ("AUX")
                  bstring = "Auxiliary Basis Set"
               CASE ("MIN")
                  bstring = "Minimal Basis Set"
               CASE ("RI_AUX")
                  bstring = "RI Auxiliary Basis Set"
               CASE ("AUX_FIT")
                  bstring = "Auxiliary Fit Basis Set"
               CASE ("LRI_AUX")
                  bstring = "LRI Basis Set"
               CASE ("P_LRI_AUX")
                  bstring = "LRI Basis Set for TDDFPT"
               CASE ("RI_XAS")
                  bstring = "RI XAS Basis Set"
               CASE ("RI_HFX")
                  bstring = "RI HFX Basis Set"
               CASE ("NUC")
                  bstring = "Nuclear Basis Set"
                  do_print = .FALSE.
               CASE ("NUC_SOFT")
                  bstring = "Nuclear Soft Basis Set"
                  do_print = .FALSE.
               END SELECT

               IF (do_print) THEN
                  CALL write_orb_basis_set(tmp_basis, output_unit, bstring)
               END IF

            END DO

            IF (qs_kind%ghost) THEN
               WRITE (UNIT=output_unit, FMT="(/,T6,A)") &
                  "The atoms of this atomic kind are GHOST atoms!"
            END IF
            IF (qs_kind%monovalent) THEN
               WRITE (UNIT=output_unit, FMT="(/,T6,A)") &
                  "The atoms of this atomic kind are MONOVALENT!"
            END IF
            IF (qs_kind%floating) THEN
               WRITE (UNIT=output_unit, FMT="(/,T6,A)") &
                  "The atoms of this atomic kind are FLOATING BASIS FUNCTIONS."
            END IF
            IF (qs_kind%covalent_radius > 0.0_dp) THEN
               WRITE (UNIT=output_unit, FMT="(/,T8,A,T71,F10.3)") &
                  "Atomic covalent radius [Angstrom]:", &
                  qs_kind%covalent_radius*angstrom
            END IF
            IF (qs_kind%vdw_radius > 0.0_dp) THEN
               WRITE (UNIT=output_unit, FMT="(/,T8,A,T71,F10.3)") &
                  "Atomic van der Waals radius [Angstrom]:", &
                  qs_kind%vdw_radius*angstrom
            END IF
            IF (qs_kind%paw_atom) THEN
               WRITE (UNIT=output_unit, FMT="(/,T6,A)") &
                  "The atoms of this atomic kind are PAW atoms (GAPW):"
               WRITE (UNIT=output_unit, FMT="(T8,A,T71,F10.3)") &
                  "Hard Gaussian function radius:", qs_kind%hard_radius, &
                  "Rho0 radius:", qs_kind%hard0_radius, &
                  "Maximum GTO radius used for PAW projector construction:", &
                  qs_kind%max_rad_local
               NULLIFY (tmp_basis)
               CALL get_basis_from_container(qs_kind%basis_sets, basis_set=tmp_basis, &
                                             basis_type="ORB_SOFT")
               CALL write_orb_basis_set(tmp_basis, output_unit, "GAPW Soft Basis Set")
            END IF
            ! Potentials
            IF (LEN_TRIM(qs_kind%sirius_atom_file) > 0) THEN
               WRITE (UNIT=output_unit, FMT="(/,T6,A,/,T8,A)") &
                  "SIRIUS FP-LAPW atom data (radial basis and core configuration):", &
                  TRIM(qs_kind%sirius_atom_file)
            ELSE IF (ASSOCIATED(qs_kind%all_potential)) THEN
               CALL write_potential(qs_kind%all_potential, output_unit)
            END IF
            IF (ASSOCIATED(qs_kind%gth_potential)) CALL write_potential(qs_kind%gth_potential, output_unit)
            IF (ASSOCIATED(qs_kind%sgp_potential)) CALL write_potential(qs_kind%sgp_potential, output_unit)
            IF (ASSOCIATED(qs_kind%tnadd_potential)) CALL write_potential(qs_kind%tnadd_potential, output_unit)
            IF (ASSOCIATED(qs_kind%dft_plus_u)) THEN
               WRITE (UNIT=output_unit, FMT="(/,T6,A,/,T8,A,T76,I5,/,T8,A,T73,F8.3,/,T8,A,T73,F8.3)") &
                  "A DFT+U correction is applied to atoms of this atomic kind:", &
                  "Angular quantum momentum number L:", qs_kind%dft_plus_u%l, &
                  "U(eff) = (U - J) value in [eV]:", qs_kind%dft_plus_u%u_minus_j_target*evolt, &
                  "Hund J value in [eV]:", qs_kind%dft_plus_u%hund_j*evolt
               IF (qs_kind%dft_plus_u%u_ramping > 0.0_dp) THEN
                  IF (qs_kind%dft_plus_u%init_u_ramping_each_scf) THEN
                     yon = "YES"
                  ELSE
                     yon = " NO"
                  END IF
                  WRITE (UNIT=output_unit, FMT="(T8,A,T73,F8.3,/,T8,A,T73,ES8.1,/,T8,A,T78,A3)") &
                     "Increment for U ramping in [eV]:", qs_kind%dft_plus_u%u_ramping*evolt, &
                     "SCF threshold value for U ramping:", qs_kind%dft_plus_u%eps_u_ramping, &
                     "Set U ramping value to zero before each wavefunction optimisation:", yon
               END IF
               IF (ASSOCIATED(qs_kind%dft_plus_u%orbitals)) THEN
                  WRITE (UNIT=output_unit, FMT="(T8,A)") &
                     "An initial orbital occupation is requested:"
                  IF (ASSOCIATED(qs_kind%dft_plus_u%nelec)) THEN
                     IF (ANY(qs_kind%dft_plus_u%nelec(:) >= 0.5_dp)) THEN
                        IF (SIZE(qs_kind%dft_plus_u%nelec) > 1) THEN
                           WRITE (UNIT=output_unit, FMT="(T9,A,T75,F6.2)") &
                              "Number of alpha electrons:", &
                              qs_kind%dft_plus_u%nelec(1), &
                              "Number of beta electrons:", &
                              qs_kind%dft_plus_u%nelec(2)
                        ELSE
                           WRITE (UNIT=output_unit, FMT="(T9,A,T75,F6.2)") &
                              "Number of electrons:", &
                              qs_kind%dft_plus_u%nelec(1)
                        END IF
                     END IF
                  END IF
                  WRITE (UNIT=output_unit, FMT="(T9,A,(T78,I3))") &
                     "Preferred (initial) orbital occupation order (orbital M values):", &
                     qs_kind%dft_plus_u%orbitals(:)
                  WRITE (UNIT=output_unit, FMT="(T9,A,T71,ES10.3,/,T9,A,T76,I5)") &
                     "Threshold value for the SCF convergence criterion:", &
                     qs_kind%dft_plus_u%eps_scf, &
                     "Number of initial SCF iterations:", &
                     qs_kind%dft_plus_u%max_scf
                  IF (qs_kind%dft_plus_u%smear) THEN
                     WRITE (UNIT=output_unit, FMT="(T9,A)") &
                        "A smearing of the orbital occupations will be performed"
                  END IF
               END IF
            END IF
            IF (ASSOCIATED(qs_kind%cneo_potential)) THEN
               WRITE (UNIT=output_unit, FMT="(/,T6,A)") &
                  "The nuclei of this atomic kind are quantum mechanical (CNEO)"
               CALL write_cneo_potential(qs_kind%cneo_potential, output_unit)
               NULLIFY (tmp_basis)
               CALL get_basis_from_container(qs_kind%basis_sets, basis_set=tmp_basis, &
                                             basis_type="NUC")
               CALL write_orb_basis_set(tmp_basis, output_unit, "Nuclear Basis Set")
               NULLIFY (tmp_basis)
               CALL get_basis_from_container(qs_kind%basis_sets, basis_set=tmp_basis, &
                                             basis_type="NUC_SOFT")
               CALL write_orb_basis_set(tmp_basis, output_unit, "Nuclear Soft Basis Set")
            END IF
         ELSE
            CPABORT("write_qs_kind requires qs_kind to be associated")
         END IF

      END IF

   END SUBROUTINE write_qs_kind

! **************************************************************************************************
!> \brief Write an atomic kind set data set to the output unit.
!> \param qs_kind_set ...
!> \param subsys_section ...
!> \par History
!>      Creation (09.02.2002,MK)
! **************************************************************************************************
   SUBROUTINE write_qs_kind_set(qs_kind_set, subsys_section)
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(section_vals_type), POINTER                   :: subsys_section

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'write_qs_kind_set'

      INTEGER                                            :: handle, ikind, nkind, output_unit
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(qs_kind_type), POINTER                        :: qs_kind

      CALL timeset(routineN, handle)

      NULLIFY (logger)
      logger => cp_get_default_logger()
      output_unit = cp_print_key_unit_nr(logger, subsys_section, &
                                         "PRINT%KINDS", extension=".Log")
      IF (output_unit > 0) THEN
         IF (ASSOCIATED(qs_kind_set)) THEN
            WRITE (UNIT=output_unit, FMT="(/,/,T2,A)") "ATOMIC KIND INFORMATION"
            nkind = SIZE(qs_kind_set)
            DO ikind = 1, nkind
               qs_kind => qs_kind_set(ikind)
               CALL write_qs_kind(qs_kind, ikind, output_unit)
            END DO
         ELSE
            CPABORT("write_qs_kind_set requires qs_kind_set to be associated")
         END IF
      END IF

      CALL cp_print_key_finished_output(output_unit, logger, subsys_section, &
                                        "PRINT%KINDS")

      CALL timestop(handle)

   END SUBROUTINE write_qs_kind_set

! **************************************************************************************************
!> \brief Write all the GTO basis sets of an atomic kind set to the output
!>     unit (for the printing of the unnormalized basis sets as read from
!>           database).
!> \param qs_kind_set ...
!> \param subsys_section ...
!> \par History
!>      Creation (17.01.2002,MK)
! **************************************************************************************************
   SUBROUTINE write_gto_basis_sets(qs_kind_set, subsys_section)

      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(section_vals_type), POINTER                   :: subsys_section

      CHARACTER(LEN=*), PARAMETER :: routineN = 'write_gto_basis_sets'

      CHARACTER(LEN=default_string_length)               :: basis_type, bstring
      INTEGER                                            :: handle, ibas, ikind, nkind, output_unit
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(gto_basis_set_type), POINTER                  :: tmp_basis
      TYPE(qs_kind_type), POINTER                        :: qs_kind

      CALL timeset(routineN, handle)

      NULLIFY (logger)
      logger => cp_get_default_logger()
      output_unit = cp_print_key_unit_nr(logger, subsys_section, &
                                         "PRINT%KINDS/BASIS_SET", &
                                         extension=".Log")
      IF (output_unit > 0) THEN
         IF (ASSOCIATED(qs_kind_set)) THEN
            WRITE (UNIT=output_unit, FMT="(/,/,T2,A)") &
               "BASIS SET INFORMATION (Unnormalised Gaussian-type functions)"
            nkind = SIZE(qs_kind_set)
            DO ikind = 1, nkind
               qs_kind => qs_kind_set(ikind)
               WRITE (UNIT=output_unit, FMT="(/,T2,I2,A)") &
                  ikind, ". Atomic kind: "//TRIM(qs_kind%name)

               DO ibas = 1, SIZE(qs_kind%basis_sets, 1)
                  NULLIFY (tmp_basis)
                  CALL get_basis_from_container(qs_kind%basis_sets, basis_set=tmp_basis, &
                                                inumbas=ibas, basis_type=basis_type)
                  IF (basis_type == "") CYCLE
                  SELECT CASE (basis_type)
                  CASE DEFAULT
                     bstring = "Basis Set"
                  CASE ("ORB")
                     bstring = "Orbital Basis Set"
                  CASE ("ORB_SOFT")
                     bstring = "GAPW Soft Basis Set"
                  CASE ("AUX")
                     bstring = "Auxiliary Basis Set"
                  CASE ("MIN")
                     bstring = "Minimal Basis Set"
                  CASE ("RI_AUX")
                     bstring = "RI Auxiliary Basis Set"
                  CASE ("AUX_FIT")
                     bstring = "Auxiliary Fit Basis Set"
                  CASE ("LRI_AUX")
                     bstring = "LRI Basis Set"
                  CASE ("P_LRI_AUX")
                     bstring = "LRI Basis Set for TDDFPT"
                  CASE ("RI_HFX")
                     bstring = "RI HFX Basis Set"
                  CASE ("NUC")
                     bstring = "Nuclear Basis Set"
                     IF (.NOT. ASSOCIATED(qs_kind%cneo_potential)) NULLIFY (tmp_basis)
                  CASE ("NUC_SOFT")
                     bstring = "Nuclear Soft Basis Set"
                     IF (.NOT. ASSOCIATED(qs_kind%cneo_potential)) NULLIFY (tmp_basis)
                  END SELECT

                  IF (ASSOCIATED(tmp_basis)) CALL write_gto_basis_set(tmp_basis, output_unit, bstring)

               END DO

            END DO
         ELSE
            CPABORT("write_gto_basis_sets require qs_kind_set to be associated")
         END IF
      END IF

      CALL cp_print_key_finished_output(output_unit, logger, subsys_section, &
                                        "PRINT%KINDS/BASIS_SET")

      CALL timestop(handle)

   END SUBROUTINE write_gto_basis_sets

! **************************************************************************************************
!> \brief ...
!> \param atomic_kind ...
!> \param qs_kind ...
!> \param ncalc ...
!> \param ncore ...
!> \param nelem ...
!> \param edelta ...
!> \param rks ...
! **************************************************************************************************
   SUBROUTINE init_atom_electronic_state(atomic_kind, qs_kind, ncalc, ncore, nelem, edelta, rks)

      TYPE(atomic_kind_type), INTENT(IN)                 :: atomic_kind
      TYPE(qs_kind_type), INTENT(IN)                     :: qs_kind
      INTEGER, DIMENSION(0:lmat, 10), INTENT(OUT)        :: ncalc, ncore, nelem
      REAL(KIND=dp), DIMENSION(0:lmat, 10, 2), &
         INTENT(OUT)                                     :: edelta
      LOGICAL, INTENT(IN), OPTIONAL                      :: rks

      INTEGER                                            :: i, iempty, ifull, ii, imaj, is, l, &
                                                            lempty, lfull, ll, ne, nn, z
      INTEGER, DIMENSION(:), POINTER                     :: econf
      INTEGER, DIMENSION(:, :), POINTER                  :: addel, laddel, naddel
      LOGICAL                                            :: bs_occupation, monovalent, &
                                                            partly_filled_level
      REAL(KIND=dp)                                      :: dmag, magnetization
      TYPE(gth_potential_type), POINTER                  :: gth_potential
      TYPE(sgp_potential_type), POINTER                  :: sgp_potential

      CALL get_atomic_kind(atomic_kind, z=z)
      NULLIFY (gth_potential)
      CALL get_qs_kind(qs_kind, &
                       gth_potential=gth_potential, &
                       sgp_potential=sgp_potential, &
                       magnetization=magnetization, &
                       bs_occupation=bs_occupation, &
                       monovalent=monovalent, &
                       addel=addel, laddel=laddel, naddel=naddel)

      IF (PRESENT(rks)) THEN
         IF (rks) THEN
            magnetization = 0.0_dp
            bs_occupation = .FALSE.
         END IF
      END IF

      ! electronic state
      nelem = 0
      ncore = 0
      ncalc = 0
      edelta = 0.0_dp
      IF (monovalent) THEN
         ncalc(0, 1) = 1
         nelem(0, 1) = 1
      ELSE IF (ASSOCIATED(gth_potential)) THEN
         CALL get_potential(gth_potential, elec_conf=econf)
         CALL set_pseudo_state(econf, z, ncalc, ncore, nelem)
      ELSE IF (ASSOCIATED(sgp_potential)) THEN
         CALL get_potential(sgp_potential, elec_conf=econf)
         CALL set_pseudo_state(econf, z, ncalc, ncore, nelem)
      ELSE
         DO l = 0, MIN(lmat, UBOUND(ptable(z)%e_conv, 1))
            ll = 2*(2*l + 1)
            nn = ptable(z)%e_conv(l)
            ii = 0
            DO
               ii = ii + 1
               IF (nn <= ll) THEN
                  nelem(l, ii) = nn
                  EXIT
               ELSE
                  nelem(l, ii) = ll
                  nn = nn - ll
               END IF
            END DO
         END DO
         ncalc = nelem - ncore
      END IF

      ! readjust the occupation number of the orbitals as requested by user
      ! this is done to break symmetry (bs) and bias the initial guess
      ! to the pre-defined multiplicity/charge state of the atom
      IF (bs_occupation) THEN
         DO is = 1, 2
            DO i = 1, SIZE(addel, 1)
               ne = addel(i, is)
               l = laddel(i, is)
               nn = naddel(i, is) - l
               IF (ne /= 0) THEN
                  IF (nn == 0) THEN
                     DO ii = SIZE(nelem, 2), 1, -1
                        IF (ncalc(l, ii) > 0) THEN
                           IF ((ncalc(l, ii) + ne) < 2*(2*l + 1) + 1) THEN
                              edelta(l, ii, is) = edelta(l, ii, is) + ne
                              nn = ii
                           ELSE
                              edelta(l, ii + 1, is) = edelta(l, ii + 1, is) + ne
                              nn = ii + 1
                           END IF
                           EXIT
                        ELSE IF (ii == 1) THEN
                           edelta(l, ii, is) = edelta(l, ii, is) + ne
                           nn = ii
                        END IF
                     END DO
                  ELSE
                     edelta(l, nn, is) = edelta(l, nn, is) + ne
                  END IF
                  IF (ncalc(l, nn) + edelta(l, nn, is) < 0) THEN
                     edelta(l, nn, is) = -ncalc(l, nn)
                  END IF
               END IF
            END DO
         END DO
         edelta = 0.5_dp*edelta
      ELSE IF (magnetization /= 0.0_dp) THEN
         dmag = 0.5_dp*ABS(magnetization)
         DO l = 0, MIN(lmat, UBOUND(ptable(z)%e_conv, 1))
            ll = 2*(2*l + 1)
            ii = 0
            DO i = 1, SIZE(ncalc, 2)
               IF (ncalc(l, i) == 0) CYCLE
               IF (ncalc(l, i) == ll) CYCLE
               IF (ncalc(l, i) > dmag .AND. (ll - ncalc(l, i)) > dmag) THEN
                  ii = i
                  EXIT
               END IF
            END DO
            IF (ii /= 0) THEN
               edelta(l, ii, 1) = magnetization*0.5_dp
               edelta(l, ii, 2) = -magnetization*0.5_dp
               EXIT
            END IF
         END DO
         IF (ii == 0) THEN
            ! Atom whose valence levels are all filled or empty: move |m|/2 electrons of the minority spin from the
            ! outermost filled level to the majority spin of the next empty level, which is np after ns (e.g. Zn
            ! 4s -> 4p) and (n+1)s after 1s, np, nd (e.g. Pd 4d -> 5s). An s level takes one electron per spin: |m| <= 2
            partly_filled_level = .FALSE.
            ifull = 0
            lfull = 0
            DO l = 0, MIN(lmat, UBOUND(ptable(z)%e_conv, 1))
               DO i = 1, SIZE(ncalc, 2)
                  IF (ncalc(l, i) == 0) CYCLE
                  IF (ncalc(l, i) /= 2*(2*l + 1)) partly_filled_level = .TRUE.
                  IF (i + l >= ifull + lfull) THEN
                     ifull = i
                     lfull = l
                  END IF
               END DO
            END DO
            IF (lfull == 0 .AND. ifull > 1) THEN
               lempty = 1
               iempty = ifull - 1
            ELSE
               lempty = 0
               iempty = ifull + lfull + 1
            END IF
            IF (partly_filled_level .OR. ifull == 0 .OR. iempty > 7 .OR. dmag > 1.0_dp) THEN
               CALL cp_abort(__LOCATION__, &
                             "Magnetization value cannot be imposed for this atom type")
            END IF
            imaj = 1
            IF (magnetization < 0.0_dp) imaj = 2
            edelta(lempty, iempty, imaj) = dmag
            edelta(lfull, ifull, 3 - imaj) = -dmag
         END IF
      END IF

      IF (qs_kind%ghost .OR. qs_kind%floating) THEN
         nelem = 0
         ncore = 0
         ncalc = 0
         edelta = 0.0_dp
      END IF

   END SUBROUTINE init_atom_electronic_state

! **************************************************************************************************
!> \brief ...
!> \param econf ...
!> \param z ...
!> \param ncalc ...
!> \param ncore ...
!> \param nelem ...
! **************************************************************************************************
   SUBROUTINE set_pseudo_state(econf, z, ncalc, ncore, nelem)
      INTEGER, DIMENSION(:), POINTER                     :: econf
      INTEGER, INTENT(IN)                                :: z
      INTEGER, DIMENSION(0:lmat, 10), INTENT(OUT)        :: ncalc, ncore, nelem

      CHARACTER(LEN=default_string_length)               :: message
      INTEGER                                            :: ii, iounit, l, ll, lmin, nc, nn
      INTEGER, DIMENSION(0:lmat)                         :: econfx
      TYPE(cp_logger_type), POINTER                      :: logger

      NULLIFY (logger)
      logger => cp_get_default_logger()
      iounit = cp_logger_get_default_io_unit(logger)

      econfx = 0
      econfx(0:SIZE(econf) - 1) = econf
      IF (SUM(econf) >= 0) THEN
         lmin = MIN(lmat, UBOUND(ptable(z)%e_conv, 1))
         ! number of core electrons
         nc = z - SUM(econf)
         ! setup ncore
         ncore = 0
         SELECT CASE (nc)
         CASE (0)
         CASE (2)
            ncore(0, 1) = 2
         CASE (10)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(1, 1) = 6
         CASE (18)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
         CASE (28)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(2, 1) = 10
         CASE (36)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(2, 1) = 10
         CASE (46)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
         CASE (54)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
         CASE (60)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(3, 1) = 14
         CASE (68)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(3, 1) = 14
         CASE (78)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ! 79 - 92 5f incore PP
         CASE (79)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 1
         CASE (80)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 2
         CASE (81)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 3
         CASE (82)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 4
         CASE (83)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 5
         CASE (84)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 6
         CASE (85)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 7
         CASE (86)
            ! this is not Rn core, add double assignment below
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 8
         CASE (87)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 9
         CASE (88)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 10
         CASE (89)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 11
         CASE (90)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 12
         CASE (91)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 13
         CASE (92)
            ncore(0, 1) = 2
            ncore(0, 2) = 2
            ncore(0, 3) = 2
            ncore(0, 4) = 2
            ncore(0, 5) = 2
            ncore(1, 1) = 6
            ncore(1, 2) = 6
            ncore(1, 3) = 6
            ncore(1, 4) = 6
            ncore(2, 1) = 10
            ncore(2, 2) = 10
            ncore(2, 3) = 10
            ncore(3, 1) = 14
            ncore(3, 2) = 14
         CASE DEFAULT
            ncore(0, 1) = -1
         END SELECT
         ! special cases of double assignments
         IF (z == 65 .AND. econfx(3) == 0) THEN
            ! 4f in core for Tb
            ncore = 0
            ncore(0, 1) = -1
         END IF
         ! if there is still no core, check for special cases
         IF (ncore(0, 1) <= 0) THEN
            IF (z >= 58 .AND. z <= 71) THEN
               ! 4f-in-core PPs for lanthanides
               nc = z - SUM(econf)
               ! setup ncore
               ncore = 0
               SELECT CASE (nc)
               CASE (29:42)
                  ncore(0, 1) = 2
                  ncore(0, 2) = 2
                  ncore(0, 3) = 2
                  ncore(1, 1) = 6
                  ncore(1, 2) = 6
                  ncore(2, 1) = 10
                  ncore(3, 1) = nc - 28
                  message = "A small-core pseudopotential with 4f-in-core is used for the lanthanide "// &
                            TRIM(ptable(z)%symbol)
                  CPHINT(TRIM(message))
               CASE (47:60)
                  ncore(0, 1) = 2
                  ncore(0, 2) = 2
                  ncore(0, 3) = 2
                  ncore(0, 4) = 2
                  ncore(1, 1) = 6
                  ncore(1, 2) = 6
                  ncore(1, 3) = 6
                  ncore(2, 1) = 10
                  ncore(2, 2) = 10
                  ncore(3, 1) = nc - 46
                  message = "A medium-core pseudopotential with 4f-in-core is used for the lanthanide "// &
                            TRIM(ptable(z)%symbol)
                  CPHINT(TRIM(message))
               CASE DEFAULT
                  ncore(0, 1) = -1
               END SELECT
            END IF
         END IF
         ! if the core is established, finish the setup
         IF (ncore(0, 1) >= 0) THEN
            DO l = 0, lmin
               ll = 2*(2*l + 1)
               nn = SUM(ncore(l, :)) + econfx(l)
               ii = 0
               DO
                  ii = ii + 1
                  IF (nn <= ll) THEN
                     nelem(l, ii) = nn
                     EXIT
                  ELSE
                     nelem(l, ii) = ll
                     nn = nn - ll
                  END IF
               END DO
            END DO
            ncalc = nelem - ncore
         ELSE
            ! test for compatibility of valence occupation and full atomic occupation
            IF (iounit > 0) THEN
               WRITE (iounit, "(/,A,A2)") "WARNING: Core states irregular for atom type ", ptable(z)%symbol
               WRITE (iounit, "(A,10I3)") "WARNING: Redefine ELEC_CONF in the KIND section"
               CPABORT("Incompatible Atomic Occupations Detected")
            END IF
         END IF
      ELSE
         lmin = MIN(lmat, UBOUND(ptable(z)%e_conv, 1))
         ncore = 0
         ncalc = 0
         DO l = 0, lmin
            ll = 2*(2*l + 1)
            nn = ABS(econfx(l))
            ii = 0
            DO
               ii = ii + 1
               IF (nn <= ll) THEN
                  ncalc(l, ii) = -nn
                  EXIT
               ELSE
                  ncalc(l, ii) = -ll
                  nn = nn - ll
               END IF
            END DO
         END DO
         nelem = ncalc
      END IF

   END SUBROUTINE set_pseudo_state

! **************************************************************************************************
!> \brief Whether a non-ghost kind carries ultrasoft augmentation.
!> \param qs_kind_set Current Gaussian kinds.
!> \return True for at least one scalar USPP kind.
! **************************************************************************************************
   FUNCTION has_uspp(qs_kind_set) RESULT(ultrasoft)
      TYPE(qs_kind_type), INTENT(IN)                     :: qs_kind_set(:)
      LOGICAL                                            :: ultrasoft

      INTEGER                                            :: ikind

      ultrasoft = .FALSE.
      DO ikind = 1, SIZE(qs_kind_set)
         IF (qs_kind_set(ikind)%ghost) CYCLE
         IF (.NOT. ASSOCIATED(qs_kind_set(ikind)%sgp_potential)) CYCLE
         IF (.NOT. ALLOCATED(qs_kind_set(ikind)%sgp_potential%upf_data)) CYCLE
         IF (qs_kind_set(ikind)%sgp_potential%upf_data%is_ultrasoft) ultrasoft = .TRUE.
      END DO
   END FUNCTION has_uspp

! **************************************************************************************************
!> \brief finds if a given qs run needs to use nlcc
!> \param qs_kind_set ...
!> \return ...
! **************************************************************************************************
   FUNCTION has_nlcc(qs_kind_set) RESULT(nlcc)

      TYPE(qs_kind_type), DIMENSION(:)                   :: qs_kind_set
      LOGICAL                                            :: nlcc

      INTEGER                                            :: ikind
      LOGICAL                                            :: nlcc_present
      TYPE(gth_potential_type), POINTER                  :: gth_potential
      TYPE(sgp_potential_type), POINTER                  :: sgp_potential

      nlcc = .FALSE.

      DO ikind = 1, SIZE(qs_kind_set)
         CALL get_qs_kind(qs_kind_set(ikind), gth_potential=gth_potential, sgp_potential=sgp_potential)
         IF (ASSOCIATED(gth_potential)) THEN
            CALL get_potential(potential=gth_potential, nlcc_present=nlcc_present)
            nlcc = nlcc .OR. nlcc_present
         ELSE IF (ASSOCIATED(sgp_potential)) THEN
            CALL get_potential(potential=sgp_potential, has_nlcc=nlcc_present)
            nlcc = nlcc .OR. nlcc_present
         END IF
      END DO

   END FUNCTION has_nlcc

! **************************************************************************************************

END MODULE qs_kind_types
