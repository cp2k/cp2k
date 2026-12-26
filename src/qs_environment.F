!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \par History
!>      - Merged with the Quickstep MODULE method_specification (17.01.2002,MK)
!>      - USE statements cleaned, added
!>        (25.09.2002,MK)
!>      - Added more LSD structure (01.2003,Joost VandeVondele)
!>      - New molecule data types introduced (Sep. 2003,MK)
!>      - Cleaning; getting rid of pnode (02.10.2003,MK)
!>      - Sub-system setup added (08.10.2003,MK)
!> \author MK (18.05.2000)
! **************************************************************************************************
MODULE qs_environment
   USE almo_scf_env_methods,            ONLY: almo_scf_env_create
   USE atom_kind_orbitals,              ONLY: calculate_atomic_relkin
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE auto_basis,                      ONLY: create_lri_aux_basis_set,&
                                              create_ri_aux_basis_set
   USE basis_set_container_types,       ONLY: add_basis_set_to_container
   USE basis_set_types,                 ONLY: basis_sort_zet,&
                                              create_primitive_basis_set,&
                                              deallocate_gto_basis_set,&
                                              gto_basis_set_type
   USE bibliography,                    ONLY: Iannuzzi2006,&
                                              Iannuzzi2007,&
                                              cite_reference,&
                                              cp2kqs2020
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_control_types,                ONLY: dft_control_type,&
                                              dftb_control_type,&
                                              gapw_control_type,&
                                              qs_control_type,&
                                              semi_empirical_control_type,&
                                              xtb_control_type
   USE cp_control_utils,                ONLY: &
        read_ddapc_section, read_dft_control, read_mgrid_section, read_qs_section, &
        read_rixs_control, read_tddfpt2_control, write_admm_control, write_dft_control, &
        write_qs_control
   USE cp_ddapc_types,                  ONLY: cp_ddapc_ewald_create
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type,&
                                              cp_to_string
   USE cp_output_handling,              ONLY: cp_out_none,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_unit_nr,&
                                              cp_printkey_is_on
   USE cp_subsys_types,                 ONLY: cp_subsys_type
   USE cp_symmetry,                     ONLY: write_symmetry
   USE distribution_1d_types,           ONLY: distribution_1d_release,&
                                              distribution_1d_type
   USE distribution_methods,            ONLY: distribute_molecules_1d
   USE ec_env_types,                    ONLY: energy_correction_type
   USE ec_environment,                  ONLY: ec_env_create,&
                                              ec_write_input
   USE et_coupling_types,               ONLY: et_coupling_create
   USE ewald_environment_types,         ONLY: ewald_env_create,&
                                              ewald_env_get,&
                                              ewald_env_set,&
                                              ewald_environment_type,&
                                              read_ewald_section,&
                                              read_ewald_section_tb
   USE ewald_pw_methods,                ONLY: ewald_pw_grid_update
   USE ewald_pw_types,                  ONLY: ewald_pw_create,&
                                              ewald_pw_type
   USE exstates_types,                  ONLY: excited_energy_type,&
                                              exstate_create
   USE external_potential_types,        ONLY: get_potential,&
                                              init_potential,&
                                              set_potential
   USE fist_nonbond_env_types,          ONLY: fist_nonbond_env_create,&
                                              fist_nonbond_env_type
   USE gamma,                           ONLY: init_md_ftable
   USE global_types,                    ONLY: global_environment_type
   USE hartree_local_methods,           ONLY: init_coulomb_local
   USE header,                          ONLY: dftb_header,&
                                              qs_header,&
                                              se_header,&
                                              tblite_header,&
                                              xtb_header
   USE hfx_types,                       ONLY: compare_hfx_sections,&
                                              hfx_create
   USE input_constants,                 ONLY: &
        atomic_guess, cdft_charge_constraint, debug_run, diag_ot, dispersion_d2, dispersion_d3, &
        dispersion_d3bj, do_et_ddapc, do_method_am1, do_method_dftb, do_method_gapw, &
        do_method_gapw_xc, do_method_gpw, do_method_lrigpw, do_method_mndo, do_method_mndod, &
        do_method_ofgpw, do_method_pdg, do_method_pm3, do_method_pm6, do_method_pm6fm, &
        do_method_pnnl, do_method_rigpw, do_method_rm1, do_method_xtb, do_qmmm_gauss, &
        do_qmmm_swave, do_spin_density, general_roks, gfn1xtb, hden_atomic, kg_tnadd_embed_ri, &
        linear_response_run, mtlr_run, plus_u_lowdin, plus_u_tensorial, rel_dkh, rel_none, &
        rel_x2c, rel_zora, restart_guess, ri_rs_mp2_method, sic_none, smear_energy_window, &
        smear_fermi_dirac, smear_list, soc_method_x2c, tblite_scc_mixer_tblite, &
        tddfpt_kernel_none, vdw_pairpot_dftd2, vdw_pairpot_dftd3, vdw_pairpot_dftd3bj, &
        vdw_pairpot_dftd4, wfi_linear_ps_method_nr, wfi_linear_wf_method_nr, &
        wfi_use_guess_method_nr, wfi_use_prev_wf_method_nr, xc_vdw_fun_none, xc_vdw_fun_nonloc, &
        xc_vdw_fun_pairpot, xtb_vdw_type_d3, xtb_vdw_type_d4, xtb_vdw_type_none
   USE input_section_types,             ONLY: section_get_ival,&
                                              section_get_ivals,&
                                              section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get,&
                                              section_vals_val_set
   USE kg_environment,                  ONLY: kg_env_create
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE kpoint_methods,                  ONLY: kpoint_env_initialize,&
                                              kpoint_initialize,&
                                              kpoint_initialize_mos
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_add_band_samples,&
                                              kpoint_create,&
                                              kpoint_reset_initialization,&
                                              kpoint_type,&
                                              read_kpoint_section,&
                                              set_kpoint_info,&
                                              write_kpoint_info
   USE lri_environment_init,            ONLY: lri_env_basis,&
                                              lri_env_init
   USE lri_environment_types,           ONLY: lri_environment_type
   USE machine,                         ONLY: m_flush
   USE mathconstants,                   ONLY: pi
   USE message_passing,                 ONLY: mp_para_env_type
   USE molecule_kind_types,             ONLY: molecule_kind_type,&
                                              write_molecule_kind_set
   USE molecule_types,                  ONLY: molecule_type
   USE mp2_setup,                       ONLY: read_mp2_section
   USE mp2_types,                       ONLY: mp2_env_create,&
                                              mp2_type
   USE multipole_types,                 ONLY: do_multipole_none
   USE orbital_pointers,                ONLY: init_orbital_pointers
   USE orbital_transformation_matrices, ONLY: init_spherical_harmonics
   USE particle_methods,                ONLY: write_particle_distances,&
                                              write_qs_particle_coordinates,&
                                              write_structure_data
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: kelvin
   USE pw_env_types,                    ONLY: pw_env_type
   USE qmmm_types_low,                  ONLY: qmmm_env_qm_type
   USE qs_basis_rotation_methods,       ONLY: qs_basis_rotation
   USE qs_dftb_parameters,              ONLY: qs_dftb_param_init
   USE qs_dftb_types,                   ONLY: qs_dftb_atom_type,&
                                              qs_dftb_pairpot_type
   USE qs_dftb_utils,                   ONLY: get_dftb_atom_param
   USE qs_dispersion_nonloc,            ONLY: qs_dispersion_nonloc_init
   USE qs_dispersion_pairpot,           ONLY: qs_dispersion_pairpot_init
   USE qs_dispersion_types,             ONLY: qs_dispersion_type
   USE qs_dispersion_utils,             ONLY: qs_dispersion_env_set,&
                                              qs_write_dispersion
   USE qs_energy_types,                 ONLY: allocate_qs_energy,&
                                              qs_energy_type
   USE qs_environment_methods,          ONLY: qs_env_setup,&
                                              qs_env_symmetry_grids
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type,&
                                              set_qs_env
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_gcp_types,                    ONLY: qs_gcp_type
   USE qs_gcp_utils,                    ONLY: qs_gcp_env_set,&
                                              qs_gcp_init
   USE qs_harris_types,                 ONLY: harris_rhoin_init,&
                                              harris_type
   USE qs_harris_utils,                 ONLY: harris_env_create,&
                                              harris_write_input
   USE qs_interactions,                 ONLY: init_interaction_radii,&
                                              init_se_nlradius,&
                                              write_core_charge_radii,&
                                              write_paw_radii,&
                                              write_pgf_orb_radii,&
                                              write_ppl_radii,&
                                              write_ppnl_radii
   USE qs_kind_types,                   ONLY: &
        check_qs_kind_set, get_qs_kind, get_qs_kind_set, has_augmented_upf, init_cneo_basis_set, &
        init_gapw_basis_set, init_gapw_nlcc, init_qs_kind_set, qs_kind_type, set_qs_kind, &
        write_gto_basis_sets, write_qs_kind_set
   USE qs_ks_types,                     ONLY: qs_ks_env_create,&
                                              qs_ks_env_type,&
                                              set_ks_env
   USE qs_local_rho_types,              ONLY: local_rho_type
   USE qs_mo_types,                     ONLY: allocate_mo_set,&
                                              mo_set_type
   USE qs_rho0_ggrid,                   ONLY: rho0_s_grid_create
   USE qs_rho0_methods,                 ONLY: init_rho0
   USE qs_rho0_types,                   ONLY: rho0_mpole_type
   USE qs_rho_atom_methods,             ONLY: init_rho_atom
   USE qs_rho_atom_types,               ONLY: rho_atom_type
   USE qs_subsys_methods,               ONLY: qs_subsys_create
   USE qs_subsys_types,                 ONLY: qs_subsys_get,&
                                              qs_subsys_set,&
                                              qs_subsys_type
   USE qs_wf_history_methods,           ONLY: wfi_create,&
                                              wfi_create_for_kp
   USE qs_wf_history_types,             ONLY: qs_wf_history_type,&
                                              wfi_release
   USE rel_control_types,               ONLY: rel_c_create,&
                                              rel_c_read_parameters,&
                                              rel_control_type
   USE scf_control_types,               ONLY: scf_c_create,&
                                              scf_c_read_parameters,&
                                              scf_c_write_parameters,&
                                              scf_control_type
   USE semi_empirical_expns3_methods,   ONLY: semi_empirical_expns3_setup
   USE semi_empirical_int_arrays,       ONLY: init_se_intd_array
   USE semi_empirical_mpole_methods,    ONLY: nddo_mpole_setup
   USE semi_empirical_mpole_types,      ONLY: nddo_mpole_type
   USE semi_empirical_store_int_types,  ONLY: semi_empirical_si_create,&
                                              semi_empirical_si_type
   USE semi_empirical_types,            ONLY: se_taper_create,&
                                              se_taper_type
   USE semi_empirical_utils,            ONLY: se_cutoff_compatible
   USE skala_model_selection,           ONLY: skala_env_configure_model,&
                                              skala_model_for_section,&
                                              skala_model_info_type,&
                                              xc_section_uses_gauxc,&
                                              xc_section_uses_native_skala_grid
   USE tblite_interface,                ONLY: tb_get_basis,&
                                              tb_init_geometry,&
                                              tb_init_wf,&
                                              tb_set_calculator
   USE transport,                       ONLY: transport_env_create
   USE xc_derivatives,                  ONLY: xc_functionals_get_needs
   USE xc_rho_cflags_types,             ONLY: xc_rho_cflags_type
   USE xtb_parameters,                  ONLY: init_xtb_basis,&
                                              xtb_parameters_init,&
                                              xtb_parameters_set,&
                                              xtb_spinpol_ext,&
                                              xtb_spinpol_init
   USE xtb_potentials,                  ONLY: xtb_pp_radius
   USE xtb_types,                       ONLY: allocate_xtb_atom_param,&
                                              get_xtb_atom_param,&
                                              set_xtb_atom_param,&
                                              write_xtb_atom_param
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   ! *** Global parameters ***
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_environment'

   ! *** Public subroutines ***
   PUBLIC :: qs_init

CONTAINS

! **************************************************************************************************
!> \brief Reject unsupported GAPW low-spin ROKS inputs before basis, grid and HFX setup.
!> \param dft_control DFT and Quickstep controls read from input
!> \param dft_section DFT input section
!> \param subsys_section Subsystem input section, including all atomic kinds
! **************************************************************************************************
   SUBROUTINE check_gapw_low_spin_roks(dft_control, dft_section, subsys_section)
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(section_vals_type), POINTER                   :: dft_section, subsys_section

      INTEGER                                            :: irep, nrep, option
      LOGICAL                                            :: active, explicit
      TYPE(section_vals_type), POINTER                   :: section, subsection, xc_section
      TYPE(xc_rho_cflags_type)                           :: needs

      IF (.NOT. dft_control%low_spin_roks) RETURN
      IF (dft_control%qs_control%gapw_xc) THEN
         CALL cp_abort(__LOCATION__, "GAPW_XC is not compatible with low spin ROKS method.")
      END IF
      IF (.NOT. dft_control%qs_control%gapw) RETURN

      IF (dft_control%qs_control%gapw_control%accurate_xcint) THEN
         CALL cp_abort(__LOCATION__, "GAPW low spin ROKS does not support GAPW_ACCURATE_XCINT.")
      END IF
      IF (dft_control%do_admm) THEN
         CALL cp_abort(__LOCATION__, "ADMM not compatible with low spin ROKS method.")
      END IF

      ! Only (semi-)local XC and exact exchange (full-AO or RI) are reevaluated for the spin configurations.
      ! Other spin-dependent corrections would retain the high-spin contribution.
      IF (dft_control%sic_method_id /= sic_none) THEN
         CALL cp_abort(__LOCATION__, "GAPW low spin ROKS does not support SIC.")
      END IF
      IF (dft_control%qs_control%s2_restraint) THEN
         CALL cp_abort(__LOCATION__, "GAPW low spin ROKS does not support S2 restraints.")
      END IF
      section => section_vals_get_subs_vals(subsys_section, "KIND")
      CALL section_vals_get(section, n_repetition=nrep)
      DO irep = 1, nrep
         subsection => section_vals_get_subs_vals(section, "DFT_PLUS_U", i_rep_section=irep)
         CALL section_vals_val_get(subsection, "_SECTION_PARAMETERS_", l_val=active)
         IF (active) CALL cp_abort(__LOCATION__, "GAPW low spin ROKS does not support DFT+U.")
      END DO
      section => section_vals_get_subs_vals(dft_section, "QS%DDAPC_RESTRAINT")
      CALL section_vals_get(section, explicit=explicit, n_repetition=nrep)
      IF (explicit) THEN
         DO irep = 1, nrep
            CALL section_vals_val_get(section, "TYPE_OF_DENSITY", i_rep_section=irep, i_val=option)
            IF (option == do_spin_density) THEN
               CALL cp_abort(__LOCATION__, "GAPW low spin ROKS does not support spin DDAPC restraints.")
            END IF
         END DO
      END IF
      section => section_vals_get_subs_vals(dft_section, "QS%CDFT%ATOM_GROUP")
      CALL section_vals_get(section, explicit=explicit, n_repetition=nrep)
      IF (explicit) THEN
         DO irep = 1, nrep
            CALL section_vals_val_get(section, "CONSTRAINT_TYPE", i_rep_section=irep, i_val=option)
            IF (option /= cdft_charge_constraint) THEN
               CALL cp_abort(__LOCATION__, "GAPW low spin ROKS does not support spin CDFT constraints.")
            END IF
         END DO
      END IF

      xc_section => section_vals_get_subs_vals(dft_section, "XC")
      section => section_vals_get_subs_vals(xc_section, "HF")
      CALL section_vals_get(section, explicit=explicit, n_repetition=nrep)
      IF (explicit) THEN
         IF (nrep /= 1) CALL cp_abort(__LOCATION__, "GAPW low spin ROKS requires a single HF section.")
         CALL section_vals_val_get(section, "ACE%ACTIVE", l_val=active)
         IF (active) CALL cp_abort(__LOCATION__, "GAPW low spin ROKS does not support ACE-HFX.")
         CALL section_vals_val_get(section, "SCREENING%SCREEN_ON_INITIAL_P", l_val=active)
         IF (active) CALL cp_abort(__LOCATION__, "GAPW low spin ROKS does not support SCREEN_ON_INITIAL_P.")
      END IF
      CALL section_vals_val_get(xc_section, "VDW_POTENTIAL%POTENTIAL_TYPE", i_val=option)
      IF (option == xc_vdw_fun_nonloc) THEN
         CALL cp_abort(__LOCATION__, "GAPW low spin ROKS does not support nonlocal vdW functionals.")
      END IF
      IF (dft_control%use_model_backend) THEN
         IF (xc_section_uses_native_skala_grid(xc_section)) THEN
            CALL cp_abort(__LOCATION__, &
                          "GAPW low spin ROKS requires the molecular GauXC grid, not native Skala grids.")
         END IF
      ELSE
         section => section_vals_get_subs_vals(xc_section, "XC_FUNCTIONAL")
         needs = xc_functionals_get_needs(section, lsd=.TRUE., calc_potential=.TRUE.)
         IF (needs%laplace_rho .OR. needs%laplace_rho_spin) THEN
            CALL cp_abort(__LOCATION__, "GAPW low spin ROKS does not support density-Laplacian functionals.")
         END IF
      END IF
   END SUBROUTINE check_gapw_low_spin_roks

! **************************************************************************************************
!> \brief Read the input and the database files for the setup of the
!>      QUICKSTEP environment.
!> \param qs_env ...
!> \param para_env ...
!> \param root_section ...
!> \param globenv ...
!> \param cp_subsys ...
!> \param kpoint_env ...
!> \param qmmm ...
!> \param qmmm_env_qm ...
!> \param force_env_section ...
!> \param subsys_section ...
!> \param use_motion_section ...
!> \param silent ...
!> \param multip ...
!> \param charge ...
!> \param blacs_env_ext ...
!> \author Creation (22.05.2000,MK)
! **************************************************************************************************
   SUBROUTINE qs_init(qs_env, para_env, root_section, globenv, cp_subsys, kpoint_env, &
                      qmmm, qmmm_env_qm, force_env_section, subsys_section, &
                      use_motion_section, silent, multip, charge, blacs_env_ext)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(section_vals_type), OPTIONAL, POINTER         :: root_section
      TYPE(global_environment_type), OPTIONAL, POINTER   :: globenv
      TYPE(cp_subsys_type), OPTIONAL, POINTER            :: cp_subsys
      TYPE(kpoint_type), OPTIONAL, POINTER               :: kpoint_env
      LOGICAL, INTENT(IN), OPTIONAL                      :: qmmm
      TYPE(qmmm_env_qm_type), OPTIONAL, POINTER          :: qmmm_env_qm
      TYPE(section_vals_type), POINTER                   :: force_env_section, subsys_section
      LOGICAL, INTENT(IN)                                :: use_motion_section
      LOGICAL, INTENT(IN), OPTIONAL                      :: silent
      INTEGER, INTENT(IN), OPTIONAL                      :: multip, charge
      TYPE(cp_blacs_env_type), OPTIONAL, POINTER         :: blacs_env_ext

      CHARACTER(LEN=default_string_length)               :: basis_type
      INTEGER                                            :: band_samples, ikind, method_id, &
                                                            nelectron_total, nkind, tddfpt_kernel
      INTEGER, ALLOCATABLE                               :: nkp_grid(:)
      LOGICAL :: defer_kpoint_output, dftb_kpoint_sym_restricted, do_active_space, do_admm_rpa, &
         do_bse, do_debug_fdiff, do_debug_forces, do_debug_stress_tensor, do_dftb_scc, &
         do_dftb_scc_high_l, do_ec_hfx, do_et, do_exx, do_gw, do_hfx, do_kpoints, &
         do_linear_response, do_mp2, do_mtlr, do_ri_hfx, do_ri_mp2, do_ri_rpa, do_ri_sos_mp2, &
         do_tddfpt, do_tddfpt_unsupported_kpoints, do_wfc_low_scaling, do_wfc_low_scaling_kpoints, &
         do_xtb_tblite, final_kpoint_reinit, is_identical, is_semi, kpoint_explicit, &
         kpoint_verbose, mp2_present, my_qmmm, ot_energies, owned_kpoints, qmmm_decoupl, &
         same_except_frac
      LOGICAL :: sample_bands, slab_hfx, use_ot, use_real_wfn, use_ref_cell
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: rtmat
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: my_cell, my_cell_ref
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(distribution_1d_type), POINTER                :: local_particles
      TYPE(energy_correction_type), POINTER              :: ec_env
      TYPE(excited_energy_type), POINTER                 :: exstate_env
      TYPE(harris_type), POINTER                         :: harris_env
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(lri_environment_type), POINTER                :: lri_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_subsys_type), POINTER                      :: subsys
      TYPE(qs_wf_history_type), POINTER                  :: wf_history
      TYPE(rel_control_type), POINTER                    :: rel_control
      TYPE(scf_control_type), POINTER                    :: scf_control
      TYPE(section_vals_type), POINTER :: active_space_section, bands_section, dft_section, &
         ec_hfx_section, ec_section, et_coupling_section, gw_section, hfx_section, kpoint_section, &
         mp2_section, rpa_hfx_section, tddfpt_section, transport_section, xc_section

      NULLIFY (my_cell, my_cell_ref, atomic_kind_set, particle_set, &
               qs_kind_set, kpoint_section, dft_section, ec_section, &
               subsys, ks_env, dft_control, blacs_env)

      CALL set_qs_env(qs_env, input=force_env_section)
      IF (.NOT. ASSOCIATED(subsys_section)) THEN
         subsys_section => section_vals_get_subs_vals(force_env_section, "SUBSYS")
      END IF
      CALL section_vals_val_get(force_env_section, "DFT%QS%METHOD", i_val=method_id)

      ! QMMM
      my_qmmm = .FALSE.
      IF (PRESENT(qmmm)) my_qmmm = qmmm
      qmmm_decoupl = .FALSE.
      IF (PRESENT(qmmm_env_qm)) THEN
         IF (qmmm_env_qm%qmmm_coupl_type == do_qmmm_gauss .OR. &
             qmmm_env_qm%qmmm_coupl_type == do_qmmm_swave) THEN
            ! For GAUSS/SWAVE methods there could be a DDAPC decoupling requested
            qmmm_decoupl = my_qmmm .AND. qmmm_env_qm%periodic .AND. qmmm_env_qm%multipole .AND. &
                           method_id /= do_method_dftb .AND. method_id /= do_method_xtb
         END IF
         qs_env%qmmm_env_qm => qmmm_env_qm
      END IF
      CALL set_qs_env(qs_env=qs_env, qmmm=my_qmmm)

      ! Possibly initialize arrays for SE
      SELECT CASE (method_id)
      CASE (do_method_rm1, do_method_am1, do_method_mndo, do_method_pdg, &
            do_method_pm3, do_method_pm6, do_method_pm6fm, do_method_mndod, do_method_pnnl)
         CALL init_se_intd_array()
         is_semi = .TRUE.
      CASE (do_method_xtb, do_method_dftb)
         is_semi = .TRUE.
      CASE DEFAULT
         is_semi = .FALSE.
      END SELECT

      ALLOCATE (subsys)
      CALL qs_subsys_create(subsys, para_env, &
                            force_env_section=force_env_section, &
                            subsys_section=subsys_section, &
                            use_motion_section=use_motion_section, &
                            root_section=root_section, &
                            cp_subsys=cp_subsys, &
                            elkind=is_semi, silent=silent)

      ALLOCATE (ks_env)
      CALL qs_ks_env_create(ks_env)
      CALL set_ks_env(ks_env, subsys=subsys)
      CALL set_qs_env(qs_env, ks_env=ks_env)
      CALL set_ks_env(ks_env, skala=qs_env%skala)

      CALL qs_subsys_get(subsys, &
                         cell=my_cell, &
                         cell_ref=my_cell_ref, &
                         use_ref_cell=use_ref_cell, &
                         atomic_kind_set=atomic_kind_set, &
                         qs_kind_set=qs_kind_set, &
                         particle_set=particle_set)

      CALL set_ks_env(ks_env, para_env=para_env)
      IF (PRESENT(blacs_env_ext)) THEN
         CALL set_ks_env(ks_env, blacs_env=blacs_env_ext)
      ELSE
         IF (PRESENT(globenv)) THEN
            CALL cp_blacs_env_create(blacs_env, para_env, globenv%blacs_grid_layout, &
                                     globenv%blacs_repeatable)
         ELSE
            CALL cp_blacs_env_create(blacs_env, para_env)
         END IF
         CALL set_ks_env(ks_env, blacs_env=blacs_env)
         CALL cp_blacs_env_release(blacs_env)
      END IF

      !   *** Setup the grids for the G-space Interpolation if any
      CALL cp_ddapc_ewald_create(qs_env%cp_ddapc_ewald, qmmm_decoupl, my_cell, &
                                 force_env_section, subsys_section, para_env)

      ! kpoints
      IF (PRESENT(kpoint_env)) THEN
         owned_kpoints = .FALSE.
         kpoints => kpoint_env
         CALL set_qs_env(qs_env=qs_env, kpoints=kpoints)
      ELSE
         owned_kpoints = .TRUE.
         NULLIFY (kpoints)
         CALL kpoint_create(kpoints)
         CALL set_qs_env(qs_env=qs_env, kpoints=kpoints)
         kpoint_section => section_vals_get_subs_vals(qs_env%input, "DFT%KPOINTS")
         CALL read_kpoint_section(kpoints, kpoint_section, my_cell%hmat, my_cell)
         CALL section_vals_get(kpoint_section, explicit=kpoint_explicit)
         ot_energies = .FALSE.
         CALL section_vals_val_get(qs_env%input, "DFT%SCF%OT%ENERGIES", l_val=ot_energies)
         IF (.NOT. kpoint_explicit .AND. ot_energies) THEN
            ! Use the production Mermin driver instead of maintaining a second sparse Gamma path.
            CALL set_kpoint_info(kpoints, kp_scheme="GAMMA")
         END IF
         bands_section => section_vals_get_subs_vals(qs_env%input, "DFT%PRINT%BAND_STRUCTURE")
         CALL section_vals_val_get(bands_section, "SAMPLE_IN_SCF", l_val=sample_bands)
         CALL get_kpoint_info(kpoints, verbose=kpoint_verbose)
         ! Band probes extend the full SCF mesh. Print it on the first initialization
         ! so a second initialization for diagnostics cannot discard the probes.
         defer_kpoint_output = kpoint_verbose .AND. .NOT. sample_bands
         IF (defer_kpoint_output) CALL set_kpoint_info(kpoints, verbose=.FALSE.)
         do_hfx = .FALSE.
         hfx_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%HF")
         CALL section_vals_get(hfx_section, explicit=do_hfx)
         slab_hfx = .FALSE.
         IF (do_hfx .AND. COUNT(my_cell%perd /= 0) == 2) THEN
            CALL section_vals_val_get(hfx_section, "RI%_SECTION_PARAMETERS_", l_val=do_ri_hfx)
            slab_hfx = .NOT. do_ri_hfx
         END IF
         do_exx = .FALSE.
         rpa_hfx_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%WF_CORRELATION%RI_RPA%HF")
         CALL section_vals_get(rpa_hfx_section, explicit=do_exx)
         do_gw = .FALSE.
         gw_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%WF_CORRELATION%RI_RPA%GW")
         CALL section_vals_get(gw_section, explicit=do_gw)
         IF (.NOT. do_gw) THEN
            gw_section => section_vals_get_subs_vals(qs_env%input, "PROPERTIES%BANDSTRUCTURE%GW")
            CALL section_vals_get(gw_section, explicit=do_gw)
         END IF
         do_tddfpt = .FALSE.
         do_tddfpt_unsupported_kpoints = .FALSE.
         do_bse = .FALSE.
         tddfpt_section => section_vals_get_subs_vals(qs_env%input, "PROPERTIES%TDDFPT")
         CALL section_vals_get(tddfpt_section, explicit=do_tddfpt)
         IF (do_tddfpt) THEN
            CALL section_vals_val_get(tddfpt_section, "KERNEL", i_val=tddfpt_kernel)
            do_tddfpt_unsupported_kpoints = tddfpt_kernel /= tddfpt_kernel_none
            IF (.NOT. do_tddfpt_unsupported_kpoints) THEN
               CALL get_kpoint_info(kpoints, use_real_wfn=use_real_wfn)
               IF (use_real_wfn) THEN
                  CALL cp_abort(__LOCATION__, "K-point TDDFPT requires complex wavefunctions.")
               END IF
            END IF
            CALL section_vals_val_get(tddfpt_section, "DO_BSE", l_val=do_bse)
            IF (.NOT. do_bse) THEN
               CALL section_vals_val_get(tddfpt_section, "DO_BSE_W_ONLY", l_val=do_bse)
            END IF
            IF (.NOT. do_bse) THEN
               CALL section_vals_val_get(tddfpt_section, "DO_BSE_GW_ONLY", l_val=do_bse)
            END IF
         END IF
         do_active_space = .FALSE.
         active_space_section => section_vals_get_subs_vals(qs_env%input, "DFT%ACTIVE_SPACE")
         CALL section_vals_get(active_space_section, explicit=do_active_space)
         do_xtb_tblite = .FALSE.
         IF (method_id == do_method_xtb) THEN
            CALL section_vals_val_get(qs_env%input, "DFT%QS%XTB%TBLITE%_SECTION_PARAMETERS_", &
                                      l_val=do_xtb_tblite)
         END IF
         do_dftb_scc = .FALSE.
         IF (method_id == do_method_dftb) THEN
            CALL section_vals_val_get(qs_env%input, "DFT%QS%DFTB%SELF_CONSISTENT", &
                                      l_val=do_dftb_scc)
         END IF
         do_linear_response = .FALSE.
         IF (PRESENT(globenv)) do_linear_response = globenv%run_type_id == linear_response_run
         do_debug_fdiff = .FALSE.
         IF (PRESENT(globenv)) do_debug_fdiff = globenv%run_type_id == debug_run
         IF (do_debug_fdiff .AND. PRESENT(root_section)) THEN
            CALL section_vals_val_get(root_section, "DEBUG%DEBUG_FORCES", &
                                      l_val=do_debug_forces)
            CALL section_vals_val_get(root_section, "DEBUG%DEBUG_STRESS_TENSOR", &
                                      l_val=do_debug_stress_tensor)
            do_debug_fdiff = do_debug_forces .OR. do_debug_stress_tensor
         END IF
         do_mp2 = .FALSE.
         do_ri_mp2 = .FALSE.
         do_ri_sos_mp2 = .FALSE.
         do_ri_rpa = .FALSE.
         do_wfc_low_scaling = .FALSE.
         do_wfc_low_scaling_kpoints = .FALSE.
         mp2_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%WF_CORRELATION")
         CALL section_vals_get(mp2_section, explicit=mp2_present)
         IF (mp2_present) THEN
            CALL section_vals_val_get(qs_env%input, "DFT%XC%WF_CORRELATION%MP2%_SECTION_PARAMETERS_", &
                                      l_val=do_mp2)
            CALL section_vals_val_get(qs_env%input, "DFT%XC%WF_CORRELATION%RI_MP2%_SECTION_PARAMETERS_", &
                                      l_val=do_ri_mp2)
            CALL section_vals_val_get(qs_env%input, "DFT%XC%WF_CORRELATION%RI_SOS_MP2%_SECTION_PARAMETERS_", &
                                      l_val=do_ri_sos_mp2)
            CALL section_vals_val_get(qs_env%input, "DFT%XC%WF_CORRELATION%RI_RPA%_SECTION_PARAMETERS_", &
                                      l_val=do_ri_rpa)
            CALL section_vals_val_get(qs_env%input, "DFT%XC%WF_CORRELATION%LOW_SCALING%_SECTION_PARAMETERS_", &
                                      l_val=do_wfc_low_scaling)
            CALL section_vals_val_get(qs_env%input, "DFT%XC%WF_CORRELATION%LOW_SCALING%DO_KPOINTS", &
                                      l_val=do_wfc_low_scaling_kpoints)
            IF (.NOT. do_bse) THEN
               CALL section_vals_val_get(qs_env%input, &
                                         "DFT%XC%WF_CORRELATION%RI_RPA%GW%BSE%_SECTION_PARAMETERS_", &
                                         l_val=do_bse)
            END IF
         END IF
         CALL restrict_unsupported_atomic_kpoint_symmetry(kpoints, method_id, do_gw, &
                                                          do_tddfpt_unsupported_kpoints, &
                                                          do_active_space, do_linear_response, &
                                                          do_debug_fdiff, &
                                                          do_mp2 .OR. do_ri_mp2 .OR. do_ri_sos_mp2, &
                                                          do_ri_rpa .AND. .NOT. do_gw, do_bse, &
                                                          do_wfc_low_scaling, do_wfc_low_scaling_kpoints, &
                                                          do_xtb_tblite, .FALSE., slab_hfx)
      END IF

      do_mtlr = .FALSE.
      IF (PRESENT(globenv)) do_mtlr = globenv%run_type_id == mtlr_run
      IF (do_mtlr .AND. kpoints%kp_scheme /= "NONE") THEN
         CPABORT("Minimum-tracking linear response with k-points is not supported.")
      END IF
      CALL kpoint_initialize(kpoints, particle_set, my_cell)
      IF (owned_kpoints) THEN
         IF (sample_bands) THEN
            IF (.NOT. has_augmented_upf(qs_kind_set)) THEN
               CPABORT("SAMPLE_IN_SCF requires original USPP or PAW.")
            END IF
            CALL section_vals_val_get(qs_env%input, "DFT%SCF%OT%_SECTION_PARAMETERS_", l_val=use_ot)
            xc_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC")
            IF (.NOT. qs_env%single_point_run .OR. my_qmmm .OR. use_ot .OR. do_hfx .OR. mp2_present .OR. &
                xc_section_uses_native_skala_grid(xc_section) .OR. xc_section_uses_gauxc(xc_section) .OR. &
                ANY(my_cell%perd /= 1)) THEN
               CALL cp_abort(__LOCATION__, "SAMPLE_IN_SCF requires a periodic single-point calculation "// &
                             "with semilocal XC and SCF diagonalization.")
            END IF
            IF (.NOT. kpoints%full_grid .AND. kpoints%kp_scheme /= "NONE" .AND. kpoints%kp_scheme /= "GAMMA") THEN
               CPABORT("SAMPLE_IN_SCF requires Gamma or FULL_GRID.")
            END IF
            CALL kpoint_add_band_samples(kpoints, bands_section, my_cell, band_samples)
            IF (band_samples > 0) THEN
               CALL cp_warn(__LOCATION__, "Band sampling adds zero-weight k points to the SCF and restart mesh.")
            END IF
         END IF
      END IF

      CALL qs_init_subsys(qs_env, para_env, subsys, my_cell, my_cell_ref, use_ref_cell, &
                          subsys_section, do_mtlr, silent=silent, multip=multip, charge=charge)

      CALL get_qs_env(qs_env, dft_control=dft_control)
      final_kpoint_reinit = .FALSE.
      IF (kpoints%symmetry .AND. .NOT. kpoints%full_grid .AND. .NOT. kpoints%inversion_symmetry_only) THEN
         ! Select the common group of the initialized PW grids before allocating k-point orbitals.
         CALL qs_env_symmetry_grids(qs_env, kpoints%integration_grids, kpoints%angular_rotations)
         final_kpoint_reinit = ALLOCATED(kpoints%integration_grids)
      END IF
      IF (owned_kpoints) THEN
         do_dftb_scc_high_l = .FALSE.
         IF (method_id == do_method_dftb .AND. do_dftb_scc) THEN
            do_dftb_scc_high_l = dftb_kind_set_has_high_l(qs_kind_set)
         END IF
         CALL restrict_unsupported_atomic_kpoint_symmetry(kpoints, method_id, do_gw, &
                                                          do_tddfpt_unsupported_kpoints, &
                                                          do_active_space, do_linear_response, &
                                                          do_debug_fdiff, &
                                                          do_mp2 .OR. do_ri_mp2 .OR. do_ri_sos_mp2, &
                                                          do_ri_rpa .AND. .NOT. do_gw, do_bse, &
                                                          do_wfc_low_scaling, do_wfc_low_scaling_kpoints, &
                                                          do_xtb_tblite, do_dftb_scc_high_l, slab_hfx, &
                                                          restricted=dftb_kpoint_sym_restricted)
         final_kpoint_reinit = final_kpoint_reinit .OR. dftb_kpoint_sym_restricted .OR. defer_kpoint_output
      END IF
      IF (final_kpoint_reinit) THEN
         CALL kpoint_reset_initialization(kpoints)
         IF (owned_kpoints) CALL set_kpoint_info(kpoints, verbose=kpoint_verbose)
         CALL kpoint_initialize(kpoints, particle_set, my_cell)
      END IF
      IF (owned_kpoints) THEN
         dft_section => section_vals_get_subs_vals(qs_env%input, "DFT")
         CALL write_kpoint_info(kpoints, dft_section=dft_section)
      END IF
      IF (method_id == do_method_lrigpw .OR. dft_control%qs_control%lri_optbas) THEN
         CALL get_qs_env(qs_env=qs_env, lri_env=lri_env)
         CALL lri_env_basis("LRI", qs_env, lri_env, qs_kind_set)
      ELSE IF (method_id == do_method_rigpw) THEN
         CALL cp_warn(__LOCATION__, "Experimental code: "// &
                      "RIGPW should only be used for testing.")
         CALL get_qs_env(qs_env=qs_env, lri_env=lri_env)
         CALL lri_env_basis("RI", qs_env, lri_env, qs_kind_set)
      END IF

      IF (my_qmmm .AND. PRESENT(qmmm_env_qm) .AND. .NOT. dft_control%qs_control%commensurate_mgrids) THEN
         IF ((qmmm_env_qm%qmmm_coupl_type == do_qmmm_gauss .OR. &
              qmmm_env_qm%qmmm_coupl_type == do_qmmm_swave) .AND. &
             method_id /= do_method_dftb .AND. method_id /= do_method_xtb) THEN
            CALL cp_abort(__LOCATION__, "QM/MM with coupling GAUSS or S-WAVE requires "// &
                          "keyword FORCE_EVAL/DFT/MGRID/COMMENSURATE to be enabled.")
         END IF
      END IF

      ! more kpoint stuff
      CALL get_qs_env(qs_env=qs_env, do_kpoints=do_kpoints, blacs_env=blacs_env)
      IF (do_kpoints) THEN
         IF (dft_control%qs_control%do_ls_scf) THEN
            CPABORT("DFT%KPOINTS are not implemented with QS/LS_SCF; use a real-space supercell instead.")
         END IF
         CALL kpoint_env_initialize(kpoints, para_env, blacs_env, with_aux_fit=dft_control%do_admm)
         CALL kpoint_initialize_mos(kpoints, qs_env%mos)
         CALL get_qs_env(qs_env=qs_env, wf_history=wf_history)
         CALL wfi_create_for_kp(wf_history)
      END IF
      ! basis set symmetry rotations
      IF (do_kpoints) THEN
         CALL qs_basis_rotation(qs_env, kpoints)
         IF (dft_control%do_admm) THEN
            CALL qs_basis_rotation(qs_env, kpoints, basis_type="AUX_FIT", storage_type="AUX_FIT")
         END IF
      END IF

      do_hfx = .FALSE.
      hfx_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%HF")
      CALL section_vals_get(hfx_section, explicit=do_hfx)
      CALL get_qs_env(qs_env, dft_control=dft_control, scf_control=scf_control, nelectron_total=nelectron_total)
      IF (do_hfx) THEN
         IF (do_kpoints) THEN
            ALLOCATE (nkp_grid, SOURCE=kpoints%nkp_grid)
            IF (kpoints%kp_scheme == "GAMMA") nkp_grid(:) = 1
         END IF
         IF (dft_control%do_admm) THEN
            basis_type = 'AUX_FIT'
         ELSE
            basis_type = 'ORB'
         END IF
         CALL hfx_create(qs_env%x_data, para_env, hfx_section, atomic_kind_set, &
                         qs_kind_set, particle_set, dft_control, my_cell, orb_basis=basis_type, &
                         nelectron_total=nelectron_total, nkp_grid=nkp_grid, ri_rs_gamma_scf=.TRUE.)
      END IF

      mp2_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%WF_CORRELATION")
      CALL section_vals_get(mp2_section, explicit=mp2_present)
      IF (mp2_present) THEN
         CPASSERT(ASSOCIATED(qs_env%mp2_env))
         CALL read_mp2_section(qs_env%input, qs_env%mp2_env)
         IF (qs_env%mp2_env%method == ri_rs_mp2_method) THEN
            IF (.NOT. do_kpoints) CPABORT("RI_RS_MP2 requires DFT%KPOINTS.")
            IF (dft_control%roks) CPABORT("RI_RS_MP2 supports RKS and UKS, but not ROKS.")
            IF (scf_control%smear%do_smear) CPABORT("RI_RS_MP2 does not support SCF%SMEAR.")
         END IF
         ! create the EXX section if necessary
         do_exx = .FALSE.
         rpa_hfx_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%WF_CORRELATION%RI_RPA%HF")
         CALL section_vals_get(rpa_hfx_section, explicit=do_exx)
         IF (do_exx) THEN

            ! do_exx in call of hfx_create decides whether to go without ADMM (do_exx=.TRUE.) or with
            ! ADMM (do_exx=.FALSE.)
            CALL section_vals_val_get(mp2_section, "RI_RPA%ADMM", l_val=do_admm_rpa)

            ! Reuse the HFX integrals from the qs_env if applicable
            qs_env%mp2_env%ri_rpa%reuse_hfx = .TRUE.
            IF (.NOT. do_hfx) qs_env%mp2_env%ri_rpa%reuse_hfx = .FALSE.
            CALL compare_hfx_sections(hfx_section, rpa_hfx_section, is_identical, same_except_frac)
            IF (.NOT. (is_identical .OR. same_except_frac)) qs_env%mp2_env%ri_rpa%reuse_hfx = .FALSE.
            IF (dft_control%do_admm .AND. .NOT. do_admm_rpa) qs_env%mp2_env%ri_rpa%reuse_hfx = .FALSE.
            ! RI-RS HFX without k-points is implemented for the SCF only
            IF (qs_env%mp2_env%ri_rpa%reuse_hfx) THEN
               IF (qs_env%x_data(1, 1)%do_hfx_ri_rs_gamma) THEN
                  CALL cp_abort(__LOCATION__, "RI_RPA%HF with RI_RS without k-points is not "// &
                                "implemented; use WF_CORRELATION%RI_RS_RPA for the RPA with RI-RS")
               END IF
            END IF

            IF (.NOT. qs_env%mp2_env%ri_rpa%reuse_hfx) THEN
               IF (do_admm_rpa) THEN
                  basis_type = 'AUX_FIT'
               ELSE
                  basis_type = 'ORB'
               END IF
               CALL hfx_create(qs_env%mp2_env%ri_rpa%x_data, para_env, rpa_hfx_section, atomic_kind_set, &
                               qs_kind_set, particle_set, dft_control, my_cell, orb_basis=basis_type, &
                               nelectron_total=nelectron_total)
            ELSE
               qs_env%mp2_env%ri_rpa%x_data => qs_env%x_data
            END IF
         END IF
      END IF

      IF (dft_control%qs_control%do_kg) THEN
         CALL cite_reference(Iannuzzi2006)
         CALL kg_env_create(qs_env, qs_env%kg_env, qs_kind_set, qs_env%input)
      END IF

      dft_section => section_vals_get_subs_vals(qs_env%input, "DFT")
      CALL section_vals_val_get(dft_section, "EXCITED_STATES%_SECTION_PARAMETERS_", &
                                l_val=qs_env%excited_state)
      NULLIFY (exstate_env)
      CALL exstate_create(exstate_env, qs_env%excited_state, dft_section)
      CALL set_qs_env(qs_env, exstate_env=exstate_env)

      et_coupling_section => section_vals_get_subs_vals(qs_env%input, &
                                                        "PROPERTIES%ET_COUPLING")
      CALL section_vals_get(et_coupling_section, explicit=do_et)
      IF (do_et) CALL et_coupling_create(qs_env%et_coupling)

      transport_section => section_vals_get_subs_vals(qs_env%input, "DFT%TRANSPORT")
      CALL section_vals_get(transport_section, explicit=qs_env%do_transport)
      IF (qs_env%do_transport) THEN
         CALL transport_env_create(qs_env)
      END IF

      CALL get_qs_env(qs_env, harris_env=harris_env)
      IF (qs_env%harris_method) THEN
         ! initialize the Harris input density and potential integrals
         IF (harris_env%density_source == hden_atomic) THEN
            CALL get_qs_env(qs_env, local_particles=local_particles)
            CALL harris_rhoin_init(harris_env%rhoin, "RHOIN", qs_kind_set, atomic_kind_set, &
                                   local_particles, dft_control%nspins)
         ELSE
            harris_env%rhoin%nspin = dft_control%nspins
         END IF
         ! Print information of the HARRIS section
         CALL harris_write_input(harris_env)
      END IF

      NULLIFY (ec_env)
      dft_section => section_vals_get_subs_vals(qs_env%input, "DFT")
      CALL section_vals_val_get(dft_section, "ENERGY_CORRECTION%_SECTION_PARAMETERS_", &
                                l_val=qs_env%energy_correction)
      ec_section => section_vals_get_subs_vals(qs_env%input, "DFT%ENERGY_CORRECTION")
      CALL ec_env_create(qs_env, ec_env, dft_section, ec_section)
      CALL set_qs_env(qs_env, ec_env=ec_env)

      IF (qs_env%energy_correction) THEN
         ! Energy correction with Hartree-Fock exchange
         ec_hfx_section => section_vals_get_subs_vals(ec_section, "XC%HF")
         CALL section_vals_get(ec_hfx_section, explicit=do_ec_hfx)

         IF (ec_env%do_ec_hfx) THEN

            ! kpoints and HFX not yet compatible
            IF (ec_env%do_kpoints) THEN
               CALL cp_abort(__LOCATION__, &
                             "Energy correction methods with hybrid functionals "// &
                             "and kpoints is not yet available.")
            END IF

            ! Hybrid functionals require same basis
            IF (ec_env%basis_inconsistent) THEN
               CALL cp_abort(__LOCATION__, &
                             "Energy correction methods with hybrid functionals: "// &
                             "correction and ground state need to use the same basis. "// &
                             "Checked by comparing basis set names only.")
            END IF

            ! Similar to RPA_HFX we can check if HFX integrals from the qs_env can be reused
            IF (ec_env%do_ec_admm .AND. .NOT. dft_control%do_admm) THEN
               CALL cp_abort(__LOCATION__, "Need an ADMM input section for ADMM EC to work")
            END IF

            ec_env%reuse_hfx = .TRUE.
            IF (.NOT. do_hfx) ec_env%reuse_hfx = .FALSE.
            CALL compare_hfx_sections(hfx_section, ec_hfx_section, is_identical, same_except_frac)
            IF (.NOT. (is_identical .OR. same_except_frac)) ec_env%reuse_hfx = .FALSE.
            IF (dft_control%do_admm .AND. .NOT. ec_env%do_ec_admm) ec_env%reuse_hfx = .FALSE.

            IF (.NOT. ec_env%reuse_hfx) THEN
               IF (ec_env%do_ec_admm) THEN
                  basis_type = 'AUX_FIT'
               ELSE
                  basis_type = 'ORB'
               END IF
               CALL hfx_create(ec_env%x_data, para_env, ec_hfx_section, atomic_kind_set, &
                               qs_kind_set, particle_set, dft_control, my_cell, orb_basis=basis_type, &
                               nelectron_total=nelectron_total)
            ELSE
               ec_env%x_data => qs_env%x_data
            END IF
         END IF

         ! Print information of the EC section
         CALL ec_write_input(ec_env)

      END IF

      IF (dft_control%qs_control%do_almo_scf) THEN
         CALL almo_scf_env_create(qs_env)
      END IF

      ! see if we have atomic relativistic corrections
      CALL get_qs_env(qs_env, rel_control=rel_control)
      SELECT CASE (rel_control%rel_method)
      CASE (rel_none, rel_x2c)
      CASE (rel_dkh, rel_zora)
         nkind = SIZE(atomic_kind_set)
         DO ikind = 1, nkind
            NULLIFY (rtmat)
            CALL calculate_atomic_relkin(atomic_kind_set(ikind), qs_kind_set(ikind), rel_control, rtmat)
            IF (ASSOCIATED(rtmat)) CALL set_qs_kind(qs_kind_set(ikind), reltmat=rtmat)
         END DO
      END SELECT

   END SUBROUTINE qs_init

! **************************************************************************************************
!> \brief Restrict atomic k-point symmetry for methods not supporting it yet
!> \param kpoints ...
!> \param method_id ...
!> \param do_gw ...
!> \param do_tddfpt ...
!> \param do_active_space ...
!> \param do_linear_response ...
!> \param do_debug_fdiff ...
!> \param do_mp2 ...
!> \param do_rpa ...
!> \param do_bse ...
!> \param do_wfc_low_scaling ...
!> \param do_wfc_low_scaling_kpoints ...
!> \param do_xtb_tblite ...
!> \param do_dftb_scc_high_l ...
!> \param slab_hfx four-center exchange in a two-dimensional cell
!> \param restricted ...
! **************************************************************************************************
   SUBROUTINE restrict_unsupported_atomic_kpoint_symmetry(kpoints, method_id, do_gw, &
                                                          do_tddfpt, do_active_space, do_linear_response, &
                                                          do_debug_fdiff, &
                                                          do_mp2, do_rpa, do_bse, do_wfc_low_scaling, &
                                                          do_wfc_low_scaling_kpoints, do_xtb_tblite, &
                                                          do_dftb_scc_high_l, slab_hfx, restricted)
      TYPE(kpoint_type), POINTER                         :: kpoints
      INTEGER, INTENT(IN)                                :: method_id
      LOGICAL, INTENT(IN) :: do_gw, do_tddfpt, do_active_space, do_linear_response, &
         do_debug_fdiff, do_mp2, do_rpa, do_bse, do_wfc_low_scaling, do_wfc_low_scaling_kpoints, &
         do_xtb_tblite, do_dftb_scc_high_l, slab_hfx
      LOGICAL, INTENT(OUT), OPTIONAL                     :: restricted

      CHARACTER(LEN=default_string_length)               :: kp_scheme, reason
      LOGICAL                                            :: full_grid, inversion_symmetry_only, &
                                                            kpoint_symmetry

      IF (PRESENT(restricted)) restricted = .FALSE.

      reason = unsupported_kpoint_method_reason(method_id, do_gw, do_tddfpt, do_linear_response, &
                                                do_mp2, do_bse, do_xtb_tblite)
      IF (LEN_TRIM(reason) > 0) THEN
         CALL get_kpoint_info(kpoints, kp_scheme=kp_scheme)
         IF (LEN_TRIM(kp_scheme) > 0 .AND. TRIM(kp_scheme) /= "NONE") THEN
            IF (TRIM(reason) == "GW") THEN
               CALL cp_abort(__LOCATION__, &
                             "DFT%KPOINTS are not supported with GW; use "// &
                             "WF_CORRELATION%LOW_SCALING%KPOINTS and RI_RPA%GW%KPOINTS_SELF_ENERGY "// &
                             "for GW k-point sampling.")
            ELSE
               CALL cp_abort(__LOCATION__, &
                             "DFT%KPOINTS are not supported with "//TRIM(reason)// &
                             "; remove DFT%KPOINTS for these calculations.")
            END IF
         END IF
      END IF
      IF (do_active_space) THEN
         CALL get_kpoint_info(kpoints, kp_scheme=kp_scheme)
         IF (LEN_TRIM(kp_scheme) > 0 .AND. TRIM(kp_scheme) /= "NONE" .AND. &
             TRIM(kp_scheme) /= "GAMMA") THEN
            CALL cp_abort(__LOCATION__, &
                          "Only Gamma-point DFT%KPOINTS are supported with ACTIVE_SPACE; "// &
                          "use SCHEME GAMMA, SCHEME NONE, or remove DFT%KPOINTS.")
         END IF
      END IF

      CALL get_kpoint_info(kpoints, symmetry=kpoint_symmetry, full_grid=full_grid, &
                           inversion_symmetry_only=inversion_symmetry_only)
      IF (.NOT. (kpoint_symmetry .AND. .NOT. full_grid .AND. .NOT. inversion_symmetry_only)) RETURN

      reason = unsupported_atomic_kpoint_symmetry_reason(method_id, do_gw, &
                                                         do_tddfpt, do_active_space, do_linear_response, &
                                                         do_debug_fdiff, &
                                                         do_mp2, do_rpa, do_bse, do_wfc_low_scaling, &
                                                         do_wfc_low_scaling_kpoints, do_xtb_tblite, &
                                                         do_dftb_scc_high_l)
      ! The 3D space group can wrap atoms across the nonperiodic boundary.
      IF (slab_hfx) reason = "2D four-center HFX"
      IF (LEN_TRIM(reason) == 0) RETURN

      CALL cp_warn(__LOCATION__, &
                   "Atomic k-point symmetry is currently not implemented for "//TRIM(reason)// &
                   "; restricting to inversion/time-reversal symmetry.")
      CALL set_kpoint_info(kpoints, inversion_symmetry_only=.TRUE.)
      IF (PRESENT(restricted)) restricted = .TRUE.

   END SUBROUTINE restrict_unsupported_atomic_kpoint_symmetry

! **************************************************************************************************
!> \brief Return the reason why k-points are not enabled for a method
!> \param method_id ...
!> \param do_gw ...
!> \param do_tddfpt ...
!> \param do_linear_response ...
!> \param do_mp2 ...
!> \param do_bse ...
!> \param do_xtb_tblite ...
!> \return reason
! **************************************************************************************************
   FUNCTION unsupported_kpoint_method_reason(method_id, do_gw, do_tddfpt, do_linear_response, &
                                             do_mp2, do_bse, do_xtb_tblite) RESULT(reason)
      INTEGER, INTENT(IN)                                :: method_id
      LOGICAL, INTENT(IN)                                :: do_gw, do_tddfpt, do_linear_response, &
                                                            do_mp2, do_bse, do_xtb_tblite
      CHARACTER(LEN=default_string_length)               :: reason

      reason = ""
      MARK_USED(do_gw)
      MARK_USED(do_mp2)
      MARK_USED(do_xtb_tblite)

      IF (do_bse) THEN
         reason = "BSE"
         RETURN
      END IF
      IF (do_tddfpt) THEN
         reason = "TDDFPT/TDDFT"
         RETURN
      END IF
      IF (do_linear_response) THEN
         reason = "LINEAR_RESPONSE/DFPT"
         RETURN
      END IF
      SELECT CASE (method_id)
      CASE (do_method_rigpw)
         reason = "RIGPW"
      CASE (do_method_ofgpw)
         reason = "OFGPW"
      CASE (do_method_mndo, do_method_mndod, do_method_am1, do_method_pm3, &
            do_method_pm6, do_method_pm6fm, do_method_pdg, do_method_rm1, do_method_pnnl)
         reason = "semiempirical methods"
      CASE DEFAULT
         reason = ""
      END SELECT

   END FUNCTION unsupported_kpoint_method_reason

! **************************************************************************************************
!> \brief Return the reason why atomic k-point symmetry is not enabled
!> \param method_id ...
!> \param do_gw ...
!> \param do_tddfpt ...
!> \param do_active_space ...
!> \param do_linear_response ...
!> \param do_debug_fdiff ...
!> \param do_mp2 ...
!> \param do_rpa ...
!> \param do_bse ...
!> \param do_wfc_low_scaling ...
!> \param do_wfc_low_scaling_kpoints ...
!> \param do_xtb_tblite ...
!> \param do_dftb_scc_high_l ...
!> \return reason
! **************************************************************************************************
   FUNCTION unsupported_atomic_kpoint_symmetry_reason(method_id, do_gw, do_tddfpt, &
                                                      do_active_space, do_linear_response, do_debug_fdiff, &
                                                      do_mp2, do_rpa, do_bse, do_wfc_low_scaling, &
                                                      do_wfc_low_scaling_kpoints, do_xtb_tblite, &
                                                      do_dftb_scc_high_l) RESULT(reason)
      INTEGER, INTENT(IN)                                :: method_id
      LOGICAL, INTENT(IN) :: do_gw, do_tddfpt, do_active_space, do_linear_response, &
         do_debug_fdiff, do_mp2, do_rpa, do_bse, do_wfc_low_scaling, do_wfc_low_scaling_kpoints, &
         do_xtb_tblite, do_dftb_scc_high_l
      CHARACTER(LEN=default_string_length)               :: reason

      reason = ""
      MARK_USED(do_debug_fdiff)
      MARK_USED(do_xtb_tblite)

      SELECT CASE (method_id)
      CASE (do_method_dftb)
         IF (do_dftb_scc_high_l) reason = "SCC-DFTB with d orbitals"
      CASE (do_method_lrigpw)
         reason = "LRIGPW"
      CASE (do_method_rigpw)
         reason = "RIGPW"
      CASE (do_method_mndo, do_method_mndod, do_method_am1, do_method_pm3, &
            do_method_pm6, do_method_pm6fm, do_method_pdg, do_method_rm1, do_method_pnnl)
         reason = "semiempirical methods"
      CASE DEFAULT
         reason = ""
      END SELECT

      IF (LEN_TRIM(reason) > 0) RETURN
      IF (do_bse) THEN
         reason = "BSE"
      ELSE IF (do_gw) THEN
         reason = "GW"
      ELSE IF (do_tddfpt) THEN
         reason = "TDDFPT/TDDFT"
      ELSE IF (do_active_space) THEN
         reason = "ACTIVE_SPACE"
      ELSE IF (do_linear_response) THEN
         reason = "LINEAR_RESPONSE/DFPT"
      ELSE IF (do_mp2) THEN
         reason = "MP2"
      ELSE IF (do_rpa .AND. do_wfc_low_scaling_kpoints) THEN
         reason = "LOW_SCALING RPA"
      ELSE IF (do_wfc_low_scaling) THEN
         reason = "LOW_SCALING WF_CORRELATION"
      ELSE IF (do_rpa) THEN
         reason = "RPA"
      END IF

   END FUNCTION unsupported_atomic_kpoint_symmetry_reason

! **************************************************************************************************
!> \brief Return whether the DFTB kind set contains d orbitals
!> \param qs_kind_set ...
!> \return has_high_l
! **************************************************************************************************
   FUNCTION dftb_kind_set_has_high_l(qs_kind_set) RESULT(has_high_l)
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      LOGICAL                                            :: has_high_l

      INTEGER                                            :: ikind, lmax
      LOGICAL                                            :: any_defined, defined
      TYPE(qs_dftb_atom_type), POINTER                   :: dftb_parameter

      has_high_l = .TRUE.
      IF (.NOT. ASSOCIATED(qs_kind_set)) RETURN

      any_defined = .FALSE.
      DO ikind = 1, SIZE(qs_kind_set)
         NULLIFY (dftb_parameter)
         CALL get_qs_kind(qs_kind_set(ikind), dftb_parameter=dftb_parameter)
         IF (.NOT. ASSOCIATED(dftb_parameter)) CYCLE
         defined = .FALSE.
         lmax = -1
         CALL get_dftb_atom_param(dftb_parameter, defined=defined, lmax=lmax)
         IF (.NOT. defined) CYCLE
         any_defined = .TRUE.
         IF (lmax > 1) RETURN
      END DO

      IF (any_defined) has_high_l = .FALSE.

   END FUNCTION dftb_kind_set_has_high_l

! **************************************************************************************************
!> \brief Initialize the qs environment (subsys)
!> \param qs_env ...
!> \param para_env ...
!> \param subsys ...
!> \param cell ...
!> \param cell_ref ...
!> \param use_ref_cell ...
!> \param subsys_section ...
!> \param do_mtlr Whether RUN_TYPE is MTLR.
!> \param silent ...
!> \param multip ...
!> \param charge ...
!> \author Creation (22.05.2000,MK)
! **************************************************************************************************
   SUBROUTINE qs_init_subsys(qs_env, para_env, subsys, cell, cell_ref, use_ref_cell, subsys_section, &
                             do_mtlr, silent, multip, charge)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_subsys_type), POINTER                      :: subsys
      TYPE(cell_type), POINTER                           :: cell, cell_ref
      LOGICAL, INTENT(IN)                                :: use_ref_cell
      TYPE(section_vals_type), POINTER                   :: subsys_section
      LOGICAL, INTENT(IN)                                :: do_mtlr
      LOGICAL, INTENT(IN), OPTIONAL                      :: silent
      INTEGER, INTENT(IN), OPTIONAL                      :: multip, charge

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'qs_init_subsys'

      CHARACTER(LEN=2)                                   :: element_symbol
      INTEGER :: gfn_type, handle, ikind, ispin, iw, lmax_sphere, maxl, maxlgto, maxlgto_lri, &
         maxlgto_nuc, maxlppl, maxlppnl, method_id, multiplicity, my_ival, n_ao, n_mo_add, &
         n_mo_auto, n_mo_target, natom, nelectron, ngauss, nkind, nlumo_dos, nlumo_molden, &
         nlumo_required, output_unit, sort_basis, tnadd_method
      INTEGER, DIMENSION(2)                              :: n_mo, nelectron_spin
      INTEGER, DIMENSION(5)                              :: ngaussflex, occ
      INTEGER, DIMENSION(:), POINTER                     :: mo_index_range
      LOGICAL :: all_potential_present, be_silent, cneo_potential_present, do_kpoints, do_ri_hfx, &
         do_ri_mp2, do_ri_rpa, do_ri_sos_mp2, do_rpa_ri_exx, do_wfc_im_time, e1terms, &
         has_unit_metric, lribas, mp2_present, orb_gradient, paw_atom
      REAL(KIND=dp)                                      :: alpha, ccore, ewald_rcut, fxx, maxocc, &
                                                            rc, rcut, total_zeff_corr, &
                                                            verlet_skin, zeff_correction
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(dftb_control_type), POINTER                   :: dftb_control
      TYPE(distribution_1d_type), POINTER                :: local_molecules, local_particles
      TYPE(ewald_environment_type), POINTER              :: ewald_env
      TYPE(ewald_pw_type), POINTER                       :: ewald_pw
      TYPE(fist_nonbond_env_type), POINTER               :: se_nonbond_env
      TYPE(gapw_control_type), POINTER                   :: gapw_control
      TYPE(gto_basis_set_type), POINTER                  :: aux_fit_basis, lri_aux_basis, &
                                                            rhoin_basis, ri_aux_basis_set, &
                                                            ri_hfx_basis, ri_xas_basis, &
                                                            tmp_basis_set
      TYPE(harris_type), POINTER                         :: harris_env
      TYPE(local_rho_type), POINTER                      :: local_rho_set
      TYPE(lri_environment_type), POINTER                :: lri_env
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos, mos_last_converged
      TYPE(molecule_kind_type), DIMENSION(:), POINTER    :: molecule_kind_set
      TYPE(molecule_type), DIMENSION(:), POINTER         :: molecule_set
      TYPE(mp2_type), POINTER                            :: mp2_env
      TYPE(nddo_mpole_type), POINTER                     :: se_nddo_mpole
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(qs_control_type), POINTER                     :: qs_control
      TYPE(qs_dftb_pairpot_type), DIMENSION(:, :), &
         POINTER                                         :: dftb_potential
      TYPE(qs_dispersion_type), POINTER                  :: dispersion_env
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(qs_gcp_type), POINTER                         :: gcp_env
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_kind_type), POINTER                        :: qs_kind
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_wf_history_type), POINTER                  :: wf_history
      TYPE(rho0_mpole_type), POINTER                     :: rho0_mpole
      TYPE(rho_atom_type), DIMENSION(:), POINTER         :: rho_atom_set
      TYPE(scf_control_type), POINTER                    :: scf_control
      TYPE(se_taper_type), POINTER                       :: se_taper
      TYPE(section_vals_type), POINTER :: dft_section, et_coupling_section, et_ddapc_section, &
         ewald_section, harris_section, lri_section, mp2_section, nl_section, poisson_section, &
         pp_section, print_section, qs_section, rixs_section, se_section, tddfpt_section, &
         xc_section
      TYPE(semi_empirical_control_type), POINTER         :: se_control
      TYPE(semi_empirical_si_type), POINTER              :: se_store_int_env
      TYPE(skala_model_info_type)                        :: model_info
      TYPE(xtb_control_type), POINTER                    :: xtb_control

      CALL timeset(routineN, handle)
      NULLIFY (logger)
      logger => cp_get_default_logger()
      output_unit = cp_logger_get_default_io_unit(logger)

      be_silent = .FALSE.
      IF (PRESENT(silent)) be_silent = silent

      CALL cite_reference(cp2kqs2020)

      ! Initialise the Quickstep environment
      NULLIFY (mos, se_taper)
      NULLIFY (dft_control)
      NULLIFY (energy)
      NULLIFY (force)
      NULLIFY (local_molecules)
      NULLIFY (local_particles)
      NULLIFY (scf_control)
      NULLIFY (dft_section)
      NULLIFY (et_coupling_section)
      NULLIFY (ks_env)
      NULLIFY (mos_last_converged)
      dft_section => section_vals_get_subs_vals(qs_env%input, "DFT")
      qs_section => section_vals_get_subs_vals(dft_section, "QS")
      et_coupling_section => section_vals_get_subs_vals(qs_env%input, "PROPERTIES%ET_COUPLING")
      ! reimplemented TDDFPT
      tddfpt_section => section_vals_get_subs_vals(qs_env%input, "PROPERTIES%TDDFPT")
      rixs_section => section_vals_get_subs_vals(qs_env%input, "PROPERTIES%RIXS")

      CALL qs_subsys_get(subsys, particle_set=particle_set, &
                         qs_kind_set=qs_kind_set, &
                         atomic_kind_set=atomic_kind_set, &
                         molecule_set=molecule_set, &
                         molecule_kind_set=molecule_kind_set)

      ! Read the input section with the DFT control parameters
      CALL read_dft_control(dft_control, dft_section, cell)
      ! Resolve the fixed XC model/backend selection once for later readers.
      xc_section => section_vals_get_subs_vals(dft_section, "XC")
      CALL skala_env_configure_model(qs_env%skala, xc_section)
      model_info = skala_model_for_section(xc_section, qs_env%skala)

      ! Set periodicity flag
      dft_control%qs_control%periodicity = SUM(cell%perd)

      ! Read the input section with the Quickstep control parameters
      CALL read_qs_section(dft_control%qs_control, qs_section, cell)

      CALL check_gapw_low_spin_roks(dft_control, dft_section, subsys_section)

      ! Print the Quickstep program banner (copyright and version number)
      IF (.NOT. be_silent) THEN
         iw = cp_print_key_unit_nr(logger, dft_section, "PRINT%PROGRAM_BANNER", extension=".Log")
         CALL section_vals_val_get(qs_section, "METHOD", i_val=method_id)
         SELECT CASE (method_id)
         CASE DEFAULT
            CALL qs_header(iw)
         CASE (do_method_rm1, do_method_am1, do_method_mndo, do_method_pdg, &
               do_method_pm3, do_method_pm6, do_method_pm6fm, do_method_mndod, do_method_pnnl)
            CALL se_header(iw)
         CASE (do_method_dftb)
            CALL dftb_header(iw)
         CASE (do_method_xtb)
            IF (dft_control%qs_control%xtb_control%do_tblite) THEN
               CALL tblite_header(iw, dft_control%qs_control%xtb_control%tblite_method)
            ELSE
               gfn_type = dft_control%qs_control%xtb_control%gfn_type
               CALL xtb_header(iw, gfn_type)
            END IF
         END SELECT
         CALL cp_print_key_finished_output(iw, logger, dft_section, &
                                           "PRINT%PROGRAM_BANNER")
      END IF

      IF (dft_control%do_sccs .AND. dft_control%qs_control%gapw) THEN
         CPABORT("SCCS is not yet implemented with GAPW")
      END IF
      CALL get_qs_env(qs_env=qs_env, do_kpoints=do_kpoints)
      IF (do_kpoints) THEN
         IF (dft_control%nspins == 2 .AND. dft_control%qs_control%xtb .AND. &
             .NOT. dft_control%qs_control%xtb_control%do_tblite .AND. &
             dft_control%qs_control%xtb_control%gfn_type == gfn1xtb .AND. &
             dft_control%qs_control%xtb_control%tblite_scc_mixer == tblite_scc_mixer_tblite .AND. &
             .NOT. dft_control%qs_control%xtb_control%tblite_mixer_damping_explicit) THEN
            CALL cp_warn(__LOCATION__, &
                         "Reducing XTB/TBLITE_MIXER/DAMPING to 0.25 for CP2K-internal GFN1-xTB "// &
                         "UKS k-point calculations with SCC_MIXER TBLITE. Set XTB/TBLITE_MIXER/DAMPING "// &
                         "explicitly to override this conservative fallback.")
            dft_control%qs_control%xtb_control%tblite_mixer_damping = 0.25_dp
         END IF
         ! reset some of the settings for wfn extrapolation for kpoints
         SELECT CASE (dft_control%qs_control%wf_interpolation_method_nr)
         CASE (wfi_linear_wf_method_nr, wfi_linear_ps_method_nr)
            CALL cp_warn(__LOCATION__, "Linear WFN-based extrapolation methods are not "// &
                         "implemented for k-points. Switching to USE_PREV_WF.")
            dft_control%qs_control%wf_interpolation_method_nr = wfi_use_prev_wf_method_nr
         END SELECT
      END IF

      ! Check if any kind of electron transfer calculation has to be performed
      CALL section_vals_val_get(et_coupling_section, "TYPE_OF_CONSTRAINT", i_val=my_ival)
      dft_control%qs_control%et_coupling_calc = .FALSE.
      IF (my_ival == do_et_ddapc) THEN
         et_ddapc_section => section_vals_get_subs_vals(et_coupling_section, "DDAPC_RESTRAINT_A")
         dft_control%qs_control%et_coupling_calc = .TRUE.
         dft_control%qs_control%ddapc_restraint = .TRUE.
         CALL read_ddapc_section(dft_control%qs_control, ddapc_restraint_section=et_ddapc_section)
      END IF

      CALL read_mgrid_section(dft_control%qs_control, dft_section)

      ! Reimplemented TDDFPT
      CALL read_tddfpt2_control(dft_control%tddfpt2_control, tddfpt_section, dft_control%qs_control)

      ! RIXS
      CALL section_vals_get(rixs_section, explicit=qs_env%do_rixs)
      IF (qs_env%do_rixs) THEN
         CALL read_rixs_control(dft_control%rixs_control, rixs_section, dft_control%qs_control)
      END IF

      ! Create relativistic control section
      BLOCK
         TYPE(rel_control_type), POINTER :: rel_control
         ALLOCATE (rel_control)
         CALL rel_c_create(rel_control)
         CALL rel_c_read_parameters(rel_control, dft_section)
         IF (dft_control%soc_method == soc_method_x2c .AND. rel_control%rel_method /= rel_x2c) THEN
            CPABORT("DFT%SOC%METHOD X2C needs DFT%RELATIVISTIC%METHOD X2C")
         END IF
         CALL set_qs_env(qs_env, rel_control=rel_control)
      END BLOCK

      ! Read DFTB parameter files
      IF (dft_control%qs_control%method_id == do_method_dftb) THEN
         NULLIFY (ewald_env, ewald_pw, dftb_potential)
         dftb_control => dft_control%qs_control%dftb_control
         CALL qs_dftb_param_init(atomic_kind_set, qs_kind_set, dftb_control, dftb_potential, &
                                 subsys_section=subsys_section, para_env=para_env)
         CALL set_qs_env(qs_env, dftb_potential=dftb_potential)
         ! check for Ewald
         IF (dftb_control%do_ewald) THEN
            ALLOCATE (ewald_env)
            CALL ewald_env_create(ewald_env, para_env)
            poisson_section => section_vals_get_subs_vals(dft_section, "POISSON")
            CALL ewald_env_set(ewald_env, poisson_section=poisson_section)
            ewald_section => section_vals_get_subs_vals(poisson_section, "EWALD")
            print_section => section_vals_get_subs_vals(qs_env%input, "PRINT%GRID_INFORMATION")
            CALL get_qs_kind_set(qs_kind_set, basis_rcut=ewald_rcut)
            CALL read_ewald_section_tb(ewald_env, ewald_section, cell_ref%hmat, &
                                       cell_periodic=cell%perd)
            ALLOCATE (ewald_pw)
            CALL ewald_pw_create(ewald_pw, ewald_env, cell, cell_ref, print_section=print_section)
            CALL set_qs_env(qs_env, ewald_env=ewald_env, ewald_pw=ewald_pw)
         END IF
      ELSE IF (dft_control%qs_control%method_id == do_method_xtb) THEN
         ! Read xTB parameter file
         xtb_control => dft_control%qs_control%xtb_control
         CALL get_qs_env(qs_env, nkind=nkind)
         IF (xtb_control%do_tblite) THEN
            ! put geometry to tblite
            CALL tb_init_geometry(qs_env, qs_env%tb_tblite)
            ! select tblite method
            CALL tb_set_calculator(qs_env%tb_tblite, xtb_control%tblite_method, &
                                   xtb_control%tblite_accuracy, xtb_control%tblite_param_file)
            !set up wave function
            CALL tb_init_wf(qs_env%tb_tblite, dft_control)
            !get basis set
            DO ikind = 1, nkind
               qs_kind => qs_kind_set(ikind)
               ! Setup proper xTB parameters
               CPASSERT(.NOT. ASSOCIATED(qs_kind%xtb_parameter))
               CALL allocate_xtb_atom_param(qs_kind%xtb_parameter)
               ! Set default parameters
               CALL get_qs_kind(qs_kind, element_symbol=element_symbol)

               NULLIFY (tmp_basis_set)
               CALL tb_get_basis(qs_env%tb_tblite, tmp_basis_set, element_symbol, qs_kind%xtb_parameter, occ)
               CALL add_basis_set_to_container(qs_kind%basis_sets, tmp_basis_set, "ORB")
               CALL set_xtb_atom_param(qs_kind%xtb_parameter, occupation=occ)

               !setting the potential for the computation
               zeff_correction = 0.0_dp
               CALL init_potential(qs_kind%all_potential, itype="BARE", &
                                   zeff=REAL(SUM(occ), dp), zeff_correction=zeff_correction)
            END DO
         ELSE
            NULLIFY (ewald_env, ewald_pw)
            DO ikind = 1, nkind
               qs_kind => qs_kind_set(ikind)
               ! Setup proper xTB parameters
               CPASSERT(.NOT. ASSOCIATED(qs_kind%xtb_parameter))
               CALL allocate_xtb_atom_param(qs_kind%xtb_parameter)
               ! Set default parameters
               gfn_type = dft_control%qs_control%xtb_control%gfn_type
               CALL get_qs_kind(qs_kind, element_symbol=element_symbol)
               CALL xtb_parameters_init(qs_kind%xtb_parameter, gfn_type, element_symbol, &
                                        xtb_control%parameter_file_path, xtb_control%parameter_file_name, &
                                        para_env)
               IF (xtb_control%do_spinpol) THEN
                  CALL xtb_spinpol_init(qs_kind%xtb_parameter, gfn_type, element_symbol, &
                                        xtb_control%parameter_file_path, xtb_control%spinpol_param_file_name, &
                                        para_env)
                  CALL xtb_spinpol_ext(qs_kind%xtb_parameter, gfn_type, xtb_control)
               END IF
               ! set dependent parameters
               CALL xtb_parameters_set(qs_kind%xtb_parameter)
               ! Generate basis set
               NULLIFY (tmp_basis_set)
               IF (qs_kind%xtb_parameter%z == 1) THEN
                  ! special case hydrogen
                  ngauss = xtb_control%h_sto_ng
               ELSE
                  ngauss = xtb_control%sto_ng
               END IF
               IF (qs_kind%xtb_parameter%defined) THEN
                  IF (xtb_control%sto_flex) THEN
                     CALL get_xtb_atom_param(qs_kind%xtb_parameter, ngauss=ngaussflex)
                     CALL init_xtb_basis(qs_kind%xtb_parameter, tmp_basis_set, ngauss, ngaussflex)
                  ELSE
                     CALL init_xtb_basis(qs_kind%xtb_parameter, tmp_basis_set, ngauss)
                  END IF
                  CALL add_basis_set_to_container(qs_kind%basis_sets, tmp_basis_set, "ORB")
               ELSE
                  CALL set_qs_kind(qs_kind, ghost=.TRUE.)
                  IF (ASSOCIATED(qs_kind%all_potential)) THEN
                     DEALLOCATE (qs_kind%all_potential%elec_conf)
                     DEALLOCATE (qs_kind%all_potential)
                  END IF
               END IF
               ! potential
               IF (qs_kind%xtb_parameter%defined) THEN
                  zeff_correction = 0.0_dp
                  CALL init_potential(qs_kind%all_potential, itype="BARE", &
                                      zeff=qs_kind%xtb_parameter%zeff, zeff_correction=zeff_correction)
                  CALL get_potential(qs_kind%all_potential, alpha_core_charge=alpha)
                  ccore = qs_kind%xtb_parameter%zeff*SQRT((alpha/pi)**3)
                  CALL set_potential(qs_kind%all_potential, ccore_charge=ccore)
                  qs_kind%xtb_parameter%zeff = qs_kind%xtb_parameter%zeff - zeff_correction
               END IF
               CALL write_xtb_atom_param(qs_kind%xtb_parameter, gfn_type, subsys_section)
            END DO
            !
            ! set repulsive potential range
            !
            ALLOCATE (xtb_control%rcpair(nkind, nkind))
            CALL xtb_pp_radius(qs_kind_set, xtb_control%rcpair, xtb_control%eps_pair, xtb_control%kf)
            ! check for Ewald
            IF (xtb_control%do_ewald) THEN
               ALLOCATE (ewald_env)
               CALL ewald_env_create(ewald_env, para_env)
               poisson_section => section_vals_get_subs_vals(dft_section, "POISSON")
               CALL ewald_env_set(ewald_env, poisson_section=poisson_section)
               ewald_section => section_vals_get_subs_vals(poisson_section, "EWALD")
               print_section => section_vals_get_subs_vals(qs_env%input, "PRINT%GRID_INFORMATION")
               IF (gfn_type == 0) THEN
                  CALL read_ewald_section_tb(ewald_env, ewald_section, cell_ref%hmat, &
                                             silent=silent, pset="EEQ", cell_periodic=cell%perd)
               ELSE
                  CALL read_ewald_section_tb(ewald_env, ewald_section, cell_ref%hmat, &
                                             silent=silent, cell_periodic=cell%perd)
               END IF
               ALLOCATE (ewald_pw)
               CALL ewald_pw_create(ewald_pw, ewald_env, cell, cell_ref, print_section=print_section)
               CALL set_qs_env(qs_env, ewald_env=ewald_env, ewald_pw=ewald_pw)
            END IF
         END IF
      END IF
      ! lri or ri env initialization
      lri_section => section_vals_get_subs_vals(qs_section, "LRIGPW")
      IF (dft_control%qs_control%method_id == do_method_lrigpw .OR. &
          dft_control%qs_control%lri_optbas .OR. &
          dft_control%qs_control%method_id == do_method_rigpw) THEN
         CALL lri_env_init(lri_env, lri_section)
         CALL set_qs_env(qs_env, lri_env=lri_env)
      END IF

      ! Check basis and fill in missing parts
      CALL check_qs_kind_set(qs_kind_set, dft_control, subsys_section=subsys_section)

      ! Check that no all-electron potential is present if GPW or GAPW_XC
      CALL get_qs_kind_set(qs_kind_set, all_potential_present=all_potential_present)
      IF ((dft_control%qs_control%method_id == do_method_gpw) .OR. &
          (dft_control%qs_control%method_id == do_method_gapw_xc) .OR. &
          (dft_control%qs_control%method_id == do_method_ofgpw)) THEN
         IF (all_potential_present) THEN
            CPABORT("All-electron calculations with GPW, GAPW_XC, and OFGPW are not implemented")
         END IF
      END IF

      ! Check that no cneo potential is present if not GAPW
      CALL get_qs_kind_set(qs_kind_set, cneo_potential_present=cneo_potential_present)
      IF (cneo_potential_present .AND. &
          dft_control%qs_control%method_id /= do_method_gapw) THEN
         CPABORT("CNEO calculations require GAPW method")
      END IF

      ! DFT+U
      CALL get_qs_kind_set(qs_kind_set, dft_plus_u_atom_present=dft_control%dft_plus_u)

      IF (dft_control%do_admm) THEN
         ! Check if ADMM basis is available
         CALL get_qs_env(qs_env, nkind=nkind)
         DO ikind = 1, nkind
            NULLIFY (aux_fit_basis)
            qs_kind => qs_kind_set(ikind)
            CALL get_qs_kind(qs_kind, basis_set=aux_fit_basis, basis_type="AUX_FIT")
            IF (.NOT. (ASSOCIATED(aux_fit_basis))) THEN
               ! AUX_FIT basis set is not available
               CPABORT("AUX_FIT basis set is not defined. ")
            END IF
         END DO
      END IF

      lribas = .FALSE.
      e1terms = .FALSE.
      IF (dft_control%qs_control%method_id == do_method_lrigpw) THEN
         lribas = .TRUE.
         CALL get_qs_env(qs_env, lri_env=lri_env)
         e1terms = lri_env%exact_1c_terms
      END IF
      IF (dft_control%qs_control%do_kg) THEN
         CALL section_vals_val_get(dft_section, "KG_METHOD%TNADD_METHOD", i_val=tnadd_method)
         IF (tnadd_method == kg_tnadd_embed_ri) lribas = .TRUE.
      END IF
      IF (lribas) THEN
         ! Check if LRI_AUX basis is available, auto-generate if needed
         CALL get_qs_env(qs_env, nkind=nkind)
         DO ikind = 1, nkind
            NULLIFY (lri_aux_basis)
            qs_kind => qs_kind_set(ikind)
            CALL get_qs_kind(qs_kind, basis_set=lri_aux_basis, basis_type="LRI_AUX")
            IF (.NOT. (ASSOCIATED(lri_aux_basis))) THEN
               ! LRI_AUX basis set is not yet loaded
               CALL cp_warn(__LOCATION__, "Automatic Generation of LRI_AUX basis. "// &
                            "This is experimental code.")
               ! Generate a default basis
               CALL create_lri_aux_basis_set(lri_aux_basis, qs_kind, dft_control%auto_basis_lri_aux, e1terms)
               CALL add_basis_set_to_container(qs_kind%basis_sets, lri_aux_basis, "LRI_AUX")
            END IF
         END DO
      END IF

      CALL section_vals_val_get(qs_env%input, "DFT%XC%HF%RI%_SECTION_PARAMETERS_", l_val=do_ri_hfx)
      CALL section_vals_val_get(qs_env%input, "DFT%XC%WF_CORRELATION%RI_RPA%HF%RI%_SECTION_PARAMETERS_", &
                                l_val=do_rpa_ri_exx)
      IF (do_ri_hfx .OR. do_rpa_ri_exx) THEN
         CALL get_qs_env(qs_env, nkind=nkind)
         CALL section_vals_val_get(qs_env%input, "DFT%SORT_BASIS", i_val=sort_basis)
         DO ikind = 1, nkind
            NULLIFY (ri_hfx_basis)
            qs_kind => qs_kind_set(ikind)
            CALL get_qs_kind(qs_kind=qs_kind, basis_set=ri_hfx_basis, &
                             basis_type="RI_HFX")
            IF (.NOT. (ASSOCIATED(ri_hfx_basis))) THEN
               CALL get_qs_kind_set(qs_kind_set, maxlgto=maxlgto)
               IF (dft_control%do_admm) THEN
                  CALL create_ri_aux_basis_set(ri_hfx_basis, qs_kind, dft_control%auto_basis_ri_hfx, &
                                               basis_type="AUX_FIT", basis_sort=sort_basis)
               ELSE
                  CALL create_ri_aux_basis_set(ri_hfx_basis, qs_kind, dft_control%auto_basis_ri_hfx, &
                                               basis_sort=sort_basis)
               END IF
               CALL add_basis_set_to_container(qs_kind%basis_sets, ri_hfx_basis, "RI_HFX")
            END IF
         END DO
      END IF

      IF (dft_control%qs_control%method_id == do_method_rigpw) THEN
         ! Check if RI_HXC basis is available, auto-generate if needed
         CALL get_qs_env(qs_env, nkind=nkind)
         DO ikind = 1, nkind
            NULLIFY (ri_hfx_basis)
            qs_kind => qs_kind_set(ikind)
            CALL get_qs_kind(qs_kind, basis_set=ri_hfx_basis, basis_type="RI_HXC")
            IF (.NOT. (ASSOCIATED(ri_hfx_basis))) THEN
               ! Generate a default basis
               CALL create_ri_aux_basis_set(ri_hfx_basis, qs_kind, dft_control%auto_basis_ri_hxc)
               CALL add_basis_set_to_container(qs_kind%basis_sets, ri_hfx_basis, "RI_HXC")
            END IF
         END DO
      END IF

      ! Harris method
      NULLIFY (harris_env)
      CALL section_vals_val_get(dft_section, "HARRIS_METHOD%_SECTION_PARAMETERS_", &
                                l_val=qs_env%harris_method)
      harris_section => section_vals_get_subs_vals(dft_section, "HARRIS_METHOD")
      CALL harris_env_create(qs_env, harris_env, harris_section)
      CALL set_qs_env(qs_env, harris_env=harris_env)
      !
      IF (qs_env%harris_method .AND. qs_env%harris_env%density_source == hden_atomic) THEN
         CALL get_qs_env(qs_env, nkind=nkind)
         ! Check if RI_HXC basis is available, auto-generate if needed
         DO ikind = 1, nkind
            NULLIFY (tmp_basis_set)
            qs_kind => qs_kind_set(ikind)
            CALL get_qs_kind(qs_kind, basis_set=rhoin_basis, basis_type="RHOIN")
            IF (.NOT. (ASSOCIATED(rhoin_basis))) THEN
               ! Generate a default basis
               CALL create_ri_aux_basis_set(tmp_basis_set, qs_kind, dft_control%auto_basis_ri_hxc)
               CALL create_primitive_basis_set(tmp_basis_set, rhoin_basis, lmax=0)
               CALL deallocate_gto_basis_set(tmp_basis_set)
               CALL add_basis_set_to_container(qs_kind%basis_sets, rhoin_basis, "RHOIN")
            END IF
         END DO
      END IF

      mp2_section => section_vals_get_subs_vals(qs_env%input, "DFT%XC%WF_CORRELATION")
      CALL section_vals_get(mp2_section, explicit=mp2_present)
      IF (mp2_present) THEN

         ! basis should be sorted for imaginary time RPA/GW
         CALL section_vals_val_get(qs_env%input, "DFT%SORT_BASIS", i_val=sort_basis)
         CALL section_vals_val_get(qs_env%input, "DFT%XC%WF_CORRELATION%LOW_SCALING%_SECTION_PARAMETERS_", &
                                   l_val=do_wfc_im_time)

         IF (do_wfc_im_time .AND. sort_basis /= basis_sort_zet) THEN
            CALL cp_warn(__LOCATION__, &
                         "Low-scaling RPA requires SORT_BASIS EXP keyword (in DFT input section) for good performance")
         END IF

         ! Check if RI_AUX basis (for MP2/RPA) is given, auto-generate if not
         CALL mp2_env_create(qs_env%mp2_env)
         CALL get_qs_env(qs_env, mp2_env=mp2_env, nkind=nkind)
         CALL section_vals_val_get(qs_env%input, "DFT%XC%WF_CORRELATION%RI_MP2%_SECTION_PARAMETERS_", l_val=do_ri_mp2)
         CALL section_vals_val_get(qs_env%input, "DFT%XC%WF_CORRELATION%RI_SOS_MP2%_SECTION_PARAMETERS_", l_val=do_ri_sos_mp2)
         CALL section_vals_val_get(qs_env%input, "DFT%XC%WF_CORRELATION%RI_RPA%_SECTION_PARAMETERS_", l_val=do_ri_rpa)
         IF (do_ri_mp2 .OR. do_ri_sos_mp2 .OR. do_ri_rpa) THEN
            DO ikind = 1, nkind
               NULLIFY (ri_aux_basis_set)
               qs_kind => qs_kind_set(ikind)
               CALL get_qs_kind(qs_kind=qs_kind, basis_set=ri_aux_basis_set, &
                                basis_type="RI_AUX")
               IF (.NOT. (ASSOCIATED(ri_aux_basis_set))) THEN
                  ! RI_AUX basis set is not yet loaded
                  ! Generate a default basis
                  CALL create_ri_aux_basis_set(ri_aux_basis_set, qs_kind, dft_control%auto_basis_ri_aux, basis_sort=sort_basis)
                  CALL add_basis_set_to_container(qs_kind%basis_sets, ri_aux_basis_set, "RI_AUX")
                  ! Add a flag, which allows to check if the basis was generated
                  !  when applying ERI_METHOD OS to mp2, ri-rpa, gw etc
                  qs_env%mp2_env%ri_aux_auto_generated = .TRUE.
               END IF
            END DO
         END IF

      END IF

      IF (dft_control%do_xas_tdp_calculation .OR. qs_env%do_rixs) THEN
         ! Check if RI_XAS basis is given, auto-generate if not
         CALL get_qs_env(qs_env, nkind=nkind)
         DO ikind = 1, nkind
            NULLIFY (ri_xas_basis)
            qs_kind => qs_kind_set(ikind)
            CALL get_qs_kind(qs_kind, basis_Set=ri_xas_basis, basis_type="RI_XAS")
            IF (.NOT. ASSOCIATED(ri_xas_basis)) THEN
               ! Generate a default basis
               CALL create_ri_aux_basis_set(ri_xas_basis, qs_kind, dft_control%auto_basis_ri_xas)
               CALL add_basis_set_to_container(qs_kind%basis_sets, ri_xas_basis, "RI_XAS")
            END IF
         END DO
      END IF

      ! Initialize the spherical harmonics and the orbital transformation matrices
      CALL get_qs_kind_set(qs_kind_set, maxlgto=maxlgto, maxlppl=maxlppl, maxlppnl=maxlppnl)

      ! CNEO nuclear basis contributes to GAPW rho0
      IF (cneo_potential_present) THEN
         CALL get_qs_kind_set(qs_kind_set, maxlgto=maxlgto_nuc, basis_type="NUC")
         maxlgto = MAX(maxlgto, maxlgto_nuc)
      END IF
      lmax_sphere = dft_control%qs_control%gapw_control%lmax_sphere
      IF (lmax_sphere < 0) THEN
         lmax_sphere = 2*maxlgto
         dft_control%qs_control%gapw_control%lmax_sphere = lmax_sphere
      END IF
      IF (dft_control%qs_control%method_id == do_method_lrigpw .OR. dft_control%qs_control%lri_optbas) THEN
         CALL get_qs_kind_set(qs_kind_set, maxlgto=maxlgto_lri, basis_type="LRI_AUX")
         !take maxlgto from lri basis if larger (usually)
         maxlgto = MAX(maxlgto, maxlgto_lri)
      ELSE IF (dft_control%qs_control%method_id == do_method_rigpw) THEN
         CALL get_qs_kind_set(qs_kind_set, maxlgto=maxlgto_lri, basis_type="RI_HXC")
         maxlgto = MAX(maxlgto, maxlgto_lri)
      END IF
      IF (dft_control%do_xas_tdp_calculation .OR. qs_env%do_rixs) THEN
         !done as a precaution
         CALL get_qs_kind_set(qs_kind_set, maxlgto=maxlgto_lri, basis_type="RI_XAS")
         maxlgto = MAX(maxlgto, maxlgto_lri)
      END IF
      maxl = MAX(2*maxlgto, maxlppl, maxlppnl, lmax_sphere) + 1

      CALL init_orbital_pointers(maxl)

      CALL init_spherical_harmonics(maxl, 0)

      !  Initialise the qs_kind_set
      CALL init_qs_kind_set(qs_kind_set)

      IF (dft_control%qs_control%method_id == do_method_gapw .AND. has_augmented_upf(qs_kind_set)) THEN
         ! The soft density alone omits the atom-centered valence contributions.
         print_section => section_vals_get_subs_vals(dft_section, "PRINT%HIRSHFELD")
         IF (cp_printkey_is_on(logger%iter_info, print_section)) THEN
            CALL cp_warn(__LOCATION__, "Skipping Hirshfeld analysis for full GAPW with USPP or PAW.")
         END IF
         CALL section_vals_val_set(print_section, "__CONTROL_VAL", i_val=cp_out_none)
      END IF

      ! Initialise GAPW soft basis and projectors
      IF (dft_control%qs_control%method_id == do_method_gapw .OR. &
          dft_control%qs_control%method_id == do_method_gapw_xc) THEN
         qs_control => dft_control%qs_control
         CALL init_gapw_basis_set(qs_kind_set, qs_control, qs_env%input, &
                                  gapw_representation=model_info%gapw_representation)
      END IF

      ! Initialise CNEO nuclear soft basis
      IF (cneo_potential_present) THEN
         CALL init_cneo_basis_set(qs_kind_set, qs_control)
      END IF

      ! Initialize the pretabulation for the calculation of the
      ! incomplete Gamma function F_n(t) after McMurchie-Davidson
      CALL get_qs_kind_set(qs_kind_set, maxlgto=maxlgto)
      maxl = MAX(3*maxlgto + 1, 0)
      CALL init_md_ftable(maxl)

      ! Initialize the atomic interaction radii
      CALL init_interaction_radii(dft_control%qs_control, qs_kind_set)
      !
      IF (dft_control%qs_control%method_id == do_method_xtb) THEN
         IF (.NOT. dft_control%qs_control%xtb_control%do_tblite) THEN
            ! cutoff radius
            CALL get_qs_env(qs_env, nkind=nkind)
            DO ikind = 1, nkind
               qs_kind => qs_kind_set(ikind)
               IF (qs_kind%xtb_parameter%defined) THEN
                  CALL get_qs_kind(qs_kind, basis_set=tmp_basis_set)
                  rcut = xtb_control%coulomb_sr_cut
                  fxx = 2.0_dp*xtb_control%coulomb_sr_eps*qs_kind%xtb_parameter%eta**2
                  fxx = 0.80_dp*(1.0_dp/fxx)**0.3333_dp
                  rcut = MIN(rcut, xtb_control%coulomb_sr_cut)
                  qs_kind%xtb_parameter%rcut = MIN(rcut, fxx)
               ELSE
                  qs_kind%xtb_parameter%rcut = 0.0_dp
               END IF
            END DO
         END IF
      END IF

      IF (.NOT. be_silent) THEN
         CALL write_pgf_orb_radii("orb", atomic_kind_set, qs_kind_set, subsys_section)
         CALL write_pgf_orb_radii("aux", atomic_kind_set, qs_kind_set, subsys_section)
         CALL write_pgf_orb_radii("lri", atomic_kind_set, qs_kind_set, subsys_section)
         CALL write_pgf_orb_radii("nuc", atomic_kind_set, qs_kind_set, subsys_section)
         CALL write_core_charge_radii(atomic_kind_set, qs_kind_set, subsys_section)
         CALL write_ppl_radii(atomic_kind_set, qs_kind_set, subsys_section)
         CALL write_ppnl_radii(atomic_kind_set, qs_kind_set, subsys_section)
         CALL write_paw_radii(atomic_kind_set, qs_kind_set, subsys_section)
      END IF

      ! Distribute molecules and atoms using the new data structures
      CALL distribute_molecules_1d(atomic_kind_set=atomic_kind_set, &
                                   particle_set=particle_set, &
                                   local_particles=local_particles, &
                                   molecule_kind_set=molecule_kind_set, &
                                   molecule_set=molecule_set, &
                                   local_molecules=local_molecules, &
                                   force_env_section=qs_env%input)

      ! SCF parameters
      ALLOCATE (scf_control)
      ! set (non)-self consistency
      IF (dft_control%qs_control%dftb) THEN
         scf_control%non_selfconsistent = .NOT. dft_control%qs_control%dftb_control%self_consistent
      END IF
      IF (dft_control%qs_control%xtb) THEN
         IF (dft_control%qs_control%xtb_control%do_tblite) THEN
            scf_control%non_selfconsistent = .FALSE.
         ELSE
            scf_control%non_selfconsistent = (dft_control%qs_control%xtb_control%gfn_type == 0)
         END IF
      END IF
      IF (qs_env%harris_method) THEN
         scf_control%non_selfconsistent = .TRUE.
      END IF
      CALL scf_c_create(scf_control)
      CALL scf_c_read_parameters(scf_control, dft_section)
      IF (scf_control%gce%do_gce) THEN
         IF (.NOT. ALL(cell%perd == 1)) THEN
            CPABORT("Grand canonical SCF is only implemented for 3D periodic calculations.")
         END IF
         IF (.NOT. scf_control%smear%do_smear) THEN
            CPABORT("Grand canonical SCF requires smearing.")
         END IF
         IF (scf_control%smear%method == smear_energy_window .OR. &
             scf_control%smear%method == smear_list) THEN
            CALL cp_abort(__LOCATION__, &
                          "Grand canonical SCF requires Fermi-Dirac, Gaussian, "// &
                          "Methfessel-Paxton or Marzari-Vanderbilt smearing.")
         END IF
         IF (scf_control%use_ot .OR. .NOT. scf_control%use_diag .OR. &
             scf_control%diagonalization%method == diag_ot) THEN
            CALL cp_abort(__LOCATION__, &
                          "Grand canonical SCF requires standard diagonalization. "// &
                          "It is not implemented with OT.")
         END IF
      END IF
      IF (.NOT. dft_control%qs_control%do_ls_scf) THEN
         SELECT CASE (dft_control%qs_control%method_id)
         CASE (do_method_dftb)
            IF (dft_control%qs_control%dftb_control%tblite_scc_mixer == tblite_scc_mixer_tblite) THEN
               scf_control%max_scf = dft_control%qs_control%dftb_control%tblite_mixer_iterations
            END IF
         CASE (do_method_xtb)
            IF (dft_control%qs_control%xtb_control%tblite_scc_mixer == tblite_scc_mixer_tblite) THEN
               scf_control%max_scf = dft_control%qs_control%xtb_control%tblite_mixer_iterations
            END IF
         END SELECT
      END IF

      ! Allocate the data structure for Quickstep energies
      CALL allocate_qs_energy(energy)

      ! Check for orthogonal basis
      has_unit_metric = .FALSE.
      IF (dft_control%qs_control%semi_empirical) THEN
         IF (dft_control%qs_control%se_control%orthogonal_basis) has_unit_metric = .TRUE.
      END IF
      IF (dft_control%qs_control%dftb) THEN
         IF (dft_control%qs_control%dftb_control%orthogonal_basis) has_unit_metric = .TRUE.
      END IF
      CALL set_qs_env(qs_env, has_unit_metric=has_unit_metric)

      IF (do_mtlr) CALL init_mtlr(dft_control, dft_section, scf_control%density_guess, particle_set, qs_kind_set)

      !  Activate the interpolation
      CALL wfi_create(wf_history, &
                      interpolation_method_nr= &
                      dft_control%qs_control%wf_interpolation_method_nr, &
                      extrapolation_order=dft_control%qs_control%wf_extrapolation_order, &
                      has_unit_metric=has_unit_metric)

      ! Set the current Quickstep environment
      CALL set_qs_env(qs_env=qs_env, &
                      scf_control=scf_control, &
                      wf_history=wf_history)

      CALL qs_subsys_set(subsys, &
                         cell_ref=cell_ref, &
                         use_ref_cell=use_ref_cell, &
                         energy=energy, &
                         force=force)

      CALL get_qs_env(qs_env, ks_env=ks_env)
      CALL set_ks_env(ks_env, dft_control=dft_control)

      CALL qs_subsys_set(subsys, local_molecules=local_molecules, &
                         local_particles=local_particles, cell=cell)

      CALL distribution_1d_release(local_particles)
      CALL distribution_1d_release(local_molecules)
      CALL wfi_release(wf_history)

      CALL get_qs_env(qs_env=qs_env, &
                      atomic_kind_set=atomic_kind_set, &
                      dft_control=dft_control, &
                      scf_control=scf_control)

      ! Decide what conditions need mo_derivs
      ! right now, this only appears to be OT
      IF (dft_control%qs_control%do_ls_scf .OR. &
          dft_control%qs_control%do_almo_scf) THEN
         CALL set_qs_env(qs_env=qs_env, requires_mo_derivs=.FALSE.)
      ELSE
         IF (scf_control%use_ot) THEN
            CALL set_qs_env(qs_env=qs_env, requires_mo_derivs=.TRUE.)
         ELSE
            CALL set_qs_env(qs_env=qs_env, requires_mo_derivs=.FALSE.)
         END IF
      END IF

      ! XXXXXXX this is backwards XXXXXXXX
      IF (dft_control%qs_control%xtb_control%do_tblite .AND. .NOT. scf_control%use_ot) THEN
         IF (.NOT. scf_control%smear%do_smear) THEN
            ! set tblite default smearing
            scf_control%smear%do_smear = .TRUE.
            scf_control%smear%method = smear_fermi_dirac
            scf_control%smear%electronic_temperature = 300._dp/kelvin
            scf_control%smear%eps_fermi_dirac = 1.E-6_dp
         END IF
      END IF
      dft_control%smear = scf_control%smear%do_smear

      ! Periodic efield needs equal occupation and orbital gradients
      IF (.NOT. (dft_control%qs_control%dftb .OR. dft_control%qs_control%xtb)) THEN
         IF (dft_control%apply_period_efield) THEN
            CALL get_qs_env(qs_env=qs_env, requires_mo_derivs=orb_gradient)
            IF (.NOT. orb_gradient) THEN
               CALL cp_abort(__LOCATION__, "Periodic Efield needs orbital gradient and direct optimization."// &
                             " Use the OT optimization method.")
            END IF
            IF (dft_control%smear) THEN
               CALL cp_abort(__LOCATION__, "Periodic Efield needs equal occupation numbers."// &
                             " Smearing option is not possible.")
            END IF
         END IF
      END IF

      ! Initialize the GAPW local densities and potentials
      IF (dft_control%qs_control%method_id == do_method_gapw .OR. &
          dft_control%qs_control%method_id == do_method_gapw_xc) THEN
         ! Allocate and initialize the set of atomic densities
         NULLIFY (rho_atom_set)
         gapw_control => dft_control%qs_control%gapw_control
         CALL init_rho_atom(rho_atom_set, atomic_kind_set, qs_kind_set, dft_control, para_env)
         CALL set_qs_env(qs_env=qs_env, rho_atom_set=rho_atom_set)
         IF (dft_control%qs_control%method_id /= do_method_gapw_xc) THEN
            CALL get_qs_env(qs_env=qs_env, local_rho_set=local_rho_set, natom=natom)
            ! Allocate and initialize the compensation density rho0
            CALL init_rho0(local_rho_set, qs_env, gapw_control)
            ! Allocate and Initialize the local coulomb term
            CALL init_coulomb_local(qs_env%hartree_local, natom)
         END IF
         ! NLCC
         CALL init_gapw_nlcc(qs_kind_set)
         ! Accurate XC integration
         IF (gapw_control%accurate_xcint) THEN
            CPASSERT(gapw_control%oweights >= 0)
            CPASSERT(.NOT. ASSOCIATED(gapw_control%aw))
            CALL get_qs_env(qs_env, nkind=nkind)
            ALLOCATE (gapw_control%aw(nkind))
            alpha = gapw_control%aweights
            DO ikind = 1, nkind
               qs_kind => qs_kind_set(ikind)
               CALL get_qs_kind(qs_kind, hard_radius=rc, paw_atom=paw_atom)
               IF (paw_atom) THEN
                  gapw_control%aw(ikind) = alpha*(1.2_dp/rc)**2
               ELSE
                  gapw_control%aw(ikind) = 0.0_dp
               END IF
            END DO
         END IF
      ELSE IF (dft_control%qs_control%method_id == do_method_lrigpw) THEN
         ! allocate local ri environment
         ! nothing to do here?
      ELSE IF (dft_control%qs_control%method_id == do_method_rigpw) THEN
         ! allocate ri environment
         ! nothing to do here?
      ELSE IF (dft_control%qs_control%semi_empirical) THEN
         NULLIFY (se_store_int_env, se_nddo_mpole, se_nonbond_env)
         natom = SIZE(particle_set)
         se_section => section_vals_get_subs_vals(qs_section, "SE")
         se_control => dft_control%qs_control%se_control

         ! Make the cutoff radii choice a bit smarter
         CALL se_cutoff_compatible(se_control, se_section, cell, output_unit)

         SELECT CASE (dft_control%qs_control%method_id)
         CASE DEFAULT
         CASE (do_method_rm1, do_method_am1, do_method_mndo, do_method_pm3, &
               do_method_pm6, do_method_pm6fm, do_method_mndod, do_method_pnnl)
            ! Neighbor lists have to be MAX(interaction range, orbital range)
            ! set new kind radius
            CALL init_se_nlradius(se_control, atomic_kind_set, qs_kind_set, subsys_section)
         END SELECT
         ! Initialize to zero the max multipole to treat in the EWALD scheme..
         se_control%max_multipole = do_multipole_none
         ! check for Ewald
         IF (se_control%do_ewald .OR. se_control%do_ewald_gks) THEN
            ALLOCATE (ewald_env)
            CALL ewald_env_create(ewald_env, para_env)
            poisson_section => section_vals_get_subs_vals(dft_section, "POISSON")
            CALL ewald_env_set(ewald_env, poisson_section=poisson_section)
            ewald_section => section_vals_get_subs_vals(poisson_section, "EWALD")
            print_section => section_vals_get_subs_vals(qs_env%input, &
                                                        "PRINT%GRID_INFORMATION")
            CALL read_ewald_section(ewald_env, ewald_section)
            ! Create ewald grids
            ALLOCATE (ewald_pw)
            CALL ewald_pw_create(ewald_pw, ewald_env, cell, cell_ref, &
                                 print_section=print_section)
            ! Initialize ewald grids
            CALL ewald_pw_grid_update(ewald_pw, ewald_env, cell%hmat)
            ! Setup the nonbond environment (real space part of Ewald)
            CALL ewald_env_get(ewald_env, rcut=ewald_rcut)
            ! Setup the maximum level of multipoles to be treated in the periodic SE scheme
            IF (se_control%do_ewald) THEN
               CALL ewald_env_get(ewald_env, max_multipole=se_control%max_multipole)
            END IF
            CALL section_vals_val_get(se_section, "NEIGHBOR_LISTS%VERLET_SKIN", &
                                      r_val=verlet_skin)
            ALLOCATE (se_nonbond_env)
            CALL fist_nonbond_env_create(se_nonbond_env, atomic_kind_set, do_nonbonded=.TRUE., &
                                         do_electrostatics=.TRUE., verlet_skin=verlet_skin, ewald_rcut=ewald_rcut, &
                                         ei_scale14=0.0_dp, vdw_scale14=0.0_dp, shift_cutoff=.FALSE.)
            ! Create and Setup NDDO multipole environment
            CALL nddo_mpole_setup(se_nddo_mpole, natom)
            CALL set_qs_env(qs_env, ewald_env=ewald_env, ewald_pw=ewald_pw, &
                            se_nonbond_env=se_nonbond_env, se_nddo_mpole=se_nddo_mpole)
            ! Handle the residual integral part 1/R^3
            CALL semi_empirical_expns3_setup(qs_kind_set, se_control, &
                                             dft_control%qs_control%method_id)
         END IF
         ! Taper function
         CALL se_taper_create(se_taper, se_control%integral_screening, se_control%do_ewald, &
                              se_control%taper_cou, se_control%range_cou, &
                              se_control%taper_exc, se_control%range_exc, &
                              se_control%taper_scr, se_control%range_scr, &
                              se_control%taper_lrc, se_control%range_lrc)
         CALL set_qs_env(qs_env, se_taper=se_taper)
         ! Store integral environment
         CALL semi_empirical_si_create(se_store_int_env, se_section)
         CALL set_qs_env(qs_env, se_store_int_env=se_store_int_env)
      END IF

      ! Initialize possible dispersion parameters
      IF (dft_control%qs_control%method_id == do_method_gpw .OR. &
          dft_control%qs_control%method_id == do_method_gapw .OR. &
          dft_control%qs_control%method_id == do_method_gapw_xc .OR. &
          dft_control%qs_control%method_id == do_method_lrigpw .OR. &
          dft_control%qs_control%method_id == do_method_rigpw .OR. &
          dft_control%qs_control%method_id == do_method_ofgpw) THEN
         ALLOCATE (dispersion_env)
         CALL qs_dispersion_env_set(dispersion_env, xc_section, model_info)
         IF (dispersion_env%type == xc_vdw_fun_pairpot) THEN
            NULLIFY (pp_section)
            pp_section => section_vals_get_subs_vals(xc_section, "VDW_POTENTIAL%PAIR_POTENTIAL")
            CALL qs_dispersion_pairpot_init(atomic_kind_set, qs_kind_set, dispersion_env, pp_section, para_env)
         ELSE IF (dispersion_env%type == xc_vdw_fun_nonloc) THEN
            NULLIFY (nl_section)
            nl_section => section_vals_get_subs_vals(xc_section, "VDW_POTENTIAL%NON_LOCAL")
            CALL qs_dispersion_nonloc_init(dispersion_env, para_env)
         END IF
         IF (dispersion_env%type == xc_vdw_fun_none .AND. &
             model_info%uses_skala_checkpoint) THEN
            CALL cp_warn(__LOCATION__, &
                         "SKALA models were optimized with a D3(BJ) dispersion "// &
                         "correction, but no dispersion correction is active. Add "// &
                         "VDW_POTENTIAL with PAIR_POTENTIAL/TYPE DFTD3(BJ) and "// &
                         "PARAMETER_FILE_NAME dftd3.dat; REFERENCE_FUNCTIONAL defaults "// &
                         "to SKALA. Zero-damping DFTD3 is not supported.")
         END IF
         CALL set_qs_env(qs_env, dispersion_env=dispersion_env)
      ELSE IF (dft_control%qs_control%method_id == do_method_dftb) THEN
         ALLOCATE (dispersion_env)
         ! set general defaults
         dispersion_env%doabc = .FALSE.
         dispersion_env%c9cnst = .FALSE.
         dispersion_env%lrc = .FALSE.
         dispersion_env%srb = .FALSE.
         dispersion_env%verbose = .FALSE.
         NULLIFY (dispersion_env%c6ab, dispersion_env%maxci, dispersion_env%r0ab, dispersion_env%rcov, &
                  dispersion_env%r2r4, dispersion_env%cn, dispersion_env%cnkind, dispersion_env%cnlist, &
                  dispersion_env%d3_exclude_pair)
         NULLIFY (dispersion_env%q_mesh, dispersion_env%kernel_table, &
                  dispersion_env%d2y_dx2, dispersion_env%dftd_section)
         NULLIFY (dispersion_env%sab_vdw, dispersion_env%sab_cn)
         IF (dftb_control%dispersion .AND. dftb_control%dispersion_type == dispersion_d3) THEN
            dispersion_env%type = xc_vdw_fun_pairpot
            dispersion_env%pp_type = vdw_pairpot_dftd3
            dispersion_env%eps_cn = dftb_control%epscn
            dispersion_env%s6 = dftb_control%sd3(1)
            dispersion_env%sr6 = dftb_control%sd3(2)
            dispersion_env%s8 = dftb_control%sd3(3)
            dispersion_env%domol = .FALSE.
            dispersion_env%kgc8 = 0._dp
            dispersion_env%rc_disp = dftb_control%rcdisp
            dispersion_env%exp_pre = 0._dp
            dispersion_env%scaling = 0._dp
            dispersion_env%nd3_exclude_pair = 0
            dispersion_env%parameter_file_name = dftb_control%dispersion_parameter_file
            CALL qs_dispersion_pairpot_init(atomic_kind_set, qs_kind_set, dispersion_env, para_env=para_env)
         ELSE IF (dftb_control%dispersion .AND. dftb_control%dispersion_type == dispersion_d3bj) THEN
            dispersion_env%type = xc_vdw_fun_pairpot
            dispersion_env%pp_type = vdw_pairpot_dftd3bj
            dispersion_env%eps_cn = dftb_control%epscn
            dispersion_env%s6 = dftb_control%sd3bj(1)
            dispersion_env%a1 = dftb_control%sd3bj(2)
            dispersion_env%s8 = dftb_control%sd3bj(3)
            dispersion_env%a2 = dftb_control%sd3bj(4)
            dispersion_env%domol = .FALSE.
            dispersion_env%kgc8 = 0._dp
            dispersion_env%rc_disp = dftb_control%rcdisp
            dispersion_env%exp_pre = 0._dp
            dispersion_env%scaling = 0._dp
            dispersion_env%nd3_exclude_pair = 0
            dispersion_env%parameter_file_name = dftb_control%dispersion_parameter_file
            CALL qs_dispersion_pairpot_init(atomic_kind_set, qs_kind_set, dispersion_env, para_env=para_env)
         ELSE IF (dftb_control%dispersion .AND. dftb_control%dispersion_type == dispersion_d2) THEN
            dispersion_env%type = xc_vdw_fun_pairpot
            dispersion_env%pp_type = vdw_pairpot_dftd2
            dispersion_env%exp_pre = dftb_control%exp_pre
            dispersion_env%scaling = dftb_control%scaling
            dispersion_env%parameter_file_name = dftb_control%dispersion_parameter_file
            dispersion_env%rc_disp = dftb_control%rcdisp
            CALL qs_dispersion_pairpot_init(atomic_kind_set, qs_kind_set, dispersion_env, para_env=para_env)
         ELSE
            dispersion_env%type = xc_vdw_fun_none
         END IF
         CALL set_qs_env(qs_env, dispersion_env=dispersion_env)
      ELSE IF (dft_control%qs_control%method_id == do_method_xtb) THEN
         IF (.NOT. (dft_control%qs_control%xtb_control%do_tblite)) THEN
            ALLOCATE (dispersion_env)
            ! set general defaults
            dispersion_env%doabc = .FALSE.
            dispersion_env%c9cnst = .FALSE.
            dispersion_env%lrc = .FALSE.
            dispersion_env%srb = .FALSE.
            dispersion_env%verbose = .FALSE.
            NULLIFY (dispersion_env%c6ab, dispersion_env%maxci, &
                     dispersion_env%r0ab, dispersion_env%rcov, &
                     dispersion_env%r2r4, dispersion_env%cn, &
                     dispersion_env%cnkind, dispersion_env%cnlist, &
                     dispersion_env%d3_exclude_pair)
            NULLIFY (dispersion_env%q_mesh, dispersion_env%kernel_table, &
                     dispersion_env%d2y_dx2, dispersion_env%dftd_section)
            NULLIFY (dispersion_env%sab_vdw, dispersion_env%sab_cn)
            dispersion_env%type = xc_vdw_fun_pairpot
            dispersion_env%eps_cn = xtb_control%epscn
            dispersion_env%s6 = xtb_control%s6
            dispersion_env%s8 = xtb_control%s8
            dispersion_env%a1 = xtb_control%a1
            dispersion_env%a2 = xtb_control%a2
            dispersion_env%domol = .FALSE.
            dispersion_env%kgc8 = 0._dp
            dispersion_env%rc_disp = xtb_control%rcdisp
            dispersion_env%rc_d4 = xtb_control%rcdisp
            dispersion_env%exp_pre = 0._dp
            dispersion_env%scaling = 0._dp
            dispersion_env%nd3_exclude_pair = 0
            dispersion_env%parameter_file_name = xtb_control%dispersion_parameter_file
            !
            SELECT CASE (xtb_control%vdw_type)
            CASE (xtb_vdw_type_none, xtb_vdw_type_d3)
               ! Match the two-body cutoff smoothing of tblite GFN1-xTB.
               IF (xtb_control%gfn_type == gfn1xtb) dispersion_env%d3_bj_cutoff_width = 0.05_dp
               dispersion_env%pp_type = vdw_pairpot_dftd3bj
               CALL qs_dispersion_pairpot_init(atomic_kind_set, qs_kind_set, dispersion_env, para_env=para_env)
               IF (xtb_control%vdw_type == xtb_vdw_type_none) dispersion_env%type = xc_vdw_fun_none
            CASE (xtb_vdw_type_d4)
               dispersion_env%pp_type = vdw_pairpot_dftd4
               dispersion_env%ref_functional = "none"
               ! GFN0 supplies its EEQ charges directly to D4. GFN1 does not, so propagate the
               ! common EEQ solver settings for the D4 charge model used in that case.
               dispersion_env%eeq_sparam = xtb_control%eeq_sparam
               CALL qs_dispersion_pairpot_init(atomic_kind_set, qs_kind_set, &
                                               dispersion_env, para_env=para_env)
               dispersion_env%cnfun = 2
            CASE DEFAULT
               CPABORT("vdw type")
            END SELECT
            CALL set_qs_env(qs_env, dispersion_env=dispersion_env)
         END IF
      ELSE IF (dft_control%qs_control%semi_empirical) THEN
         ALLOCATE (dispersion_env)
         ! set general defaults
         dispersion_env%doabc = .FALSE.
         dispersion_env%c9cnst = .FALSE.
         dispersion_env%lrc = .FALSE.
         dispersion_env%srb = .FALSE.
         dispersion_env%verbose = .FALSE.
         NULLIFY (dispersion_env%c6ab, dispersion_env%maxci, dispersion_env%r0ab, dispersion_env%rcov, &
                  dispersion_env%r2r4, dispersion_env%cn, dispersion_env%cnkind, dispersion_env%cnlist, &
                  dispersion_env%d3_exclude_pair)
         NULLIFY (dispersion_env%q_mesh, dispersion_env%kernel_table, &
                  dispersion_env%d2y_dx2, dispersion_env%dftd_section)
         NULLIFY (dispersion_env%sab_vdw, dispersion_env%sab_cn)
         IF (se_control%dispersion) THEN
            dispersion_env%type = xc_vdw_fun_pairpot
            dispersion_env%pp_type = vdw_pairpot_dftd3
            dispersion_env%eps_cn = se_control%epscn
            dispersion_env%s6 = se_control%sd3(1)
            dispersion_env%sr6 = se_control%sd3(2)
            dispersion_env%s8 = se_control%sd3(3)
            dispersion_env%domol = .FALSE.
            dispersion_env%kgc8 = 0._dp
            dispersion_env%rc_disp = se_control%rcdisp
            dispersion_env%exp_pre = 0._dp
            dispersion_env%scaling = 0._dp
            dispersion_env%nd3_exclude_pair = 0
            dispersion_env%parameter_file_name = se_control%dispersion_parameter_file
            CALL qs_dispersion_pairpot_init(atomic_kind_set, qs_kind_set, dispersion_env, para_env=para_env)
         ELSE
            dispersion_env%type = xc_vdw_fun_none
         END IF
         CALL set_qs_env(qs_env, dispersion_env=dispersion_env)
      END IF

      ! Initialize possible geomertical counterpoise correction potential
      IF (dft_control%qs_control%method_id == do_method_gpw .OR. &
          dft_control%qs_control%method_id == do_method_gapw .OR. &
          dft_control%qs_control%method_id == do_method_gapw_xc .OR. &
          dft_control%qs_control%method_id == do_method_lrigpw .OR. &
          dft_control%qs_control%method_id == do_method_rigpw .OR. &
          dft_control%qs_control%method_id == do_method_ofgpw) THEN
         ALLOCATE (gcp_env)
         NULLIFY (xc_section)
         xc_section => section_vals_get_subs_vals(dft_section, "XC")
         CALL qs_gcp_env_set(gcp_env, xc_section)
         CALL qs_gcp_init(qs_env, gcp_env)
         CALL set_qs_env(qs_env, gcp_env=gcp_env)
      END IF

      ! Allocate the MO data types
      CALL get_qs_kind_set(qs_kind_set, nsgf=n_ao, nelectron=nelectron)

      ! The total number of electrons
      IF (PRESENT(charge)) THEN
         dft_control%charge = charge
         nelectron = nelectron - dft_control%charge
      ELSE
         nelectron = nelectron - dft_control%charge
      END IF

      IF (dft_control%multiplicity == 0) THEN
         IF (MODULO(nelectron, 2) == 0) THEN
            dft_control%multiplicity = 1
         ELSE
            dft_control%multiplicity = 2
         END IF
      END IF

      multiplicity = dft_control%multiplicity

      IF (PRESENT(multip)) THEN
         multiplicity = multip
      END IF

      IF ((dft_control%nspins < 1) .OR. (dft_control%nspins > 2)) THEN
         CPABORT("nspins should be 1 or 2 for the time being ...")
      END IF

      IF ((MODULO(nelectron, 2) /= 0) .AND. (dft_control%nspins == 1)) THEN
         IF (.NOT. dft_control%qs_control%ofgpw .AND. .NOT. dft_control%smear) THEN
            CPABORT("Use the LSD option for an odd number of electrons")
         END IF
      END IF

      ! The transition potential method to calculate XAS needs LSD
      IF (dft_control%do_xas_calculation) THEN
         IF (dft_control%nspins == 1) THEN
            CPABORT("Use the LSD option for XAS with transition potential")
         END IF
      END IF

      ! assigning the number of states per spin initial version, not yet very
      ! general. Should work for an even number of electrons and a single
      ! additional electron this set of options that requires full matrices,
      ! however, makes things a bit ugly right now.... we try to make a
      ! distinction between the number of electrons per spin and the number of
      ! MOs per spin this should allow the use of fractional occupations later on
      IF (dft_control%qs_control%ofgpw) THEN

         IF (dft_control%nspins == 1) THEN
            maxocc = nelectron
            nelectron_spin(1) = nelectron
            nelectron_spin(2) = 0
            n_mo(1) = 1
            n_mo(2) = 0
         ELSE
            nelectron_spin(1) = (nelectron + multiplicity - 1)/2
            nelectron_spin(2) = (nelectron - multiplicity + 1)/2
            IF (nelectron_spin(1) < 0) THEN
               CPABORT("LSD: too few electrons for this multiplicity")
            END IF
            maxocc = MAXVAL(nelectron_spin)
            n_mo(1) = MIN(nelectron_spin(1), 1)
            n_mo(2) = MIN(nelectron_spin(2), 1)
         END IF

      ELSE

         IF (dft_control%nspins == 1) THEN
            maxocc = 2.0_dp
            nelectron_spin(1) = nelectron
            nelectron_spin(2) = 0
            IF (MODULO(nelectron, 2) == 0) THEN
               n_mo(1) = nelectron/2
            ELSE
               n_mo(1) = INT(nelectron/2._dp) + 1
            END IF
            n_mo(2) = 0
         ELSE
            maxocc = 1.0_dp

            ! The simplist spin distribution is written here. Special cases will
            ! need additional user input
            IF (MODULO(nelectron + multiplicity - 1, 2) /= 0) THEN
               CPABORT("LSD: try to use a different multiplicity")
            END IF

            nelectron_spin(1) = (nelectron + multiplicity - 1)/2
            nelectron_spin(2) = (nelectron - multiplicity + 1)/2

            IF (nelectron_spin(2) < 0) THEN
               CPABORT("LSD: too few electrons for this multiplicity")
            END IF
            IF (dft_control%smear .AND. scf_control%smear%fixed_mag_mom > REAL(nelectron, dp)) THEN
               CPABORT("SCF%SMEAR%FIXED_MAGNETIC_MOMENT is larger than the number of electrons")
            END IF

            n_mo(1) = nelectron_spin(1)
            n_mo(2) = nelectron_spin(2)

         END IF

      END IF

      ! Read the total_zeff_corr here [SGh]
      CALL get_qs_kind_set(qs_kind_set, total_zeff_corr=total_zeff_corr)
      ! store it in qs_env
      qs_env%total_zeff_corr = total_zeff_corr

      ! Store the number of electrons once and for all
      CALL qs_subsys_set(subsys, &
                         nelectron_total=nelectron, &
                         nelectron_spin=nelectron_spin)

      IF (ANY(scf_control%added_mos_auto) .AND. .NOT. scf_control%smear%do_smear) THEN
         CPABORT("ADDED_MOS AUTO requires smearing")
      END IF
      IF (ANY(scf_control%added_mos_auto) .AND. .NOT. do_kpoints) THEN
         CPABORT("ADDED_MOS AUTO currently requires a K-point calculation")
      END IF

      IF (scf_control%smear%do_smear .AND. ANY(scf_control%added_mos_auto)) THEN
         n_mo_auto = MAX(4, CEILING(0.2_dp*REAL(MAXVAL(n_mo(1:dft_control%nspins)), KIND=dp)))
         IF (dft_control%nspins == 2 .AND. ALL(scf_control%added_mos_auto(1:2))) THEN
            n_mo_target = MIN(n_ao, MAXVAL(n_mo(1:2)) + n_mo_auto)
            DO ispin = 1, 2
               scf_control%added_mos(ispin) = MAX(0, n_mo_target - n_mo(ispin))
               scf_control%added_mos_auto(ispin) = .TRUE.
            END DO
         ELSE
            DO ispin = 1, dft_control%nspins
               IF (scf_control%added_mos_auto(ispin)) THEN
                  scf_control%added_mos(ispin) = MIN(n_mo_auto, MAX(0, n_ao - n_mo(ispin)))
                  scf_control%added_mos_auto(ispin) = .TRUE.
               END IF
            END DO
         END IF
         IF (output_unit > 0) THEN
            IF (dft_control%nspins == 2) THEN
               WRITE (UNIT=output_unit, FMT="(T2,A,2I5)") &
                  "SCF smearing: automatically selected ADDED_MOS:", &
                  scf_control%added_mos(1:dft_control%nspins)
            ELSE
               WRITE (UNIT=output_unit, FMT="(T2,A,I0)") &
                  "SCF smearing: automatically selected ADDED_MOS: ", scf_control%added_mos(1)
            END IF
         END IF
      END IF

      ! Ensure that all orbitals requested for printout are added even
      ! if the keyword ADDED_MOS was not specified or set properly
      mo_index_range => section_get_ivals(dft_section, "PRINT%MO%MO_INDEX_RANGE")
      CPASSERT(ASSOCIATED(mo_index_range))
      IF (ALL(mo_index_range > 0)) THEN
         IF (mo_index_range(1) > mo_index_range(2)) THEN
            CALL cp_abort(__LOCATION__, &
                          "The upper orbital index ("// &
                          TRIM(ADJUSTL(cp_to_string(mo_index_range(2))))// &
                          ") of the MO_INDEX_RANGE should be equal or larger "// &
                          "than the lower orbital index ("// &
                          TRIM(ADJUSTL(cp_to_string(mo_index_range(1))))// &
                          ") for printout.")
         END IF
         ! Adapt ADDED_MOS automatically if needed for printout
         IF (.NOT. scf_control%use_ot) THEN
            scf_control%added_mos(1) = MIN(MAX(scf_control%added_mos(1), &
                                               mo_index_range(2) - n_mo(1)), &
                                           n_ao - n_mo(1))
            IF (dft_control%nspins == 2) THEN
               scf_control%added_mos(2) = MIN(MAX(scf_control%added_mos(2), &
                                                  mo_index_range(2) - n_mo(2)), &
                                              n_ao - n_mo(2))
            END IF
         END IF
      ELSE IF (mo_index_range(2) < 0) THEN
         IF (.NOT. scf_control%use_ot) THEN
            ! Add all available orbitals
            scf_control%added_mos(1) = n_ao - n_mo(1)
            IF (dft_control%nspins == 2) THEN
               ! Ensure the same number for the spin-down (beta) orbitals
               scf_control%added_mos(2) = n_ao - n_mo(2)
            END IF
         END IF
      END IF

      nlumo_dos = section_get_ival(dft_section, "PRINT%DOS%NLUMO")
      nlumo_molden = section_get_ival(dft_section, "PRINT%MO_MOLDEN%NLUMO")
      nlumo_required = MAX(nlumo_dos, nlumo_molden)
      IF (nlumo_dos == -1 .OR. nlumo_molden == -1) nlumo_required = -1
      IF (.NOT. scf_control%use_ot .AND. nlumo_required /= 0) THEN
         IF (nlumo_required == -1) THEN
            IF (scf_control%added_mos(1) /= -1 .OR. &
                (dft_control%nspins == 2 .AND. scf_control%added_mos(2) /= -1)) THEN
               CALL cp_warn(__LOCATION__, &
                            "NLUMO requested by DOS/PDOS/Molden exceeds SCF%ADDED_MOS. "// &
                            "For diagonalization calculations, SCF%ADDED_MOS is "// &
                            "increased to provide the requested unoccupied orbitals.")
            END IF
            scf_control%added_mos(1) = -1
            IF (dft_control%nspins == 2) scf_control%added_mos(2) = -1
         ELSE
            IF (scf_control%added_mos(1) >= 0 .AND. &
                nlumo_required > scf_control%added_mos(1)) THEN
               CALL cp_warn(__LOCATION__, &
                            "NLUMO requested by DOS/PDOS/Molden exceeds SCF%ADDED_MOS. "// &
                            "For diagonalization calculations, SCF%ADDED_MOS is "// &
                            "increased to provide the requested unoccupied orbitals.")
               scf_control%added_mos(1) = nlumo_required
            END IF
            IF (dft_control%nspins == 2 .AND. scf_control%added_mos(2) > 0 .AND. &
                nlumo_required > scf_control%added_mos(2)) THEN
               scf_control%added_mos(2) = nlumo_required
            END IF
         END IF
      END IF

      IF (dft_control%nspins == 2) THEN
         ! Check and set number of added (unoccupied) orbitals for beta spin
         IF (scf_control%added_mos(2) == 0) THEN
            n_mo_add = scf_control%added_mos(1)
         ELSE
            n_mo_add = scf_control%added_mos(2)
         END IF
         IF (n_mo_add < 0) n_mo_add = n_ao - n_mo(2)  ! use all available MOs
         IF (n_mo_add > n_ao - n_mo(2)) THEN
            CPWARN("More ADDED_MOs requested for beta spin than available.")
         END IF
         scf_control%added_mos(2) = MIN(n_mo_add, n_ao - n_mo(2))
         n_mo(2) = n_mo(2) + scf_control%added_mos(2)
      END IF

      ! proceed alpha orbitals after the beta orbitals; this is essential to avoid
      ! reduction in the number of available unoccupied molecular orbitals.
      ! E.g. n_ao = 10, nelectrons = 10, multiplicity = 3 implies n_mo(1) = 6, n_mo(2) = 4;
      ! added_mos(1:2) = (6,undef) should increase the number of molecular orbitals as
      ! n_mo(1) = min(n_ao, n_mo(1) + added_mos(1)) = 10, n_mo(2) = 10.
      ! However, if we try to proceed alpha orbitals first, this leads us n_mo(1:2) = (10,8)
      ! due to the following assignment instruction above:
      !   IF (scf_control%added_mos(2) > 0) THEN ... ELSE; n_mo_add = scf_control%added_mos(1); END IF
      IF (dft_control%qs_control%xtb_control%do_tblite .AND. .NOT. scf_control%use_ot) THEN
         scf_control%added_mos(1) = n_ao - n_mo(1)  ! tblite needs all MO's
      ELSE IF (scf_control%added_mos(1) < 0) THEN
         scf_control%added_mos(1) = n_ao - n_mo(1)  ! use all available MOs
      ELSE IF (scf_control%added_mos(1) > n_ao - n_mo(1)) THEN
         CALL cp_warn(__LOCATION__, &
                      "More added MOs requested than available. "// &
                      "The full set of unoccupied MOs will be used. "// &
                      "Use 'ADDED_MOS -1' to always use all available MOs "// &
                      "and to get rid of this warning.")
      END IF
      scf_control%added_mos(1) = MIN(scf_control%added_mos(1), n_ao - n_mo(1))
      n_mo(1) = n_mo(1) + scf_control%added_mos(1)

      IF (dft_control%nspins == 2) THEN
         IF (n_mo(2) > n_mo(1)) THEN
            CALL cp_warn(__LOCATION__, &
                         "More beta than alpha MOs requested. "// &
                         "The number of beta MOs will be reduced to the number alpha MOs.")
         END IF
         n_mo(2) = MIN(n_mo(1), n_mo(2))
         CPASSERT(n_mo(1) >= nelectron_spin(1))
         CPASSERT(n_mo(2) >= nelectron_spin(2))
      END IF

      ! kpoints
      CALL get_qs_env(qs_env=qs_env, do_kpoints=do_kpoints)
      IF (do_kpoints .AND. dft_control%nspins == 2) THEN
         ! we need equal number of calculated states
         IF (n_mo(2) /= n_mo(1)) THEN
            CALL cp_warn(__LOCATION__, &
                         "Kpoints: Different number of MOs requested. "// &
                         "The number of beta MOs will be set to the number alpha MOs.")
         END IF
         n_mo(2) = n_mo(1)
         CPASSERT(n_mo(1) >= nelectron_spin(1))
         CPASSERT(n_mo(2) >= nelectron_spin(2))
      END IF

      ! Compatibility checks for smearing
      IF (scf_control%smear%do_smear) THEN
         IF (scf_control%added_mos(1) == 0) THEN
            CPABORT("Extra MOs (ADDED_MOS) are required for smearing")
         END IF
      END IF

      ! Some options require that all MOs are computed ...
      IF ((scf_control%level_shift /= 0.0_dp) .OR. &
          (scf_control%diagonalization%eps_jacobi /= 0.0_dp) .OR. &
          (dft_control%roks .AND. (.NOT. scf_control%use_ot))) THEN
         n_mo(:) = n_ao
      END IF

      ! Compatibility checks for ROKS
      IF (dft_control%roks .AND. (.NOT. scf_control%use_ot)) THEN
         IF (scf_control%roks_scheme == general_roks) THEN
            CPWARN("General ROKS scheme is not yet tested!")
         END IF
         IF (scf_control%smear%do_smear) THEN
            CALL cp_abort(__LOCATION__, &
                          "The options ROKS and SMEAR are not compatible. "// &
                          "Try UKS instead of ROKS")
         END IF
      END IF
      IF (dft_control%low_spin_roks) THEN
         SELECT CASE (dft_control%qs_control%method_id)
         CASE DEFAULT
         CASE (do_method_xtb, do_method_dftb)
            CALL cp_abort(__LOCATION__, &
                          "xTB/DFTB methods are not compatible with low spin ROKS.")
         CASE (do_method_rm1, do_method_am1, do_method_mndo, do_method_pm3, &
               do_method_pm6, do_method_pm6fm, do_method_mndod, do_method_pnnl)
            CALL cp_abort(__LOCATION__, &
                          "SE methods are not compatible with low spin ROKS.")
         END SELECT
      END IF

      ! in principle the restricted calculation could be performed
      ! using just one set of MOs and special casing most of the code
      ! right now we'll just take care of what is effectively an additional constraint
      ! at as few places as possible, just duplicating the beta orbitals
      IF (dft_control%restricted .AND. (output_unit > 0)) THEN
         ! it is really not yet tested till the end ! Joost
         WRITE (output_unit, *) ""
         WRITE (output_unit, *) " **************************************"
         WRITE (output_unit, *) " restricted calculation cutting corners"
         WRITE (output_unit, *) " experimental feature, check code      "
         WRITE (output_unit, *) " **************************************"
      END IF

      ! no point in allocating these things here ?
      IF (dft_control%qs_control%do_ls_scf) THEN
         NULLIFY (mos)
      ELSE
         ALLOCATE (mos(dft_control%nspins))
         DO ispin = 1, dft_control%nspins
            CALL allocate_mo_set(mo_set=mos(ispin), &
                                 nao=n_ao, &
                                 nmo=n_mo(ispin), &
                                 nelectron=nelectron_spin(ispin), &
                                 n_el_f=REAL(nelectron_spin(ispin), dp), &
                                 maxocc=maxocc, &
                                 flexible_electron_count=dft_control%relax_multiplicity)
         END DO
      END IF

      CALL set_qs_env(qs_env, mos=mos)

      ! allocate mos when switch_surf_dip is triggered [SGh]
      IF (dft_control%switch_surf_dip) THEN
         ALLOCATE (mos_last_converged(dft_control%nspins))
         DO ispin = 1, dft_control%nspins
            CALL allocate_mo_set(mo_set=mos_last_converged(ispin), &
                                 nao=n_ao, &
                                 nmo=n_mo(ispin), &
                                 nelectron=nelectron_spin(ispin), &
                                 n_el_f=REAL(nelectron_spin(ispin), dp), &
                                 maxocc=maxocc, &
                                 flexible_electron_count=dft_control%relax_multiplicity)
         END DO
         CALL set_qs_env(qs_env, mos_last_converged=mos_last_converged)
      END IF

      IF (.NOT. be_silent) THEN
         ! Print the DFT control parameters
         IF (PRESENT(multip)) THEN
            dft_control%multiplicity = multiplicity
         END IF
         CALL write_dft_control(dft_control, dft_section)

         ! Print the vdW control parameters
         IF (dft_control%qs_control%method_id == do_method_gpw .OR. &
             dft_control%qs_control%method_id == do_method_gapw .OR. &
             dft_control%qs_control%method_id == do_method_gapw_xc .OR. &
             dft_control%qs_control%method_id == do_method_lrigpw .OR. &
             dft_control%qs_control%method_id == do_method_rigpw .OR. &
             dft_control%qs_control%method_id == do_method_dftb .OR. &
             (dft_control%qs_control%method_id == do_method_xtb .AND. &
              (.NOT. dft_control%qs_control%xtb_control%do_tblite)) .OR. &
             dft_control%qs_control%method_id == do_method_ofgpw) THEN
            CALL get_qs_env(qs_env, dispersion_env=dispersion_env)
            CALL qs_write_dispersion(qs_env, dispersion_env)
         END IF

         ! Print the Quickstep control parameters
         CALL write_qs_control(dft_control%qs_control, dft_section)

         ! Print the ADMM control parameters
         IF (dft_control%do_admm) THEN
            CALL write_admm_control(dft_control%admm_control, dft_section)
         END IF

         ! Print XES/XAS control parameters
         IF (dft_control%do_xas_calculation) THEN
            CALL cite_reference(Iannuzzi2007)
            !CALL write_xas_control(dft_control%xas_control,dft_section)
         END IF

         ! Print the unnormalized basis set information (input data)
         CALL write_gto_basis_sets(qs_kind_set, subsys_section)

         ! Print the atomic kind set
         CALL write_qs_kind_set(qs_kind_set, subsys_section)

         ! Print the molecule kind set
         CALL write_molecule_kind_set(molecule_kind_set, subsys_section)

         ! Print the total number of kinds, atoms, basis functions etc.
         CALL write_total_numbers(qs_kind_set, particle_set, qs_env%input)

         ! Print the atomic coordinates
         CALL write_qs_particle_coordinates(particle_set, qs_kind_set, subsys_section, label="QUICKSTEP")

         ! Print the interatomic distances
         CALL write_particle_distances(particle_set, cell, subsys_section)

         ! Print the requested structure data
         CALL write_structure_data(particle_set, cell, subsys_section)

         ! Print symmetry information
         CALL write_symmetry(particle_set, cell, subsys_section)

         ! Print the SCF parameters
         IF ((.NOT. dft_control%qs_control%do_ls_scf) .AND. &
             (.NOT. dft_control%qs_control%do_almo_scf)) THEN
            CALL scf_c_write_parameters(scf_control, dft_section)
         END IF
      END IF

      ! Sets up pw_env, qs_charges, mpools ...
      CALL qs_env_setup(qs_env)

      ! Allocate and initialise rho0 soft on the global grid
      IF (dft_control%qs_control%method_id == do_method_gapw) THEN
         CALL get_qs_env(qs_env=qs_env, pw_env=pw_env, rho0_mpole=rho0_mpole)
         CALL rho0_s_grid_create(pw_env, rho0_mpole)
      END IF

      IF (output_unit > 0) CALL m_flush(output_unit)
      CALL timestop(handle)

   END SUBROUTINE qs_init_subsys

! **************************************************************************************************
!> \brief Resolve MTLR settings and one independent target per KIND before the first SCF.
!> \param dft_control ...
!> \param dft_section ...
!> \param guess ...
!> \param particles ...
!> \param kinds ...
! **************************************************************************************************
   SUBROUTINE init_mtlr(dft_control, dft_section, guess, particles, kinds)
      TYPE(dft_control_type), INTENT(INOUT)              :: dft_control
      TYPE(section_vals_type), INTENT(IN)                :: dft_section
      INTEGER, INTENT(IN)                                :: guess
      TYPE(particle_type), DIMENSION(:), INTENT(IN)      :: particles
      TYPE(qs_kind_type), DIMENSION(:), INTENT(INOUT)    :: kinds

      INTEGER                                            :: atom, i, ikind, irep, nrep
      INTEGER, DIMENSION(:), POINTER                     :: atoms
      LOGICAL                                            :: has_atoms
      REAL(KIND=dp), DIMENSION(:), POINTER               :: strength
      TYPE(section_vals_type), POINTER                   :: section, targets

      IF (dft_control%nspins /= 2) CPABORT("MTLR requires two spin channels (UKS).")
      IF (ALL(dft_control%plus_u_method_id /= [plus_u_lowdin, plus_u_tensorial])) THEN
         CPABORT("MTLR requires PLUS_U_METHOD LOWDIN or TENSORIAL.")
      END IF
      IF (guess /= atomic_guess .AND. guess /= restart_guess) THEN
         CPABORT("MTLR requires SCF_GUESS ATOMIC or RESTART.")
      END IF

      section => section_vals_get_subs_vals(dft_section, "MTLR")
      CALL section_vals_val_get(section, "MAX_ITER", i_val=dft_control%mtlr%max_iter)
      CALL section_vals_val_get(section, "EPS_U_J", r_val=dft_control%mtlr%eps_u_j)
      CALL section_vals_val_get(section, "REFERENCE_SCF", l_val=dft_control%mtlr%reference_scf)
      IF (dft_control%mtlr%max_iter < 1) CPABORT("MTLR requires MAX_ITER >= 1.")
      IF (dft_control%mtlr%eps_u_j <= 0.0_dp) CPABORT("MTLR requires a positive EPS_U_J.")
      IF (guess == restart_guess .AND. .NOT. dft_control%mtlr%reference_scf) THEN
         CPABORT("MTLR with SCF_GUESS RESTART requires REFERENCE_SCF ON.")
      END IF
      dft_control%qs_control%wf_interpolation_method_nr = &
         MERGE(wfi_use_prev_wf_method_nr, wfi_use_guess_method_nr, dft_control%mtlr%reference_scf)

      targets => section_vals_get_subs_vals(section, "TARGET")
      CALL section_vals_get(targets, n_repetition=nrep)
      DO irep = 1, nrep
         CALL section_vals_val_get(targets, "ATOM", i_rep_section=irep, explicit=has_atoms)
         IF (.NOT. has_atoms) CPABORT("Each MTLR TARGET requires at least one ATOM.")
         CALL section_vals_val_get(targets, "ATOM", i_rep_section=irep, i_vals=atoms)
         CALL section_vals_val_get(targets, "PERTURBATION_STRENGTH", i_rep_section=irep, r_vals=strength)
         IF (SIZE(atoms) == 0) CPABORT("Each MTLR TARGET requires at least one ATOM.")
         DO i = 1, SIZE(atoms)
            atom = atoms(i)
            IF (atom < 1 .OR. atom > SIZE(particles)) THEN
               CPABORT("MTLR atom index out of range: "//cp_to_string(atom))
            END IF
            ikind = particles(atom)%atomic_kind%kind_number
            IF (.NOT. ASSOCIATED(kinds(ikind)%dft_plus_u)) THEN
               CPABORT("MTLR requires DFT_PLUS_U for KIND "//TRIM(kinds(ikind)%name))
            END IF
            ASSOCIATE (site => kinds(ikind)%dft_plus_u%mtlr)
               IF (ALLOCATED(site%strength)) THEN
                  CPABORT("Select only one MTLR representative atom for KIND "//TRIM(kinds(ikind)%name))
               END IF
               site%atom = atom
               ALLOCATE (site%strength, SOURCE=strength)
            END ASSOCIATE
         END DO
      END DO
   END SUBROUTINE init_mtlr

! **************************************************************************************************
!> \brief Write the total number of kinds, atoms, etc. to the logical unit
!>      number lunit.
!> \param qs_kind_set ...
!> \param particle_set ...
!> \param force_env_section ...
!> \author Creation (06.10.2000)
! **************************************************************************************************
   SUBROUTINE write_total_numbers(qs_kind_set, particle_set, force_env_section)

      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(section_vals_type), POINTER                   :: force_env_section

      INTEGER                                            :: maxlgto, maxlppl, maxlppnl, natom, &
                                                            natom_q, ncgf, nkind, nkind_q, npgf, &
                                                            nset, nsgf, nshell, output_unit
      TYPE(cp_logger_type), POINTER                      :: logger

      NULLIFY (logger)
      logger => cp_get_default_logger()
      output_unit = cp_print_key_unit_nr(logger, force_env_section, "PRINT%TOTAL_NUMBERS", &
                                         extension=".Log")

      IF (output_unit > 0) THEN
         natom = SIZE(particle_set)
         nkind = SIZE(qs_kind_set)

         CALL get_qs_kind_set(qs_kind_set, &
                              maxlgto=maxlgto, &
                              ncgf=ncgf, &
                              npgf=npgf, &
                              nset=nset, &
                              nsgf=nsgf, &
                              nshell=nshell, &
                              maxlppl=maxlppl, &
                              maxlppnl=maxlppnl)

         WRITE (UNIT=output_unit, FMT="(/,/,T2,A)") &
            "TOTAL NUMBERS AND MAXIMUM NUMBERS"

         IF (nset + npgf + ncgf > 0) THEN
            WRITE (UNIT=output_unit, FMT="(/,T3,A,(T30,A,T71,I10))") &
               "Total number of", &
               "- Atomic kinds:                  ", nkind, &
               "- Atoms:                         ", natom, &
               "- Shell sets:                    ", nset, &
               "- Shells:                        ", nshell, &
               "- Primitive Cartesian functions: ", npgf, &
               "- Cartesian basis functions:     ", ncgf, &
               "- Spherical basis functions:     ", nsgf
         ELSE IF (nshell + nsgf > 0) THEN
            WRITE (UNIT=output_unit, FMT="(/,T3,A,(T30,A,T71,I10))") &
               "Total number of", &
               "- Atomic kinds:                  ", nkind, &
               "- Atoms:                         ", natom, &
               "- Shells:                        ", nshell, &
               "- Spherical basis functions:     ", nsgf
         ELSE
            WRITE (UNIT=output_unit, FMT="(/,T3,A,(T30,A,T71,I10))") &
               "Total number of", &
               "- Atomic kinds:                  ", nkind, &
               "- Atoms:                         ", natom
         END IF

         IF ((maxlppl > -1) .AND. (maxlppnl > -1)) THEN
            WRITE (UNIT=output_unit, FMT="(/,T3,A,(T30,A,T75,I6))") &
               "Maximum angular momentum of the", &
               "- Orbital basis functions:                   ", maxlgto, &
               "- Local part of the GTH pseudopotential:     ", maxlppl, &
               "- Non-local part of the GTH pseudopotential: ", maxlppnl
         ELSE IF (maxlppl > -1) THEN
            WRITE (UNIT=output_unit, FMT="(/,T3,A,(T30,A,T75,I6))") &
               "Maximum angular momentum of the", &
               "- Orbital basis functions:                   ", maxlgto, &
               "- Local part of the GTH pseudopotential:     ", maxlppl
         ELSE
            WRITE (UNIT=output_unit, FMT="(/,T3,A,T75,I6)") &
               "Maximum angular momentum of the orbital basis functions: ", maxlgto
         END IF

         ! LRI_AUX BASIS
         CALL get_qs_kind_set(qs_kind_set, &
                              maxlgto=maxlgto, &
                              ncgf=ncgf, &
                              npgf=npgf, &
                              nset=nset, &
                              nsgf=nsgf, &
                              nshell=nshell, &
                              basis_type="LRI_AUX")
         IF (nset + npgf + ncgf > 0) THEN
            WRITE (UNIT=output_unit, FMT="(/,T3,A,/,T3,A,(T30,A,T71,I10))") &
               "LRI_AUX Basis: ", &
               "Total number of", &
               "- Shell sets:                    ", nset, &
               "- Shells:                        ", nshell, &
               "- Primitive Cartesian functions: ", npgf, &
               "- Cartesian basis functions:     ", ncgf, &
               "- Spherical basis functions:     ", nsgf
            WRITE (UNIT=output_unit, FMT="(T30,A,T75,I6)") &
               "  Maximum angular momentum ", maxlgto
         END IF

         ! RI_HXC BASIS
         CALL get_qs_kind_set(qs_kind_set, &
                              maxlgto=maxlgto, &
                              ncgf=ncgf, &
                              npgf=npgf, &
                              nset=nset, &
                              nsgf=nsgf, &
                              nshell=nshell, &
                              basis_type="RI_HXC")
         IF (nset + npgf + ncgf > 0) THEN
            WRITE (UNIT=output_unit, FMT="(/,T3,A,/,T3,A,(T30,A,T71,I10))") &
               "RI_HXC Basis: ", &
               "Total number of", &
               "- Shell sets:                    ", nset, &
               "- Shells:                        ", nshell, &
               "- Primitive Cartesian functions: ", npgf, &
               "- Cartesian basis functions:     ", ncgf, &
               "- Spherical basis functions:     ", nsgf
            WRITE (UNIT=output_unit, FMT="(T30,A,T75,I6)") &
               "  Maximum angular momentum ", maxlgto
         END IF

         ! AUX_FIT BASIS
         CALL get_qs_kind_set(qs_kind_set, &
                              maxlgto=maxlgto, &
                              ncgf=ncgf, &
                              npgf=npgf, &
                              nset=nset, &
                              nsgf=nsgf, &
                              nshell=nshell, &
                              basis_type="AUX_FIT")
         IF (nset + npgf + ncgf > 0) THEN
            WRITE (UNIT=output_unit, FMT="(/,T3,A,/,T3,A,(T30,A,T71,I10))") &
               "AUX_FIT ADMM-Basis: ", &
               "Total number of", &
               "- Shell sets:                    ", nset, &
               "- Shells:                        ", nshell, &
               "- Primitive Cartesian functions: ", npgf, &
               "- Cartesian basis functions:     ", ncgf, &
               "- Spherical basis functions:     ", nsgf
            WRITE (UNIT=output_unit, FMT="(T30,A,T75,I6)") &
               "  Maximum angular momentum ", maxlgto
         END IF

         ! NUCLEAR BASIS
         CALL get_qs_kind_set(qs_kind_set, &
                              nkind_q=nkind_q, &
                              natom_q=natom_q, &
                              maxlgto=maxlgto, &
                              ncgf=ncgf, &
                              npgf=npgf, &
                              nset=nset, &
                              nsgf=nsgf, &
                              nshell=nshell, &
                              basis_type="NUC")
         IF (nset + npgf + ncgf > 0) THEN
            WRITE (UNIT=output_unit, FMT="(/,T3,A,/,T3,A,(T30,A,T71,I10))") &
               "Nuclear Basis: ", &
               "Total number of", &
               "- Quantum atomic kinds:          ", nkind_q, &
               "- Quantum atoms:                 ", natom_q, &
               "- Shell sets:                    ", nset, &
               "- Shells:                        ", nshell, &
               "- Primitive Cartesian functions: ", npgf, &
               "- Cartesian basis functions:     ", ncgf, &
               "- Spherical basis functions:     ", nsgf
            WRITE (UNIT=output_unit, FMT="(T30,A,T75,I6)") &
               "  Maximum angular momentum ", maxlgto
         END IF

      END IF
      CALL cp_print_key_finished_output(output_unit, logger, force_env_section, &
                                        "PRINT%TOTAL_NUMBERS")

   END SUBROUTINE write_total_numbers

END MODULE qs_environment
