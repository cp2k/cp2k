!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief function that build the dft section of the input
!> \par History
!>      10.2005 moved out of input_cp2k [fawzi]
!> \author fawzi
! **************************************************************************************************
MODULE input_cp2k_dft
   USE basis_set_types,                 ONLY: basis_sort_default,&
                                              basis_sort_zet
   USE bibliography,                    ONLY: &
        Andermatt2016, Andreussi2012, Andreussi2019, Avezac2005, Bengtsson1999, Blochl1995, &
        Boettger2000, Brelaz1979, Chai2024a, Chai2025a, Douglas1974, Dyall1997, Fattebert2002, &
        Guidon2010, Hartwigsen1998, Hess1986, Iannuzzi2006, Kunert2003, Liu2009, Marek2025, &
        Mattiat2022, Merlot2014, Perdew1981, VandeVondele2005b, Yin2017, vanLenthe1993, &
        vanLenthe1994, vanWullen1998
   USE cp_output_handling,              ONLY: add_last_numeric,&
                                              cp_print_key_section_create,&
                                              high_print_level,&
                                              low_print_level,&
                                              medium_print_level,&
                                              silent_print_level
   USE cp_spline_utils,                 ONLY: pw_interp,&
                                              spline3_pbc_interp
   USE cp_units,                        ONLY: cp_unit_to_cp2k
   USE input_constants,                 ONLY: &
        admm1_type, admm2_type, admmp_type, admmq_type, admms_type, do_admm_aux_exch_func_bee, &
        do_admm_aux_exch_func_bee_libxc, do_admm_aux_exch_func_default, &
        do_admm_aux_exch_func_default_libxc, do_admm_aux_exch_func_none, &
        do_admm_aux_exch_func_opt, do_admm_aux_exch_func_opt_libxc, do_admm_aux_exch_func_pbex, &
        do_admm_aux_exch_func_pbex_libxc, do_admm_aux_exch_func_sx_libxc, &
        do_admm_basis_projection, do_admm_blocked_projection, do_admm_blocking_purify_full, &
        do_admm_charge_constrained_projection, do_admm_exch_scaling_merlot, &
        do_admm_exch_scaling_none, do_admm_purify_cauchy, do_admm_purify_cauchy_subspace, &
        do_admm_purify_mcweeny, do_admm_purify_mo_diag, do_admm_purify_mo_no_diag, &
        do_admm_purify_none, do_admm_purify_none_dm, do_arnoldi, do_bch, do_cn, do_em, do_etrs, &
        do_exact, do_pade, do_taylor, ehrenfest, gaussian, kg_color_dsatur, kg_color_greedy, &
        kg_tnadd_atomic, kg_tnadd_embed, kg_tnadd_embed_ri, kg_tnadd_none, no_admm_type, &
        numerical, plus_u_lowdin, plus_u_mulliken, plus_u_mulliken_charges, plus_u_tensorial, &
        real_time_propagation, rel_dkh, rel_none, rel_sczora_mp, rel_x2c, rel_zora, rel_zora_mp, &
        rtp_bse_ham_gw, rtp_bse_ham_ks, rtp_bse_ham_ks_free, rtp_bse_header_bse, &
        rtp_bse_header_ipa, rtp_bse_header_rpa, rtp_bse_header_tdhf, rtp_bse_kernel_ri_ao, &
        rtp_bse_kernel_ri_default, rtp_bse_kernel_ri_rs, rtp_bse_screening_alpha, &
        rtp_bse_screening_bare, rtp_bse_screening_none, rtp_bse_screening_screened, &
        rtp_method_bse, rtp_method_sbe, rtp_method_tddft, sbe_kpoints_general, sbe_kpoints_kset, &
        sbe_kpoints_kset_mpack, sbe_kpoints_mpack, sccs_andreussi, sccs_derivative_cd3, &
        sccs_derivative_cd5, sccs_derivative_cd7, sccs_derivative_fft, sccs_fattebert_gygi, &
        sccs_saa_andreussi, sic_ad, sic_eo, sic_list_all, sic_list_unpaired, sic_mauri_spz, &
        sic_mauri_us, sic_none, slater, soc_method_gth, soc_method_x2c, use_mom_ref_coac, &
        use_mom_ref_com, use_mom_ref_user, use_mom_ref_zero, use_restart_wfn, use_rt_restart, &
        use_scf_wfn, weight_type_mass, weight_type_unit
   USE input_cp2k_almo,                 ONLY: create_almo_scf_section
   USE input_cp2k_as,                   ONLY: create_active_space_section
   USE input_cp2k_ec,                   ONLY: create_ec_section
   USE input_cp2k_exstate,              ONLY: create_exstate_section
   USE input_cp2k_external,             ONLY: create_ext_den_section,&
                                              create_ext_pot_section,&
                                              create_ext_vxc_section
   USE input_cp2k_fde,                  ONLY: create_fde_section
   USE input_cp2k_field,                ONLY: create_efield_section,&
                                              create_per_efield_section
   USE input_cp2k_harris,               ONLY: create_harris_section
   USE input_cp2k_kpoints,              ONLY: create_kpoint_set_section,&
                                              create_kpoints_section
   USE input_cp2k_loc,                  ONLY: create_localize_section
   USE input_cp2k_ls,                   ONLY: create_ls_scf_section
   USE input_cp2k_poisson,              ONLY: create_poisson_section
   USE input_cp2k_print_dft,            ONLY: create_print_dft_section
   USE input_cp2k_projection_rtp,       ONLY: create_projection_rtp_section
   USE input_cp2k_qs,                   ONLY: create_lrigpw_section,&
                                              create_qs_section
   USE input_cp2k_rsgrid,               ONLY: create_rsgrid_section
   USE input_cp2k_scf,                  ONLY: create_scf_section
   USE input_cp2k_smeagol,              ONLY: create_dft_smeagol_section
   USE input_cp2k_transport,            ONLY: create_transport_section
   USE input_cp2k_xas,                  ONLY: create_xas_section,&
                                              create_xas_tdp_section
   USE input_cp2k_xc,                   ONLY: create_xc_section
   USE input_keyword_types,             ONLY: keyword_create,&
                                              keyword_release,&
                                              keyword_type
   USE input_section_types,             ONLY: section_add_keyword,&
                                              section_add_subsection,&
                                              section_create,&
                                              section_release,&
                                              section_type
   USE input_val_types,                 ONLY: char_t,&
                                              integer_t,&
                                              lchar_t,&
                                              logical_t,&
                                              real_t
   USE kinds,                           ONLY: dp
   USE physcon,                         ONLY: evolt,&
                                              femtoseconds
   USE pw_spline_utils,                 ONLY: no_precond,&
                                              precond_spl3_1,&
                                              precond_spl3_2,&
                                              precond_spl3_3,&
                                              precond_spl3_aint,&
                                              precond_spl3_aint2
   USE string_utilities,                ONLY: s2a
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'input_cp2k_dft'

   PUBLIC :: create_dft_section
   PUBLIC :: create_bsse_section
   PUBLIC :: create_interp_section
   PUBLIC :: create_mgrid_section

CONTAINS

! **************************************************************************************************
!> \brief creates the dft section
!> \param section the section to be created
!> \author fawzi
! **************************************************************************************************
   SUBROUTINE create_dft_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="DFT", &
                          description="Controls electronic-structure settings for Quickstep and related "// &
                          "Gaussian-basis DFT methods.", &
                          n_keywords=3, n_subsections=4, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="BASIS_SET_FILE_NAME", &
                          description="Name of a basis-set library file, optionally including a path. "// &
                          "This keyword can be repeated to search several basis-set files.", &
                          usage="BASIS_SET_FILE_NAME <FILENAME>", &
                          type_of_var=lchar_t, repeats=.TRUE., &
                          default_lc_val="BASIS_SET", n_var=1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="POTENTIAL_FILE_NAME", &
                          description="Name of the pseudopotential library file, optionally including a path. "// &
                          "This keyword can be repeated to search several pseudopotential files. "// &
                          "Files are searched in input order and the first matching potential is used. "// &
                          "The potential selected for each kind is set with KIND%POTENTIAL.", &
                          usage="POTENTIAL_FILE_NAME <FILENAME>", &
                          type_of_var=lchar_t, repeats=.TRUE., &
                          default_lc_val="POTENTIAL", n_var=1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="WFN_RESTART_FILE_NAME", &
                          variants=["RESTART_FILE_NAME"], &
                          description="Name of the wavefunction restart file, may include a path."// &
                          " If no file is specified, the default is to open the file as generated by the wfn restart print key.", &
                          usage="WFN_RESTART_FILE_NAME <FILENAME>", &
                          type_of_var=lchar_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="UKS", &
                          variants=s2a("UNRESTRICTED_KOHN_SHAM", &
                                       "LSD", &
                                       "SPIN_POLARIZED"), &
                          description="Requests a spin-polarized calculation using alpha "// &
                          "and beta orbitals, i.e. no spin restriction is applied", &
                          usage="LSD", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, &
                          name="ROKS", &
                          variants=["RESTRICTED_OPEN_KOHN_SHAM"], &
                          description="Requests a restricted open Kohn-Sham calculation", &
                          usage="ROKS", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, &
                          name="MULTIPLICITY", &
                          variants=["MULTIP"], &
                          description="Two times the total spin plus one. "// &
                          "Specify 3 for a triplet, 4 for a quartet, "// &
                          "and so on. Default is 1 (singlet) for an "// &
                          "even number and 2 (doublet) for an odd number "// &
                          "of electrons. With SCF%SMEAR, the multiplicity only sets the start of the "// &
                          "SCF and is not kept; SCF%SMEAR%FIXED_MAGNETIC_MOMENT fixes the magnetic "// &
                          "moment.", &
                          usage="MULTIPLICITY 3", &
                          default_i_val=0) ! this default value is just a flag to get the above
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="CHARGE", &
                          description="The total charge of the system", &
                          usage="CHARGE -1", &
                          default_i_val=0)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="PLUS_U_METHOD", &
                          description="Method employed for the calculation of the DFT+U contribution", &
                          repeats=.FALSE., &
                          enum_c_vals=s2a("LOWDIN", "MULLIKEN", "MULLIKEN_CHARGES", "TENSORIAL"), &
                          enum_i_vals=[plus_u_lowdin, plus_u_mulliken, plus_u_mulliken_charges, &
                                       plus_u_tensorial], &
                          enum_desc=s2a("Method based on Lowdin population analysis "// &
                                        "(computationally expensive, since the diagonalization of the "// &
                                        "overlap matrix is required, but possibly more robust than Mulliken)", &
                                        "Method based on Mulliken population analysis using the net AO and "// &
                                        "overlap populations (computationally cheap method)", &
                                        "Method based on Mulliken gross orbital populations (GOP)", &
                                        "Method based on Tensorial population analysis approach"), &
                          n_var=1, &
                          default_i_val=plus_u_mulliken, &
                          usage="PLUS_U_METHOD Lowdin")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="RELAX_MULTIPLICITY", &
                          variants=["RELAX_MULTIP"], &
                          description="Tolerance in Hartrees. Do not enforce the occupation "// &
                          "of alpha and beta MOs due to the initially "// &
                          "defined multiplicity, but rather follow the Aufbau principle. "// &
                          "A value greater than zero activates this option. "// &
                          "If alpha/beta MOs differ in energy less than this tolerance, "// &
                          "then alpha-MO occupation is preferred even if it is higher "// &
                          "in energy (within the tolerance). "// &
                          "Such spin-symmetry broken (spin-polarized) occupation is used "// &
                          "as SCF input, which (is assumed to) bias the SCF "// &
                          "towards a spin-polarized solution. "// &
                          "Thus, larger tolerance increases chances of ending up "// &
                          "with spin-polarization. "// &
                          "This option is only valid for unrestricted (i.e. spin polarised) "// &
                          "Kohn-Sham (UKS) calculations. It also needs non-zero "// &
                          "[ADDED_MOS](#CP2K_INPUT.FORCE_EVAL.DFT.SCF.ADDED_MOS) to actually affect the calculations, "// &
                          "which is why it is not expected to work with [OT](#CP2K_INPUT.FORCE_EVAL.DFT.SCF.OT) "// &
                          "and may raise errors when used with OT. "// &
                          "For more details see [this discussion](https://github.com/cp2k/cp2k/issues/4389).", &
                          usage="RELAX_MULTIPLICITY 0.00001", &
                          repeats=.FALSE., &
                          default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SUBCELLS", &
                          description="Read the grid size for subcell generation in the construction of "// &
                          "neighbor lists.", usage="SUBCELLS 1.5", &
                          n_var=1, default_r_val=2.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="AUTO_BASIS", &
                          description="Specify type and size of automatically generated auxiliary "// &
                          "(RI) basis sets. Exactly two arguments are required for this option. "// &
                          "The first argument of basis type should be one of the following: "// &
                          "`RI_AUX`, `AUX_FIT`, `LRI_AUX`, `P_LRI_AUX`, `RI_HXC`, `RI_XAS`, or "// &
                          "`RI_HFX`. The second argument of basis size should be one of the "// &
                          "following: `SMALL`, `MEDIUM`, `LARGE`, or `HUGE`. The default is not "// &
                          "using any of these basis sets, requested by `AUTO_BASIS X X` (exactly "// &
                          "as written here).", &
                          usage="AUTO_BASIS {basis_type} {basis_size}", &
                          type_of_var=char_t, repeats=.TRUE., n_var=-1, default_c_vals=["X", "X"])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="SURFACE_DIPOLE_CORRECTION", &
                          variants=s2a("SURFACE_DIPOLE", &
                                       "SURF_DIP"), &
                          description="For slab calculations with asymmetric geometries, activate the correction of "// &
                          "the electrostatic potential with "// &
                          "by compensating for the surface dipole. Implemented only for slabs with normal "// &
                          "parallel to one Cartesian axis. The normal direction is given by the keyword SURF_DIP_DIR. "// &
                          "The dipole moment of a charged slab depends on the position of the plane where the "// &
                          "correction is applied: set SURF_DIP_POS to keep this plane fixed when atoms move.", &
                          usage="SURF_DIP", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE., &
                          citations=[Bengtsson1999])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="SURF_DIP_DIR", &
                          description="Cartesian axis parallel to surface normal.", &
                          enum_c_vals=s2a("X", "Y", "Z"), &
                          enum_i_vals=[1, 2, 3], &
                          enum_desc=s2a("Along x", "Along y", "Along z"), &
                          n_var=1, &
                          default_i_val=3, &
                          usage="SURF_DIP_DIR Z")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="SURF_DIP_POS", &
                          description="This keyword assigns an user defined position in Angstroms "// &
                          "in the direction normal to the surface (given by SURF_DIP_DIR). "// &
                          "The default value is -1.0_dp which applies the correction at a position "// &
                          "that has minimum electron density on the grid.", &
                          usage="SURF_DIP_POS -1.0_dp", &
                          default_r_val=-1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="SURF_DIP_SWITCH", &
                          description="WARNING: Experimental feature under development that will help the "// &
                          "user to switch parameters to facilitate  SCF convergence. In its current form the "// &
                          "surface dipole correction is switched off if the calculation does not converge in "// &
                          "(0.5*MAX_SCF + 1) outer_scf steps. "// &
                          "The default value is .FALSE.", &
                          usage="SURF_DIP_SWITCH .TRUE.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="CORE_CORR_DIP", &
                          description="If the total CORE_CORRECTION is non-zero and surface dipole "// &
                          "correction is switched on, presence of this keyword will adjust electron "// &
                          "density via MO occupation to reflect the total CORE_CORRECTION. "// &
                          "The default value is .FALSE.", &
                          usage="CORE_CORR_DIP .TRUE.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="SORT_BASIS", &
                          description="Sorts basis functions according to a selected criterion. "// &
                          "Sorting by exponent can improve data locality for selected exact-exchange and RI workflows.", &
                          enum_c_vals=s2a("DEFAULT", "EXP"), &
                          enum_i_vals=[basis_sort_default, basis_sort_zet], &
                          enum_desc=s2a("don't sort", "sort w.r.t. exponent"), &
                          default_i_val=basis_sort_default, &
                          usage="SORT_BASIS EXP")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (subsection)
      CALL create_mtlr_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_scf_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_ls_scf_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_almo_scf_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_kg_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_fde_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_harris_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_ec_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_exstate_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_admm_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_qs_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_mgrid_section(subsection, create_subsections=.TRUE.)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_xc_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_relativistic_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_sic_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_low_spin_roks_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_efield_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_per_efield_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_ext_pot_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_transport_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! ZMP sections to include the external density or v_xc potential
      CALL create_ext_den_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_ext_vxc_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_poisson_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_kpoints_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_kpoint_set_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_implicit_solv_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_density_fitting_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_xas_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_xas_tdp_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_localize_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_rtp_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_print_dft_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_sccs_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_active_space_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_dft_smeagol_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_hairy_probes_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_pcc_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_paep_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_spin_orbit_coupling_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_dft_section

! **************************************************************************************************
!> \brief Minimum-tracking linear response for Hubbard U and Hund's J.
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_mtlr_section(section)
      TYPE(section_type), POINTER :: section

      TYPE(keyword_type), POINTER :: keyword
      TYPE(section_type), POINTER :: target

      NULLIFY (keyword, target)
      CALL section_create(section, __LOCATION__, name="MTLR", &
                          description="Calculate self-consistent Hubbard U and Hund's J with RUN_TYPE MTLR. "// &
                          "Use UKS and PLUS_U_METHOD LOWDIN or TENSORIAL. All target KINDs are updated together.", &
                          n_keywords=3, n_subsections=1, repeats=.FALSE.)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_ITER", &
                          description="Maximum number of U/J iterations.", default_i_val=10, usage="MAX_ITER 10")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_U_J", &
                          description="Converge when the changes in both U and J are below this threshold for every target.", &
                          unit_str="eV", default_r_val=0.1_dp/evolt, usage="EPS_U_J [eV] 0.01")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="REFERENCE_SCF", &
                          description="Converge an unperturbed reference at each U/J iteration and use its orbitals "// &
                          "for every perturbation. Required with SCF_GUESS RESTART.", &
                          default_l_val=.TRUE., lone_keyword_l_val=.TRUE., usage="REFERENCE_SCF ON")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL section_create(target, __LOCATION__, name="TARGET", &
                          description="Perturb each listed atom separately. Repeat this section to specify "// &
                          "different perturbation strengths for different targets.", &
                          n_keywords=2, n_subsections=0, repeats=.TRUE.)
      CALL keyword_create(keyword, __LOCATION__, name="ATOM", &
                          description="Global atom indices in the full structure, starting at 1. Select at most one "// &
                          "representative per KIND with active DFT_PLUS_U. Its U and J apply to the entire KIND.", &
                          type_of_var=integer_t, n_var=-1, usage="ATOM 9 13")
      CALL section_add_keyword(target, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PERTURBATION_STRENGTH", &
                          description="List of 3 to 9 local perturbations. Each value requires a separate SCF per atom.", &
                          repeats=.FALSE., n_var=-1, type_of_var=real_t, unit_str="hartree", &
                          default_r_vals=[-0.2_dp, -0.1_dp, 0.0_dp, 0.1_dp, 0.2_dp]* &
                          cp_unit_to_cp2k(value=1.0_dp, unit_str="eV"), &
                          usage="PERTURBATION_STRENGTH [eV] -0.20 -0.10 0.00 0.10 0.20")
      CALL section_add_keyword(target, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, target)
      CALL section_release(target)
   END SUBROUTINE create_mtlr_section

! **************************************************************************************************
!> \brief Hairy Probe DFT Model
!> \param section ...
!> \author Margherita Buraschi
! **************************************************************************************************

   SUBROUTINE create_hairy_probes_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      NULLIFY (keyword)
      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, &
                          name="HAIRY_PROBES", &
                          description="Sets up a Hairy Probe calculation. ", &
                          n_keywords=0, n_subsections=0, repeats=.TRUE.)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="_SECTION_PARAMETERS_", &
                          description="Controls the activation of hairy probe", &
                          usage="&HAIRY_PROBES ON", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ATOM_IDS", &
                          description="Indexes of the atoms to which the probes are attached.", &
                          usage="ATOM_IDS <INTEGER> .. <INTEGER>", &
                          type_of_var=integer_t, n_var=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="T", &
                          description="Electronic temperature [K]", &
                          usage="T <REAL>", &
                          default_r_val=cp_unit_to_cp2k(value=300.0_dp, unit_str="K"), &
                          unit_str="K")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MU", &
                          description="Chemical potential of the electrons in the probes [eV] ", &
                          usage="MU <REAL>", &
                          default_r_val=cp_unit_to_cp2k(value=0.0_dp, unit_str="eV"), &
                          unit_str="eV")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ALPHA", &
                          description="Parameter for solution probes ", &
                          usage="ALPHA <REAL>", &
                          default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_HP", &
                          description=" Tolerance for accuracy checks on occupation numbers "// &
                          "calculated using hair-probes. ", &
                          usage="EPS_HP <REAL>", &
                          default_r_val=1.0E-5_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
   END SUBROUTINE create_hairy_probes_section
!####################################################################################

! **************************************************************************************************
!> \brief Implicit Solvation Model
!> \param section ...
!> \author tlaino
! **************************************************************************************************
   SUBROUTINE create_implicit_solv_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: print_key, subsection

      NULLIFY (keyword, subsection, print_key)
      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="SCRF", &
                          description="Adds an implicit solvation model to the DFT calculation."// &
                          " Know also as Self Consistent Reaction Field.", &
                          n_keywords=0, n_subsections=0, repeats=.FALSE.)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_OUT", &
                          description="Value of the dielectric constant outside the sphere", &
                          usage="EPS_OUT <REAL>", &
                          default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LMAX", &
                          description="Maximum value of L used in the multipole expansion", &
                          usage="LMAX <INTEGER>", &
                          default_i_val=3)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL create_sphere_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "program_run_info", &
                                       description="Controls the printing basic info about the method", &
                                       print_level=low_print_level, add_last=add_last_numeric, filename="__STD_OUT__")
      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)

   END SUBROUTINE create_implicit_solv_section

! **************************************************************************************************
!> \brief Create Sphere cavity
!> \param section ...
!> \author tlaino
! **************************************************************************************************
   SUBROUTINE create_sphere_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      NULLIFY (keyword, subsection)
      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="SPHERE", &
                          description="Treats the implicit solvent environment like a sphere", &
                          n_keywords=0, n_subsections=0, repeats=.FALSE.)

      CALL keyword_create(keyword, __LOCATION__, name="RADIUS", &
                          description="Value of the spherical cavity in the dielectric medium", &
                          usage="RADIUS <REAL>", &
                          unit_str="angstrom", &
                          type_of_var=real_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL create_center_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_sphere_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
!> \author tlaino
! **************************************************************************************************
   SUBROUTINE create_center_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      NULLIFY (keyword)
      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="CENTER", &
                          description="Defines the center of the sphere.", &
                          n_keywords=0, n_subsections=0, repeats=.FALSE.)
      CALL keyword_create(keyword, __LOCATION__, name="XYZ", &
                          description="Coordinates of the center of the sphere", &
                          usage="XYZ <REAL> <REAL> <REAL>", &
                          unit_str="angstrom", &
                          type_of_var=real_t, n_var=3)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ATOM_LIST", &
                          description="Defines a list of atoms to define the center of the sphere", &
                          usage="ATOM_LIST <INTEGER> .. <INTEGER>", &
                          type_of_var=integer_t, n_var=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="WEIGHT_TYPE", &
                          description="Defines the weight used to define the center of the sphere"// &
                          " (if ATOM_LIST is provided)", &
                          usage="WEIGHT_TYPE (UNIT|MASS)", &
                          enum_c_vals=["UNIT", "MASS"], &
                          enum_i_vals=[weight_type_unit, weight_type_mass], &
                          default_i_val=weight_type_unit)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FIXED", &
                          description="Specify if the center of the sphere should be fixed or"// &
                          " allowed to move", &
                          usage="FIXED <LOGICAL>", &
                          default_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_center_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_admm_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      NULLIFY (keyword)
      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="AUXILIARY_DENSITY_MATRIX_METHOD", &
                          description="Controls the auxiliary density matrix method (ADMM), which evaluates "// &
                          "Hartree-Fock exchange on a smaller auxiliary basis and adds an exchange correction.", &
                          n_keywords=1, n_subsections=1, repeats=.FALSE., &
                          citations=[Guidon2010])

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="ADMM_TYPE", &
         description="Named ADMM variant from the literature. This shortcut sets METHOD, "// &
         "ADMM_PURIFICATION_METHOD, and EXCH_SCALING_MODEL consistently for the selected variant.", &
         enum_c_vals=s2a("NONE", "ADMM1", "ADMM2", "ADMMS", "ADMMP", "ADMMQ"), &
         enum_desc=s2a("No short name is used, use specific definitions (default)", &
                       "ADMM1 method from Guidon2010", &
                       "ADMM2 method from Guidon2010", &
                       "ADMMS method from Merlot2014", &
                       "ADMMP method from Merlot2014", &
                       "ADMMQ method from Merlot2014"), &
         enum_i_vals=[no_admm_type, admm1_type, admm2_type, admms_type, admmp_type, admmq_type], &
         default_i_val=no_admm_type, &
         citations=[Guidon2010, Merlot2014])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="ADMM_PURIFICATION_METHOD", &
         description="Method that shall be used for wavefunction fitting. Use MO_DIAG for MD.", &
         enum_c_vals=s2a("NONE", "CAUCHY", "CAUCHY_SUBSPACE", "MO_DIAG", "MO_NO_DIAG", "MCWEENY", "NONE_DM"), &
         enum_i_vals=[do_admm_purify_none, do_admm_purify_cauchy, do_admm_purify_cauchy_subspace, &
                      do_admm_purify_mo_diag, do_admm_purify_mo_no_diag, &
                      do_admm_purify_mcweeny, do_admm_purify_none_dm], &
         enum_desc=s2a("Do not apply any purification", &
                       "Perform purification via general Cauchy representation", &
                       "Perform purification via Cauchy representation in occupied subspace", &
                       "Calculate MO derivatives via Cauchy representation by diagonalization", &
                       "Calculate MO derivatives via Cauchy representation by inversion", &
                       "Perform original McWeeny purification via matrix multiplications", &
                       "Do not apply any purification, works directly with density matrix"), &
         default_i_val=do_admm_purify_mo_diag)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="METHOD", &
         description="Method that shall be used for wavefunction fitting. Use BASIS_PROJECTION for MD.", &
         enum_c_vals=s2a("BASIS_PROJECTION", "BLOCKED_PROJECTION_PURIFY_FULL", "BLOCKED_PROJECTION", &
                         "CHARGE_CONSTRAINED_PROJECTION"), &
         enum_i_vals=[do_admm_basis_projection, do_admm_blocking_purify_full, do_admm_blocked_projection, &
                      do_admm_charge_constrained_projection], &
         enum_desc=s2a("Construct auxiliary density matrix from auxiliary basis.", &
                       "Construct auxiliary density from a blocked Fock matrix,"// &
                       " but use the original matrix for purification.", &
                       "Construct auxiliary density from a blocked Fock matrix.", &
                       "Construct auxiliary density from auxiliary basis enforcing charge constrain."), &
         default_i_val=do_admm_basis_projection)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="EXCH_SCALING_MODEL", &
         description="Scaling of the exchange correction calculated by the auxiliary density matrix.", &
         enum_c_vals=s2a("NONE", "MERLOT"), &
         enum_i_vals=[do_admm_exch_scaling_none, do_admm_exch_scaling_merlot], &
         enum_desc=s2a("No scaling is enabled, refers to methods ADMM1, ADMM2 or ADMMQ.", &
                       "Exchange scaling according to Merlot (2014)"), &
         default_i_val=do_admm_exch_scaling_none)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="EXCH_CORRECTION_FUNC", &
         description="Exchange functional used for the ADMM correction. It should be chosen consistently "// &
         "with the exchange functional in the main XC setup. LibXC implementations require linking with LibXC.", &
         enum_c_vals=s2a("DEFAULT", "PBEX", "NONE", "OPTX", "BECKE88X", &
                         "PBEX_LIBXC", "BECKE88X_LIBXC", "OPTX_LIBXC", "DEFAULT_LIBXC", "LDA_X_LIBXC"), &
         enum_i_vals=[do_admm_aux_exch_func_default, do_admm_aux_exch_func_pbex, &
                      do_admm_aux_exch_func_none, do_admm_aux_exch_func_opt, do_admm_aux_exch_func_bee, &
                      do_admm_aux_exch_func_pbex_libxc, do_admm_aux_exch_func_bee_libxc, &
                      do_admm_aux_exch_func_opt_libxc, do_admm_aux_exch_func_default_libxc, &
                      do_admm_aux_exch_func_sx_libxc], &
         enum_desc=s2a("Use PBE-based corrections according to the chosen interaction operator.", &
                       "Use PBEX functional for exchange correction.", &
                       "No correction: X(D)-x(d)-> 0.", &
                       "Use OPTX functional for exchange correction.", &
                       "Use Becke88X functional for exchange correction.", &
                       "Use PBEX functional (LibXC implementation) for exchange correction.", &
                       "Use Becke88X functional (LibXC implementation) for exchange correction.", &
                       "Use OPTX functional (LibXC implementation) for exchange correction.", &
                       "Use PBE-based corrections (LibXC where possible) to the chosen interaction operator.", &
                       "Use Slater X functional (LibXC where possible) for exchange correction."), &
         default_i_val=do_admm_aux_exch_func_default)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="optx_a1", &
                          description="OPTX a1 coefficient", &
                          default_r_val=1.05151_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="optx_a2", &
                          description="OPTX a2 coefficient", &
                          default_r_val=1.43169_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="optx_gamma", &
                          description="OPTX gamma coefficient", &
                          default_r_val=0.006_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="BLOCK_LIST", &
                          description="Specifies a list of atoms.", &
                          usage="BLOCK_LIST {integer} {integer} .. {integer}", &
                          n_var=-1, type_of_var=integer_t, repeats=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_FILTER", &
                          description="Define accuracy of DBCSR operations", &
                          usage="EPS_FILTER", default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_admm_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_density_fitting_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: print_key

      NULLIFY (keyword, print_key)
      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="DENSITY_FITTING", &
                          description="Setup parameters for density fitting (Bloechl charges or density derived "// &
                          "atomic point charges (DDAPC) charges)", &
                          n_keywords=7, n_subsections=0, repeats=.FALSE., &
                          citations=[Blochl1995])

      CALL keyword_create(keyword, __LOCATION__, name="NUM_GAUSS", &
                          description="Specifies the numbers of gaussian used to fit the QM density for each atomic site.", &
                          usage="NUM_GAUSS {integer}", &
                          n_var=1, type_of_var=integer_t, default_i_val=3)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PFACTOR", &
                          description="Specifies the progression factor for the gaussian exponent for each atomic site.", &
                          usage="PFACTOR {real}", &
                          n_var=1, type_of_var=real_t, default_r_val=1.5_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MIN_RADIUS", &
                          description="Specifies the smallest radius of the gaussian used in the fit. All other radius are"// &
                          " obtained with the progression factor.", &
                          usage="MIN_RADIUS {real}", &
                          unit_str="angstrom", n_var=1, type_of_var=real_t, default_r_val=0.5_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RADII", &
                          description="Specifies all the radius of the gaussian used in the fit for each atomic site. The use"// &
                          " of this keyword disables all other keywords of this section.", &
                          usage="RADII {real} {real} .. {real}", &
                          unit_str="angstrom", n_var=-1, type_of_var=real_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="GCUT", &
                          description="Cutoff for charge fit in G-space.", &
                          usage="GCUT {real}", &
                          n_var=1, type_of_var=real_t, default_r_val=SQRT(6.0_dp))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "program_run_info", &
                                       description="Controls the printing of basic information during the run", &
                                       print_level=high_print_level, add_last=add_last_numeric, filename="__STD_OUT__")

      CALL keyword_create(keyword, __LOCATION__, name="CONDITION_NUMBER", &
                          description="Prints information regarding the condition numbers of the A matrix (to be inverted)", &
                          usage="CONDITION_NUMBER <LOGICAL>", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)

   END SUBROUTINE create_density_fitting_section

! **************************************************************************************************
!> \brief creates the input section for the relativistic part
!> \param section the section to create
!> \author jens
! **************************************************************************************************
   SUBROUTINE create_relativistic_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="RELATIVISTIC", &
                          description="Scalar-relativistic correction for elements with an all-electron "// &
                          "potential (POTENTIAL ALL, usually with METHOD GAPW). Near a heavy nucleus the "// &
                          "inner electrons move at a sizeable fraction of the speed of light: s and p "// &
                          "orbitals contract, d and f orbitals expand, and this changes total energies, "// &
                          "d-band positions, band gaps and bond lengths. Use it from about the 3d "// &
                          "transition metals on (e.g. Zn, Ag, Au, Hg) and for core-level energies of any "// &
                          "element. Atoms with a pseudopotential are not changed, because the correction "// &
                          "is already in their pseudopotential; spin-orbit coupling is set in DFT%SOC. With "// &
                          "METHOD X2C every atom needs an all-electron potential.", &
                          n_keywords=3, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="METHOD", &
                          description="Relativistic Hamiltonian used for the correction. With DKH and ZORA, "// &
                          "CP2K solves the free atom of every element once with and once without relativity "// &
                          "and adds the difference to the kinetic-energy matrix on each atom; this correction "// &
                          "does not depend on the atomic positions or the cell, so it adds nothing to forces "// &
                          "and stress. X2C computes the correction for the whole system.", &
                          default_i_val=rel_none, &
                          enum_c_vals=s2a("NONE", "DKH", "ZORA", "X2C"), &
                          enum_i_vals=[rel_none, rel_dkh, rel_zora, rel_x2c], &
                          enum_desc=s2a("No relativistic correction.", &
                                        "Douglas-Kroll-Hess (DKH) Hamiltonian: an expansion in powers of "// &
                                        "the nuclear potential, up to the order set by DKH_ORDER.", &
                                        "Zeroth-order regular approximation (ZORA): the relativistic "// &
                                        "kinetic energy to lowest order of an expansion that stays finite "// &
                                        "at the nucleus; the type is set by ZORA_TYPE.", &
                                        "Exact two-component (X2C) Hamiltonian: the positive-energy "// &
                                        "part of the Dirac equation of the electrons in the field of all "// &
                                        "nuclei. It is computed for the whole system, not only for an "// &
                                        "isolated atom, and it enters forces and stress."), &
                          citations=[Douglas1974, Hess1986, vanLenthe1993, Dyall1997, Liu2009])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DKH_ORDER", &
                          description="Order of the Douglas-Kroll-Hess (DKH) Hamiltonian (0, 1, 2 or 3); a "// &
                          "higher order is more accurate. Order 2 is enough for valence electrons: order 3 "// &
                          "shifts the 6s and 5d energies of the Au atom by 0.02 eV and those of Zn by "// &
                          "0.001 eV. Order 3 matters for core levels of heavy elements. Orders 0 and 1 are "// &
                          "far from converged and are only for tests.", &
                          usage="DKH_ORDER 2", default_i_val=2)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ZORA_TYPE", &
                          description="Type of the zeroth-order regular approximation (ZORA), used with "// &
                          "METHOD ZORA. ZORA puts a fixed model potential (MP) of the free atom into its "// &
                          "kinetic energy instead of the self-consistent potential (van Wüllen), so the "// &
                          "correction does not change during the SCF. The model potential is the nuclear "// &
                          "attraction plus the Coulomb and exchange-correlation potential of a simple "// &
                          "electron density of the neutral atom.", &
                          usage="ZORA_TYPE SCMP", default_i_val=rel_sczora_mp, &
                          enum_c_vals=s2a("MP", "SCMP"), &
                          enum_desc=s2a("ZORA with the model potential (MP), without scaling. Core levels "// &
                                        "of heavy elements come out much too low (Au 1s: 10 %).", &
                                        "Scaled (SC) ZORA with the model potential (MP), van Lenthe et "// &
                                        "al. Every orbital energy of the free atom is divided by "// &
                                        "1 + ⟨ψ|p c²/(2c² − V)² p|ψ⟩ (ψ orbital, p momentum, c speed of "// &
                                        "light, V model potential), the norm of the relativistic wave "// &
                                        "function. This repairs the core levels (Au 1s within 0.2 % of "// &
                                        "DKH order 3); valence energies do not change."), &
                          enum_i_vals=[rel_zora_mp, rel_sczora_mp], &
                          citations=[vanLenthe1994, vanWullen1998])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_relativistic_section

! **************************************************************************************************
!> \brief creates the KG section
!> \param section ...
!> \author Martin Haeufel [2012.07]
! **************************************************************************************************
   SUBROUTINE create_kg_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: print_key, subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="KG_METHOD", &
                          description="Specifies the parameters for a Kim-Gordon-like partitioning"// &
                          " into molecular subunits", &
                          n_keywords=0, n_subsections=1, repeats=.FALSE., &
                          citations=[Iannuzzi2006, Brelaz1979, Andermatt2016])

      NULLIFY (keyword, subsection, print_key)

      ! add a XC section
      CALL create_xc_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! add LRI section
      CALL create_lrigpw_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL keyword_create(keyword, __LOCATION__, name="COLORING_METHOD", &
                          description="Which algorithm to use for coloring.", &
                          usage="COLORING_METHOD GREEDY", &
                          default_i_val=kg_color_dsatur, &
                          enum_c_vals=s2a("DSATUR", "GREEDY"), &
                          enum_desc=s2a("Maximum degree of saturation, relatively accurate", &
                                        "Greedy, fast coloring, less accurate"), &
                          enum_i_vals=[kg_color_dsatur, kg_color_greedy])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="TNADD_METHOD", &
                          description="Algorithm to use for the calculation of the nonadditive kinetic energy.", &
                          usage="TNADD_METHOD ATOMIC", &
                          default_i_val=kg_tnadd_embed, &
                          enum_c_vals=s2a("EMBEDDING", "RI_EMBEDDING", "ATOMIC", "NONE"), &
                          enum_desc=s2a("Use full embedding potential (see Iannuzzi et al)", &
                                        "Use full embedding potential with RI density fitting", &
                                        "Use sum of atomic model potentials", &
                                        "Do not use kinetic energy embedding"), &
                          enum_i_vals=[kg_tnadd_embed, kg_tnadd_embed_ri, kg_tnadd_atomic, kg_tnadd_none])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="INTEGRATION_GRID", &
                          description="Grid [small,medium,large,huge]to be used for the TNADD integration.", &
                          usage="INTEGRATION_GRID MEDIUM", &
                          default_c_val="MEDIUM")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL section_create(subsection, __LOCATION__, name="PRINT", &
                          description="Print section", &
                          n_keywords=0, n_subsections=1, repeats=.FALSE.)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "NEIGHBOR_LISTS", &
                                       description="Controls the printing of the neighbor lists.", &
                                       print_level=low_print_level, filename="__STD_OUT__", unit_str="angstrom")

      CALL keyword_create(keyword, __LOCATION__, &
                          name="SAB_ORB_FULL", &
                          description="Activates the printing of the full orbital "// &
                          "orbital neighbor lists.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="SAB_ORB_MOLECULAR", &
                          description="Activates the printing of the orbital "// &
                          "orbital neighbor lists for molecular subsets.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="SAC_KIN", &
                          description="Activates the printing of the orbital "// &
                          "atomic potential neighbor list.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(subsection, print_key)
      CALL section_release(print_key)

      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_kg_section

! **************************************************************************************************
!> \brief Create the BSSE section for counterpoise correction
!> \param section the section to create
!> \author teo
! **************************************************************************************************
   SUBROUTINE create_bsse_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="BSSE", &
                          description="This section is used to set up the BSSE calculation. "// &
                          "It also requires that for each atomic kind X a kind X_ghost is present, "// &
                          "with the GHOST keyword specified, in addition to the other required fields.", &
                          n_keywords=3, n_subsections=1, repeats=.FALSE.)

      NULLIFY (keyword, subsection)
      ! FRAGMENT SECTION
      CALL section_create(subsection, __LOCATION__, name="FRAGMENT", &
                          description="Specify the atom number belonging to this fragment.", &
                          n_keywords=2, n_subsections=0, repeats=.TRUE.)

      CALL keyword_create(keyword, __LOCATION__, name="LIST", &
                          description="Specifies a list of atoms.", &
                          usage="LIST {integer} {integer} .. {integer}", &
                          repeats=.TRUE., n_var=-1, type_of_var=integer_t)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! CONFIGURATION SECTION
      CALL section_create(subsection, __LOCATION__, name="CONFIGURATION", &
                          description="Specify additional parameters for the combinatorial configurations. "// &
                          "Use this section to manually specify charge and multiplicity of the fragments "// &
                          "and their combinations.", &
                          n_keywords=2, n_subsections=0, repeats=.TRUE.)

      CALL keyword_create(keyword, __LOCATION__, name="GLB_CONF", &
                          description="Specifies the global configuration using 1 or 0 for each fragment. "// &
                          "1 specifies the respective fragment as used, 0 as unused.", &
                          usage="GLB_CONF {integer} {integer} .. {integer}", &
                          n_var=-1, type_of_var=integer_t)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SUB_CONF", &
                          description="Specifies the subconfiguration using 1 or 0 belonging to the global configuration. "// &
                          "1 specifies the respective fragment as real, 0 as ghost.", &
                          usage="SUB_CONF {integer} {integer} .. {integer}", &
                          n_var=-1, type_of_var=integer_t)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="MULTIPLICITY", &
                          variants=["MULTIP"], &
                          description="Specify for each fragment the multiplicity. Two times the total spin plus one. "// &
                          "Specify 3 for a triplet, 4 for a quartet,and so on. Default is 1 (singlet) for an "// &
                          "even number and 2 (doublet) for an odd number of electrons.", &
                          usage="MULTIPLICITY 3", &
                          default_i_val=0) ! this default value is just a flag to get the above
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CHARGE", &
                          description="The total charge for each fragment.", &
                          usage="CHARGE -1", &
                          default_i_val=0)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL section_create(subsection, __LOCATION__, name="FRAGMENT_ENERGIES", &
                          description="This section contains the energies of the fragments already"// &
                          " computed. It is useful as a summary and specifically for restarting BSSE runs.", &
                          n_keywords=2, n_subsections=0, repeats=.TRUE.)
      CALL keyword_create(keyword, __LOCATION__, name="_DEFAULT_KEYWORD_", &
                          description="The energy computed for each fragment", repeats=.TRUE., &
                          usage="{REAL}", type_of_var=real_t)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_print_bsse_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_bsse_section

! **************************************************************************************************
!> \brief Create the print bsse section
!> \param section the section to create
!> \author teo
! **************************************************************************************************
   SUBROUTINE create_print_bsse_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(section_type), POINTER                        :: print_key

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="print", &
                          description="Section of possible print options in BSSE code.", &
                          n_keywords=0, n_subsections=1, repeats=.FALSE.)

      NULLIFY (print_key)
      CALL cp_print_key_section_create(print_key, __LOCATION__, "PROGRAM_RUN_INFO", &
                                       description="Controls the printing of information regarding the run.", &
                                       print_level=low_print_level, filename="__STD_OUT__")
      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "RESTART", &
                                       description="Controls the dumping of the restart file during BSSE runs. "// &
                                       "By default the restart is updated after each configuration calculation is "// &
                                       "completed.", &
                                       print_level=silent_print_level, common_iter_levels=0, &
                                       add_last=add_last_numeric, filename="")
      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)

   END SUBROUTINE create_print_bsse_section

! **************************************************************************************************
!> \brief input section for optional parameters for RIGPW
!> \param section the section to create
!> \author JGH [06.2017]
! **************************************************************************************************
   SUBROUTINE create_rigpw_section(section)
      TYPE(section_type), POINTER                        :: section

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="RIGPW", &
                          description="This section specifies optional parameters for RIGPW.", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE.)

!     CALL keyword_create(keyword, __LOCATION__, name="RI_OVERLAP_MATRIX", &
!                         description="Specifies whether to calculate the inverse or the "// &
!                         "pseudoinverse of the overlap matrix of the auxiliary "// &
!                         "basis set. Calculating the pseudoinverse is necessary "// &
!                         "for very large auxiliary basis sets, but more expensive. "// &
!                         "Using the pseudoinverse, consistent forces are not "// &
!                         "guaranteed yet.", &
!                         usage="RI_OVERLAP_MATRIX INVERSE", &
!                         enum_c_vals=s2a("INVERSE", "PSEUDO_INVERSE_SVD", "PSEUDO_INVERSE_DIAG", &
!                                         "AUTOSELECT"), &
!                         enum_desc=s2a("Calculate inverse of the overlap matrix.", &
!                                       "Calculate the pseuodinverse of the overlap matrix "// &
!                                       "using singular value decomposition.", &
!                                       "Calculate the pseudoinverse of the overlap matrix "// &
!                                       "by prior diagonalization.", &
!                                       "Choose automatically for each pair whether to "// &
!                                       "calculate the inverse or pseudoinverse based on the "// &
!                                       "condition number of the overlap matrix for each pair. "// &
!                                       "Calculating the pseudoinverse is much more expensive."), &
!                         enum_i_vals=(/do_lri_inv, do_lri_pseudoinv_svd, &
!                                       do_lri_pseudoinv_diag, do_lri_inv_auto/), &
!                         default_i_val=do_lri_inv)
!     CALL section_add_keyword(section, keyword)
!     CALL keyword_release(keyword)

   END SUBROUTINE create_rigpw_section

! **************************************************************************************************
!> \brief creates the multigrid
!> \param section             input section to create
!> \param create_subsections  indicates whether or not subsections INTERPOLATOR and RS_GRID
!>                            should be created
!> \author fawzi
! **************************************************************************************************
   SUBROUTINE create_mgrid_section(section, create_subsections)
      TYPE(section_type), POINTER                        :: section
      LOGICAL, INTENT(IN)                                :: create_subsections

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="mgrid", &
                          description="Controls the multigrid used by GPW/GAPW to represent densities, "// &
                          "potentials, and Gaussian products on real-space grids.", &
                          n_keywords=5, n_subsections=1, repeats=.FALSE.)
      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="NGRIDS", &
                          description="Number of multigrid levels. Smooth Gaussian products can be mapped to "// &
                          "coarser levels, while sharper products require finer levels.", &
                          usage="ngrids 1", default_i_val=4)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="cutoff", &
                          description= &
                          "Plane-wave cutoff of the finest real-space grid level. "// &
                          "Increasing this value improves the grid representation, but it is "// &
                          "not a substitute for converging the Gaussian basis set. "// &
                          "Default value for SE or DFTB calculation is 1.0 [Ry].", &
                          usage="cutoff 300", &
                          default_r_val=cp_unit_to_cp2k(value=280.0_dp, unit_str="Ry"), &
                          n_var=1, unit_str="Ry")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="progression_factor", &
                          description="Factor used to derive the cutoff of coarser multigrid levels when "// &
                          "they are not given explicitly.", &
                          usage="progression_factor <integer>", default_r_val=3._dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="commensurate", &
                          description="If the grids should be commensurate. If true overrides "// &
                          "the progression factor and the cutoffs of the sub grids", &
                          usage="commensurate", default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="realspace", &
                          description="If both rho and rho_gspace are needed ", &
                          usage="realspace", default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="REL_CUTOFF", &
                          variants=["RELATIVE_CUTOFF"], &
                          description="Controls to which multigrid level a Gaussian product is mapped. "// &
                          "It is the reference cutoff for a Gaussian with exponent alpha=1. Larger values "// &
                          "keep more Gaussian products on finer grids and can be important for accurate "// &
                          "energies, forces, stress tensors, and variable-cell simulations.", &
                          usage="RELATIVE_CUTOFF real", default_r_val=20.0_dp, &
                          unit_str="Ry")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MULTIGRID_SET", &
                          description="Activate a manual setting of the multigrids", &
                          usage="MULTIGRID_SET", default_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="SKIP_LOAD_BALANCE_DISTRIBUTED", &
                          description="Skips load balancing on distributed multigrids.  "// &
                          "Memory usage is O(p) so may be used "// &
                          "for all but the very largest runs.", &
                          usage="SKIP_LOAD_BALANCE_DISTRIBUTED", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
!    CALL keyword_create(keyword, __LOCATION__, name="SKIP_LOAD_BALANCE_DISTRIBUTED",&
!         description="Skip load balancing on distributed multigrids, which might be memory intensive."//&
!                     "If not explicitly specified, runs using more than 1024 MPI tasks will default to .TRUE.",&
!         usage="SKIP_LOAD_BALANCE_DISTRIBUTED", default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)

      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MULTIGRID_CUTOFF", &
                          variants=["CUTOFF_LIST"], &
                          description="List of cutoff values to set up multigrids manually", &
                          usage="MULTIGRID_CUTOFF 200.0 100.0 ", &
                          n_var=-1, &
                          type_of_var=real_t, &
                          unit_str="Ry")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      IF (create_subsections) THEN
         NULLIFY (subsection)
         CALL create_rsgrid_section(subsection)
         CALL section_add_subsection(section, subsection)
         CALL section_release(subsection)

         NULLIFY (subsection)
         CALL create_interp_section(subsection)
         CALL section_add_subsection(section, subsection)
         CALL section_release(subsection)
      END IF
   END SUBROUTINE create_mgrid_section

! **************************************************************************************************
!> \brief creates the interpolation section
!> \param section ...
!> \author tlaino
! **************************************************************************************************
   SUBROUTINE create_interp_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: print_key

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="interpolator", &
                          description="kind of interpolation used between the multigrids", &
                          n_keywords=5, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword, print_key)

      CALL keyword_create(keyword, __LOCATION__, name="kind", &
                          description="The interpolator to use. SPLINE3 automatically enables commensurate grids.", &
                          usage="kind spline3", &
                          default_i_val=pw_interp, &
                          enum_c_vals=s2a("pw", "spline3"), &
                          enum_i_vals=[pw_interp, spline3_pbc_interp])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="safe_computation", &
                          description="if a non unrolled calculation is to be performed in parallel", &
                          usage="safe_computation OFF", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="aint_precond", &
                          description="the approximate inverse to use to get the starting point"// &
                          " for the linear solver of the spline3 methods", &
                          usage="aint_precond copy", &
                          default_i_val=precond_spl3_aint, &
                          enum_c_vals=s2a("copy", "spl3_nopbc_aint1", "spl3_nopbc_aint2", &
                                          "spl3_nopbc_precond1", "spl3_nopbc_precond2", "spl3_nopbc_precond3"), &
                          enum_i_vals=[no_precond, precond_spl3_aint, precond_spl3_aint2, &
                                       precond_spl3_1, precond_spl3_2, precond_spl3_3])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="precond", &
                          description="The preconditioner used"// &
                          " for the linear solver of the spline3 methods", &
                          usage="PRECOND copy", &
                          default_i_val=precond_spl3_3, &
                          enum_c_vals=s2a("copy", "spl3_nopbc_aint1", "spl3_nopbc_aint2", &
                                          "spl3_nopbc_precond1", "spl3_nopbc_precond2", "spl3_nopbc_precond3"), &
                          enum_i_vals=[no_precond, precond_spl3_aint, precond_spl3_aint2, &
                                       precond_spl3_1, precond_spl3_2, precond_spl3_3])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="eps_x", &
                          description="accuracy on the solution for spline3 the interpolators", &
                          usage="eps_x 1.e-15", default_r_val=1.e-10_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="eps_r", &
                          description="accuracy on the residual for spline3 the interpolators", &
                          usage="eps_r 1.e-15", default_r_val=1.e-10_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="max_iter", &
                          variants=['maxiter'], &
                          description="the maximum number of iterations", &
                          usage="max_iter 200", default_i_val=100)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (print_key)
      CALL cp_print_key_section_create(print_key, __LOCATION__, "conv_info", &
                                       description="if convergence information about the linear solver"// &
                                       " of the spline methods should be printed", &
                                       print_level=medium_print_level, each_iter_names=s2a("SPLINE_FIND_COEFFS"), &
                                       each_iter_values=[10], filename="__STD_OUT__", &
                                       add_last=add_last_numeric)
      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)

   END SUBROUTINE create_interp_section

! **************************************************************************************************
!> \brief creates the sic (self interaction correction) section
!> \param section ...
!> \author fawzi
! **************************************************************************************************
   SUBROUTINE create_sic_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="sic", &
                          description="parameters for the self interaction correction", &
                          n_keywords=6, n_subsections=0, repeats=.FALSE., &
                          citations=[VandeVondele2005b, Perdew1981, Avezac2005])

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SIC_SCALING_A", &
                          description="Scaling of the coulomb term in sic [experimental]", &
                          usage="SIC_SCALING_A 0.5", &
                          citations=[VandeVondele2005b], &
                          default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SIC_SCALING_B", &
                          description="Scaling of the xc term in sic [experimental]", &
                          usage="SIC_SCALING_B 0.5", &
                          citations=[VandeVondele2005b], &
                          default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SIC_METHOD", &
                          description="Method used to remove the self interaction", &
                          usage="SIC_METHOD MAURI_US", &
                          default_i_val=sic_none, &
                          enum_c_vals=s2a("NONE", "MAURI_US", "MAURI_SPZ", "AD", "EXPLICIT_ORBITALS"), &
                          enum_i_vals=[sic_none, sic_mauri_us, sic_mauri_spz, sic_ad, sic_eo], &
                          enum_desc=s2a("Do not apply a sic correction", &
                                        "Employ a (scaled) correction proposed by Mauri and co-workers"// &
                                        " on the spin density / doublet unpaired orbital", &
                                        "Employ a (scaled) Perdew-Zunger expression"// &
                                        " on the spin density / doublet unpaired orbital", &
                                        "The average density correction", &
                                        "(scaled) Perdew-Zunger correction explicitly on a set of orbitals."), &
                          citations=[VandeVondele2005b, Perdew1981, Avezac2005])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ORBITAL_SET", &
                          description="Type of orbitals treated with the SIC", &
                          usage="ORBITAL_SET ALL", &
                          default_i_val=sic_list_unpaired, &
                          enum_c_vals=s2a("UNPAIRED", "ALL"), &
                          enum_desc=s2a("correction for the unpaired orbitals only, requires a restricted open shell calculation", &
                                        "correction for all orbitals, requires a LSD or ROKS calculation"), &
                          enum_i_vals=[sic_list_unpaired, sic_list_all])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_sic_section

! **************************************************************************************************
!> \brief creates the low spin roks section
!> \param section ...
!> \author Joost VandeVondele
! **************************************************************************************************
   SUBROUTINE create_low_spin_roks_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="LOW_SPIN_ROKS", &
                          description="Specify the details of the low spin ROKS method. "// &
                          "In particular, one can specify various terms added to the energy of the high spin roks configuration"// &
                          " with an energy scaling factor, and a prescription of the spin state. "// &
                          "With METHOD GAPW, energies and orbital derivatives are supported for LDA/GGA, "// &
                          "hybrids (without ADMM), tau-dependent meta-GGAs, and molecular GauXC/Skala. "// &
                          "Nuclear forces, analytical stress, and native-grid Skala are not supported with GAPW. "// &
                          "The GauXC path requires isolated all-electron calculations with HOST execution.", &
                          n_keywords=6, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_SCALING", &
                          description="The scaling factors for each term added to the total energy. "// &
                          "This list should contain one number for each term added to the total energy.", &
                          usage="ENERGY_SCALING 1.0 -1.0 ", &
                          n_var=-1, type_of_var=real_t, repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, name="SPIN_CONFIGURATION", &
         description="For each singly occupied orbital, specify if this should be an alpha (=1) or a beta (=2) orbital. "// &
         "This keyword should be repeated, each repetition corresponding to an additional term.", &
         usage="SPIN_CONFIGURATION 1 2", &
         n_var=-1, type_of_var=integer_t, repeats=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_low_spin_roks_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_rtp_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: print_key, print_section, subsection

      NULLIFY (keyword)
      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="REAL_TIME_PROPAGATION", &
                          description="Parameters needed to set up the real time propagation"// &
                          " for the electron dynamics. This currently works only in the NVE ensemble.", &
                          n_keywords=4, n_subsections=4, repeats=.FALSE., &
                          citations=[Kunert2003, Andermatt2016, Mattiat2022])

      CALL keyword_create(keyword, __LOCATION__, name="MAX_ITER", &
                          description="Maximal number of iterations for the self consistent propagator loop.", &
                          usage="MAX_ITER 10", &
                          default_i_val=10)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_ITER", &
                          description="Convergence criterion for the self consistent propagator loop.", &
                          usage="EPS_ITER 1.0E-5", &
                          default_r_val=1.0E-7_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ASPC_ORDER", &
                          description="Specifies how many steps will be used for extrapolation. "// &
                          "One will be always used which is means X(t+dt)=X(t)", &
                          usage="ASPC_ORDER 3", &
                          default_i_val=3)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAT_EXP", &
                          description="Which method should be used to calculate the exponential"// &
                          " in the propagator. It is recommended to use BCH when employing density_propagation "// &
                          "and ARNOLDI otherwise.", &
                          usage="MAT_EXP TAYLOR", default_i_val=do_arnoldi, &
                          enum_c_vals=s2a("TAYLOR", "PADE", "ARNOLDI", "BCH", "EXACT"), &
                          enum_i_vals=[do_taylor, do_pade, do_arnoldi, do_bch, do_exact], &
                          enum_desc=s2a("exponential is evaluated using scaling and squaring in combination"// &
                                        " with a taylor expansion of the exponential.", &
                                        "uses scaling and squaring together with the pade approximation", &
                                        "uses arnoldi subspace algorithm to compute exp(H)*MO directly, can't be used in "// &
                                        "combination with Crank Nicholson or density propagation", &
                                        "Uses a Baker-Campbell-Hausdorff expansion to propagate the density matrix,"// &
                                        " only works for density propagation", &
                                        "Uses diagonalisation of the exponent matrices to determine the "// &
                                        "matrix exponential exactly. Only implemented for "// &
                                        "[RTBSE](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE). "// &
                                        "The linearized propagation runs RK4 and does not read "// &
                                        "[MAT_EXP](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.MAT_EXP), "// &
                                        "[EXP_ACCURACY](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.EXP_ACCURACY) "// &
                                        "or [MAX_ITER](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.MAX_ITER)."))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DENSITY_PROPAGATION", &
                          description="The density matrix is propagated instead of the molecular orbitals. "// &
                          "This can allow a linear scaling simulation. The density matrix is filtered with "// &
                          "the threshold based on the EPS_FILTER keyword from the LS_SCF section", &
                          usage="DENSITY_PROPAGATION .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SC_CHECK_START", &
                          description="Specifies how many iteration steps will be done without "// &
                          "a check for self consistency. Can save some time in big calculations.", &
                          usage="SC_CHECK_START 3", &
                          default_i_val=0)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EXP_ACCURACY", &
                          description="Accuracy for the taylor and pade approximation. "// &
                          "This is only an upper bound bound since the norm used for the guess "// &
                          "is an upper bound for the needed one.", &
                          usage="EXP_ACCURACY 1.0E-6", &
                          default_r_val=1.0E-9_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PROPAGATOR", &
                          description="Which propagator should be used for the orbitals", &
                          usage="PROPAGATOR ETRS", default_i_val=do_etrs, &
                          enum_c_vals=s2a("ETRS", "CN", "EM"), &
                          enum_i_vals=[do_etrs, do_cn, do_em], &
                          enum_desc=s2a("enforced time reversible symmetry", &
                                        "Crank Nicholson propagator", &
                                        "Exponential midpoint propagator"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="INITIAL_WFN", &
                          description="Controls the initial WFN used for propagation. "// &
                          "Note that some energy contributions may not be "// &
                          "initialized in the restart cases, for instance "// &
                          "electronic entropy energy in the case of smearing.", &
                          usage="INITIAL_WFN SCF_WFN", default_i_val=use_scf_wfn, &
                          enum_c_vals=s2a("SCF_WFN", "RESTART_WFN", "RT_RESTART"), &
                          enum_i_vals=[use_scf_wfn, use_restart_wfn, use_rt_restart], &
                          enum_desc=s2a("An SCF run is performed to get the initial state.", &
                                        "A wavefunction from a previous SCF is propagated. Especially useful,"// &
                                        " if electronic constraints or restraints are used in the previous calculation, "// &
                                        "since these do not work in the rtp scheme.", &
                                        "use the wavefunction of a real time propagation/ehrenfest run. The "// &
                                        "linearized RT-BSE (LINEARIZED_BSE_PROPAGATION in "// &
                                        "[RTBSE](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE)) "// &
                                        "continues from the step its restart files store, checked before the SCF; "// &
                                        "without any restart file it warns and starts from the SCF. It aborts on a "// &
                                        "set that does not fit the run, such as an incomplete or unreadable set or "// &
                                        "one written with another "// &
                                        "[KERNEL](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE.KERNEL), "// &
                                        "TDA setting, delta kick, number of spins or, without "// &
                                       "[AUTO_TIMESTEP](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE.AUTO_TIMESTEP), "// &
                                        "time step."))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="APPLY_WFN_MIX_INIT_RESTART", &
                          description="If set to True and in the case of INITIAL_WFN=RESTART_WFN, call the "// &
                          "DFT%PRINT%WFN_MIX section to mix the read initial wfn. The starting wave-function of the "// &
                          "RTP will be the mixed one. Setting this to True without a defined WFN_MIX section will "// &
                          "not do anything as defining a WFN_MIX section without this keyword for RTP run with "// &
                          "INITIAL_WFN=RESTART_WFN. Note that if INITIAL_WFN=SCF_WFN, this keyword is not needed to "// &
                          "apply the mixing defined in the WFN_MIX section. Default is False.", &
                          usage="APPLY_WFN_MIX_INIT_RESTART", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LOCALIZE_INITIAL_WFN", &
                          description="Replace the occupied orbitals of the initial wavefunction by "// &
                          "localized orbitals, computed as requested in the DFT%LOCALIZE section, "// &
                          "before the propagation starts. Applies to INITIAL_WFN SCF_WFN and RESTART_WFN; "// &
                          "with RESTART_WFN the localization is done before APPLY_WFN_MIX_INIT_RESTART, so that "// &
                          "WFN_MIX acts on the localized orbitals. The rotation is unitary within orbitals "// &
                          "of equal occupation: the density matrix and all observables are unchanged, "// &
                          "only the orbital representation of the propagated wavefunction differs. "// &
                          "Ignored with INITIAL_WFN RT_RESTART and in the linear scaling propagation.", &
                          usage="LOCALIZE_INITIAL_WFN", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="APPLY_DELTA_PULSE", &
                          description="Applies a delta kick to the initial wfn (only RTP for now - the EMD"// &
                          " case is not yet implemented). In TDDFT, only works for "// &
                          "[INITIAL_WFN](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.INITIAL_WFN) SCF_WFN. "// &
                          "The linearized RT-BSE (LINEARIZED_BSE_PROPAGATION in "// &
                          "[RTBSE](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE)) is driven by this kick "// &
                          "or by a [DFT%EFIELD](#CP2K_INPUT.FORCE_EVAL.DFT.EFIELD), not both; a continuation sets it as "// &
                          "the continued run did and does not apply the kick again.", &
                          usage="APPLY_DELTA_PULSE", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="APPLY_DELTA_PULSE_MAG", &
                          description="Applies a magnetic delta kick to the initial wfn (only RTP for now - the EMD"// &
                          " case is not yet implemented). Only work for INITIAL_WFN=SCF_WFN", &
                          usage="APPLY_DELTA_PULSE_MAG", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="VELOCITY_GAUGE", &
                          description="Perform propagation in the velocity gauge using the explicit vector potential"// &
                          " only a constant vector potential as of now (corresponding to a delta-pulse)."// &
                          " uses DELTA_PULSE_SCALE and DELTA_PULSE_DIRECTION to define the vector potential", &
                          usage="VELOCITY_GAUGE T", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="GAUGE_ORIG", &
                          description="Define gauge origin for magnetic perturbation", &
                          usage="GAUGE_ORIG COM", &
                          enum_c_vals=s2a("COM", "COAC", "USER_DEFINED", "ZERO"), &
                          enum_desc=s2a("Use Center of Mass", &
                                        "Use Center of Atomic Charges", &
                                        "Use User Defined Point (Keyword:REF_POINT)", &
                                        "Use Origin of Coordinate System"), &
                          enum_i_vals=[use_mom_ref_com, &
                                       use_mom_ref_coac, &
                                       use_mom_ref_user, &
                                       use_mom_ref_zero], &
                          default_i_val=use_mom_ref_com)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="GAUGE_ORIG_MANUAL", &
                          description="Manually defined gauge origin for magnetic perturbation [in Bohr!]", &
                          usage="GAUGE_ORIG_MANUAL x y z", &
                          repeats=.FALSE., &
                          n_var=3, default_r_vals=[0._dp, 0._dp, 0._dp], &
                          type_of_var=real_t, &
                          unit_str='bohr')
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="VG_COM_NL", &
                          description="apply gauge transformed non-local potential term"// &
                          " only affects VELOCITY_GAUGE=.TRUE.", &
                          usage="VG_COM_NL T", &
                          default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="COM_NL", &
                          description="Include non-local commutator for periodic delta pulse."// &
                          " only affects PERIODIC=.TRUE.", &
                          usage="COM_NL", &
                          default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LEN_REP", &
                          description="Use length representation delta pulse (in conjunction with PERIODIC T)."// &
                          " This corresponds to a 1st order perturbation in the length gauge."// &
                          " Note that this is NOT compatible with a periodic calculation!"// &
                          " Uses the reference point defined in DFT%PRINT%MOMENTS ", &
                          usage="LEN_REP T", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PERIODIC", &
                          description="Apply a delta-kick that is compatible with periodic boundary conditions"// &
                          " for any value of DELTA_PULSE_SCALE. Uses perturbation theory for the preparation of"// &
                          " the initial wfn with the velocity operator as perturbation."// &
                          " If LEN_REP is .FALSE. this corresponds to a first order velocity gauge."// &
                          " Note that the pulse is only applied when INITIAL_WFN is set to SCF_WFN,"// &
                          " and not for restarts (RT_RESTART).", &
                          usage="PERIODIC", &
                          default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LOCALIZE", &
                          description="Localise the Molecular orbitals each n steps "// &
                          "real-time propagated TDDFT, 0 means never localise", &
                          usage="LOCALIZE", default_i_val=0)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DELTA_PULSE_DIRECTION", &
                          description="Direction of the applied electric field. The k vector is given as"// &
                          " 2*Pi*[i,j,k]*inv(h_mat), which for PERIODIC .FALSE. yields exp(ikr) periodic with"// &
                          " the unit cell, only if DELTA_PULSE_SCALE is set to unity. For an orthorhombic cell"// &
                          " [1,0,0] yields [2*Pi/L_x,0,0]. For small cells, this results in a very large kick.", &
                          usage="DELTA_PULSE_DIRECTION 1 1 1", n_var=3, default_i_vals=[1, 0, 0], &
                          type_of_var=integer_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DELTA_PULSE_SCALE", &
                          description="Scale the k vector, which for PERIODIC .FALSE. results in exp(ikr) no"// &
                          " longer being periodic with the unit cell. The norm of k is the strength of the"// &
                          " applied electric field in atomic units.", &
                          usage="DELTA_PULSE_SCALE 0.01 ", n_var=1, default_r_val=0.001_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="HFX_BALANCE_IN_CORE", &
                          description="If HFX is used, this keyword forces a redistribution/recalculation"// &
                          " of the integrals, balanced with respect to the in core steps.", &
                          usage="HFX_BALANCE_IN_CORE", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MCWEENY_MAX_ITER", &
                          description="Determines the maximum amount of McWeeny steps used after each converged"// &
                          " step in density propagation", &
                          usage="MCWEENY_MAX_ITER 2", default_i_val=1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="ACCURACY_REFINEMENT", &
         description="If using density propagation some parts should be calculated with a higher accuracy than the rest"// &
         " to reduce numerical noise. This factor determines by how much the filtering threshold is"// &
         " reduced for these calculations.", &
         usage="ACCURACY_REFINEMENT", default_i_val=100)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MCWEENY_EPS", &
                          description="Threshold after which McWeeny is terminated", &
                          usage="MCWEENY_EPS 0.00001", &
                          default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (print_section)
      CALL section_create(print_section, __LOCATION__, name="PRINT", &
                          description="Section of possible print options for an RTP runs", &
                          repeats=.FALSE.)

      NULLIFY (print_key)
      CALL cp_print_key_section_create(print_key, __LOCATION__, "PROGRAM_RUN_INFO", &
                                       description="Controls the printing within real time propagation and Eherenfest dynamics", &
                                       print_level=low_print_level, filename="__STD_OUT__")
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      CALL cp_print_key_section_create( &
         print_key, __LOCATION__, "RESTART", &
         description="Controls the writing of the restart files during rtp: the latest wavefunction, or the "// &
         "density matrix in density propagation. See also "// &
         "[RESTART_HISTORY](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.PRINT.RESTART_HISTORY). "// &
         "In the linearized [RTBSE](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE) (its "// &
         "[LINEARIZED_BSE_PROPAGATION](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE.LINEARIZED_BSE_PROPAGATION)), "// &
         "every write is a set of files stamped with its step (`.step-<n>`), which counts as written once the "// &
         "file ending in `.info` names it; the newest earlier sets, as many as this section's "// &
         "[BACKUP_COPIES](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.PRINT.RESTART.BACKUP_COPIES), "// &
         "are kept under their own stamps (no `.bak-<n>` rotation), and a continuation with "// &
         "[INITIAL_WFN](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.INITIAL_WFN) RT_RESTART falls back "// &
         "to the newest complete set.", &
         print_level=low_print_level, common_iter_levels=3, &
         each_iter_names=s2a("MD"), each_iter_values=[20], &
         add_last=add_last_numeric, filename="RESTART", do_backup=.TRUE.)
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "RESTART_HISTORY", &
                                       description="Dumps unique wavefunction restart files during the run, "// &
                                       "keeping all of them. In density propagation it dumps the density "// &
                                       "matrix instead. For the latest wavefunction restart file, see RESTART.", &
                                       print_level=low_print_level, common_iter_levels=0, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[500], &
                                       filename="RESTART", do_backup=.TRUE.)
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "FIELD", &
                                       description="Print the time-dependent electric field applied during an EMD "// &
                                       "simulation, in atomic units. With "// &
                                       "[VELOCITY_GAUGE](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.VELOCITY_GAUGE) "// &
                                       "and in SBE, the vector potential follows in three more columns.", &
                                       print_level=high_print_level, common_iter_levels=1, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[1], &
                                       filename="FIELD")
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      CALL create_projection_rtp_section(print_key)
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "CURRENT_INT", &
                                       description="Print the integral of the current density (only if the"// &
                                       " imaginary part of the density is NOT zero). "// &
                                       "For SBE, print current per unit cell, summed over spins.", &
                                       print_level=high_print_level, common_iter_levels=1, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[1], &
                                       filename="rtp_j_int")
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "CURRENT", &
                                       description="Print the current during an EMD simulation to cube files.", &
                                       print_level=high_print_level, common_iter_levels=0, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[20], &
                                       filename="current", do_backup=.TRUE.)
      CALL keyword_create(keyword, __LOCATION__, name="STRIDE", &
                          description="The stride (X,Y,Z) used to write the cube file "// &
                          "(larger values result in smaller cube files). You can provide 3 numbers (for X,Y,Z) or"// &
                          " 1 number valid for all components.", &
                          usage="STRIDE 2 2 2", n_var=-1, default_i_vals=[2, 2, 2], type_of_var=integer_t)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      ! Marek : Add print option for ASCII density files - DEVELOPMENT ONLY?
      CALL cp_print_key_section_create(print_key, __LOCATION__, "DENSITY_MATRIX", &
                                       description="Prints the density matrix at iterations in clear text to a file", &
                                       print_level=high_print_level, common_iter_levels=0, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[1], &
                                       filename="rho")
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)
      ! Marek : Moments ASCII print
      CALL cp_print_key_section_create(print_key, __LOCATION__, "MOMENTS", &
                                       description="Prints the time-dependent electronic moments at "// &
                                       "iterations in clear text to a file.", &
                                       print_level=high_print_level, common_iter_levels=1, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[1], &
                                       filename="__STD_OUT__")
      CALL keyword_create(keyword, __LOCATION__, name="REFERENCE", &
                          variants=s2a("REF"), &
                          description="Define the reference point for the calculation of the electrostatic moment.", &
                          usage="REFERENCE COM", &
                          enum_c_vals=s2a("COM", "COAC", "USER_DEFINED", "ZERO"), &
                          enum_desc=s2a("Use Center of Mass", &
                                        "Use Center of Atomic Charges", &
                                        "Use User Defined Point (Keyword:REFERENCE_POINT)", &
                                        "Use Origin of Coordinate System"), &
                          enum_i_vals=[use_mom_ref_com, &
                                       use_mom_ref_coac, &
                                       use_mom_ref_user, &
                                       use_mom_ref_zero], &
                          default_i_val=use_mom_ref_coac)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="REFERENCE_POINT", &
                          variants=s2a("REF_POINT"), &
                          description="Fixed reference point for the calculations of the electrostatic moment.", &
                          usage="REFERENCE_POINT x y z", &
                          repeats=.FALSE., &
                          n_var=3, default_r_vals=[0._dp, 0._dp, 0._dp], &
                          type_of_var=real_t, &
                          unit_str='angstrom')
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)
      ! Marek : Fourier transform of MOMENTS ASCII print
      CALL cp_print_key_section_create(print_key, __LOCATION__, "MOMENTS_FT", &
                                       description="Prints the calculated Fourier transform of "// &
                                       "time-dependent moments. For calculations with real time pulse (not delta kick) "// &
                                       "can be supplied with starting time.", &
                                       print_level=medium_print_level, common_iter_levels=0, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[1], &
                                       filename="MOMENTS_FT")
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)
      ! Marek : Chosen element of (Fourier transformed) polarizability tensor (energy dependent) - text format
      CALL cp_print_key_section_create(print_key, __LOCATION__, "POLARIZABILITY", &
                                       description="Prints the chosen element of the energy dependent polarizability tensor "// &
                                       "to a specified file. The tensor is calculated as ratio of "// &
                                       "Fourier transform of the dipole "// &
                                       "moment trace and Fourier transform of the applied field "// &
                                       "(for delta kick, constant real field is applied.", &
                                       print_level=medium_print_level, common_iter_levels=0, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[1], &
                                       filename="POLARIZABILITY")
      CALL keyword_create(keyword, __LOCATION__, "ELEMENT", &
                          description="Specifies the element of polarizability which is to be printed out "// &
                          "(indexing starts at 1). If not explicitly provided, RTBSE code tries to guess "// &
                          "the optimal values - for applied electric field (both delta pulse and RT field) "// &
                          "with only a single non-zero cartesian component, prints the 3 trivially available elements.", &
                          type_of_var=integer_t, default_i_vals=[1, 1], n_var=2, usage="ELEMENT 1 1", repeats=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)
      ! Liouvillian eigenvalue diagnostic (linearized RT-BSE, TDA and ABBA)
      CALL cp_print_key_section_create(print_key, __LOCATION__, "LIOUVILLIAN_EIG", &
                                       description="Writes the excitation energies of RTBSE%DIAGNOSE_LIOUVILLIAN_EIG, "// &
                                       "computed once at initialization without propagation, in atomic units and eV.", &
                                       print_level=medium_print_level, common_iter_levels=0, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[1], &
                                       filename="LIOUVILLIAN_EIG")
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "E_CONSTITUENTS", &
                                       description="Print the energy constituents (relevant to RTP) which make up "// &
                                       "the Total Energy", &
                                       print_level=high_print_level, common_iter_levels=1, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[1], &
                                       filename="rtp")
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      ! RTBSE subsection
      NULLIFY (subsection)
      CALL create_rtbse_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)
      ! FT subsection
      CALL create_ft_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! SBE subsection
      NULLIFY (subsection)
      CALL create_strong_field_section(subsection)
      ! SBE PRINT keys
      CALL create_sbe_print_keys(print_section)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! Add the print section
      CALL section_add_subsection(section, print_section)
      CALL section_release(print_section)

   END SUBROUTINE create_rtp_section
! **************************************************************************************************
!> \brief Creates the subsection for specialized options of RTBSE code
!> \param section The created RTBSE section
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE create_rtbse_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      NULLIFY (keyword, subsection)
      CPASSERT(.NOT. ASSOCIATED(section))

      CALL section_create(section, __LOCATION__, name="RTBSE", &
                          description="Controls options for the real-time Bethe-Salpeter (RTBSE) propagation. "// &
                          "Note that running RTBSE requires previous low-scaling "// &
                          "[GW](#CP2K_INPUT.FORCE_EVAL.PROPERTIES.BANDSTRUCTURE.GW) calculation and "// &
                          "[RUN_TYPE](#CP2K_INPUT.GLOBAL.RUN_TYPE) RT_PROPAGATION. More details, including a "// &
                          "description of the output files, are available in "// &
                          "the [methods](../../../../methods/properties/optical/rtbse) section of the documentation.", &
                          repeats=.FALSE., citations=[Marek2025])

      ! Marek : Controlling flow to RTBSE
      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Which method is used for the time propagation of electronic structure. "// &
                          "By default, use the TDDFT method. Can also choose RT-BSE method, which propagates the lesser "// &
                          "Green's function instead of density matrix/molecular orbitals.", &
                          usage="&RTBSE TDDFT", &
                          default_i_val=rtp_method_tddft, &
                          lone_keyword_i_val=rtp_method_bse, &
                          enum_c_vals=s2a("TDDFT", "RTBSE"), &
                          enum_i_vals=[rtp_method_tddft, rtp_method_bse], &
                          enum_desc=s2a("Use TDDFT for density matrix/MO propagation.", &
                                        "Use RT-BSE for Green's function propagation"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! Marek : Development option - run GWBSE starting from the KS Hamiltonian
      CALL keyword_create(keyword, __LOCATION__, name="RTBSE_HAMILTONIAN", &
                          description="Which Hamiltonian to use as the single-particle Hamiltonian"// &
                          " in the Green's propagator of the full RT-BSE. The linearized RT-BSE refuses it"// &
                          " and takes its energies from "// &
                          "[RTBSE%KERNEL%ENERGIES](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE.KERNEL.ENERGIES).", &
                          usage="RTBSE_HAMILTONIAN GW", &
                          default_i_val=rtp_bse_ham_gw, &
                          enum_c_vals=s2a("KS", "GW", "KS_FREE"), &
                          enum_i_vals=[rtp_bse_ham_ks, rtp_bse_ham_gw, rtp_bse_ham_ks_free], &
                          enum_desc=s2a("Use Kohn-Sham Hamiltonian for Green's propagation.", &
                                        "Use GW Hamiltonian for Green's function propagation. The GW "// &
                                        "eigenvalues from the highest-level GW flavor will be picked.", &
                                        "Use Kohn-Sham Hamiltonian and neglect interaction terms "// &
                                        "(Hartree and Fock exchange) in the Green's function propagation."))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! Switch for linearized rtbse propagation
      CALL keyword_create(keyword, __LOCATION__, name="LINEARIZED_BSE_PROPAGATION", &
                          variants=s2a("LRRTBSE"), &
                          description="Linearizes the BSE propagation, whose response is then linear in its "// &
                          "perturbation: the electric delta kick "// &
                          "[APPLY_DELTA_PULSE](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.APPLY_DELTA_PULSE) "// &
                          "or a [DFT%EFIELD](#CP2K_INPUT.FORCE_EVAL.DFT.EFIELD) with "// &
                          "[ENVELOP](#CP2K_INPUT.FORCE_EVAL.DFT.EFIELD.ENVELOP) GAUSSIAN or CUSTOM. "// &
                          "The linearized propagation needs "// &
                          "[SUBSYS%CELL%PERIODIC](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL.PERIODIC) NONE, "// &
                          "does not support "// &
                          "[APPLY_DELTA_PULSE_MAG](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.APPLY_DELTA_PULSE_MAG), "// &
                          "[VELOCITY_GAUGE](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.VELOCITY_GAUGE) "// &
                          "or a nonzero "// &
                          "[MOTION%MD%STEP_START_VAL](#CP2K_INPUT.MOTION.MD.STEP_START_VAL), "// &
                          "runs RK4 and does not read "// &
                          "[MAT_EXP](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.MAT_EXP), "// &
                          "[EXP_ACCURACY](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.EXP_ACCURACY) "// &
                          "or [MAX_ITER](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.MAX_ITER). "// &
                          "A run is continued with INITIAL_WFN RT_RESTART.", &
                          usage="LINEARIZED_BSE_PROPAGATION .T.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! Energy cutoff (occupied) for active MO window in linearized RT-BSE
      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_CUTOFF_OCC", &
                          description="Energy cutoff (relative to HOMO) defining the lowest "// &
                          "occupied molecular orbital included in the active MO window of the "// &
                          "linearized RT-BSE propagation. Only used when "// &
                          "LINEARIZED_BSE_PROPAGATION=.TRUE.. A non-positive value disables the "// &
                          "occupied truncation.", &
                          usage="ENERGY_CUTOFF_OCC 5.0", &
                          unit_str="eV", &
                          default_r_val=-1.0_dp/evolt)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! Energy cutoff (empty) for active MO window in linearized RT-BSE
      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_CUTOFF_EMPTY", &
                          description="Energy cutoff (relative to LUMO) defining the highest "// &
                          "virtual molecular orbital included in the active MO window of the "// &
                          "linearized RT-BSE propagation. Only used when "// &
                          "LINEARIZED_BSE_PROPAGATION=.TRUE.. A non-positive value disables the "// &
                          "virtual truncation.", &
                          usage="ENERGY_CUTOFF_EMPTY 5.0", &
                          unit_str="eV", &
                          default_r_val=-1.0_dp/evolt)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="AUTO_TIMESTEP", &
         variants=s2a("ENFORCE_MAX_DT"), &
         description="For linearized RT-BSE, recompute "// &
         "[MOTION%MD%TIMESTEP](#CP2K_INPUT.MOTION.MD.TIMESTEP) and "// &
         "[MOTION%MD%STEPS](#CP2K_INPUT.MOTION.MD.STEPS) to keep the propagation time with the "// &
         "largest time step up to t*, or t*/4 without TDA. t* is the smallest of the RK4 stability "// &
         "limit of the active levels alone (a kernel can lower the true one) "// &
         "and, per [DFT%EFIELD](#CP2K_INPUT.FORCE_EVAL.DFT.EFIELD), its GAUSSIAN "// &
         "[SIGMA](#CP2K_INPUT.FORCE_EVAL.DFT.EFIELD.GAUSSIAN_ENV.SIGMA) and a tenth of the period of "// &
         "its EFIELD frequency: the [WAVELENGTH](#CP2K_INPUT.FORCE_EVAL.DFT.EFIELD.WAVELENGTH) frequency plus the "// &
         "[TDA_SHIFT_TO_FIRST_PEAK](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE.TDA_SHIFT_TO_FIRST_PEAK) "// &
         "shift. The run header prints t* and its bound. A continuation keeps the stored time step, "// &
         "rescaling STEPS.", &
         usage="AUTO_TIMESTEP", &
         default_l_val=.FALSE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! Tamm-Dancoff approximation for the linearized RT-BSE kernel
      CALL keyword_create(keyword, __LOCATION__, name="TDA", &
                          description="Apply the Tamm-Dancoff approximation to the linearized RT-BSE kernel: "// &
                          "the Hartree and exchange contributions are restricted so that the OV and VO "// &
                          "blocks of the density response remain decoupled (i.e. only A-block coupling is kept, "// &
                          "B-block coupling is dropped). Requires LINEARIZED_BSE_PROPAGATION=.TRUE.: the full "// &
                          "RT-BSE refuses TDA=.TRUE..", &
                          usage="TDA", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! First-peak shift for the TDA path
      CALL keyword_create(keyword, __LOCATION__, name="TDA_SHIFT_TO_FIRST_PEAK", &
                          description="With TDA, propagate the linearized RT-BSE in a frame rotating with the "// &
                          "lowest active occupied-virtual gap. The active-MO single-particle "// &
                          "diagonals are shifted by +Omega_0/2 (occupied) and -Omega_0/2 (virtual) with "// &
                          "Omega_0 = eps_min_ai, so the lowest active OV mode oscillates at zero frequency "// &
                          "in the rotating frame (RK4-exact for peak 1). omega_max becomes the full active "// &
                          "OV width Delta = eps_max_ai - eps_min_ai. The rotation is undone at I/O so "// &
                          "observables remain in the lab frame. Only effective when TDA=.TRUE.; refused for an "// &
                          "open-shell (UKS or ROKS) run. No shift is applied, with a warning, when the active "// &
                          "window holds no occupied-virtual pair, when its lowest such gap is not positive, or "// &
                          "when the spread of its gaps is at most 1e-8 times the lowest gap. "// &
                          "Use with caution, additional convergence checks w.r.t. dt needed.", &
                          usage="TDA_SHIFT_TO_FIRST_PEAK", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DEBUG_DISABLE_HARTREE", &
                          description="Debug switch for kernel tests of the linearized RT-BSE: disables the "// &
                          "Hartree kernel in the propagation and the diagnostic, on top of what the "// &
                          "[KERNEL](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE.KERNEL) section sets. "// &
                          "The Coulomb RI setup is still built so the run stays internally consistent.", &
                          usage="DEBUG_DISABLE_HARTREE", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KERNEL_RI", &
                          description="RI framework of the Hartree and exchange kernels of the linearized RT-BSE. RS and "// &
                          "AO select their framework whatever GW was run; DEFAULT follows the GW. The full RT-BSE has no "// &
                          "RS kernel and overrides an explicit RS to AO with a warning. AO is not available with "// &
                          "[GW%RI_RS%AUTO_RI](#CP2K_INPUT.FORCE_EVAL.PROPERTIES.BANDSTRUCTURE.GW.RI_RS.AUTO_RI); "// &
                          "the run aborts before the GW.", &
                          usage="KERNEL_RI RS", &
                          enum_c_vals=s2a("DEFAULT", "RS", "AO"), &
                          enum_i_vals=[rtp_bse_kernel_ri_default, rtp_bse_kernel_ri_rs, rtp_bse_kernel_ri_ao], &
                          enum_desc=s2a("RS if the GW of PROPERTIES%BANDSTRUCTURE%GW runs with "// &
                                        "[RI_RS](#CP2K_INPUT.FORCE_EVAL.PROPERTIES.BANDSTRUCTURE.GW.RI_RS), else AO.", &
                                        "Real-space RI grid kernels (linearized RT-BSE only).", &
                                        "Kernels from the conventional three-center RI integrals over atomic orbitals."), &
                          default_i_val=rtp_bse_kernel_ri_default, n_var=1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DEBUG_DISABLE_SEX", &
                          description="Disables the exchange kernel of the linearized RT-BSE.", &
                          usage="DEBUG_DISABLE_SEX", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE., &
                          deprecation_notice="Use DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL%SCREENING NONE instead, "// &
                          "or KERNEL RPA with ENERGIES GW, which runs the same Hartree-only kernel on the GW "// &
                          "energies; together with DEBUG_DISABLE_HARTREE, use KERNEL IPA.", &
                          removed=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! Liouvillian eigenvalue diagnostic (matrix-free probe at init; TDA + ABBA)
      CALL keyword_create(keyword, __LOCATION__, name="DIAGNOSE_LIOUVILLIAN_EIG", &
                          description="Diagnostic for linearized RT-BSE: at initialization, build the ABBA-matrix "// &
                          "blocks of the Liouvillian on the active occupied-virtual (OV) pairs, one probe per pair "// &
                          "with TDA and two without, and print the excitation energies: the eigenvalues of A, or "// &
                          "the square roots of those of (A-B)(A+B). With TDA they check the linear-response BSE of "// &
                          "[PROPERTIES%BSE](#CP2K_INPUT.FORCE_EVAL.PROPERTIES.BSE) free of broadening and "// &
                          "propagation time. The run stops when an assembled matrix is not Hermitian, as a large "// &
                          "EPS_FILTER_RHO causes, or when A-B or A+B is not positive definite, where the "// &
                          "propagation would grow without bound. The print key LIOUVILLIAN_EIG writes the file.", &
                          usage="DIAGNOSE_LIOUVILLIAN_EIG", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_FILTER_RHO", &
                          description="RI-RS linearized RT-BSE: block-filter threshold on the AO density the kernels act "// &
                          "on, the response density $\Delta\rho$ and the probe density of "// &
                 "[DIAGNOSE_LIOUVILLIAN_EIG](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE.DIAGNOSE_LIOUVILLIAN_EIG). "// &
                          "The Hartree kernel reuses the filtered grid density of the exchange kernel; without an exchange "// &
                          "kernel, under "// &
                          "[KERNEL%SCREENING](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE.KERNEL.SCREENING) "// &
                          "NONE or the header IPA, nothing is filtered. Absolute, so its strength is its ratio to the "// &
                          "scale of the filtered density.", &
                          usage="EPS_FILTER_RHO 1.0E-6", &
                          default_r_val=-1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CUTOFF_RADIUS_W0", &
                          description="RI-RS linearized RT-BSE: real-space truncation radius of the grid interaction W0 of "// &
                          "the exchange kernel. Grid block pairs whose centroids lie further apart are dropped, in W0 at "// &
                          "build and in the grid density at every step. The cut is validated for "// &
                          "[KERNEL%SCREENING](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE.KERNEL.SCREENING) "// &
                          "SCREENED; under BARE or ALPHA, where W0 is the bare V, the run warns. Without an exchange "// &
                          "kernel, or when [KERNEL_RI](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE.KERNEL_RI) "// &
                          "selects the atomic-orbital RI kernel, the radius has no effect and the run warns. It does not "// &
                          "affect the GW. Zero or negative disables the truncation.", &
                          usage="CUTOFF_RADIUS_W0 30.0", &
                          default_r_val=cp_unit_to_cp2k(value=-1.0_dp, unit_str="angstrom"), &
                          type_of_var=real_t, unit_str="angstrom")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL create_rtbse_kernel_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_rtbse_section

! **************************************************************************************************
!> \brief Creates the KERNEL subsection of RTBSE: kernel header, energies, screening and alpha
!> \param section the created KERNEL section
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE create_rtbse_kernel_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      ! Steps:
      !   1. The KERNEL section and its description
      !   2. The header, which sets the defaults of ENERGIES and SCREENING
      !   3. ENERGIES and SCREENING
      !   4. ALPHA

      NULLIFY (keyword)
      ! section_create allocates the section into this pointer
      CPASSERT(.NOT. ASSOCIATED(section))

      ! 1. The KERNEL section and its description
      CALL section_create(section, __LOCATION__, name="KERNEL", &
                          description="Kernel of the linearized RT-BSE. The header selects the method and sets the "// &
                          "defaults of [ENERGIES](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE.KERNEL.ENERGIES) "// &
                          "and [SCREENING](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.RTBSE.KERNEL.SCREENING).", &
                          repeats=.FALSE.)

      ! 2. The header, which sets the defaults of ENERGIES and SCREENING
      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Method of the linearized RT-BSE kernel.", &
                          usage="&KERNEL TDHF", &
                          default_i_val=rtp_bse_header_bse, &
                          lone_keyword_i_val=rtp_bse_header_bse, &
                          enum_c_vals=s2a("BSE", "RPA", "TDHF", "IPA"), &
                          enum_i_vals=[rtp_bse_header_bse, rtp_bse_header_rpa, rtp_bse_header_tdhf, &
                                       rtp_bse_header_ipa], &
                          enum_desc=s2a("Hartree and screened exchange kernel on GW energies: ENERGIES GW, "// &
                                        "SCREENING SCREENED.", &
                                        "Hartree kernel only, on SCF energies: ENERGIES SCF, SCREENING NONE.", &
                                        "Hartree and bare exchange kernel on SCF energies: ENERGIES SCF, "// &
                                        "SCREENING BARE; on a Hartree-Fock SCF this is TDHF.", &
                                        "No kernel, independent transitions on GW energies: ENERGIES GW; "// &
                                        "SCREENING cannot be set."))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! 3. ENERGIES and SCREENING
      CALL keyword_create(keyword, __LOCATION__, name="ENERGIES", &
                          description="Single-particle energies of the propagation. The default follows the header of this "// &
                          "section; the one shown is the header BSE's.", &
                          usage="ENERGIES SCF", &
                          default_i_val=rtp_bse_ham_gw, &
                          enum_c_vals=s2a("SCF", "GW"), &
                          enum_i_vals=[rtp_bse_ham_ks, rtp_bse_ham_gw], &
                          enum_desc=s2a("Orbital energies of the SCF.", &
                                        "Quasiparticle energies of the highest-level GW flavor of "// &
                                        "[PROPERTIES%BANDSTRUCTURE%GW](#CP2K_INPUT.FORCE_EVAL.PROPERTIES.BANDSTRUCTURE.GW)."))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCREENING", &
                          description="Interaction of the exchange kernel. The default follows the header of this section; "// &
                          "the one shown is the header BSE's.", &
                          usage="SCREENING BARE", &
                          default_i_val=rtp_bse_screening_screened, &
                          enum_c_vals=s2a("SCREENED", "BARE", "ALPHA", "NONE"), &
                          enum_i_vals=[rtp_bse_screening_screened, rtp_bse_screening_bare, &
                                       rtp_bse_screening_alpha, rtp_bse_screening_none], &
                          enum_desc=s2a("$W = V + W^c(\omega=0)$, with the correlation part from the GW "// &
                                        "of [PROPERTIES%BANDSTRUCTURE%GW](#CP2K_INPUT.FORCE_EVAL.PROPERTIES.BANDSTRUCTURE.GW); "// &
                                        "a static [COHSEX](#CP2K_INPUT.FORCE_EVAL.PROPERTIES.BANDSTRUCTURE.GW.COHSEX) without "// &
                                        "[RI_RS](#CP2K_INPUT.FORCE_EVAL.PROPERTIES.BANDSTRUCTURE.GW.RI_RS) keeps no "// &
                                        "$W^c(\omega=0)$, and the run is refused.", &
                                        "$W = V$, the bare Coulomb interaction.", &
                                        "$W = \alpha V$, with $\alpha$ from ALPHA.", &
                                        "No exchange kernel."))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! 4. ALPHA
      CALL keyword_create(keyword, __LOCATION__, name="ALPHA", &
                          description="Scale $\alpha$ of the bare Coulomb interaction, $W = \alpha V$, under SCREENING "// &
                          "ALPHA, where it must be set to 0 or above; elsewhere it has no effect and the run warns. ALPHA "// &
                          "1 runs the kernel of SCREENING BARE. ALPHA 0 scales the exchange kernel to zero but, unlike "// &
                          "SCREENING NONE, still runs it at the cost of BARE. Above 1 the run warns. Unlike "// &
                          "[ALPHA](#CP2K_INPUT.FORCE_EVAL.PROPERTIES.BSE.SCREENING_IN_W.ALPHA) of the linear-response BSE, "// &
                          "it neither switches the screening nor falls back to 0.25.", &
                          usage="ALPHA 0.25", &
                          type_of_var=real_t, default_r_val=-1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_rtbse_kernel_section
! **************************************************************************************************
!> \brief Creates the subsection for Fourier transform options applicable to RTP output
!> \param ft_section The created FT section
!> \date 11.2025
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE create_ft_section(ft_section)
      TYPE(section_type), POINTER                        :: ft_section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(ft_section))

      ! Create the section itself
      CALL section_create(ft_section, __LOCATION__, &
                          name="FT", &
                          description="Define parameters for Fourier transforms used in RTP outputs.", &
                          repeats=.FALSE.)

      ! Start time keyword
      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, "START_TIME", &
                          description="The starting time from which damping is applied and from which on the trace is "// &
                          "considered for the Fourier transform (Fourier transform is used for the calculation of "// &
                          "MOMENTS_FT and POLARIZABILITY). Useful for real-time pulse - "// &
                          "one can specify the center of the pulse as the starting point.", &
                          type_of_var=real_t, &
                          unit_str="fs", &
                          default_r_val=0.0_dp)
      CALL section_add_keyword(ft_section, keyword)
      CALL keyword_release(keyword)

      ! Damping keyword
      CALL keyword_create(keyword, __LOCATION__, "DAMPING", &
                          description="Numerical Fourier transform (required for calculation of "// &
                          "MOMENTS_FT and POLARIZABILITY) can oscillate "// &
                          "when the final time trace values are far away from zero. "// &
                          "This keyword controls the exponential damping added to the Fourier transform "// &
                          "(Fourier transform is used for calculation of MOMENTS_FT and POLARIZABILITY). "// &
                          "For negative values (the default), calculates the damping at the run time so that the last point "// &
                          "in the time trace is reduced by factor e^(-4). When set manually, determines the time in which "// &
                          "the moments trace is reduced by factor of e^(-1), except when set to zero, in which case "// &
                          "the damping is not applied.", &
                          type_of_var=real_t, &
                          unit_str="fs", &
                          default_r_val=-1.0_dp/femtoseconds)
      CALL section_add_keyword(ft_section, keyword)
      CALL keyword_release(keyword)

      ! Create the Padé subsection
      NULLIFY (subsection)
      CALL section_create(subsection, __LOCATION__, name="PADE", &
                          description="Defines the parameters for the Padé interpolation of the "// &
                          "Fourier transforms used in the output of RTP. Only available with the GreenX library linked to CP2K.", &
                          repeats=.FALSE.)

      ! Explicit presence of the section turns on the Padé interpolation
      CALL keyword_create(keyword, __LOCATION__, "_SECTION_PARAMETERS_", &
                          description="Turns on the Padé interpolation", &
                          type_of_var=logical_t, &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      ! Minimum interpolated energy
      CALL keyword_create(keyword, __LOCATION__, "E_MIN", &
                          description="The minimum energy of the Padé interpolation output.", &
                          type_of_var=real_t, &
                          unit_str="eV", &
                          default_r_val=0.0_dp)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      ! Maximum interpolated energy
      CALL keyword_create(keyword, __LOCATION__, "E_MAX", &
                          description="The maximum energy of the Padé interpolation output.", &
                          type_of_var=real_t, &
                          unit_str="eV", &
                          default_r_val=100.0_dp)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      ! Energy resolution
      CALL keyword_create(keyword, __LOCATION__, "E_STEP", &
                          description="The energy resolution of the Padé interpolation output.", &
                          type_of_var=real_t, &
                          unit_str="eV", &
                          default_r_val=0.02_dp/evolt)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      ! Minimum fitting energy
      CALL keyword_create(keyword, __LOCATION__, "FIT_E_MIN", &
                          description="The lower boundary in energy for the points "// &
                          "used in the fitting of Padé parameters. If negative, uses "// &
                          "value of E_MIN (default).", &
                          type_of_var=real_t, &
                          unit_str="eV", &
                          default_r_val=-1.0_dp)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      ! Maximum fitting energy
      CALL keyword_create(keyword, __LOCATION__, "FIT_E_MAX", &
                          description="The upper boundary in energy for the points "// &
                          "used in the fitting of Padé parameters. If negative, uses "// &
                          "the value of E_MAX (default).", &
                          type_of_var=real_t, &
                          unit_str="eV", &
                          default_r_val=-1.0_dp)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      ! Add the Padé subsection
      CALL section_add_subsection(ft_section, subsection)
      CALL section_release(subsection)
   END SUBROUTINE create_ft_section
! **************************************************************************************************
!> \brief Creates the subsection for specialized options of Semiconductor Bloch Equations code
!> \param section The created SBE section
!> \date 10.2025
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE create_strong_field_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: set_section, subsection

      NULLIFY (keyword)
      CPASSERT(.NOT. ASSOCIATED(section))

      CALL section_create(section, __LOCATION__, &
                          name="STRONG_FIELD_PROPAGATION_IN_SOLIDS", &
                          description="Define the specialized parameters for the real-time methods "// &
                          "for strong field propagation in solids, e.g. SBE. "// &
                          "Explicit presence is needed to trigger "// &
                          "the strong field propagation methods.", &
                          repeats=.FALSE.)

      CALL keyword_create(keyword, __LOCATION__, name="METHOD", &
                          description="When set to SBE, uses semiconductor Bloch equations to propagate electron density "// &
                          "only in time, without interacting terms. "// &
                          "All other values are for future use and not yet implemented.", &
                          default_i_val=rtp_method_sbe, &
                          lone_keyword_i_val=rtp_method_sbe, &
                          enum_i_vals=[rtp_method_tddft, rtp_method_sbe], &
                          enum_c_vals=s2a("TDDFT", "SBE"), &
                          enum_desc=s2a("Run propagation with TDDFT. Not yet implemented.", "Run propagation with SBE."))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! Dephasing time
      CALL keyword_create(keyword, __LOCATION__, name="DEPHASING_TIME", &
                          description="Dephasing $T_2$ time. For $T_2 = 0$, no dephasing is applied.", &
                          type_of_var=real_t, &
                          unit_str="fs", &
                          default_r_val=1.0e3_dp/femtoseconds)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! Soothing width
      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_WINDOW_WITHOUT_DEPHASING", &
                          description="Defines energy window $w$, which sets energy scale at which the "// &
                          "near degenerate bands are not dephased. This is necessary since the degenerate "// &
                          "bands generally mix at random rotations when produced by eigensolvers "// &
                          "and their dephasing would lead to loss of electrons in the system. "// &
                          "Dephasing is turned off smoothly by term "// &
                          "$\partial_t\rho^{\mathrm{deph}}_{mn}= "// &
                          "-\frac{1-\mathrm{e}^{-(\epsilon_n-\epsilon_m)^2/w^2}}{T_2}\rho_{mn}$. "// &
                          "Choose this value below the bandgap and above numerical splitting of degenerate bands -- "// &
                          "too small value will lead to dephasing applied to arbitrary rotations of degenerate bands, "// &
                          "while too large value will lead to no dephasing being applied.", &
                          type_of_var=real_t, &
                          unit_str="eV", &
                          default_r_val=25.0e-3_dp/evolt)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! KPOINTS for SBE
      NULLIFY (subsection)
      CALL section_create(subsection, __LOCATION__, name="KPOINTS", &
                          description="Controls the KPOINT grid used in the SBE calculation. "// &
                          "Note that time-dependent current density and time-dependent band occupations are "// &
                          "quantities integrated over all $\vec{k}$-points and converge slowly with "// &
                          "the grid size. The typical grid required for converged results can be much "// &
                          "denser than the grid used for SCF.", &
                          repeats=.FALSE.)

      ! Add grid dimensions
      CALL keyword_create(keyword, __LOCATION__, name="GRID", &
                          description="Defines the grid dimensions for MONKHORST-PACK KPOINT scheme. "// &
                          "Used for integrated observables, e.g. time-dependent current density and "// &
                          "time-dependent band occupations.", &
                          usage="GRID 4 2 2", &
                          default_i_vals=[1, 1, 1], &
                          type_of_var=integer_t, &
                          n_var=3)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      ! Scheme for KPOINTS
      CALL keyword_create(keyword, __LOCATION__, name="SCHEME", &
                          description="Which scheme is used to create the set of KPOINTS.", &
                          enum_i_vals=[sbe_kpoints_mpack, sbe_kpoints_kset, sbe_kpoints_kset_mpack, sbe_kpoints_general], &
                          default_i_val=sbe_kpoints_mpack, &
                          enum_c_vals=s2a("MONKHORST-PACK", "KPOINT_SET", "SET+MP", "GENERAL"), &
                          enum_desc=s2a("Regular Monkhorst-Pack grid, dimensions specified "// &
                                        "in the &KPOINTS section.", &
                                        "Specific path through the Brillouin zone, "// &
                                        "defined in the &KPOINT_SET subsection.", &
                                        "Both KPOINT_SET and MONKHORST-PACK (MP) schemes are used -- MP is "// &
                                        "used for integrated observables, KPOINT_SET is used for k-resolved ones.", &
                                        "Explicitly specify kpoint coordinates and weights via KPOINT keywords.") &
                          )
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KPOINT", &
                          description="Explicit kpoint position and weight, in reciprocal cell vectors", &
                          repeats=.TRUE., &
                          n_var=4, &
                          type_of_var=real_t, &
                          default_r_vals=[0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp] &
                          )
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      ! Add the KPOINT_SET section(s)
      NULLIFY (set_section)
      CALL create_kpoint_set_section(set_section)
      CALL section_add_subsection(subsection, set_section)
      CALL section_release(set_section)

      ! Add KPOINTS section to SBE section
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_strong_field_section
! **************************************************************************************************
!> \brief Creates the print keys implemented in SBE only (for now) in a print section
!> \param print_section Relevant print section
!> \date 07.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE create_sbe_print_keys(print_section)
      TYPE(section_type), POINTER                        :: print_section

      TYPE(section_type), POINTER                        :: print_key

      NULLIFY (print_key)

      ! MO occupations
      CALL cp_print_key_section_create(print_key, __LOCATION__, "OCCUPATIONS_MO", &
                                       description="Prints the diagonal entries of the density matrix "// &
                                       "in the MO basis. Also prints vacancies, i.e. 1-occupations.", &
                                       print_level=high_print_level, common_iter_levels=1, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[1], &
                                       filename="occupations")
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      ! k-resolved MO occupations
      CALL cp_print_key_section_create(print_key, __LOCATION__, "OCCUPATIONS_KP", &
                                       description="Prints the k-resolved bands as function of time.", &
                                       print_level=high_print_level, common_iter_levels=1, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[1], &
                                       filename="occupations_kp")
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      ! Induced current -- the filled bands carried to k+A subtracted
      CALL cp_print_key_section_create(print_key, __LOCATION__, "CURRENT_INT_INDUCED", &
                                       description="Only for SBE: prints the current per unit cell, summed "// &
                                       "over spins, of the density matrix "// &
                                       "$\rho(\vec{k},t)$ minus $P^0(\vec{k}+\vec{A}(t))$, the density matrix of the "// &
                                       "bands filled in the initial state at the $\vec{k}$-point shifted by the vector "// &
                                       "potential $\vec{A}(t)$. In the $\vec{k}$-continuum, CURRENT_INT_INDUCED equals "// &
                                       "[CURRENT_INT](#CP2K_INPUT.FORCE_EVAL.DFT.REAL_TIME_PROPAGATION.PRINT.CURRENT_INT); "// &
                                       "on a finite grid, it lacks the current of the shifted filled bands. "// &
                                       "Same format as CURRENT_INT.", &
                                       print_level=high_print_level, common_iter_levels=1, &
                                       each_iter_names=s2a("MD"), &
                                       each_iter_values=[1], &
                                       filename="rtp_j_int_induced")
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      ! Restart Hamiltonian -- saved once before the propagation is run
      CALL cp_print_key_section_create(print_key, __LOCATION__, "RESTART_HAM", &
                                       description="Controls printing of the restart Hamiltonian in SBE, "// &
                                       "which allows for skipping of the SCF part before starting the calculation.", &
                                       print_level=medium_print_level, common_iter_levels=0, &
                                       each_iter_names=s2a("SCF"), &
                                       each_iter_values=[1], &
                                       filename="restart_ham")
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

      ! Bandstructure -- saved once before the propagation is run, on different grid than the SCF
      CALL cp_print_key_section_create(print_key, __LOCATION__, "BANDSTRUCTURE", &
                                 description="Controls printing of the initial bandstructure before the real time propagation, "// &
                                       "calculated on the k-grid specific for the time-propagation.", &
                                       print_level=high_print_level, common_iter_levels=0, &
                                       each_iter_names=s2a("SCF"), &
                                       each_iter_values=[1], &
                                       filename="bandstructure")
      CALL section_add_subsection(print_section, print_key)
      CALL section_release(print_key)

   END SUBROUTINE create_sbe_print_keys
! **************************************************************************************************
!> \brief      Create CP2K input section for the SCCS model
!> \param section ...
!> \par History:
!>      - Creation (10.10.2013,MK)
!> \author     Matthias Krack (MK)
!> \version    1.0
! **************************************************************************************************
   SUBROUTINE create_sccs_section(section)

      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))

      CALL section_create(section, __LOCATION__, &
                          name="SCCS", &
                          description="Define the parameters for self-consistent continuum solvation (SCCS) model", &
                          citations=[Fattebert2002, Andreussi2012, Yin2017], &
                          n_keywords=10, &
                          n_subsections=4, &
                          repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="_SECTION_PARAMETERS_", &
                          description="Controls the activation of the SCCS section", &
                          usage="&SCCS ON", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="ALPHA", &
                          description="Solvent specific tunable parameter for the calculation of "// &
                          "the repulsion term $G^\text{rep} = \alpha S$ "// &
                          "where $S$ is the (quantum) surface of the cavity", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.0_dp, &
                          unit_str="mN/m")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="BETA", &
                          description="Solvent specific tunable parameter for the calculation of "// &
                          "the dispersion term $G^\text{dis} = \beta V$ "// &
                          "where $V$ is the (quantum) volume of the cavity", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.0_dp, &
                          unit_str="GPa")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="DELTA_RHO", &
                          description="Numerical increment for the calculation of the (quantum) "// &
                          "surface of the solute cavity", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=2.0E-5_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="DERIVATIVE_METHOD", &
                          description="Method for the calculation of the numerical derivatives on the real-space grids", &
                          usage="DERIVATIVE_METHOD cd5", &
                          repeats=.FALSE., &
                          n_var=1, &
                          default_i_val=sccs_derivative_fft, &
                          enum_c_vals=s2a("FFT", "CD3", "CD5", "CD7"), &
                          enum_i_vals=[sccs_derivative_fft, &
                                       sccs_derivative_cd3, &
                                       sccs_derivative_cd5, &
                                       sccs_derivative_cd7], &
                          enum_desc=s2a("Fast Fourier transformation", &
                                        "3-point stencil central differences", &
                                        "5-point stencil central differences", &
                                        "7-point stencil central differences"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="RELATIVE_PERMITTIVITY", &
                          variants=s2a("DIELECTRIC_CONSTANT", "EPSILON_RELATIVE", "EPSILON_SOLVENT"), &
                          description="Relative permittivity (dielectric constant) of the solvent (medium)", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=80.0_dp, &
                          usage="RELATIVE_PERMITTIVITY 78.36")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="EPS_SCCS", &
                          variants=s2a("EPS_ITER", "TAU_POL"), &
                          description="Tolerance for the convergence of the polarisation density, "// &
                          "i.e. requested accuracy for the SCCS iteration cycle", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=1.0E-6_dp, &
                          usage="EPS_ITER 1.0E-7")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="EPS_SCF", &
                          description="The SCCS iteration cycle is activated only if the SCF iteration cycle "// &
                          "is converged to this threshold value", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.5_dp, &
                          usage="EPS_SCF 1.0E-2")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="GAMMA", &
                          variants=s2a("SURFACE_TENSION"), &
                          description="Surface tension of the solvent used for the calculation of "// &
                          "the cavitation term $G^\text{cav} = \gamma S$ "// &
                          "where $S$ is the (quantum) surface of the cavity", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.0_dp, &
                          unit_str="mN/m")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="MAX_ITER", &
                          description="Maximum number of SCCS iteration steps performed to converge "// &
                          "within the given tolerance", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=integer_t, &
                          default_i_val=100, &
                          usage="MAX_ITER 50")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="METHOD", &
                          description="Method used for the smoothing of the dielectric function", &
                          usage="METHOD Fattebert-Gygi", &
                          default_i_val=sccs_andreussi, &
                          enum_c_vals=s2a("ANDREUSSI", "FATTEBERT-GYGI", "SAA_ANDREUSSI"), &
                          enum_i_vals=[sccs_andreussi, sccs_fattebert_gygi, sccs_saa_andreussi], &
                          enum_desc=s2a("Smoothing function proposed by Andreussi et al.", &
                                        "Smoothing function proposed by Fattebert and Gygi", &
                                        "Smoothing function of the solvent aware algorithm"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="MIXING", &
                          variants=["ETA"], &
                          description="Mixing parameter (Hartree damping) employed during the iteration procedure", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.6_dp, &
                          usage="MIXING 0.2")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="CORE_FILL", &
                          description="Add a normalised Gaussian fill density $Z_{val}/(\sqrt{\pi}\sigma)^3 "// &
                          "\exp(-r^2/\sigma^2)$ on each atom to the electronic density used for the "// &
                          "definition of the dielectric function. This fills the low valence density "// &
                          "region at the nuclei of pseudopotential atoms, which otherwise may be treated "// &
                          "as solvent if a grid point is close to a nucleus (similar to the solvent_mode "// &
                          "'full' of the Environ library). Kinds without removed core electrons (Z_val = Z, "// &
                          "e.g. H, He-q2, Li-q3, Be-q4) are not filled by default. "// &
                          "The resulting ionic forces are included.", &
                          usage="CORE_FILL", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="CORE_FILL_SPREAD", &
                          description="Default spread $\sigma$ of the Gaussian fill density used with CORE_FILL "// &
                          "(Environ default 0.5 bohr). Can be overwritten per kind in the CORE_FILL_KIND section.", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          unit_str="bohr", &
                          default_r_val=0.5_dp, &
                          usage="CORE_FILL_SPREAD [bohr] 0.5")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (subsection)

      CALL section_create(subsection, __LOCATION__, &
                          name="CORE_FILL_KIND", &
                          description="Per-kind spread of the CORE_FILL Gaussian fill density. "// &
                          "Each line contains a kind label (as defined in &KIND) and the spread in bohr. "// &
                          "A spread <= 0 disables the fill for that kind. Kinds not listed use "// &
                          "CORE_FILL_SPREAD, except kinds without removed core electrons (Z_val = Z) which are "// &
                          "not filled.", &
                          n_keywords=1, &
                          n_subsections=0, &
                          repeats=.FALSE.)
      CALL keyword_create(keyword, __LOCATION__, name="_DEFAULT_KEYWORD_", &
                          description="Kind label and spread in bohr", &
                          repeats=.TRUE., &
                          usage="{kind label} {spread in bohr}", &
                          type_of_var=lchar_t)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL section_create(subsection, __LOCATION__, &
                          name="ANDREUSSI", &
                          description="Define the parameters of the dielectric smoothing function proposed by "// &
                          "Andreussi et al.", &
                          citations=[Andreussi2012], &
                          n_keywords=2, &
                          n_subsections=0, &
                          repeats=.FALSE.)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="RHO_MAX", &
                          description="Maximum density value used for the smoothing of the dielectric function", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.0035_dp, &
                          usage="RHO_MAX 0.01")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="RHO_MIN", &
                          description="Minimum density value used for the smoothing of the dielectric function", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.0001_dp, &
                          usage="RHO_MIN 0.0003")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL section_create(subsection, __LOCATION__, &
                          name="FATTEBERT-GYGI", &
                          description="Define the parameters of the dielectric smoothing function proposed by "// &
                          "Fattebert and Gygi", &
                          citations=[Fattebert2002], &
                          n_keywords=2, &
                          n_subsections=0, &
                          repeats=.FALSE.)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="BETA", &
                          description="Parameter &beta; changes the width of the interface solute-solvent", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=1.7_dp, &
                          usage="BETA 1.3")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="RHO_ZERO", &
                          variants=["RHO0"], &
                          description="Parameter $\rho_0$ defines the critical density in the middle "// &
                          "of the interface solute-solvent", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.0006_dp, &
                          usage="RHO_ZERO 0.0004")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL section_create(subsection, __LOCATION__, &
                          name="SAA_ANDREUSSI", &
                          description="Define the parameters of the dielectric smoothing function of "// &
                          "the solvent aware algorithm proposed by Andreussi et al.", &
                          citations=[Andreussi2019, Chai2025a], &
                          n_keywords=7, &
                          n_subsections=0, &
                          repeats=.FALSE.)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="RHO_MAX", &
                          description="Maximum density value used for the smoothing of the dielectric function", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.0035_dp, &
                          usage="RHO_MAX 0.01")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="RHO_MIN", &
                          description="Minimum density value used for the smoothing of the dielectric function", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.0001_dp, &
                          usage="RHO_MIN 0.0003")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="F0", &
                          description="The threshold of the filled fraction that controls whether a point in space "// &
                          "needs to be removed from the continuum", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.65_dp, &
                          usage="F0 0.65")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="DELTA_ETA", &
                          description="Controls the softness of function t(r)", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.02_dp, &
                          usage="DELTA_ETA 0.02")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="DELTA_ZETA", &
                          description="Controls the softness of function u(r)", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          unit_str='bohr', &
                          default_r_val=0.5_dp, &
                          usage="DELTA_ZETA 0.5")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="ALPHA_ZETA", &
                          description="The scaling factor for R_SOLV", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=2.0_dp, &
                          usage="ALPHA_ZETA 2.0")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="R_SOLV", &
                          description="The solvent radius", &
                          repeats=.FALSE., &
                          n_var=1, &
                          type_of_var=real_t, &
                          unit_str='bohr', &
                          default_r_val=2.6_dp, &
                          usage="R_SOLV 2.6")
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_sccs_section

! **************************************************************************************************
!> \brief      Create CP2K input section for the planar counter charge density
!> \param section ...
!> \author     Ziwei Chai
!> \version    1.0
! **************************************************************************************************
   SUBROUTINE create_pcc_section(section)

      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))

      CALL section_create(section, __LOCATION__, &
                          name="PLANAR_COUNTER_CHARGE", &
                          description="Define the parameters for the planar counter charge density", &
                          citations=[Chai2024a], &
                          n_keywords=4, &
                          n_subsections=0, &
                          repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="_SECTION_PARAMETERS_", &
                          description="Controls the activation of the planar counter charge section", &
                          usage="&PLANAR_COUNTER_CHARGE ON", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PARALLEL_PLANE", &
                          enum_c_vals=s2a('XY', 'YZ', 'XZ'), &
                          enum_i_vals=[3, 1, 2], &
                          description="The coordinate plane that the surface is parallel to.", &
                          enum_desc=s2a("Parallel to XY", "Parallel to YZ", "Parallel to XZ"), &
                          n_var=1, &
                          default_i_val=3, &
                          usage="PARALLEL_PLANE XY")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="DIST_EDGE", &
                          description="Controls the distance between the center of the Gaussian "// &
                          "and the cell boundary", &
                          usage="DIST_EDGE 1.0", &
                          unit_str="angstrom", &
                          type_of_var=real_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="GAU_C", &
                          description="Controls the spread of the Gaussian distribution", &
                          usage="GAU_C 0.1", &
                          unit_str="angstrom", &
                          type_of_var=real_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_pcc_section

! **************************************************************************************************
!> \brief      Create CP2K input section for calculating and printing the planar averaged
!>             electrostatic potential (Hartree potential) for symmetric slab systems
!> \param section ...
!> \author     Ziwei Chai
!> \version    1.0
! **************************************************************************************************
   SUBROUTINE create_paep_section(section)

      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))

      CALL section_create(section, __LOCATION__, &
                          name="PLANAR_AVERAGED_V_HARTREE", &
                          description="Define the parameters for calculating and printing the planar "// &
                          "averaged electrostatic potential (Hartree potential) "// &
                          "for symmetric slab systems", &
                          n_keywords=2, &
                          n_subsections=0, &
                          repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="_SECTION_PARAMETERS_", &
                          description="Controls the activation of the planar averaged electrostatic "// &
                          "potential (Hartree potential) section", &
                          usage="&PLANAR_AVERAGED_V_HARTREE ON", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PARALLEL_PLANE", &
                          enum_c_vals=s2a('XY', 'YZ', 'XZ'), &
                          enum_i_vals=[3, 1, 2], &
                          description="The coordinate plane that the surface is parallel to.", &
                          enum_desc=s2a("Parallel to XY", "Parallel to YZ", "Parallel to XZ"), &
                          n_var=1, &
                          default_i_val=3, &
                          usage="PARALLEL_PLANE XY")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_paep_section

! **************************************************************************************************
!> \brief Spin-orbit coupling in the total energy, forces and stress
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_spin_orbit_coupling_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: print_key, subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="SOC", &
                          description="Adds spin-orbit coupling, the coupling of the spin of an electron "// &
                          "to its motion, to a DFT calculation. Spin-orbit coupling splits bands and "// &
                          "changes total energy, forces and stress, mainly for heavy elements. At every "// &
                          "k point, the Kohn-Sham Hamiltonian plus the spin-orbit matrices is "// &
                          "diagonalised in the space of all Kohn-Sham orbitals times spin up and spin "// &
                          "down; the eigenstates are called spinors. METHOD selects where the spin-orbit "// &
                          "matrices come from, SELF_CONSISTENT whether spin-orbit coupling is added once "// &
                          "after the SCF or in every SCF step. Supported are spin-restricted, "// &
                          "non-magnetic systems with an even number of electrons, with k points or at "// &
                          "the Gamma point, in Kohn-Sham DFT with LDA or GGA functionals (meta-GGA: "// &
                          "energy only), with or without a dispersion correction (pair potential or "// &
                          "non-local van der Waals functional). DFT+U is supported without "// &
                          "SELF_CONSISTENT (DFT+U%METHOD LOWDIN or TENSORIAL with k points, MULLIKEN). "// &
                          "A non-linear core correction (NLCC) requires GPW and an LDA or GGA functional. "// &
                          "Unsupported settings (for example UKS or external fields) stop with an error message.", &
                          n_keywords=4, n_subsections=1, repeats=.FALSE., &
                          citations=[Hartwigsen1998, Boettger2000])

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Activates spin-orbit coupling in the total energy.", &
                          usage="&SOC", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="METHOD", &
                          description="Selects where the spin-orbit matrices come from. Use GTH for "// &
                          "pseudopotential spin-orbit terms and X2C for all-electron atoms.", &
                          usage="METHOD X2C", &
                          enum_c_vals=s2a("GTH", "X2C"), &
                          enum_i_vals=[soc_method_gth, soc_method_x2c], &
                          enum_desc=s2a("Spin-orbit part of the pseudopotentials. GTH potentials must "// &
                                        "include spin-orbit coefficients (for example GTH_SOC_POTENTIALS). "// &
                                        "UPF potentials must be fully relativistic and norm-conserving. "// &
                                        "For semilocal ECPs, use POTENTIAL GRPP, POTENTIAL MOLECP with "// &
                                        "spin-orbit terms, or specify differences in KIND%GRPP_CHANNEL. "// &
                                        "A scalar ECP alone does not define a spin-orbit splitting. "// &
                                        "Atoms with an all-electron potential get no spin-orbit coupling "// &
                                        "(warning). Works with GPW and, without SELF_CONSISTENT, also "// &
                                        "with GAPW and GAPW_XC.", &
                                        "Spin-orbit coupling of the exact two-component (X2C) "// &
                                        "Hamiltonian for all-electron atoms. Needs "// &
                                        "DFT%RELATIVISTIC%METHOD X2C (otherwise the run stops) and "// &
                                        "therefore QS%METHOD GAPW and POTENTIAL ALL. The one-electron "// &
                                        "spin-orbit term comes from the decoupling of the X2C "// &
                                        "Hamiltonian. The two-electron spin-orbit terms are approximated "// &
                                        "by screening the nuclear charges (screened-nuclear-spin-orbit "// &
                                        "approximation, Boettger 2000): for orbitals with angular "// &
                                        "momentum l = 0, 1, 2, 3, the nuclear charge Z is reduced by "// &
                                        "Q(l) = 0, 2, 10, 28 electrons; here also Q(4) = 60 and Q(5) = "// &
                                        "110, and where Q(l) is not smaller than Z (for example d "// &
                                        "functions of carbon), the largest Q below Z is used. Only "// &
                                        "without SELF_CONSISTENT and without forces and stress: "// &
                                        "spin-orbit coupling energy, spinor energies and band structure."), &
                          default_i_val=soc_method_gth)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SELF_CONSISTENT", &
                          description="Selects whether spin-orbit coupling is added once after the SCF "// &
                          "or in every SCF step. Adding it once is cheaper; adding it in every SCF step "// &
                          "lets the electron density respond to spin-orbit coupling. Without "// &
                          "SELF_CONSISTENT: The SCF runs without spin-orbit coupling. Afterwards, the "// &
                          "spinors are computed once, and the sum of the occupied spinor energies minus "// &
                          "the sum of the occupied orbital energies of the SCF is added to the total "// &
                          "energy. The electron density is the one without spin-orbit coupling. Forces "// &
                          "and stress use the Z-vector equation, a linear equation for the response of "// &
                          "the orbitals. With SELF_CONSISTENT: The spinors are computed in every SCF "// &
                          "step, and the electron density is the density of the occupied spinors. The "// &
                          "total energy contains the expectation value of the spin-orbit operator. Needs "// &
                          "SCF%DIAGONALIZATION with ALGORITHM STANDARD and density mixing; not with "// &
                          "QS%METHOD GAPW or GAPW_XC (so not with METHOD X2C) and not with DFT+U.", &
                          usage="SELF_CONSISTENT", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="IGNORE_Z_VECTOR_CONVERGENCE_FAILURE", &
                          description="Forces and stress without SELF_CONSISTENT need the Z-vector "// &
                          "equation, "// &
                          "which is solved by conjugate gradients to a relative residual of 1E-10 in at most "// &
                          "100 iterations. If it does not converge, the run stops, as forces and stress would "// &
                          "be wrong. With this keyword, the run continues with a warning and the "// &
                          "unconverged Z-vector.", &
                          usage="IGNORE_Z_VECTOR_CONVERGENCE_FAILURE", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (subsection)
      CALL section_create(subsection, __LOCATION__, name="PRINT", &
                          description="Printing of the spinors.", n_keywords=0, n_subsections=1, repeats=.FALSE.)
      NULLIFY (print_key)
      CALL cp_print_key_section_create(print_key, __LOCATION__, "SPINOR_ENERGIES", &
                                       description="Prints the spinor energies in eV at every k point of the "// &
                                       "SCF, the occupied ones marked.", &
                                       print_level=high_print_level, filename="__STD_OUT__")
      CALL section_add_subsection(subsection, print_key)
      CALL section_release(print_key)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_spin_orbit_coupling_section

END MODULE input_cp2k_dft
