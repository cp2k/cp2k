!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief checks the input and perform some automatic "magic" on it
!> \par History
!>      01.2006 created [fawzi]
!> \author fawzi
! **************************************************************************************************
MODULE input_cp2k_check
   USE cell_types,                      ONLY: use_perd_none
   USE cp_log_handling,                 ONLY: cp_to_string
   USE cp_output_handling,              ONLY: debug_print_level
   USE cp_parser_types,                 ONLY: cp_parser_type,&
                                              parser_create,&
                                              parser_release
   USE cp_units,                        ONLY: cp_unit_set_create,&
                                              cp_unit_set_release,&
                                              cp_unit_set_type
   USE input_constants,                 ONLY: &
        cell_opt_run, cohsex_off, custom_env, debug_run, default_fire2_method_id, &
        default_fire_method_id, do_band, do_qs, do_region_global, do_thermo_al, do_thermo_csvr, &
        do_thermo_gle, do_thermo_nose, do_thermo_same_as_part, ehrenfest, gaussian_env, &
        geo_opt_run, mimic_run, mon_car_run, mtlr_run, negf_run, npt_f_ensemble, npt_i_ensemble, &
        npt_ia_ensemble, pint_run, real_time_propagation, rtp_bse_ham_gw, rtp_bse_ham_ks, &
        rtp_bse_header_bse, rtp_bse_header_ipa, rtp_bse_header_rpa, rtp_bse_header_tdhf, &
        rtp_bse_screening_alpha, rtp_bse_screening_bare, rtp_bse_screening_none, &
        rtp_bse_screening_screened, rtp_method_bse, rtp_method_bse_linearized, vdw_nl_LMKLL, &
        vib_anal, xc_funct_b3lyp, xc_funct_beefvdw, xc_funct_blyp, xc_funct_bp, xc_funct_hcth120, &
        xc_funct_no_shortcut, xc_funct_olyp, xc_funct_pade, xc_funct_pbe, xc_funct_pbe0, &
        xc_funct_tpss, xc_funct_xwpbe, xc_none, xc_vdw_fun_nonloc
   USE input_keyword_types,             ONLY: keyword_type
   USE input_parsing,                   ONLY: section_vals_parse
   USE input_section_types,             ONLY: &
        section_type, section_vals_add_values, section_vals_create, section_vals_get, &
        section_vals_get_subs_vals, section_vals_get_subs_vals2, section_vals_get_subs_vals3, &
        section_vals_release, section_vals_remove_values, section_vals_set_subs_vals, &
        section_vals_type, section_vals_val_get, section_vals_val_set, section_vals_val_unset
   USE input_val_types,                 ONLY: logical_t,&
                                              val_duplicate,&
                                              val_type
   USE kinds,                           ONLY: default_path_length,&
                                              default_string_length,&
                                              dp
   USE memory_utilities,                ONLY: reallocate
   USE message_passing,                 ONLY: mp_para_env_type
   USE xc_input_constants,              ONLY: do_vwn5
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   LOGICAL, PRIVATE, PARAMETER :: debug_this_module = .TRUE.
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'input_cp2k_check'

   PUBLIC :: check_cp2k_input, xc_functionals_expand, remove_restart_info, rtbse_kernel_defaults

CONTAINS

! **************************************************************************************************
!> \brief performs further checks on an input that parsed successfully
!> \param input_declaration ...
!> \param input_file the parsed input
!> \param para_env ...
!> \param output_unit ...
!> \author fawzi
!> \note
!>      at the moment does nothing
! **************************************************************************************************
   SUBROUTINE check_cp2k_input(input_declaration, input_file, para_env, output_unit)
      TYPE(section_type), POINTER                        :: input_declaration
      TYPE(section_vals_type), POINTER                   :: input_file
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN), OPTIONAL                      :: output_unit

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'check_cp2k_input'

      INTEGER                                            :: force_eval_method, handle, iforce_eval, &
                                                            nforce_eval, run_type, shortcut
      LOGICAL                                            :: apply_ext_potential, do_center, &
                                                            explicit, explicit_embed, explicit_mix
      TYPE(section_vals_type), POINTER                   :: section, section1, section2, section3, &
                                                            section4, sections

      CALL timeset(routineN, handle)
      CPASSERT(ASSOCIATED(input_file))
      CPASSERT(input_file%ref_count > 0)
      ! ext_restart
      IF (PRESENT(output_unit)) THEN
         CALL handle_ext_restart(input_declaration, input_file, para_env, output_unit)
      END IF

      ! checks on force_eval section
      sections => section_vals_get_subs_vals(input_file, "FORCE_EVAL")
      CALL section_vals_get(sections, n_repetition=nforce_eval)

      ! multiple force_eval only if present RESPA, or MIXED or EMBED calculation is performed
      section2 => section_vals_get_subs_vals(input_file, "MOTION%MD%RESPA")
      CALL section_vals_get(section2, explicit=explicit)
      DO iforce_eval = 1, nforce_eval
         section3 => section_vals_get_subs_vals(sections, "MIXED", &
                                                i_rep_section=iforce_eval)
         CALL section_vals_get(section3, explicit=explicit_mix)
         IF (explicit_mix) EXIT
      END DO
      DO iforce_eval = 1, nforce_eval
         section4 => section_vals_get_subs_vals(sections, "EMBED", &
                                                i_rep_section=iforce_eval)
         CALL section_vals_get(section4, explicit=explicit_embed)
         IF (explicit_embed) EXIT
      END DO
      ! also allow multiple force_eval for NEGF run
      CALL section_vals_val_get(input_file, "GLOBAL%RUN_TYPE", i_val=run_type)

      IF (((explicit .AND. (nforce_eval == 1)) .OR. (.NOT. explicit .AND. (nforce_eval > 1))) .AND. run_type /= negf_run) THEN
         IF ((explicit_mix .AND. (nforce_eval == 1)) .OR. (.NOT. explicit_mix .AND. (nforce_eval > 1))) THEN
            IF ((explicit_embed .AND. (nforce_eval == 1)) .OR. (.NOT. explicit_embed .AND. (nforce_eval > 1))) THEN
               CALL cp_abort(__LOCATION__, &
                             "Error multiple force_env without RESPA or MIXED or EMBED, or RESPA with one single "// &
                             "or MIXED with only two force_env section.")
            END IF
         END IF
      END IF
      DO iforce_eval = 1, nforce_eval
         section => section_vals_get_subs_vals3(sections, "DFT", i_rep_section=iforce_eval)
         ! xc: expand and fix default for tddfpt
         section1 => section_vals_get_subs_vals(section, "XC")
         section2 => section_vals_get_subs_vals(section, "XC%XC_FUNCTIONAL")
         CALL xc_functionals_expand(section2, section1)
         section1 => section_vals_get_subs_vals(section, "XAS_TDP%KERNEL")
         section2 => section_vals_get_subs_vals(section, "XAS_TDP%KERNEL%XC_FUNCTIONAL")
         ! No hybrid functional shortcuts allowed for XAS_TDP kernel definitions
         ! This collieds with the independent HFX definition in the kernel section
         CALL section_vals_val_get(section2, "_SECTION_PARAMETERS_", i_val=shortcut)
         IF (shortcut == xc_funct_pbe0 .OR. shortcut == xc_funct_b3lyp) THEN
            CPABORT("No kernel shortcuts for hybrid functionals allowed in XAS_TDP")
         END IF
         CALL xc_functionals_expand(section2, section1)
         section1 => section_vals_get_subs_vals(sections, "PROPERTIES%RIXS%XAS_TDP%KERNEL")
         section2 => section_vals_get_subs_vals(sections, "PROPERTIES%RIXS%XAS_TDP%KERNEL%XC_FUNCTIONAL")
         CALL xc_functionals_expand(section2, section1)
         section1 => section_vals_get_subs_vals(section, "ACTIVE_SPACE%XC")
         section2 => section_vals_get_subs_vals(section, "ACTIVE_SPACE%XC%XC_FUNCTIONAL")
         CALL xc_functionals_expand(section2, section1)
         CALL check_properties_bse(sections, iforce_eval)
         CALL check_rtbse_linearized_input(input_file, sections, iforce_eval)
         CALL move_density_fitting_to_qs_ddapc(section)
      END DO
      CALL check_otf_mlff(input_file, sections)

      ! additional checks for a MiMiC run
      IF (run_type == mimic_run) THEN
         ! disable CENTER_COORDINATES
         CALL section_vals_val_get(sections, "SUBSYS%TOPOLOGY%CENTER_COORDINATES%_SECTION_PARAMETERS_", &
                                   l_val=do_center)
         IF (do_center) THEN
            CALL section_vals_val_set(sections, &
                                      "SUBSYS%TOPOLOGY%CENTER_COORDINATES%_SECTION_PARAMETERS_", &
                                      l_val=.FALSE.)
            CPWARN("Turning off CENTER_COORDINATES for a MiMiC run.")
         END IF

         ! do not allow the use of external potential
         section => section_vals_get_subs_vals(sections, "DFT%EXTERNAL_POTENTIAL")
         CALL section_vals_get(section, explicit=apply_ext_potential)
         IF (apply_ext_potential) THEN
            CPABORT("The EXTERNAL_POTENTIAL section is not allowed for the MiMiC runtype.")
         END IF

         ! force eval methods supported with MiMiC
         CALL section_vals_val_get(sections, "METHOD", i_val=force_eval_method)
         IF (force_eval_method /= do_qs) THEN
            CPABORT("At the moment, only Quickstep method is supported with MiMiC.")
         END IF
      END IF

      CALL timestop(handle)
   END SUBROUTINE check_cp2k_input

! **************************************************************************************************
!> \brief Refuses, before the SCF, the input combinations OTF_MLFF cannot run
!> \param input_file the parsed input, for GLOBAL%RUN_TYPE and MOTION
!> \param force_env_sections the FORCE_EVAL sections
! **************************************************************************************************
   SUBROUTINE check_otf_mlff(input_file, force_env_sections)
      TYPE(section_vals_type), POINTER                   :: input_file, force_env_sections

      INTEGER                                            :: force_eval_method, iforce_eval, &
                                                            n_otf_mlff, nforce_eval, optimizer, &
                                                            run_type
      LOGICAL                                            :: do_electrons, do_otf_mlff, predict_energy
      TYPE(section_vals_type), POINTER                   :: electrons_sec, otf_mlff_sec

      NULLIFY (electrons_sec, otf_mlff_sec)
      n_otf_mlff = 0
      predict_energy = .TRUE.
      CALL section_vals_get(force_env_sections, n_repetition=nforce_eval)
      DO iforce_eval = 1, nforce_eval
         otf_mlff_sec => section_vals_get_subs_vals(force_env_sections, "OTF_MLFF", &
                                                    i_rep_section=iforce_eval)
         CALL section_vals_val_get(otf_mlff_sec, "_SECTION_PARAMETERS_", l_val=do_otf_mlff)
         IF (.NOT. do_otf_mlff) CYCLE
         n_otf_mlff = n_otf_mlff + 1
         CALL section_vals_val_get(otf_mlff_sec, "PREDICT_ENERGY", l_val=predict_energy)
         CALL section_vals_val_get(force_env_sections, "METHOD", i_rep_section=iforce_eval, &
                                   i_val=force_eval_method)
         IF (force_eval_method /= do_qs) THEN
            CPABORT("OTF_MLFF is only available for METHOD QUICKSTEP.")
         END IF
      END DO
      IF (n_otf_mlff == 0) RETURN

      ! Prokyon can only be initialized once per process, and models on different processes would write
      ! to the same files, because these are named after the project
      IF (n_otf_mlff > 1) THEN
         CPABORT("OTF_MLFF can only be used in one FORCE_EVAL section.")
      END IF

      CALL section_vals_val_get(input_file, "GLOBAL%RUN_TYPE", i_val=run_type)
      SELECT CASE (run_type)
      CASE (do_band, pint_run, vib_anal)
         CALL cp_abort(__LOCATION__, &
                       "OTF_MLFF does not support RUN_TYPE BAND, PINT and VIBRATIONAL_ANALYSIS, "// &
                       "because they need more than one force environment.")
      CASE (ehrenfest, real_time_propagation, mtlr_run)
         CALL cp_abort(__LOCATION__, &
                       "OTF_MLFF does not support RUN_TYPE EHRENFEST_DYN, RT_PROPAGATION and MTLR, "// &
                       "because they need the wavefunctions, which Prokyon does not predict.")
      END SELECT

      ! ELECTRONS needs the Fermi level of every step, but it is only calculated in reference steps.
      ! Constant-potential MD also changes the number of electrons, which the model does not know.
      electrons_sec => section_vals_get_subs_vals(input_file, "MOTION%MD%ELECTRONS")
      CALL section_vals_get(electrons_sec, explicit=do_electrons)
      IF (do_electrons) THEN
         CPABORT("OTF_MLFF cannot be used together with the section MD%ELECTRONS.")
      END IF

      IF (.NOT. predict_energy) THEN
         ! Only the first two run types have an optimizer
         optimizer = default_fire_method_id
         SELECT CASE (run_type)
         CASE (geo_opt_run)
            CALL section_vals_val_get(input_file, "MOTION%GEO_OPT%OPTIMIZER", i_val=optimizer)
         CASE (cell_opt_run)
            CALL section_vals_val_get(input_file, "MOTION%CELL_OPT%OPTIMIZER", i_val=optimizer)
         CASE (debug_run, mon_car_run)
            CPABORT("RUN_TYPE DEBUG and MC with OTF_MLFF require PREDICT_ENERGY.")
         END SELECT
         IF (optimizer /= default_fire_method_id .AND. optimizer /= default_fire2_method_id) THEN
            CALL cp_abort(__LOCATION__, &
                          "PREDICT_ENERGY F is only possible with the optimizers FIRE and FIRE2, "// &
                          "because the others need the energy.")
         END IF
      END IF

   END SUBROUTINE check_otf_mlff

! **************************************************************************************************
!> \brief Moves the parameters of the fit of the DDAP charges from the deprecated section
!>        DFT%DENSITY_FITTING to DFT%QS%DDAPC, where the code reads them
!> \param dft_section the DFT section of one FORCE_EVAL
! **************************************************************************************************
   SUBROUTINE move_density_fitting_to_qs_ddapc(dft_section)
      TYPE(section_vals_type), POINTER                   :: dft_section

      CHARACTER(LEN=*), DIMENSION(5), PARAMETER :: &
         fit_keywords = ["NUM_GAUSS ", "PFACTOR   ", "MIN_RADIUS", "RADII     ", "GCUT      "]

      INTEGER                                            :: i
      LOGICAL                                            :: ddapc_explicit, &
                                                            density_fitting_explicit, &
                                                            keyword_explicit
      TYPE(section_vals_type), POINTER                   :: ddapc_section, density_fitting_section, &
                                                            print_key
      TYPE(val_type), POINTER                            :: fit_value, fit_value_copy

      density_fitting_section => section_vals_get_subs_vals(dft_section, "DENSITY_FITTING")
      CALL section_vals_get(density_fitting_section, explicit=density_fitting_explicit)
      IF (.NOT. density_fitting_explicit) RETURN

      ddapc_section => section_vals_get_subs_vals(dft_section, "QS%DDAPC")
      CALL section_vals_get(ddapc_section, explicit=ddapc_explicit)
      IF (ddapc_explicit) THEN
         CPABORT("Give the DDAPC fit parameters only in DFT%QS%DDAPC, not also in DFT%DENSITY_FITTING.")
      END IF

      CALL section_vals_add_values(ddapc_section)
      DO i = 1, SIZE(fit_keywords)
         CALL section_vals_val_get(density_fitting_section, TRIM(fit_keywords(i)), &
                                   explicit=keyword_explicit, val=fit_value)
         IF (keyword_explicit) THEN
            NULLIFY (fit_value_copy)
            CALL val_duplicate(fit_value, fit_value_copy)
            CALL section_vals_val_set(ddapc_section, TRIM(fit_keywords(i)), val=fit_value_copy)
         END IF
      END DO
      print_key => section_vals_get_subs_vals(density_fitting_section, "PROGRAM_RUN_INFO")
      CALL section_vals_set_subs_vals(ddapc_section, "PROGRAM_RUN_INFO", print_key)
      CALL section_vals_remove_values(density_fitting_section)

   END SUBROUTINE move_density_fitting_to_qs_ddapc

! **************************************************************************************************
!> \brief Refuses, before the SCF, the input combinations PROPERTIES%BSE cannot run: no GW in
!>        PROPERTIES%BANDSTRUCTURE, its RI_RS, a periodic cell, k-points beyond Gamma, an RTBSE in the
!>        same run, NTO cubes (the GW releases the SCF grids they are collocated on)
!> \param force_env_sections the FORCE_EVAL sections
!> \param iforce_eval the repetition checked
! **************************************************************************************************
   SUBROUTINE check_properties_bse(force_env_sections, iforce_eval)
      TYPE(section_vals_type), POINTER                   :: force_env_sections
      INTEGER, INTENT(IN)                                :: iforce_eval

      INTEGER                                            :: n_special_kp, periodic, print_level_nto, &
                                                            rtp_method
      INTEGER, DIMENSION(:), POINTER                     :: nkp_grid_dos
      LOGICAL                                            :: cube_files, do_bse, do_gw, do_ri_rs
      TYPE(section_vals_type), POINTER                   :: bs_sec, bse_sec, dft_sec, gw_sec, &
                                                            properties_sec, subsys_sec

      NULLIFY (bs_sec, bse_sec, dft_sec, gw_sec, nkp_grid_dos, properties_sec, subsys_sec)
      properties_sec => section_vals_get_subs_vals3(force_env_sections, "PROPERTIES", i_rep_section=iforce_eval)
      bse_sec => section_vals_get_subs_vals(properties_sec, "BSE")
      CALL section_vals_get(bse_sec, explicit=do_bse)
      IF (.NOT. do_bse) RETURN

      bs_sec => section_vals_get_subs_vals(properties_sec, "BANDSTRUCTURE")
      gw_sec => section_vals_get_subs_vals(bs_sec, "GW")
      CALL section_vals_get(gw_sec, explicit=do_gw)
      IF (.NOT. do_gw) CPABORT("PROPERTIES%BSE needs PROPERTIES%BANDSTRUCTURE%GW")
      ! the BSE kernel is built from the three-center RI integrals, which RI_RS replaces by a grid
      CALL section_vals_val_get(gw_sec, "RI_RS%_SECTION_PARAMETERS_", l_val=do_ri_rs)
      IF (do_ri_rs) THEN
         CALL cp_abort(__LOCATION__, &
                       "PROPERTIES%BSE needs the three-center RI integrals of the GW: remove the "// &
                       "RI_RS subsection from PROPERTIES%BANDSTRUCTURE%GW")
      END IF
      subsys_sec => section_vals_get_subs_vals3(force_env_sections, "SUBSYS", i_rep_section=iforce_eval)
      CALL section_vals_val_get(subsys_sec, "CELL%PERIODIC", i_val=periodic)
      IF (periodic /= use_perd_none) THEN
         CALL cp_abort(__LOCATION__, &
                       "The BSE treats non-periodic systems only: PROPERTIES%BSE needs "// &
                       "PERIODIC NONE in the CELL section")
      END IF
      ! the BSE reads the MOs and the GW energies at the Gamma point, the only k-point of a
      ! non-periodic run unless a band path or a DOS k-grid adds more
      CALL section_vals_val_get(bs_sec, "BANDSTRUCTURE_PATH%SPECIAL_POINT", n_rep_val=n_special_kp)
      CALL section_vals_val_get(bs_sec, "DOS%KPOINTS", i_vals=nkp_grid_dos)
      IF (n_special_kp > 0 .OR. ANY(nkp_grid_dos > 1)) THEN
         CALL cp_abort(__LOCATION__, &
                       "PROPERTIES%BSE needs the Gamma point only: remove BANDSTRUCTURE_PATH and "// &
                       "DOS%KPOINTS from PROPERTIES%BANDSTRUCTURE")
      END IF
      ! both read the W(0) and the neighbour list the GW keeps, and PROPERTIES%BSE frees them
      dft_sec => section_vals_get_subs_vals3(force_env_sections, "DFT", i_rep_section=iforce_eval)
      CALL section_vals_val_get(dft_sec, "REAL_TIME_PROPAGATION%RTBSE%_SECTION_PARAMETERS_", i_val=rtp_method)
      IF (rtp_method == rtp_method_bse .OR. rtp_method == rtp_method_bse_linearized) THEN
         CALL cp_abort(__LOCATION__, &
                       "PROPERTIES%BSE and DFT%REAL_TIME_PROPAGATION%RTBSE may not share a run: "// &
                       "remove one of the two sections")
      END IF
      ! the GW releases the SCF grids at its init; the NTO cube writer collocates on them
      ! (CUBE_FILES defaults to true; the print key's level is the switch, OFF encoded as
      ! debug_print_level + 1, read as read_bse_section reads it)
      CALL section_vals_val_get(bse_sec, "NTO_ANALYSIS%_SECTION_PARAMETERS_", i_val=print_level_nto)
      CALL section_vals_val_get(bse_sec, "NTO_ANALYSIS%CUBE_FILES", l_val=cube_files)
      IF (print_level_nto /= debug_print_level + 1 .AND. cube_files) THEN
         CALL cp_abort(__LOCATION__, &
                       "PROPERTIES%BSE runs after the GW released the SCF grids: set "// &
                       "NTO_ANALYSIS%CUBE_FILES to F, or write the cubes from the BSE of "// &
                       "XC%WF_CORRELATION%RI_RPA%GW")
      END IF

   END SUBROUTINE check_properties_bse

! **************************************************************************************************
!> \brief Refuses, before the SCF, the input combinations RT-BSE cannot run, one class per step of
!>        the step plan below.
!> \param input_file the parsed input, for GLOBAL%RUN_TYPE and MOTION%MD
!> \param force_env_sections the FORCE_EVAL sections
!> \param iforce_eval the repetition checked
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE check_rtbse_linearized_input(input_file, force_env_sections, iforce_eval)
      TYPE(section_vals_type), POINTER                   :: input_file, force_env_sections
      INTEGER, INTENT(IN)                                :: iforce_eval

      CHARACTER(LEN=*), PARAMETER :: routineN = 'check_rtbse_linearized_input'

      INTEGER :: cohsex, default_energies, default_screening, envelop_id, handle, i_field, &
         kernel_energies, kernel_header, kernel_screening, n_fields, periodic, rtp_method, &
         run_type, screening, step_start
      LOGICAL :: alpha_set, efield, energies_set, gw_explicit, gw_ri_rs, kick, kick_mag, &
         linearized, linearized_keyword, roks, screening_set, tda, tda_shift, uks, velocity_gauge
      REAL(KIND=dp)                                      :: sigma
      TYPE(section_vals_type), POINTER                   :: dft_sec, efield_sec, gaussian_sec, &
                                                            gw_sec, properties_sec, rtbse_sec, &
                                                            rtp_sec, subsys_sec

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Refuse RT-BSE outside RT_PROPAGATION; full RT-BSE: refuse TDA, an open shell, a non-default KERNEL
      !   2. Linearized: refuse a run without GW or with STEP_START_VAL /= 0
      !   3. Linearized: refuse VELOCITY_GAUGE and a magnetic kick; require the kick or a DFT%EFIELD, not both
      !   4. Linearized: refuse an EFIELD envelope other than GAUSSIAN or CUSTOM, and a SIGMA <= 0
      !   5. Refuse the first-peak shift for an open shell
      !   6. Linearized: refuse a periodic cell
      !   7. Linearized: refuse RTBSE_HAMILTONIAN and the KERNEL inputs that do not run
      !   8. Refuse a static COHSEX without RI_RS where the kernel needs W(omega=0)

      ! 1. Refuse RT-BSE outside RT_PROPAGATION; full RT-BSE: refuse TDA, an open shell, a non-default KERNEL
      CALL section_vals_val_get(input_file, "GLOBAL%RUN_TYPE", i_val=run_type)
      dft_sec => section_vals_get_subs_vals3(force_env_sections, "DFT", i_rep_section=iforce_eval)
      rtp_sec => section_vals_get_subs_vals(dft_sec, "REAL_TIME_PROPAGATION")
      CALL section_vals_val_get(rtp_sec, "RTBSE%_SECTION_PARAMETERS_", i_val=rtp_method)
      ! only the RT_PROPAGATION driver runs RT-BSE: EHRENFEST_DYN fails after the SCF, ENERGY at the MPI finalize
      IF (run_type /= real_time_propagation .AND. rtp_method == rtp_method_bse) THEN
         CALL cp_abort(__LOCATION__, &
                       "DFT%REAL_TIME_PROPAGATION%RTBSE is not supported with a GLOBAL%RUN_TYPE other than "// &
                       "RT_PROPAGATION: set GLOBAL%RUN_TYPE RT_PROPAGATION, or remove the RTBSE section")
      END IF
      linearized = .FALSE.
      tda = .FALSE.
      IF (run_type == real_time_propagation) THEN
         ! the condition read_rtp_section resolves to rtp_method_bse_linearized
         CALL section_vals_val_get(rtp_sec, "RTBSE%LINEARIZED_BSE_PROPAGATION", l_val=linearized_keyword)
         linearized = rtp_method == rtp_method_bse .AND. linearized_keyword
         ! the full RT-BSE propagator has no Tamm-Dancoff branch
         CALL section_vals_val_get(rtp_sec, "RTBSE%TDA", l_val=tda)
         IF (rtp_method == rtp_method_bse .AND. tda .AND. .NOT. linearized_keyword) THEN
            CALL cp_abort(__LOCATION__, &
                          "DFT%REAL_TIME_PROPAGATION%RTBSE%TDA requires "// &
                          "DFT%REAL_TIME_PROPAGATION%RTBSE%LINEARIZED_BSE_PROPAGATION .TRUE.: the full RT-BSE "// &
                          "propagates without the Tamm-Dancoff approximation")
         END IF
         ! the full RT-BSE propagator is tested for closed shells only
         CALL section_vals_val_get(dft_sec, "UKS", l_val=uks)
         CALL section_vals_val_get(dft_sec, "ROKS", l_val=roks)
         IF (rtp_method == rtp_method_bse .AND. (uks .OR. roks) .AND. .NOT. linearized_keyword) THEN
            CALL cp_abort(__LOCATION__, &
                          "DFT%UKS and DFT%ROKS require "// &
                          "DFT%REAL_TIME_PROPAGATION%RTBSE%LINEARIZED_BSE_PROPAGATION .TRUE.: the full RT-BSE "// &
                          "is tested for closed shells only")
         END IF
         ! the full RT-BSE takes its energies from RTBSE_HAMILTONIAN and reads no KERNEL section
         CALL section_vals_val_get(rtp_sec, "RTBSE%KERNEL%_SECTION_PARAMETERS_", i_val=kernel_header)
         CALL section_vals_val_get(rtp_sec, "RTBSE%KERNEL%ENERGIES", i_val=kernel_energies, &
                                   explicit=energies_set)
         CALL section_vals_val_get(rtp_sec, "RTBSE%KERNEL%SCREENING", i_val=kernel_screening, &
                                   explicit=screening_set)
         CALL section_vals_val_get(rtp_sec, "RTBSE%KERNEL%ALPHA", explicit=alpha_set)
         IF (rtp_method == rtp_method_bse .AND. .NOT. linearized_keyword .AND. &
             (kernel_header /= rtp_bse_header_bse .OR. alpha_set .OR. &
              (energies_set .AND. kernel_energies /= rtp_bse_ham_gw) .OR. &
              (screening_set .AND. kernel_screening /= rtp_bse_screening_screened))) THEN
            CALL cp_abort(__LOCATION__, &
                          "DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL other than its default requires "// &
                          "DFT%REAL_TIME_PROPAGATION%RTBSE%LINEARIZED_BSE_PROPAGATION .TRUE.: the full RT-BSE "// &
                          "takes its energies from RTBSE_HAMILTONIAN and with them its exchange, screened on GW "// &
                          "energies and bare on KS ones")
         END IF
      END IF
      IF (.NOT. linearized) THEN
         CALL timestop(handle)
         RETURN
      END IF

      ! 2. Linearized: refuse a run without GW or with STEP_START_VAL /= 0
      ! the sizes, and with a kernel the RI integrals, come from the GW setup, under every KERNEL header;
      ! without it the run fails only after the SCF
      properties_sec => section_vals_get_subs_vals3(force_env_sections, "PROPERTIES", i_rep_section=iforce_eval)
      gw_sec => section_vals_get_subs_vals(properties_sec, "BANDSTRUCTURE%GW")
      CALL section_vals_get(gw_sec, explicit=gw_explicit)
      IF (.NOT. gw_explicit) THEN
         CALL cp_abort(__LOCATION__, &
                       "Linearized RT-BSE takes its molecular orbitals and their energies, and with a kernel "// &
                       "its RI integrals, from the GW setup of PROPERTIES%BANDSTRUCTURE%GW, under every "// &
                       "DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL header and with KERNEL%ENERGIES SCF too: add the "// &
                       "section PROPERTIES%BANDSTRUCTURE%GW")
      END IF
      CALL section_vals_val_get(input_file, "MOTION%MD%STEP_START_VAL", i_val=step_start)
      IF (step_start /= 0) THEN
         CALL cp_abort(__LOCATION__, &
                       "Linearized RT-BSE requires MOTION%MD%STEP_START_VAL 0: it numbers its steps from 0 "// &
                       "and continues a run only through DFT%REAL_TIME_PROPAGATION%INITIAL_WFN RT_RESTART; "// &
                       "a value carried in by EXT_RESTART is switched off with EXT_RESTART%RESTART_COUNTERS F")
      END IF
      ! 3. Linearized: refuse VELOCITY_GAUGE and a magnetic kick; require the kick or a DFT%EFIELD, not both
      ! the kick and the field enter in the length gauge; the velocity gauge's vector potential has no term
      CALL section_vals_val_get(rtp_sec, "VELOCITY_GAUGE", l_val=velocity_gauge)
      IF (velocity_gauge) THEN
         CALL cp_abort(__LOCATION__, &
                       "Linearized RT-BSE couples the kick and the field in the length gauge only: set "// &
                       "DFT%REAL_TIME_PROPAGATION%VELOCITY_GAUGE F")
      END IF
      ! the propagation applies the electric kick or the field; a magnetic kick would be ignored silently
      CALL section_vals_val_get(rtp_sec, "APPLY_DELTA_PULSE", l_val=kick)
      CALL section_vals_val_get(rtp_sec, "APPLY_DELTA_PULSE_MAG", l_val=kick_mag)
      IF (kick_mag) THEN
         CALL cp_abort(__LOCATION__, &
                       "Linearized RT-BSE has no magnetic delta kick: set "// &
                       "DFT%REAL_TIME_PROPAGATION%APPLY_DELTA_PULSE_MAG F")
      END IF
      ! one drive per run: print_ft divides the dipole's transform by the kick's strength or the field's transform
      efield_sec => section_vals_get_subs_vals(dft_sec, "EFIELD")
      CALL section_vals_get(efield_sec, explicit=efield)
      IF (kick .AND. efield) THEN
         CALL cp_abort(__LOCATION__, &
                       "Linearized RT-BSE is driven by DFT%REAL_TIME_PROPAGATION%APPLY_DELTA_PULSE or by a "// &
                       "DFT%EFIELD, not by both: set APPLY_DELTA_PULSE F or remove the EFIELD section")
      END IF
      IF (.NOT. (kick .OR. efield)) THEN
         CALL cp_abort(__LOCATION__, &
                       "Linearized RT-BSE needs the delta kick or a DFT%EFIELD: set "// &
                       "DFT%REAL_TIME_PROPAGATION%APPLY_DELTA_PULSE T or add a DFT%EFIELD section with ENVELOP "// &
                       "GAUSSIAN or CUSTOM")
      END IF

      ! 4. Linearized: refuse an EFIELD envelope other than GAUSSIAN or CUSTOM, and a SIGMA <= 0
      ! CONSTANT and RAMP count their windows in MD steps, which AUTO_TIMESTEP rescales and the RK4 stage
      ! times fall between; SIGMA divides t - T0, and its default -1 is no width the input chose
      IF (efield) THEN
         CALL section_vals_get(efield_sec, n_repetition=n_fields)
         DO i_field = 1, n_fields
            CALL section_vals_val_get(efield_sec, "ENVELOP", i_rep_section=i_field, i_val=envelop_id)
            IF (envelop_id /= gaussian_env .AND. envelop_id /= custom_env) THEN
               CALL cp_abort(__LOCATION__, &
                             "Linearized RT-BSE takes a DFT%EFIELD with ENVELOP GAUSSIAN or CUSTOM only, since "// &
                             "CONSTANT and RAMP switch the field at MD steps: set ENVELOP GAUSSIAN or CUSTOM in "// &
                             "every DFT%EFIELD section; ENVELOP defaults to CONSTANT")
            END IF
            IF (envelop_id /= gaussian_env) CYCLE
            gaussian_sec => section_vals_get_subs_vals(efield_sec, "GAUSSIAN_ENV", i_rep_section=i_field)
            CALL section_vals_val_get(gaussian_sec, "SIGMA", r_val=sigma)
            IF (sigma <= 0.0_dp) THEN
               CALL cp_abort(__LOCATION__, &
                             "Linearized RT-BSE needs a positive DFT%EFIELD%GAUSSIAN_ENV%SIGMA, the width of "// &
                             "the pulse: set it in DFT%EFIELD section "//TRIM(ADJUSTL(cp_to_string(i_field)))// &
                             "; its default is -1")
            END IF
         END DO
      END IF
      ! 5. Refuse the first-peak shift for an open shell
      ! the shift takes its gap from one minimum and maximum over both spins
      CALL section_vals_val_get(rtp_sec, "RTBSE%TDA_SHIFT_TO_FIRST_PEAK", l_val=tda_shift)
      IF (tda .AND. tda_shift .AND. (uks .OR. roks)) THEN
         CALL cp_abort(__LOCATION__, &
                       "DFT%REAL_TIME_PROPAGATION%RTBSE%TDA_SHIFT_TO_FIRST_PEAK is not implemented for an "// &
                       "open-shell (UKS or ROKS) run, whose first-peak gap would mix the spin channels: set it to F")
      END IF
      ! 6. Linearized: refuse a periodic cell
      ! the kick or the field couples through the dipole operator about the reference point of
      ! REAL_TIME_PROPAGATION%PRINT%MOMENTS; on a periodic cell the atoms fold to images around that point, so
      ! the response would change with it; the W0 cut of CUTOFF_RADIUS_W0 needs a non-periodic cell too
      subsys_sec => section_vals_get_subs_vals3(force_env_sections, "SUBSYS", i_rep_section=iforce_eval)
      CALL section_vals_val_get(subsys_sec, "CELL%PERIODIC", i_val=periodic)
      IF (periodic /= use_perd_none) THEN
         CALL cp_abort(__LOCATION__, &
                       "Linearized RT-BSE needs a non-periodic cell, since its kick or field acts through the "// &
                       "dipole about the reference point of DFT%REAL_TIME_PROPAGATION%PRINT%MOMENTS: set PERIODIC "// &
                       "NONE in the SUBSYS%CELL section")
      END IF
      ! 7. Linearized: refuse RTBSE_HAMILTONIAN and the KERNEL inputs that do not run
      ! first, so that an input still setting RTBSE_HAMILTONIAN gets this refusal, not the COHSEX one
      rtbse_sec => section_vals_get_subs_vals(rtp_sec, "RTBSE")
      CALL check_rtbse_kernel_section(rtbse_sec)
      ! 8. Refuse a static COHSEX without RI_RS where the kernel needs W(omega=0)
      CALL rtbse_kernel_defaults(kernel_header, default_energies, default_screening)
      IF (screening_set) THEN
         screening = kernel_screening
      ELSE
         screening = default_screening
      END IF
      ! without RI_RS the static COHSEX keeps no W(omega=0), which the SEX kernel reads under SCREENED on
      ! both backends; IPA runs no SEX kernel
      CALL section_vals_val_get(properties_sec, "BANDSTRUCTURE%GW%RI_RS%_SECTION_PARAMETERS_", l_val=gw_ri_rs)
      CALL section_vals_val_get(properties_sec, "BANDSTRUCTURE%GW%COHSEX%_SECTION_PARAMETERS_", i_val=cohsex)
      IF (cohsex /= cohsex_off .AND. .NOT. gw_ri_rs .AND. kernel_header /= rtp_bse_header_ipa .AND. &
          screening == rtp_bse_screening_screened) THEN
         CALL cp_abort(__LOCATION__, &
                       "Linearized RT-BSE needs the screened interaction W(omega=0) from the GW of "// &
                       "PROPERTIES%BANDSTRUCTURE%GW under DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL%SCREENING "// &
                       "SCREENED, the default of the header BSE, and the static COHSEX of "// &
                       "PROPERTIES%BANDSTRUCTURE%GW%COHSEX keeps it only with PROPERTIES%BANDSTRUCTURE%GW%RI_RS: "// &
                       "set RI_RS, set another KERNEL%SCREENING, or remove the COHSEX section")
      END IF

      CALL timestop(handle)
   END SUBROUTINE check_rtbse_linearized_input

! **************************************************************************************************
!> \brief Refuses, before the SCF, the RTBSE inputs of the linearized RT-BSE that do not run: an
!>        explicit RTBSE_HAMILTONIAN, which the KERNEL section replaces, a SCREENING under the
!>        header IPA, and SCREENING ALPHA without an ALPHA of 0 or above
!> \param rtbse_sec the DFT%REAL_TIME_PROPAGATION%RTBSE section of a linearized run
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE check_rtbse_kernel_section(rtbse_sec)
      TYPE(section_vals_type), POINTER                   :: rtbse_sec

      INTEGER                                            :: header, screening
      LOGICAL                                            :: hamiltonian_set, screening_set
      REAL(KIND=dp)                                      :: alpha

      CALL section_vals_val_get(rtbse_sec, "KERNEL%_SECTION_PARAMETERS_", i_val=header)
      CALL section_vals_val_get(rtbse_sec, "KERNEL%SCREENING", i_val=screening, explicit=screening_set)
      CALL section_vals_val_get(rtbse_sec, "KERNEL%ALPHA", r_val=alpha)
      IF (header == rtp_bse_header_ipa .AND. screening_set) THEN
         CALL cp_abort(__LOCATION__, &
                       "DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL IPA runs without the Hartree and exchange kernels, "// &
                       "so DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL%SCREENING has no effect there: remove SCREENING, "// &
                       "or choose the header BSE, RPA or TDHF")
      END IF
      ! ALPHA's default -1 marks it unset
      IF (screening_set .AND. screening == rtp_bse_screening_alpha .AND. alpha < 0.0_dp) THEN
         CALL cp_abort(__LOCATION__, &
                       "DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL%SCREENING ALPHA replaces W by alpha times the bare "// &
                       "Coulomb interaction: set DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL%ALPHA to 0 or above")
      END IF
      CALL section_vals_val_get(rtbse_sec, "RTBSE_HAMILTONIAN", explicit=hamiltonian_set)
      IF (hamiltonian_set) THEN
         CALL cp_abort(__LOCATION__, &
                       "DFT%REAL_TIME_PROPAGATION%RTBSE%RTBSE_HAMILTONIAN is read by the full RT-BSE only: the "// &
                       "linearized RT-BSE takes its energies from DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL%ENERGIES. "// &
                       "Remove RTBSE_HAMILTONIAN: RTBSE_HAMILTONIAN KS becomes ENERGIES SCF, with SCREENING BARE on "// &
                       "the atomic-orbital RI kernel (KERNEL_RI AO), where KS ran the bare exchange")
      END IF
   END SUBROUTINE check_rtbse_kernel_section

! **************************************************************************************************
!> \brief expand a shortcutted functional section
!> \param functionals the functional section to expand
!> \param xc_section ...
!> \author fawzi
! **************************************************************************************************
   SUBROUTINE xc_functionals_expand(functionals, xc_section)
      TYPE(section_vals_type), POINTER                   :: functionals, xc_section

      CHARACTER(LEN=512)                                 :: wrn_msg
      INTEGER                                            :: ifun, nfun, shortcut
      TYPE(section_vals_type), POINTER                   :: xc_fun

      CALL section_vals_val_get(functionals, "_SECTION_PARAMETERS_", &
                                i_val=shortcut)

      ifun = 0
      nfun = 0
      DO
         ifun = ifun + 1
         xc_fun => section_vals_get_subs_vals2(functionals, i_section=ifun)
         IF (.NOT. ASSOCIATED(xc_fun)) EXIT
         nfun = nfun + 1
      END DO
!
      IF (shortcut /= xc_funct_no_shortcut .AND. shortcut /= xc_none .AND. nfun > 0) THEN
         WRITE (wrn_msg, '(A)') "User requested a shortcut while defining an explicit XC functional. "// &
            "This is not recommended as it could lead to spurious behaviour. Please check input parameters."
         CPWARN(wrn_msg)
      END IF

      SELECT CASE (shortcut)
      CASE (xc_funct_no_shortcut, xc_none)
         ! nothing to expand
      CASE (xc_funct_pbe0)
         CALL section_vals_val_set(functionals, "PBE%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "PBE%SCALE_X", &
                                   r_val=0.75_dp)
         CALL section_vals_val_set(functionals, "PBE%SCALE_C", &
                                   r_val=1.0_dp)
         ! Hartree Fock Exact Exchange
         CALL section_vals_val_set(xc_section, "HF%FRACTION", &
                                   r_val=0.25_dp)
         CALL section_vals_val_set(functionals, "_SECTION_PARAMETERS_", &
                                   i_val=xc_funct_no_shortcut)
      CASE (xc_funct_beefvdw)
         CALL section_vals_val_set(functionals, "PBE%_SECTION_PARAMETERS_", & !40% PBEc
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "PBE%SCALE_C", &
                                   r_val=0.3998335231_dp)
         CALL section_vals_val_set(functionals, "PBE%SCALE_X", & !no PBEx
                                   r_val=0.0000000000_dp)

         !PW92 correlation functional from libxc is required.
         !The cp2k-native PW92 gives disagreeing results (in the 0.01E_H
         !decimal) and yields inconsistent forces in a DEBUG run.
         !(rk, 6.3.2014)
         CALL section_vals_val_set(functionals, "LDA_C_PW%_SECTION_PARAMETERS_", & !60%LDA
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "LDA_C_PW%SCALE", &
                                   r_val=0.6001664769_dp)

         CALL section_vals_val_set(functionals, "BEEF%_SECTION_PARAMETERS_", & !BEEF exchange
                                   l_val=.TRUE.)

         !NONLOCAL, LMKLL.
         CALL section_vals_val_set(xc_section, "VDW_POTENTIAL%DISPERSION_FUNCTIONAL", &
                                   i_val=xc_vdw_fun_nonloc)
         CALL section_vals_val_set(xc_section, "VDW_POTENTIAL%NON_LOCAL%TYPE", &
                                   i_val=vdw_nl_LMKLL)
         CALL section_vals_val_set(functionals, "_SECTION_PARAMETERS_", &
                                   i_val=xc_funct_no_shortcut)
      CASE (xc_funct_b3lyp)
         CALL section_vals_val_set(functionals, "BECKE88%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "BECKE88%SCALE_X", &
                                   r_val=0.72_dp)
         CALL section_vals_val_set(functionals, "LYP%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "LYP%SCALE_C", &
                                   r_val=0.81_dp)
         CALL section_vals_val_set(functionals, "VWN%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "VWN%FUNCTIONAL_TYPE", &
                                   i_val=do_vwn5)
         CALL section_vals_val_set(functionals, "VWN%SCALE_C", &
                                   r_val=0.19_dp)
         CALL section_vals_val_set(functionals, "XALPHA%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "XALPHA%SCALE_X", &
                                   r_val=0.08_dp)
         ! Hartree Fock Exact Exchange
         CALL section_vals_val_set(xc_section, "HF%FRACTION", &
                                   r_val=0.20_dp)
         CALL section_vals_val_set(functionals, "_SECTION_PARAMETERS_", &
                                   i_val=xc_funct_no_shortcut)
      CASE (xc_funct_blyp)
         CALL section_vals_val_set(functionals, "BECKE88%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "LYP%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "_SECTION_PARAMETERS_", &
                                   i_val=xc_funct_no_shortcut)
      CASE (xc_funct_bp)
         CALL section_vals_val_set(functionals, "BECKE88%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "P86C%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "_SECTION_PARAMETERS_", &
                                   i_val=xc_funct_no_shortcut)
      CASE (xc_funct_pade)
         CALL section_vals_val_set(functionals, "PADE%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "_SECTION_PARAMETERS_", &
                                   i_val=xc_funct_no_shortcut)
      CASE (xc_funct_pbe)
         CALL section_vals_val_set(functionals, "PBE%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "_SECTION_PARAMETERS_", &
                                   i_val=xc_funct_no_shortcut)
      CASE (xc_funct_xwpbe)
         CALL section_vals_val_set(functionals, "XWPBE%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "_SECTION_PARAMETERS_", &
                                   i_val=xc_funct_no_shortcut)
      CASE (xc_funct_tpss)
         CALL section_vals_val_set(functionals, "TPSS%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "_SECTION_PARAMETERS_", &
                                   i_val=xc_funct_no_shortcut)
      CASE (xc_funct_olyp)
         CALL section_vals_val_set(functionals, "OPTX%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "LYP%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "_SECTION_PARAMETERS_", &
                                   i_val=xc_funct_no_shortcut)
      CASE (xc_funct_hcth120)
         CALL section_vals_val_set(functionals, "HCTH%_SECTION_PARAMETERS_", &
                                   l_val=.TRUE.)
         CALL section_vals_val_set(functionals, "HCTH%PARAMETER_SET", &
                                   i_val=120)
         CALL section_vals_val_set(functionals, "_SECTION_PARAMETERS_", &
                                   i_val=xc_funct_no_shortcut)
      CASE default
         CPABORT("unknown shortcut "//TRIM(ADJUSTL(cp_to_string(shortcut))))
      END SELECT
   END SUBROUTINE xc_functionals_expand

! **************************************************************************************************
!> \brief Replaces the requested sections in the input with those found
!>      in the external restart (EXT_RESTART%RESTART_FILE_NAME).
!> \param input_declaration ...
!> \param input_file the input file to initialize
!> \param para_env ...
!> \param output_unit ...
!> \author fawzi
! **************************************************************************************************
   SUBROUTINE handle_ext_restart(input_declaration, input_file, para_env, output_unit)
      TYPE(section_type), POINTER                        :: input_declaration
      TYPE(section_vals_type), POINTER                   :: input_file
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: output_unit

      CHARACTER(LEN=*), PARAMETER :: routineN = 'handle_ext_restart'

      CHARACTER(default_path_length)                     :: r_file_path
      INTEGER                                            :: handle
      TYPE(section_vals_type), POINTER                   :: r_section

      CALL timeset(routineN, handle)
      ! Handle restart file
      r_section => section_vals_get_subs_vals(input_file, "EXT_RESTART")
      CALL section_vals_val_get(r_section, "RESTART_FILE_NAME", c_val=r_file_path)

      IF (r_file_path /= " ") THEN
         BLOCK
            CHARACTER(default_path_length)                     :: binary_restart_file
            CHARACTER(default_string_length)                   :: path
            CHARACTER(LEN=default_string_length), &
               DIMENSION(:), POINTER                           :: restarted_infos
            INTEGER                                            :: ensemble, i_rep_val, &
                                                                  iforce_eval, myi, n_rep_val, &
                                                                  nforce_eval1, nforce_eval2
            INTEGER, DIMENSION(:), POINTER                     :: ivec, iwalkers_status, iwork, &
                                                                  rwalkers_status
            LOGICAL                                            :: bsse_check, check, explicit1, explicit2, &
                                                                  flag, flag2, qmmm_check, subsys_check
            REAL(KIND=dp)                                      :: myt
            REAL(KIND=dp), DIMENSION(:), POINTER               :: vec, work
            TYPE(section_vals_type), POINTER                   :: rep_sections, restart_file, &
                                                                  section, section1, section2, &
                                                                  sections1, sections2

            NULLIFY (restarted_infos, iwalkers_status, rwalkers_status, vec, ivec, work, iwork)
            CALL section_vals_val_get(r_section, "BINARY_RESTART_FILE_NAME", c_val=binary_restart_file)

            BLOCK
               TYPE(cp_parser_type)                      :: cpparser
               TYPE(cp_unit_set_type)                   :: default_units
               ! parse the input
               NULLIFY (restart_file)
               CALL section_vals_create(restart_file, input_declaration)
               CALL parser_create(cpparser, file_name=r_file_path, para_env=para_env)
               CALL cp_unit_set_create(default_units, "OUTPUT")
               CALL section_vals_parse(restart_file, cpparser, root_section=.FALSE., &
                                       default_units=default_units)
               CALL cp_unit_set_release(default_units)
               CALL parser_release(cpparser)
            END BLOCK

            ! Restart and input files same number of force_env sections
            sections1 => section_vals_get_subs_vals(restart_file, "FORCE_EVAL")
            CALL section_vals_get(sections1, n_repetition=nforce_eval1)
            sections2 => section_vals_get_subs_vals(input_file, "FORCE_EVAL")
            CALL section_vals_get(sections2, n_repetition=nforce_eval2)
            IF (nforce_eval1 /= nforce_eval2) THEN
               CPABORT("Restart and input file MUST have the number of force_env sections")
            END IF
            ! Handle default restarts
            CALL handle_defaults_restart(r_section)

            ! Real restart of force_evals
            DO iforce_eval = 1, nforce_eval1
               section1 => section_vals_get_subs_vals3(sections1, "SUBSYS", &
                                                       i_rep_section=iforce_eval)
               section2 => section_vals_get_subs_vals3(sections2, "SUBSYS", &
                                                       i_rep_section=iforce_eval)
               ! Some care needs to be handled when treating multiple force_eval
               ! Both subsys need to be consistently associated or not
               ! Mixed stuff will be rejected for safety reason..
               subsys_check = (ASSOCIATED(section1) .EQV. ASSOCIATED(section2))
               IF (subsys_check) THEN
                  IF (ASSOCIATED(section1)) THEN
                     CALL section_vals_val_get(r_section, "RESTART_CELL", l_val=flag)
                     IF (flag) THEN
                        section => section_vals_get_subs_vals(section1, "CELL")
                        CALL section_vals_set_subs_vals(section2, "CELL", section)
                        CALL set_restart_info("CELL", restarted_infos)
                     END IF

                     CALL section_vals_val_get(r_section, "RESTART_POS", l_val=flag)
                     IF (flag) THEN
                        section => section_vals_get_subs_vals(section1, "COORD")
                        CALL section_vals_set_subs_vals(section2, "COORD", section)
                        CALL set_restart_info("COORDINATES", restarted_infos)
                        ! Copy over also the information on the multiple_unit_cell
                        CALL section_vals_val_get(section1, "TOPOLOGY%MULTIPLE_UNIT_CELL", i_vals=ivec)
                        ALLOCATE (iwork(3))
                        iwork = ivec
                        CALL section_vals_val_set(section2, "TOPOLOGY%MULTIPLE_UNIT_CELL", i_vals_ptr=iwork)
                     END IF

                     CALL section_vals_val_get(r_section, "RESTART_RANDOMG", l_val=flag)
                     IF (flag) THEN
                        section => section_vals_get_subs_vals(section1, "RNG_INIT")
                        CALL section_vals_set_subs_vals(section2, "RNG_INIT", section)
                        CALL set_restart_info("RANDOM NUMBER GENERATOR", restarted_infos)
                     END IF

                     CALL section_vals_val_get(r_section, "RESTART_VEL", l_val=flag)
                     IF (flag) THEN
                        section => section_vals_get_subs_vals(section1, "VELOCITY")
                        CALL section_vals_set_subs_vals(section2, "VELOCITY", section)
                        CALL set_restart_info("VELOCITIES", restarted_infos)
                     END IF

                     ! Core-Shell information "restarted" only when strictly necessary
                     CALL section_vals_val_get(r_section, "RESTART_SHELL_POS", l_val=flag)
                     IF (flag) THEN
                        section => section_vals_get_subs_vals(section1, "SHELL_COORD")
                        CALL section_vals_set_subs_vals(section2, "SHELL_COORD", section)
                        IF (check_restart(section1, section2, "SHELL_COORD")) THEN
                           CALL set_restart_info("SHELL COORDINATES", restarted_infos)
                        END IF
                     END IF
                     CALL section_vals_val_get(r_section, "RESTART_CORE_POS", l_val=flag)
                     IF (flag) THEN
                        section => section_vals_get_subs_vals(section1, "CORE_COORD")
                        CALL section_vals_set_subs_vals(section2, "CORE_COORD", section)
                        IF (check_restart(section1, section2, "CORE_COORD")) THEN
                           CALL set_restart_info("CORE COORDINATES", restarted_infos)
                        END IF
                     END IF
                     CALL section_vals_val_get(r_section, "RESTART_SHELL_VELOCITY", l_val=flag)
                     IF (flag) THEN
                        section => section_vals_get_subs_vals(section1, "SHELL_VELOCITY")
                        CALL section_vals_set_subs_vals(section2, "SHELL_VELOCITY", section)
                        IF (check_restart(section1, section2, "SHELL_VELOCITY")) THEN
                           CALL set_restart_info("SHELL VELOCITIES", restarted_infos)
                        END IF
                     END IF
                     CALL section_vals_val_get(r_section, "RESTART_CORE_VELOCITY", l_val=flag)
                     IF (flag) THEN
                        section => section_vals_get_subs_vals(section1, "CORE_VELOCITY")
                        CALL section_vals_set_subs_vals(section2, "CORE_VELOCITY", section)
                        IF (check_restart(section1, section2, "CORE_VELOCITY")) THEN
                           CALL set_restart_info("CORE VELOCITIES", restarted_infos)
                        END IF
                     END IF
                  END IF
               ELSE
                  CALL cp_abort(__LOCATION__, &
                                "Error while reading the restart file. Two force_eval have incompatible"// &
                                " subsys.One of them has an allocated subsys while the other has not! Check your"// &
                                " input file or whether the restart file is compatible with the input!")
               END IF
               ! QMMM restarts
               CALL section_vals_val_get(r_section, "RESTART_QMMM", l_val=flag)
               section1 => section_vals_get_subs_vals3(sections1, "QMMM", i_rep_section=iforce_eval)
               section2 => section_vals_get_subs_vals3(sections2, "QMMM", i_rep_section=iforce_eval)
               CALL section_vals_get(section1, explicit=explicit1)
               CALL section_vals_get(section2, explicit=explicit2)
               qmmm_check = (explicit1 .AND. explicit2)
               IF (flag .AND. qmmm_check) THEN
                  CALL set_restart_info("QMMM TRANSLATION VECTOR", restarted_infos)
                  CALL section_vals_val_get(section1, "INITIAL_TRANSLATION_VECTOR", r_vals=vec)
                  ALLOCATE (work(3))
                  work = vec
                  CALL section_vals_val_set(section2, "INITIAL_TRANSLATION_VECTOR", r_vals_ptr=work)
               END IF
               ! BSSE restarts
               CALL section_vals_val_get(r_section, "RESTART_BSSE", l_val=flag)
               section1 => section_vals_get_subs_vals3(sections1, "BSSE", i_rep_section=iforce_eval)
               section2 => section_vals_get_subs_vals3(sections2, "BSSE", i_rep_section=iforce_eval)
               CALL section_vals_get(section1, explicit=explicit1)
               CALL section_vals_get(section2, explicit=explicit2)
               bsse_check = (explicit1 .AND. explicit2)
               IF (flag .AND. bsse_check) THEN
                  section => section_vals_get_subs_vals(section1, "FRAGMENT_ENERGIES")
                  CALL section_vals_set_subs_vals(section2, "FRAGMENT_ENERGIES", section)
                  CALL set_restart_info("BSSE FRAGMENT ENERGIES", restarted_infos)
               END IF
            END DO

            CALL section_vals_val_get(r_section, "RESTART_COUNTERS", l_val=flag)
            IF (flag) THEN
               IF (check_restart(input_file, restart_file, "MOTION%MD")) THEN
                  CALL section_vals_val_get(restart_file, "MOTION%MD%STEP_START_VAL", i_val=myi)
                  CALL section_vals_val_set(input_file, "MOTION%MD%STEP_START_VAL", i_val=myi)
                  CALL section_vals_val_get(restart_file, "MOTION%MD%TIME_START_VAL", r_val=myt)
                  CALL section_vals_val_set(input_file, "MOTION%MD%TIME_START_VAL", r_val=myt)
                  CALL section_vals_val_get(restart_file, "MOTION%MD%ECONS_START_VAL", r_val=myt)
                  CALL section_vals_val_set(input_file, "MOTION%MD%ECONS_START_VAL", r_val=myt)
                  CALL set_restart_info("MD COUNTERS", restarted_infos)
               END IF
               !
               ! Electronic extended variable (&MOTION&MD&ELECTRONS): q, p and the potentiostat
               ! state belong to the trajectory, so they are restored together with the MD counters.
               ! Without this a continued run silently restarts from the input deck's Q_INIT/P_INIT.
               ! check_restart requires the section in BOTH decks, so inputs without &ELECTRONS
               ! are unaffected.
               IF (check_restart(input_file, restart_file, "MOTION%MD%ELECTRONS")) THEN
                  CALL section_vals_val_get(restart_file, "MOTION%MD%ELECTRONS%Q_INIT", r_val=myt)
                  CALL section_vals_val_set(input_file, "MOTION%MD%ELECTRONS%Q_INIT", r_val=myt)
                  CALL section_vals_val_get(restart_file, "MOTION%MD%ELECTRONS%P_INIT", r_val=myt)
                  CALL section_vals_val_set(input_file, "MOTION%MD%ELECTRONS%P_INIT", r_val=myt)
                  CALL section_vals_val_get(restart_file, "MOTION%MD%ELECTRONS%POTENTIOSTAT_ENERGY", &
                                            r_val=myt)
                  CALL section_vals_val_set(input_file, "MOTION%MD%ELECTRONS%POTENTIOSTAT_ENERGY", &
                                            r_val=myt)
                  CALL section_vals_val_get(restart_file, "MOTION%MD%ELECTRONS%CURRENT_FERMI_LEVEL", &
                                            r_val=myt)
                  CALL section_vals_val_set(input_file, "MOTION%MD%ELECTRONS%CURRENT_FERMI_LEVEL", &
                                            r_val=myt)
                  CALL section_vals_val_get(restart_file, "MOTION%MD%ELECTRONS%CURRENT_WORKFUNCTION", &
                                            r_val=myt)
                  CALL section_vals_val_set(input_file, "MOTION%MD%ELECTRONS%CURRENT_WORKFUNCTION", &
                                            r_val=myt)
                  CALL set_restart_info("ELECTRONIC POTENTIOSTAT STATE", restarted_infos)
               END IF
               !
               IF (check_restart(input_file, restart_file, "MOTION%GEO_OPT")) THEN
                  ! GEO_OPT
                  CALL section_vals_val_get(restart_file, "MOTION%GEO_OPT%STEP_START_VAL", i_val=myi)
                  CALL section_vals_val_set(input_file, "MOTION%GEO_OPT%STEP_START_VAL", i_val=myi)
                  CALL set_restart_info("GEO_OPT COUNTERS", restarted_infos)
                  ! ROT_OPT
                  IF (check_restart(input_file, restart_file, "MOTION%GEO_OPT%TRANSITION_STATE%DIMER%ROT_OPT")) THEN
                     CALL section_vals_val_get(restart_file, "MOTION%GEO_OPT%TRANSITION_STATE%DIMER%ROT_OPT%STEP_START_VAL", &
                                               i_val=myi)
                     CALL section_vals_val_set(input_file, "MOTION%GEO_OPT%TRANSITION_STATE%DIMER%ROT_OPT%STEP_START_VAL", &
                                               i_val=myi)
                     CALL set_restart_info("ROT_OPT COUNTERS", restarted_infos)
                  END IF
               END IF
               !
               IF (check_restart(input_file, restart_file, "MOTION%GEO_OPT")) THEN
                  ! CELL_OPT
                  CALL section_vals_val_get(restart_file, "MOTION%CELL_OPT%STEP_START_VAL", i_val=myi)
                  CALL section_vals_val_set(input_file, "MOTION%CELL_OPT%STEP_START_VAL", i_val=myi)
                  CALL set_restart_info("CELL_OPT COUNTERS", restarted_infos)
               END IF
               !
               IF (check_restart(input_file, restart_file, "OPTIMIZE_INPUT")) THEN
                  CALL section_vals_val_get(restart_file, "OPTIMIZE_INPUT%ITER_START_VAL", i_val=myi)
                  CALL section_vals_val_set(input_file, "OPTIMIZE_INPUT%ITER_START_VAL", i_val=myi)
                  CALL set_restart_info("OPTIMIZE_INPUT ITERATION NUMBER", restarted_infos)
               END IF
               !
               IF (check_restart(input_file, restart_file, "MOTION%PINT")) THEN
                  ! PINT
                  CALL section_vals_val_get(restart_file, "MOTION%PINT%ITERATION", i_val=myi)
                  CALL section_vals_val_set(input_file, "MOTION%PINT%ITERATION", i_val=myi)
                  CALL set_restart_info("PINT ITERATION NUMBER", restarted_infos)
               END IF
               !
               CALL section_vals_val_get(r_section, "RESTART_METADYNAMICS", l_val=flag2)
               IF (flag2 .AND. check_restart(input_file, restart_file, "MOTION%FREE_ENERGY%METADYN")) THEN
                  CALL section_vals_val_get(restart_file, &
                                            "MOTION%FREE_ENERGY%METADYN%STEP_START_VAL", i_val=myi)
                  CALL section_vals_val_set(input_file, &
                                            "MOTION%FREE_ENERGY%METADYN%STEP_START_VAL", i_val=myi)
                  CALL section_vals_val_get(restart_file, &
                                            "MOTION%FREE_ENERGY%METADYN%NHILLS_START_VAL", i_val=myi)
                  CALL section_vals_val_set(input_file, &
                                            "MOTION%FREE_ENERGY%METADYN%NHILLS_START_VAL", i_val=myi)
                  !RG Adaptive hills
                  CALL section_vals_val_get(restart_file, &
                                            "MOTION%FREE_ENERGY%METADYN%OLD_HILL_NUMBER", i_val=myi)
                  CALL section_vals_val_set(input_file, &
                                            "MOTION%FREE_ENERGY%METADYN%OLD_HILL_NUMBER", i_val=myi)
                  CALL section_vals_val_get(restart_file, &
                                            "MOTION%FREE_ENERGY%METADYN%OLD_HILL_STEP", i_val=myi)
                  CALL section_vals_val_set(input_file, &
                                            "MOTION%FREE_ENERGY%METADYN%OLD_HILL_STEP", i_val=myi)
                  !RG Adaptive hills
                  CALL set_restart_info("METADYNAMIC COUNTERS", restarted_infos)
               END IF
            END IF

            CALL section_vals_val_get(r_section, "RESTART_AVERAGES", l_val=flag)
            IF (flag) THEN
               IF (check_restart(input_file, restart_file, "MOTION%MD")) THEN
                  rep_sections => section_vals_get_subs_vals(restart_file, "MOTION%MD%AVERAGES%RESTART_AVERAGES")
                  CALL section_vals_set_subs_vals(input_file, "MOTION%MD%AVERAGES%RESTART_AVERAGES", rep_sections)
                  CALL set_restart_info("MD AVERAGES", restarted_infos)
               END IF
            END IF

            CALL section_vals_val_get(r_section, "RESTART_BAND", l_val=flag)
            IF (flag .AND. check_restart(input_file, restart_file, "MOTION%BAND")) THEN
               rep_sections => section_vals_get_subs_vals(restart_file, "MOTION%BAND%REPLICA")
               CALL section_vals_set_subs_vals(input_file, "MOTION%BAND%REPLICA", rep_sections)
               CALL set_restart_info("BAND CALCULATION", restarted_infos)
            END IF

            CALL section_vals_val_get(r_section, "RESTART_OPTIMIZE_INPUT_VARIABLES", l_val=flag)
            IF (flag .AND. check_restart(input_file, restart_file, "OPTIMIZE_INPUT%VARIABLE")) THEN
               rep_sections => section_vals_get_subs_vals(restart_file, "OPTIMIZE_INPUT%VARIABLE")
               CALL section_vals_set_subs_vals(input_file, "OPTIMIZE_INPUT%VARIABLE", rep_sections)
               CALL set_restart_info("OPTIMIZE_INPUT: VARIABLES", restarted_infos)
            END IF

            CALL section_vals_val_get(r_section, "RESTART_BAROSTAT", l_val=flag)
            IF (flag .AND. check_restart(input_file, restart_file, "MOTION%MD%BAROSTAT")) THEN
               section => section_vals_get_subs_vals(restart_file, &
                                                     "MOTION%MD%BAROSTAT%MASS")
               CALL section_vals_set_subs_vals(input_file, "MOTION%MD%BAROSTAT%MASS", &
                                               section)
               section => section_vals_get_subs_vals(restart_file, &
                                                     "MOTION%MD%BAROSTAT%VELOCITY")
               CALL section_vals_set_subs_vals(input_file, "MOTION%MD%BAROSTAT%VELOCITY", &
                                               section)
               CALL set_restart_info("BAROSTAT", restarted_infos)
            END IF

            flag = check_restart(input_file, restart_file, "MOTION%MD")
            IF (flag) THEN
               CALL section_vals_val_get(input_file, "MOTION%MD%ENSEMBLE", i_val=ensemble)
               IF (ensemble == npt_i_ensemble .OR. ensemble == npt_f_ensemble .OR. ensemble == npt_ia_ensemble) THEN
                  CALL section_vals_val_get(r_section, "RESTART_BAROSTAT_THERMOSTAT", l_val=flag)
                  check = check_restart(input_file, restart_file, "MOTION%MD%BAROSTAT")
                  CALL restart_thermostat(flag, input_file, restart_file, "MOTION%MD%BAROSTAT%THERMOSTAT", &
                                          check=check)
                  IF (flag .AND. check) CALL set_restart_info("THERMOSTAT OF BAROSTAT", restarted_infos)
               END IF
            END IF

            check = check_restart(input_file, restart_file, "MOTION%MD%SHELL")
            IF (check) THEN
               CALL section_vals_val_get(r_section, "RESTART_SHELL_THERMOSTAT", l_val=flag)
               CALL restart_thermostat(flag, input_file, restart_file, "MOTION%MD%SHELL%THERMOSTAT")
               CALL set_restart_info("SHELL THERMOSTAT", restarted_infos)
            END IF

            CALL section_vals_val_get(r_section, "RESTART_THERMOSTAT", l_val=flag)
            CALL restart_thermostat(flag, input_file, restart_file, "MOTION%MD%THERMOSTAT")
            IF (flag) CALL set_restart_info("PARTICLE THERMOSTAT", restarted_infos)

            CALL section_vals_val_get(r_section, "RESTART_CONSTRAINT", l_val=flag)
            IF (flag .AND. check_restart(input_file, restart_file, "MOTION%CONSTRAINT")) THEN
               section => section_vals_get_subs_vals(restart_file, "MOTION%CONSTRAINT")
               CALL section_vals_set_subs_vals(input_file, "MOTION%CONSTRAINT", section)
               CALL set_restart_info("CONSTRAINTS/RESTRAINTS", restarted_infos)
            END IF

            CALL section_vals_val_get(r_section, "RESTART_METADYNAMICS", l_val=flag)
            IF (flag .AND. check_restart(input_file, restart_file, "MOTION%FREE_ENERGY%METADYN")) THEN
               section => section_vals_get_subs_vals(restart_file, &
                                                     "MOTION%FREE_ENERGY%METADYN%SPAWNED_HILLS_POS")
               CALL section_vals_set_subs_vals(input_file, "MOTION%FREE_ENERGY%METADYN%SPAWNED_HILLS_POS", &
                                               section)
               section => section_vals_get_subs_vals(restart_file, &
                                                     "MOTION%FREE_ENERGY%METADYN%SPAWNED_HILLS_SCALE")
               CALL section_vals_set_subs_vals(input_file, "MOTION%FREE_ENERGY%METADYN%SPAWNED_HILLS_SCALE", &
                                               section)
               section => section_vals_get_subs_vals(restart_file, &
                                                     "MOTION%FREE_ENERGY%METADYN%SPAWNED_HILLS_HEIGHT")
               CALL section_vals_set_subs_vals(input_file, "MOTION%FREE_ENERGY%METADYN%SPAWNED_HILLS_HEIGHT", &
                                               section)
               section => section_vals_get_subs_vals(restart_file, &
                                                     "MOTION%FREE_ENERGY%METADYN%SPAWNED_HILLS_INVDT")
               CALL section_vals_set_subs_vals(input_file, "MOTION%FREE_ENERGY%METADYN%SPAWNED_HILLS_INVDT", &
                                               section)
               ! Extended Lagrangian
               section => section_vals_get_subs_vals(restart_file, &
                                                     "MOTION%FREE_ENERGY%METADYN%EXT_LAGRANGE_SS0")
               CALL section_vals_set_subs_vals(input_file, "MOTION%FREE_ENERGY%METADYN%EXT_LAGRANGE_SS0", &
                                               section)
               section => section_vals_get_subs_vals(restart_file, &
                                                     "MOTION%FREE_ENERGY%METADYN%EXT_LAGRANGE_VVP")
               CALL section_vals_set_subs_vals(input_file, "MOTION%FREE_ENERGY%METADYN%EXT_LAGRANGE_VVP", &
                                               section)
               section => section_vals_get_subs_vals(restart_file, &
                                                     "MOTION%FREE_ENERGY%METADYN%EXT_LAGRANGE_SS")
               CALL section_vals_set_subs_vals(input_file, "MOTION%FREE_ENERGY%METADYN%EXT_LAGRANGE_SS", &
                                               section)
               section => section_vals_get_subs_vals(restart_file, &
                                                     "MOTION%FREE_ENERGY%METADYN%EXT_LAGRANGE_FS")
               CALL section_vals_set_subs_vals(input_file, "MOTION%FREE_ENERGY%METADYN%EXT_LAGRANGE_FS", &
                                               section)
               CALL set_restart_info("METADYNAMICS", restarted_infos)
            END IF

            CALL section_vals_val_get(r_section, "RESTART_TEMPERATURE_ANNEALING", l_val=flag)
            IF (flag .AND. check_restart(input_file, restart_file, "MOTION%MD")) THEN
               CALL section_vals_val_get(input_file, "MOTION%MD%TEMPERATURE_ANNEALING", r_val=myt, explicit=explicit1)
               IF ((.NOT. explicit1) .OR. (ABS(1._dp - myt) <= 1.E-10_dp)) THEN
                  CALL cp_warn(__LOCATION__, &
                               "I'm about to override the input temperature "// &
                               "with the temperature found in external restart "// &
                               "but TEMPERATURE_ANNEALING isn't explicitly given or it is set to 1.")
               END IF
               CALL section_vals_val_get(restart_file, "MOTION%MD%TEMPERATURE", r_val=myt, explicit=explicit1)
               IF (explicit1) THEN
                  CALL section_vals_val_get(input_file, "MOTION%MD%TEMPERATURE", r_val=myt)
               ELSE
                  CALL cp_warn(__LOCATION__, &
                               "I'm not going to override the input temperature "// &
                               "since the temperature isn't explicitly given in the external restart.")
               END IF
            END IF

            CALL section_vals_val_get(r_section, "RESTART_WALKERS", l_val=flag)
            IF (flag .AND. check_restart(input_file, restart_file, "MOTION%FREE_ENERGY%METADYN%MULTIPLE_WALKERS")) THEN
               CALL section_vals_val_get(restart_file, "MOTION%FREE_ENERGY%METADYN%MULTIPLE_WALKERS%WALKERS_STATUS", &
                                         i_vals=rwalkers_status)
               ALLOCATE (iwalkers_status(SIZE(rwalkers_status)))
               iwalkers_status = rwalkers_status
               CALL section_vals_val_set(input_file, "MOTION%FREE_ENERGY%METADYN%MULTIPLE_WALKERS%WALKERS_STATUS", &
                                         i_vals_ptr=iwalkers_status)
               CALL set_restart_info("WALKERS INFO", restarted_infos)
            END IF

            CALL section_vals_val_get(r_section, "RESTART_DIMER", l_val=flag)
            IF (flag .AND. check_restart(input_file, restart_file, "MOTION%GEO_OPT%TRANSITION_STATE%DIMER")) THEN
               section => section_vals_get_subs_vals(restart_file, &
                                                     "MOTION%GEO_OPT%TRANSITION_STATE%DIMER%DIMER_VECTOR")
               CALL section_vals_set_subs_vals(input_file, "MOTION%GEO_OPT%TRANSITION_STATE%DIMER%DIMER_VECTOR", &
                                               section)
               CALL set_restart_info("DIMER TRANSITION STATE SEARCH", restarted_infos)
            END IF

            CALL section_vals_val_get(r_section, "CUSTOM_PATH", n_rep_val=n_rep_val)
            DO i_rep_val = 1, n_rep_val
               CALL section_vals_val_get(r_section, "CUSTOM_PATH", i_rep_val=i_rep_val, c_val=path)
               IF (path /= " ") THEN
                  section => section_vals_get_subs_vals(restart_file, path)
                  CALL section_vals_set_subs_vals(input_file, path, section)
                  CALL set_restart_info("USER RESTART: "//TRIM(path), restarted_infos)
               END IF
            END DO

            CALL section_vals_val_get(r_section, "RESTART_RTP", l_val=flag)
            !          IF(flag.AND.check_restart(input_file, restart_file, "FORCE_EVAL%DFT%REAL_TIME_PROPAGATION")) THEN
            IF (flag) THEN
               section => section_vals_get_subs_vals(restart_file, &
                                                     "FORCE_EVAL%DFT%REAL_TIME_PROPAGATION")
               CALL section_vals_val_get(section, "INITIAL_WFN", i_val=myi)
               CALL section_vals_val_set(input_file, "FORCE_EVAL%DFT%REAL_TIME_PROPAGATION%INITIAL_WFN", &
                                         i_val=myi)
               CALL set_restart_info("REAL TIME PROPAGATION", restarted_infos)
            END IF

            ! PIMD
            CALL section_vals_val_get(r_section, "RESTART_PINT_POS", l_val=flag)
            IF (flag) THEN
               section => section_vals_get_subs_vals(restart_file, "MOTION%PINT%BEADS%COORD")
               CALL section_vals_set_subs_vals(input_file, "MOTION%PINT%BEADS%COORD", section)
               CALL set_restart_info("PINT BEAD POSITIONS", restarted_infos)
            END IF
            CALL section_vals_val_get(r_section, "RESTART_PINT_VEL", l_val=flag)
            IF (flag) THEN
               section => section_vals_get_subs_vals(restart_file, "MOTION%PINT%BEADS%VELOCITY")
               CALL section_vals_set_subs_vals(input_file, "MOTION%PINT%BEADS%VELOCITY", section)
               CALL set_restart_info("PINT BEAD VELOCITIES", restarted_infos)
            END IF
            CALL section_vals_val_get(r_section, "RESTART_PINT_NOSE", l_val=flag)
            IF (flag) THEN
               section => section_vals_get_subs_vals(restart_file, "MOTION%PINT%NOSE%COORD")
               CALL section_vals_set_subs_vals(input_file, "MOTION%PINT%NOSE%COORD", section)
               section => section_vals_get_subs_vals(restart_file, "MOTION%PINT%NOSE%VELOCITY")
               CALL section_vals_set_subs_vals(input_file, "MOTION%PINT%NOSE%VELOCITY", section)
               CALL set_restart_info("PINT NOSE THERMOSTAT", restarted_infos)
            END IF
            CALL section_vals_val_get(r_section, "RESTART_PINT_GLE", l_val=flag)
            IF (flag) THEN
               section => section_vals_get_subs_vals(restart_file, "MOTION%PINT%GLE")
               CALL section_vals_set_subs_vals(input_file, "MOTION%PINT%GLE", section)
               CALL set_restart_info("PINT GLE THERMOSTAT", restarted_infos)
            END IF

            ! PIMC
            !
            CALL section_vals_val_get(r_section, "RESTART_HELIUM_POS", l_val=flag)
            IF (flag) THEN
               CALL section_vals_val_get(input_file, "MOTION%PINT%HELIUM%NUM_ENV", &
                                         explicit=explicit1)
               IF (.NOT. explicit1) THEN
                  CALL section_vals_val_get(restart_file, "MOTION%PINT%HELIUM%NUM_ENV", i_val=myi)
                  CALL section_vals_val_set(input_file, "MOTION%PINT%HELIUM%NUM_ENV", i_val=myi)
               END IF
               section => section_vals_get_subs_vals(restart_file, "MOTION%PINT%HELIUM%COORD")
               CALL section_vals_set_subs_vals(input_file, "MOTION%PINT%HELIUM%COORD", section)
               CALL set_restart_info("HELIUM BEAD POSITIONS", restarted_infos)
            END IF
            !
            CALL section_vals_val_get(r_section, "RESTART_HELIUM_PERMUTATION", l_val=flag)
            IF (flag) THEN
               CALL section_vals_val_get(input_file, "MOTION%PINT%HELIUM%NUM_ENV", &
                                         explicit=explicit1)
               IF (.NOT. explicit1) THEN
                  CALL section_vals_val_get(restart_file, "MOTION%PINT%HELIUM%NUM_ENV", i_val=myi)
                  CALL section_vals_val_set(input_file, "MOTION%PINT%HELIUM%NUM_ENV", i_val=myi)
               END IF
               section => section_vals_get_subs_vals(restart_file, "MOTION%PINT%HELIUM%PERM")
               CALL section_vals_set_subs_vals(input_file, "MOTION%PINT%HELIUM%PERM", section)
               CALL set_restart_info("HELIUM PERMUTATION STATE", restarted_infos)
            END IF
            !
            CALL section_vals_val_get(r_section, "RESTART_HELIUM_FORCE", l_val=flag)
            IF (flag) THEN
               CALL section_vals_val_get(input_file, "MOTION%PINT%HELIUM%NUM_ENV", &
                                         explicit=explicit1)
               IF (.NOT. explicit1) THEN
                  CALL section_vals_val_get(restart_file, "MOTION%PINT%HELIUM%NUM_ENV", i_val=myi)
                  CALL section_vals_val_set(input_file, "MOTION%PINT%HELIUM%NUM_ENV", i_val=myi)
               END IF
               section => section_vals_get_subs_vals(restart_file, "MOTION%PINT%HELIUM%FORCE")
               CALL section_vals_set_subs_vals(input_file, "MOTION%PINT%HELIUM%FORCE", section)
               CALL set_restart_info("HELIUM FORCES ON SOLUTE", restarted_infos)
            END IF
            !
            CALL section_vals_val_get(r_section, "RESTART_HELIUM_RNG", l_val=flag)
            IF (flag) THEN
               CALL section_vals_val_get(input_file, "MOTION%PINT%HELIUM%NUM_ENV", &
                                         explicit=explicit1)
               IF (.NOT. explicit1) THEN
                  CALL section_vals_val_get(restart_file, "MOTION%PINT%HELIUM%NUM_ENV", i_val=myi)
                  CALL section_vals_val_set(input_file, "MOTION%PINT%HELIUM%NUM_ENV", i_val=myi)
               END IF
               section => section_vals_get_subs_vals(restart_file, "MOTION%PINT%HELIUM%RNG_STATE")
               CALL section_vals_set_subs_vals(input_file, "MOTION%PINT%HELIUM%RNG_STATE", section)
               CALL set_restart_info("HELIUM RNG STATE", restarted_infos)
            END IF
            !
            !
            CALL section_vals_val_get(r_section, "RESTART_HELIUM_DENSITIES", l_val=flag)
            IF (flag) THEN
               CALL section_vals_val_get(input_file, "MOTION%PINT%HELIUM%NUM_ENV", &
                                         explicit=explicit1)
               IF (.NOT. explicit1) THEN
                  CALL section_vals_val_get(restart_file, "MOTION%PINT%HELIUM%NUM_ENV", i_val=myi)
                  CALL section_vals_val_set(input_file, "MOTION%PINT%HELIUM%NUM_ENV", i_val=myi)
               END IF
               section => section_vals_get_subs_vals(restart_file, "MOTION%PINT%HELIUM%RHO")
               CALL section_vals_set_subs_vals(input_file, "MOTION%PINT%HELIUM%RHO", section)
               CALL set_restart_info("HELIUM DENSITIES", restarted_infos)
            END IF
            !
            CALL section_vals_val_set(r_section, "RESTART_FILE_NAME", c_val=" ")
            CALL section_vals_release(restart_file)
            CALL release_restart_info(restarted_infos, r_file_path, binary_restart_file, &
                                      output_unit)
         END BLOCK
      END IF
      CALL timestop(handle)
   END SUBROUTINE handle_ext_restart

! **************************************************************************************************
!> \brief store information on the restarted quantities
!> \param label ...
!> \param restarted_infos ...
!> \author Teodoro Laino [tlaino] 09.2008 - University of Zurich
! **************************************************************************************************
   SUBROUTINE set_restart_info(label, restarted_infos)

      CHARACTER(LEN=*), INTENT(IN)                       :: label
      CHARACTER(LEN=default_string_length), &
         DIMENSION(:), POINTER                           :: restarted_infos

      INTEGER                                            :: isize

      isize = 0
      IF (ASSOCIATED(restarted_infos)) isize = SIZE(restarted_infos)
      isize = isize + 1
      CALL reallocate(restarted_infos, 1, isize)
      restarted_infos(isize) = TRIM(label)

   END SUBROUTINE set_restart_info

! **************************************************************************************************
!> \brief dumps on output the information on the information effectively restarted
!> \param restarted_infos ...
!> \param r_file_path ...
!> \param binary_restart_file ...
!> \param output_unit ...
!> \author Teodoro Laino [tlaino] 09.2008 - University of Zurich
! **************************************************************************************************
   SUBROUTINE release_restart_info(restarted_infos, r_file_path, &
                                   binary_restart_file, output_unit)
      CHARACTER(LEN=default_string_length), &
         DIMENSION(:), POINTER                           :: restarted_infos
      CHARACTER(LEN=*), INTENT(IN)                       :: r_file_path, binary_restart_file
      INTEGER, INTENT(IN)                                :: output_unit

      INTEGER                                            :: i, j

      IF (output_unit > 0 .AND. ASSOCIATED(restarted_infos)) THEN
         WRITE (output_unit, '(1X,79("*"))')
         WRITE (output_unit, '(1X,"*",T30,A,T80,"*")') " RESTART INFORMATION "
         WRITE (output_unit, '(1X,79("*"))')
         WRITE (output_unit, '(1X,"*",T80,"*")')
         i = 1
         WRITE (output_unit, '(1X,"*",A,T26,A,T80,"*")') "    RESTART FILE NAME:  ", &
            r_file_path(53*(i - 1) + 1:53*i)
         DO i = 2, CEILING(REAL(LEN_TRIM(r_file_path), KIND=dp)/53.0_dp)
            WRITE (output_unit, '(T1,1X,"*",T26,A,T80,"*")') r_file_path(53*(i - 1) + 1:53*i)
         END DO
         IF (LEN_TRIM(binary_restart_file) > 0) THEN
            i = 1
            WRITE (output_unit, '(1X,"*",A,T26,A,T80,"*")') "  BINARY RESTART FILE:  ", &
               binary_restart_file(53*(i - 1) + 1:53*i)
            DO i = 2, CEILING(REAL(LEN_TRIM(binary_restart_file), KIND=dp)/53.0_dp)
               WRITE (output_unit, '(T1,1X,"*",T26,A,T80,"*")') binary_restart_file(53*(i - 1) + 1:53*i)
            END DO
         END IF
         WRITE (output_unit, '(1X,"*",T80,"*")')
         WRITE (output_unit, '(1X,"*", A,T80,"*")') " RESTARTED QUANTITIES:  "
         DO j = 1, SIZE(restarted_infos)
            DO i = 1, CEILING(REAL(LEN_TRIM(restarted_infos(j)), KIND=dp)/53.0_dp)
               WRITE (output_unit, '(T1,1X,"*",T26,A,T80,"*")') restarted_infos(j) (53*(i - 1) + 1:53*i)
            END DO
         END DO
         WRITE (output_unit, '(1X,79("*"),/)')
      END IF
      IF (ASSOCIATED(restarted_infos)) THEN
         DEALLOCATE (restarted_infos)
      END IF
   END SUBROUTINE release_restart_info

! **************************************************************************************************
!> \brief Possibly restart thermostats information
!> \param flag ...
!> \param input_file the input file to initialize
!> \param restart_file ...
!> \param path ...
!> \param check ...
!> \author Teodoro Laino [tlaino] 10.2007- University of Zurich
! **************************************************************************************************
   SUBROUTINE restart_thermostat(flag, input_file, restart_file, path, check)
      LOGICAL, INTENT(IN)                                :: flag
      TYPE(section_vals_type), POINTER                   :: input_file, restart_file
      CHARACTER(LEN=*), INTENT(IN)                       :: path
      LOGICAL, INTENT(IN), OPTIONAL                      :: check

      INTEGER                                            :: input_region, input_type, &
                                                            restart_region, restart_type
      LOGICAL                                            :: check_loc, skip_other_checks
      TYPE(section_vals_type), POINTER                   :: section

      check_loc = check_restart(input_file, restart_file, TRIM(path))
      skip_other_checks = PRESENT(check)
      IF (skip_other_checks) check_loc = check
      IF (flag .AND. check_loc) THEN
         ! Let's check if the thermostat type is different otherwise it does not make any
         ! sense to do any kind of restart
         CALL section_vals_val_get(input_file, TRIM(path)//"%TYPE", i_val=input_type)
         CALL section_vals_val_get(restart_file, TRIM(path)//"%TYPE", i_val=restart_type)

         IF (input_type == do_thermo_same_as_part) THEN
            CALL section_vals_val_get(input_file, "MOTION%MD%THERMOSTAT%TYPE", i_val=input_type)
         END IF

         IF (skip_other_checks) THEN
            input_region = do_region_global
            restart_region = do_region_global
         ELSE
            ! Also the regions must be the same..
            CALL section_vals_val_get(input_file, TRIM(path)//"%REGION", i_val=input_region)
            CALL section_vals_val_get(restart_file, TRIM(path)//"%REGION", i_val=restart_region)
         END IF

         IF ((input_type == restart_type) .AND. (input_region == restart_region)) THEN
            SELECT CASE (input_type)
            CASE (do_thermo_nose)
               section => section_vals_get_subs_vals(restart_file, TRIM(path)//"%NOSE%COORD")
               CALL section_vals_set_subs_vals(input_file, TRIM(path)//"%NOSE%COORD", section)

               section => section_vals_get_subs_vals(restart_file, TRIM(path)//"%NOSE%VELOCITY")
               CALL section_vals_set_subs_vals(input_file, TRIM(path)//"%NOSE%VELOCITY", section)

               section => section_vals_get_subs_vals(restart_file, TRIM(path)//"%NOSE%MASS")
               CALL section_vals_set_subs_vals(input_file, TRIM(path)//"%NOSE%MASS", section)

               section => section_vals_get_subs_vals(restart_file, TRIM(path)//"%NOSE%FORCE")
               CALL section_vals_set_subs_vals(input_file, TRIM(path)//"%NOSE%FORCE", section)
            CASE (do_thermo_csvr)
               section => section_vals_get_subs_vals(restart_file, TRIM(path)//"%CSVR%THERMOSTAT_ENERGY")
               CALL section_vals_set_subs_vals(input_file, TRIM(path)//"%CSVR%THERMOSTAT_ENERGY", section)
               section => section_vals_get_subs_vals(restart_file, TRIM(path)//"%CSVR%RNG_INIT")
               CALL section_vals_set_subs_vals(input_file, TRIM(path)//"%CSVR%RNG_INIT", section)
            CASE (do_thermo_gle)
               section => section_vals_get_subs_vals(restart_file, TRIM(path)//"%GLE%THERMOSTAT_ENERGY")
               CALL section_vals_set_subs_vals(input_file, TRIM(path)//"%GLE%THERMOSTAT_ENERGY", section)
               section => section_vals_get_subs_vals(restart_file, TRIM(path)//"%GLE%RNG_INIT")
               CALL section_vals_set_subs_vals(input_file, TRIM(path)//"%GLE%RNG_INIT", section)
               section => section_vals_get_subs_vals(restart_file, TRIM(path)//"%GLE%S")
               CALL section_vals_set_subs_vals(input_file, TRIM(path)//"%GLE%S", section)
            CASE (do_thermo_al)
               section => section_vals_get_subs_vals(restart_file, TRIM(path)//"%AD_LANGEVIN%CHI")
               CALL section_vals_set_subs_vals(input_file, TRIM(path)//"%AD_LANGEVIN%CHI", section)
               section => section_vals_get_subs_vals(restart_file, TRIM(path)//"%AD_LANGEVIN%MASS")
               CALL section_vals_set_subs_vals(input_file, TRIM(path)//"%AD_LANGEVIN%MASS", section)
            END SELECT
         ELSE
            IF (input_type /= restart_type) THEN
               CALL cp_warn(__LOCATION__, &
                            "Requested to restart thermostat: "//TRIM(path)//". The thermostat "// &
                            "specified in the input file and the information present in the restart "// &
                            "file do not match the same type of thermostat! Restarting is not possible! "// &
                            "Thermostat will not be restarted! ")
            END IF
            IF (input_region /= restart_region) THEN
               CALL cp_warn(__LOCATION__, &
                            "Requested to restart thermostat: "//TRIM(path)//". The thermostat "// &
                            "specified in the input file and the information present in the restart "// &
                            "file do not match the same type of REGION! Restarting is not possible! "// &
                            "Thermostat will not be restarted! ")
            END IF
         END IF
      END IF
   END SUBROUTINE restart_thermostat

! **************************************************************************************************
!> \brief Checks if there are the proper conditions to do a restart
!> \param input_file the input file to initialize
!> \param restart_file ...
!> \param tag_section ...
!> \return ...
!> \author teo
! **************************************************************************************************
   FUNCTION check_restart(input_file, restart_file, tag_section) RESULT(do_restart)
      TYPE(section_vals_type), POINTER                   :: input_file, restart_file
      CHARACTER(LEN=*), INTENT(IN)                       :: tag_section
      LOGICAL                                            :: do_restart

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'check_restart'

      INTEGER                                            :: handle
      LOGICAL                                            :: explicit1, explicit2
      TYPE(section_vals_type), POINTER                   :: work_section

      CALL timeset(routineN, handle)
      NULLIFY (work_section)
      work_section => section_vals_get_subs_vals(input_file, TRIM(tag_section))
      CALL section_vals_get(work_section, explicit=explicit1)
      work_section => section_vals_get_subs_vals(restart_file, TRIM(tag_section))
      CALL section_vals_get(work_section, explicit=explicit2)

      do_restart = explicit1 .AND. explicit2
      CALL timestop(handle)
   END FUNCTION check_restart

! **************************************************************************************************
!> \brief Removes section used to restart a calculation from an
!>      input file in memory
!> \param input_file the input file to initialize
!> \author teo
! **************************************************************************************************
   SUBROUTINE remove_restart_info(input_file)
      TYPE(section_vals_type), POINTER                   :: input_file

      CHARACTER(LEN=*), PARAMETER :: routineN = 'remove_restart_info'

      INTEGER                                            :: handle, iforce_eval, nforce_eval1
      LOGICAL                                            :: explicit1
      TYPE(section_vals_type), POINTER                   :: md_section, motion_section, section1, &
                                                            section_to_delete, sections1, &
                                                            work_section

      CALL timeset(routineN, handle)

      NULLIFY (work_section)
      section_to_delete => section_vals_get_subs_vals(input_file, "EXT_RESTART")
      CALL section_vals_remove_values(section_to_delete)
      sections1 => section_vals_get_subs_vals(input_file, "FORCE_EVAL")
      CALL section_vals_get(sections1, n_repetition=nforce_eval1)

      DO iforce_eval = 1, nforce_eval1
         section1 => section_vals_get_subs_vals3(sections1, "SUBSYS", i_rep_section=iforce_eval)
         section_to_delete => section_vals_get_subs_vals(section1, "COORD")
         CALL section_vals_remove_values(section_to_delete)
         section_to_delete => section_vals_get_subs_vals(section1, "VELOCITY")
         CALL section_vals_remove_values(section_to_delete)
      END DO

      motion_section => section_vals_get_subs_vals(input_file, "MOTION")
      md_section => section_vals_get_subs_vals(motion_section, "MD")
      CALL section_vals_get(md_section, explicit=explicit1)
      IF (explicit1) THEN
         CALL section_vals_val_unset(md_section, "STEP_START_VAL")
         CALL section_vals_val_unset(md_section, "TIME_START_VAL")
         CALL section_vals_val_unset(md_section, "ECONS_START_VAL")
      END IF
      work_section => section_vals_get_subs_vals(motion_section, "FREE_ENERGY%METADYN")
      CALL section_vals_get(work_section, explicit=explicit1)
      IF (explicit1) THEN
         CALL section_vals_val_unset(motion_section, "FREE_ENERGY%METADYN%STEP_START_VAL")
         CALL section_vals_val_unset(motion_section, "FREE_ENERGY%METADYN%NHILLS_START_VAL")
      END IF
      section_to_delete => section_vals_get_subs_vals(motion_section, "BAND%REPLICA")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "AVERAGES%RESTART_AVERAGES")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "THERMOSTAT%NOSE%COORD")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "THERMOSTAT%NOSE%VELOCITY")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "THERMOSTAT%NOSE%MASS")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "THERMOSTAT%NOSE%FORCE")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "BAROSTAT%MASS")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "BAROSTAT%VELOCITY")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "BAROSTAT%THERMOSTAT%NOSE%COORD")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "BAROSTAT%THERMOSTAT%NOSE%VELOCITY")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "BAROSTAT%THERMOSTAT%NOSE%MASS")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "BAROSTAT%THERMOSTAT%NOSE%FORCE")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "SHELL%THERMOSTAT%NOSE%COORD")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "SHELL%THERMOSTAT%NOSE%VELOCITY")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "SHELL%THERMOSTAT%NOSE%MASS")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(md_section, "SHELL%THERMOSTAT%NOSE%FORCE")
      CALL section_vals_remove_values(section_to_delete)
      ! Constrained/Restrained section
      section_to_delete => section_vals_get_subs_vals(motion_section, "CONSTRAINT%FIX_ATOM_RESTART")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(motion_section, "CONSTRAINT%COLVAR_RESTART")
      CALL section_vals_remove_values(section_to_delete)
      ! Free energies restarts
      section_to_delete => section_vals_get_subs_vals(motion_section, "FREE_ENERGY%METADYN%SPAWNED_HILLS_POS")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(motion_section, "FREE_ENERGY%METADYN%SPAWNED_HILLS_SCALE")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(motion_section, "FREE_ENERGY%METADYN%SPAWNED_HILLS_HEIGHT")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(motion_section, "FREE_ENERGY%METADYN%SPAWNED_HILLS_INVDT")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(motion_section, "FREE_ENERGY%METADYN%EXT_LAGRANGE_SS0")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(motion_section, "FREE_ENERGY%METADYN%EXT_LAGRANGE_VVP")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(motion_section, "FREE_ENERGY%METADYN%EXT_LAGRANGE_SS")
      CALL section_vals_remove_values(section_to_delete)
      section_to_delete => section_vals_get_subs_vals(motion_section, "FREE_ENERGY%METADYN%EXT_LAGRANGE_FS")
      CALL section_vals_remove_values(section_to_delete)
      CALL timestop(handle)
   END SUBROUTINE remove_restart_info

! **************************************************************************************************
!> \brief This subroutine controls the defaults for the restartable quantities..
!> \param r_section ...
!> \author teo - University of Zurich - 09.2007 [tlaino]
! **************************************************************************************************
   SUBROUTINE handle_defaults_restart(r_section)
      TYPE(section_vals_type), POINTER                   :: r_section

      CHARACTER(LEN=*), PARAMETER :: routineN = 'handle_defaults_restart'

      INTEGER                                            :: handle, ik, nval
      LOGICAL                                            :: restart_default
      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: section

      CALL timeset(routineN, handle)
      NULLIFY (keyword, section)
      CALL section_vals_get(r_section, section=section)
      CALL section_vals_val_get(r_section, "RESTART_DEFAULT", l_val=restart_default)
      DO ik = -1, section%n_keywords
         keyword => section%keywords(ik)%keyword
         IF (ASSOCIATED(keyword)) THEN
            IF (keyword%type_of_var == logical_t .AND. keyword%names(1) (1:8) == "RESTART_") THEN
               IF (TRIM(keyword%names(1)) == "RESTART_DEFAULT") CYCLE
               CALL section_vals_val_get(r_section, keyword%names(1), n_rep_val=nval)
               IF (nval == 0) THEN
                  ! User didn't specify any value, use the value of the RESTART_DEFAULT keyword..
                  CALL section_vals_val_set(r_section, keyword%names(1), l_val=restart_default)
               END IF
            END IF
         END IF
      END DO
      CALL timestop(handle)

   END SUBROUTINE handle_defaults_restart

! **************************************************************************************************
!> \brief Energies and screening that a linearized RT-BSE kernel header implies
!> \param header header of RTBSE%KERNEL, one of rtp_bse_header_*
!> \param energies single-particle energies, rtp_bse_ham_ks (SCF) or rtp_bse_ham_gw
!> \param screening interaction of the exchange kernel, one of rtp_bse_screening_*
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE rtbse_kernel_defaults(header, energies, screening)
      INTEGER, INTENT(IN)                                :: header
      INTEGER, INTENT(OUT)                               :: energies, screening

      SELECT CASE (header)
      CASE (rtp_bse_header_bse)
         energies = rtp_bse_ham_gw
         screening = rtp_bse_screening_screened
      CASE (rtp_bse_header_rpa)
         energies = rtp_bse_ham_ks
         screening = rtp_bse_screening_none
      CASE (rtp_bse_header_tdhf)
         energies = rtp_bse_ham_ks
         screening = rtp_bse_screening_bare
      CASE (rtp_bse_header_ipa)
         ! independent quasiparticle transitions, as the KERNEL section's text says
         energies = rtp_bse_ham_gw
         screening = rtp_bse_screening_none
      CASE DEFAULT
         CPABORT("Unknown header of DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL")
      END SELECT

   END SUBROUTINE rtbse_kernel_defaults

END MODULE input_cp2k_check
