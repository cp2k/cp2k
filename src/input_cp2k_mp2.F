!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief input section for MP2
!> \par History
!>      05.2011 created
!> \author MDB
! **************************************************************************************************
MODULE input_cp2k_mp2
   USE bibliography,                    ONLY: &
        Bussy2023, DelBen2012, DelBen2013, DelBen2015, DelBen2015b, Graml2026, Hedin1965, &
        Hybertsen1986, Rybkin2016, Stein2022, Stein2024, Tyagi2024, Tyagi2026, Wilhelm2016a, &
        Wilhelm2016b, Wilhelm2017, Wilhelm2018, Wilhelm2021
   USE cp_eri_mme_interface,            ONLY: create_eri_mme_section
   USE cp_output_handling,              ONLY: add_last_numeric,&
                                              cp_print_key_section_create,&
                                              debug_print_level,&
                                              high_print_level,&
                                              low_print_level,&
                                              medium_print_level,&
                                              silent_print_level
   USE cp_units,                        ONLY: cp_unit_to_cp2k
   USE input_constants,                 ONLY: &
        G0W0, bse_abba, bse_abba_mk_davidson, bse_abba_olsen_stratmann, bse_both, bse_fulldiag, &
        bse_iter_and_cond, bse_iter_en_cond, bse_iter_or_cond, bse_iter_res_cond, bse_iterdiag, &
        bse_precond_full_diag, bse_precond_qp_diff, bse_screening_alpha, bse_screening_rpa, &
        bse_screening_tdhf, bse_screening_w0, bse_singlet, bse_tda, bse_triplet, cohsex_diagonal, &
        cohsex_off, cohsex_qp_update, do_eri_gpw, do_eri_mme, do_eri_os, do_potential_coulomb, &
        do_potential_id, do_potential_long, do_potential_mix_cl, do_potential_short, &
        do_potential_truncated, eri_default, evGW, evGW0, gaussian, gw_no_print_exx, &
        gw_pade_approx, gw_print_exx, gw_read_exx, gw_skip_for_regtest, gw_two_pole_model, &
        kp_weights_W_auto, kp_weights_W_tailored, kp_weights_W_uniform, mp2_method_direct, &
        mp2_method_gpw, mp2_method_none, numerical, ot_precond_full_all, ot_precond_full_kinetic, &
        ot_precond_full_single, ot_precond_full_single_inverse, ot_precond_none, &
        ot_precond_s_inverse, ri_default, ri_rpa_g0w0_crossing_bisection, &
        ri_rpa_g0w0_crossing_newton, ri_rpa_g0w0_crossing_z_shot, rpa_exchange_axk, &
        rpa_exchange_none, rpa_exchange_sosex, sigma_PBE0_S1, sigma_PBE0_S2, sigma_PBE_S1, &
        sigma_PBE_S2, sigma_none, soc_lda, soc_none, soc_pbe, wfc_mm_style_gemm, &
        wfc_mm_style_syrk, z_solver_cg, z_solver_pople, z_solver_richardson, z_solver_sd
   USE input_cp2k_hfx,                  ONLY: create_hfx_section
   USE input_cp2k_kpoints,              ONLY: create_kpoint_set_section
   USE input_cp2k_ri_rs,                ONLY: create_ri_rs_rpa_section
   USE input_keyword_types,             ONLY: keyword_create,&
                                              keyword_release,&
                                              keyword_type
   USE input_section_types,             ONLY: section_add_keyword,&
                                              section_add_subsection,&
                                              section_create,&
                                              section_release,&
                                              section_type
   USE input_val_types,                 ONLY: integer_t,&
                                              logical_t,&
                                              real_t
   USE kinds,                           ONLY: dp
   USE string_utilities,                ONLY: newline,&
                                              s2a
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'input_cp2k_mp2'

   PUBLIC :: create_mp2_section, create_bse_section

CONTAINS

! **************************************************************************************************
!> \brief creates the input section for the mp2 part
!> \param section the section to create
!> \author MDB
! **************************************************************************************************
   SUBROUTINE create_mp2_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: print_key, subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="WF_CORRELATION", &
                          description="Controls wavefunction-based correlation methods such as MP2, "// &
                          "RI-MP2, RI-SOS-MP2, RI-RPA, and GW inside RI-RPA.", &
                          n_keywords=4, n_subsections=7, repeats=.TRUE., &
                          citations=[DelBen2012, DelBen2013, DelBen2015, DelBen2015b, Rybkin2016, &
                                     Wilhelm2016a, Wilhelm2016b, Wilhelm2017, Wilhelm2018, Stein2022, &
                                     Stein2024, Bussy2023])

      NULLIFY (keyword, subsection)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="MEMORY", &
         description="Maximum allowed total memory usage during MP2 and related WF_CORRELATION methods [MiB].", &
         usage="MEMORY 1500 ", &
         default_r_val=1.024E+3_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="E_GAP", &
         description="Lower end of the energy range of the minimax grids in Hartree. "// &
         "Defaults to -1.0: determined at the first geometry, see MINIMAX_SAFETY_FACTOR, and "// &
         "written to the restart file. To be set only if separate calculations shall use the same grids.", &
         usage="E_GAP  0.5", &
         default_r_val=-1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="E_RANGE", &
         description="Ratio of the upper and the lower end of the energy range of the minimax grids. "// &
         "Defaults to -1.0: determined at the first geometry, see MINIMAX_SAFETY_FACTOR, and "// &
         "written to the restart file. To be set only if separate calculations shall use the same grids.", &
         usage="E_RANGE  10.0", &
         default_r_val=-1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="MINIMAX_SAFETY_FACTOR", &
         description="The minimax grids of RPA and SOS-MP2 are built for the energies between "// &
         "$E_\text{min}$ and $E_\text{max}$, the smallest and the largest energy difference between "// &
         "empty and occupied states. Forces and stress do not contain the derivative of the grids, so the "// &
         "grids of the first geometry are kept for all later geometries of a geometry or cell optimisation "// &
         "or molecular dynamics. They are built for $E_\text{min}$ divided by this factor and "// &
         "$E_\text{max}$ multiplied by this factor and thus cover the energy differences of later "// &
         "geometries as long as these change by less than this factor; E_RANGE is only increased / "// &
         "E_GAP is only decreased if $E_\text{min}$ or $E_\text{max}$ of a later geometry lies outside of it. "// &
         "The range is stored as E_GAP and E_RANGE, which are written to the restart file, and a run "// &
         "started from the restart file continues with the same grids. "// &
         "Separate calculations, e.g. the points of an equation of state, get the same grids if E_GAP and "// &
         "E_RANGE of one of them are set in all of them. "// &
         "Not used by GW and by RI_RS_RPA with Fermi-Dirac smearing.", &
         usage="MINIMAX_SAFETY_FACTOR 1.5", &
         default_r_val=1.2_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="SCALE_S", &
         description="Scaling factor of the singlet energy component (opposite spin, OS) of the "// &
         "MP2, RI-MP2 and SOS-MP2 correlation energy. ", &
         usage="SCALE_S  1.0", &
         default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="SCALE_T", &
         description="Scaling factor of the triplet energy component (same spin, SS) of the MP2 "// &
         "and RI-MP2 correlation energy.", &
         usage="SCALE_T  1.0", &
         default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="GROUP_SIZE", &
         variants=["NUMBER_PROC"], &
         description="Group size used in the computation of GPW and MME integrals and the MP2 correlation energy. "// &
         "The group size must be a divisor of the total number of MPI ranks. "// &
         "A smaller group size (for example the number of MPI ranks per node) "// &
         "accelerates the computation of integrals but a too large group size increases communication costs. "// &
         "A too small group size may lead to out of memory.", &
         usage="GROUP_SIZE 2", &
         default_i_val=1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (subsection)
      CALL create_mp2_details_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_ri_mp2(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_ri_rpa(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_ri_laplace(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! here we generate an imag. time subsection to use with RPA or Laplace-SOS-MP2
      CALL create_low_scaling(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_ri_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_integrals_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_canonical_gradients(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_ri_rs_rpa_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      NULLIFY (print_key)
      CALL cp_print_key_section_create(print_key, __LOCATION__, "PRINT", &
                                       description="Controls the printing basic info about WFC methods", &
                                       print_level=low_print_level, add_last=add_last_numeric, filename="__STD_OUT__")
      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)

   END SUBROUTINE create_mp2_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_mp2_details_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="MP2", &
                          description="Parameters influencing MP2 (non-RI).", &
                          n_keywords=3, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Activates MP2 calculations.", &
                          usage="&MP2 .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="METHOD", &
         citations=[DelBen2012, DelBen2013], &
         description="Selects the implementation used to compute the canonical MP2 energy.", &
         usage="METHOD MP2_GPW", &
         enum_c_vals=s2a("NONE", "DIRECT_CANONICAL", "MP2_GPW"), &
         enum_i_vals=[mp2_method_none, mp2_method_direct, mp2_method_gpw], &
         enum_desc=s2a("Skip MP2 calculation.", &
                       "Use the direct canonical MP2 approach.", &
                       "Use the GPW approach to MP2 integrals."), &
         default_i_val=mp2_method_direct)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="BIG_SEND", &
         description="Influencing the direct canonical MP2 method: Send big "// &
         "messages between processes (useful for >48 processors).", &
         usage="BIG_SEND", &
         default_l_val=.TRUE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_mp2_details_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_ri_mp2(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="RI_MP2", &
                          description="Parameters influencing the RI-MP2 method. RI-MP2 supports gradients.", &
                          n_keywords=3, n_subsections=1, repeats=.FALSE., &
                          citations=[DelBen2013])

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Activates an RI-MP2 calculation.", &
                          usage="&RI_MP2 .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="BLOCK_SIZE", &
                          variants=["MESSAGE_SIZE"], &
                          description="Determines the blocking used for communication in RI-MP2. Larger BLOCK_SIZE "// &
                          "reduces communication but requires more memory. The default (-1) is automatic.", &
                          usage="BLOCK_SIZE 2", &
                          default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NUMBER_INTEGRATION_GROUPS", &
                          description="Sets the number of integration groups of the communication scheme in RI-MP2. "// &
                          "Integrals will be replicated such that each integration group has all integrals available. "// &
                          "Must be a divisor of the number of subgroups (see GROUP_SIZE keyword in the WF_CORRELATION "// &
                          "section. Smaller groups reduce the communication costs but increase the memory developments. "// &
                          "If the provided value is non-positive or not a divisor of the number of subgroups, "// &
                          "the number of integration groups is determined automatically (default).", &
                          usage="NUMBER_INTEGRATION_GROUPS 2", &
                          default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="PRINT_DGEMM_INFO", &
         description="Print details about all DGEMM calls.", &
         lone_keyword_l_val=.TRUE., &
         default_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_ri_mp2

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_opt_ri_basis(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="OPT_RI_BASIS", &
                          description="Parameters influencing the optimization of the RI MP2 basis. "// &
                          "Only exponents of non-contracted auxiliary basis can be optimized. "// &
                          "An initial RI auxiliary basis has to be specified.", &
                          n_keywords=6, n_subsections=0, repeats=.FALSE., &
                          citations=[DelBen2013])
      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Putting the &OPT_RI_BASIS section activates optimization of RI basis.", &
                          usage="&OPT_RI_BASIS .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DELTA_I_REL", &
                          variants=["DI_REL"], &
                          description="Target accuracy in the relative deviation of the amplitudes calculated with "// &
                          "and without RI approximation, (more details in Chem.Phys.Lett.294(1998)143).", &
                          usage="DELTA_I_REL  1.0E-6_dp", &
                          default_r_val=1.0E-6_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DELTA_RI", &
                          variants=["DRI"], &
                          description="Target accuracy in the absolute difference between the RI-MP2 "// &
                          "and the exact MP2 energy, DRI=ABS(E_MP2-E_RI-MP2).", &
                          usage="DELTA_RI  1.0E-6_dp", &
                          default_r_val=5.0E-6_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_DERIV", &
                          variants=["EPS_NUM_DERIV"], &
                          description="The derivatives of the MP2 energy with respect to the "// &
                          "exponents of the basis are calculated numerically. "// &
                          "The change in the exponent a_i employed for the numerical evaluation "// &
                          "is defined as h_i=EPS_DERIV*a_i.", &
                          usage="EPS_DERIV  1.0E-3_dp", &
                          default_r_val=1.0E-3_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_ITER", &
                          variants=["MAX_NUM_ITER"], &
                          description="Specifies the maximum number of steps in the RI basis optimization.", &
                          usage="MAX_ITER 100", &
                          default_i_val=50)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NUM_FUNC", &
                          description="Specifies the number of function, for each angular momentum (s, p, d ...), "// &
                          "employed in the automatically generated initial guess. "// &
                          "This will be effective only if RI_AUX_BASIS_SET in the KIND section is not specified.", &
                          usage="NUM_FUNC {number of s func.} {number of p func.} ...", &
                          n_var=-1, default_i_vals=[-1], type_of_var=integer_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="BASIS_SIZE", &
                          description="Specifies the size of the auxiliary basis set automatically "// &
                          "generated as initial guess. This will be effective only if RI_AUX_BASIS_SET "// &
                          "in the KIND section and NUM_FUNC are not specified.", &
                          usage="BASIS_SIZE  (MEDIUM|LARGE|VERY_LARGE)", &
                          enum_c_vals=s2a("MEDIUM", "LARGE", "VERY_LARGE"), &
                          enum_i_vals=[0, 1, 2], &
                          default_i_val=0)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_opt_ri_basis

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_ri_laplace(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="RI_SOS_MP2", &
                          description="Parameters influencing the RI-SOS-MP2-Laplace method", &
                          n_keywords=3, n_subsections=1, repeats=.FALSE., &
                          citations=[DelBen2013])

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Putting the &RI_SOS_MP2 section activates RI-SOS-MP2 calculation.", &
                          usage="&RI_SOS_MP2 .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="QUADRATURE_POINTS", &
         variants=["LAPLACE_NUM_QUAD_POINTS"], &
         description="Number of quadrature points for the numerical integration in the RI-SOS-MP2-Laplace method.", &
         usage="QUADRATURE_POINTS 6", &
         default_i_val=5)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="NUM_INTEG_GROUPS", &
         description="Number of groups for the integration in the Laplace method. Each groups processes "// &
         "the same amount of quadrature points. It must be a divisor of the number of quadrature points and "// &
         "NUM_INTEG_GROUPS*GROUP_SIZE must be a divisor of the total number of processes. The default (-1) is automatic.", &
         usage="NUM_INTEG_GROUPS 2", &
         default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_ri_laplace

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_canonical_gradients(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="CANONICAL_GRADIENTS", &
                          description="Parameters influencing gradient calculations of canonical RI methods. "// &
                          "Ignored if the IM_TIME section is set.", &
                          n_keywords=3, n_subsections=1, repeats=.FALSE., &
                          citations=[DelBen2015b, Rybkin2016, Stein2022, Stein2024])

      NULLIFY (subsection, keyword)
      CALL create_cphf(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_CANONICAL", &
                          description="Threshold under which a given ij or ab pair is considered to be degenerate and "// &
                          "its contribution to the density matrix is calculated directly. "// &
                          "Ignored in case of energy-only calculation.", &
                          usage="EPS_CANONICAL 1.0E-8", type_of_var=real_t, &
                          default_r_val=1.0E-7_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="FREE_HFX_BUFFER", &
         description="Free the buffer containing the 4 center integrals used in the Hartree-Fock exchange calculation. "// &
         "Ignored for energy-only calculations. May fail.", &
         usage="FREE_HFX_BUFFER", &
         default_l_val=.FALSE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="DOT_PRODUCT_BLKSIZE", &
         description="Dot products for the calculation of the RPA/SOS-MP2 density matrices "// &
         "are calculated in batches of the size given by this keyword. Larger block sizes "// &
         "improve the performance but reduce the numerical accuracy. Recommended block sizes are multiples of the number of "// &
         "doubles per cache line (usually 8). Ignored with MP2 gradients. Set it to -1 to prevent blocking.", &
         default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="MAX_PARALLEL_COMM", &
         description="Sets the maximum number of parallel communication steps of the non-blocking communication scheme. "// &
         "The number of channels is determined from the available memory. If set to a value smaller than one, "// &
         "CP2K will use all memory for communication. A value of one enforces the blocking communication scheme "// &
         "increasing the communication costs.", &
         default_i_val=2)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_canonical_gradients

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_ri_rpa(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="RI_RPA", &
                          description="Controls RI-RPA and GW calculations.", &
                          n_keywords=8, n_subsections=4, repeats=.FALSE., &
                          citations=[DelBen2013, DelBen2015])

      NULLIFY (keyword, subsection)
      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Activates an RI-RPA calculation.", &
                          usage="&RI_RPA .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="SIGMA_FUNCTIONAL", &
         description="Determine parametrization for sigma-functional", &
         usage="SIGMA_FUNCTIONAL PBE_S2", &
         enum_c_vals=s2a("NONE", "PBE0_S1", "PBE0_S2", "PBE_S1", "PBE_S2"), &
         enum_i_vals=[sigma_none, sigma_PBE0_S1, sigma_PBE0_S2, sigma_PBE_S1, sigma_PBE_S2], &
         enum_desc=s2a("No sigma functional calculation", &
                       "use parameters based on PBE0 with S1 set.", &
                       "use parameters based on PBE0 with S2 set.", &
                       "use parameters based on PBE with S1 set.", &
                       "use parameters based on PBE with S2 set." &
                       ), &
         default_i_val=sigma_none)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="QUADRATURE_POINTS", &
                          variants=["RPA_NUM_QUAD_POINTS"], &
                          description="Number of quadrature points for the RI-RPA numerical integration.", &
                          usage="QUADRATURE_POINTS 60", &
                          default_i_val=40)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NUM_INTEG_GROUPS", &
                          description="Number of groups for the integration in the Laplace method. Each groups processes "// &
                          "the same amount of quadrature points. It must be a divisor of the number of quadrature points and "// &
                          "NUM_INTEG_GROUPS*GROUP_SIZE must be a divisor of the total number of processes. "// &
                          "The default (-1) is automatic.", &
                          usage="NUM_INTEG_GROUPS 2", &
                          default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="MM_STYLE", &
                          description="Matrix multiplication style for the Q matrix.", &
                          usage="MM_STYLE GEMM", &
                          enum_c_vals=s2a("GEMM", "SYRK"), &
                          enum_i_vals=[wfc_mm_style_gemm, wfc_mm_style_syrk], &
                          enum_desc=s2a("Use pdgemm: more flops, maybe faster.", &
                                        "Use pdysrk: fewer flops, maybe slower."), &
                          default_i_val=wfc_mm_style_gemm)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="MINIMAX_QUADRATURE", &
         variants=["MINIMAX"], &
         description="Use the Minimax quadrature scheme for the numerical integration. "// &
         "It usually needs fewer quadrature points than Clenshaw-Curtis but is limited to 20 points.", &
         usage="MINIMAX_QUADRATURE", &
         default_l_val=.FALSE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="RSE", &
         variants=["SE"], &
         description="Decide whether to add singles correction.", &
         usage="RSE", &
         default_l_val=.FALSE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="ADMM", &
         description="Decide whether to use ADMM in the exact-exchange calculation for RPA and/or GW. "// &
         "The ADMM XC correction is governed by the AUXILIARY_DENSITY_MATRIX_METHOD section in &DFT. "// &
         "ADMM can provide significant speedup and memory savings, especially with diffuse basis sets. "// &
         "For GW band-gap calculations, RI_SIGMA_X can also be used. ", &
         usage="ADMM", &
         default_l_val=.FALSE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="SCALE_RPA", &
         description="Scales RPA energy contributions (RPA, exchange correction).", &
         usage="SCALE_RPA 1.0", &
         default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="PRINT_DGEMM_INFO", &
         description="Print details about all DGEMM calls.", &
         lone_keyword_l_val=.TRUE., &
         default_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! here we generate a hfx subsection to use in the case EXX has to be computed after RPA
      CALL create_hfx_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! here we generate a G0W0 subsection to use if G0W0 is desired
      CALL create_ri_g0w0(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! here we the RPA exchange section
      CALL create_rpa_exchange(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_ri_rpa

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_rpa_exchange(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="EXCHANGE_CORRECTION", &
                          description="Parameters influencing exchange corrections to RPA. No gradients available.", &
                          n_keywords=3, n_subsections=1, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Choose the kind of exchange correction.", &
                          usage="&EXCHANGE_CORRECTION AXK", &
                          enum_c_vals=s2a("NONE", "AXK", "SOSEX"), &
                          enum_i_vals=[rpa_exchange_none, rpa_exchange_axk, rpa_exchange_sosex], &
                          enum_desc=s2a("Apply no exchange correction.", &
                                        "Apply Approximate eXchange Kernel (AXK) correction.", &
                                        "Apply Second Order Screened eXchange (SOSEX) correction."), &
                          default_i_val=rpa_exchange_none)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="BLOCK_SIZE", &
         description="Choose the block size of the contraction step. Larger block sizes improve performance but "// &
         "require more memory (quadratically!, number of stored elements: $o^2\cdot N_B^2$). "// &
         "Nonpositive numbers turn off blocking.", &
         usage="BLOCK_SIZE 1", &
         default_i_val=1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="USE_HFX_IMPLEMENTATION", &
         description="Use a HF-based implementation with RI_RPA%HF section. Recommended for large systems.", &
         usage="USE_HFX_IMPLEMENTATION T", &
         default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_rpa_exchange

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_ri_g0w0(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="GW", &
                          description="GW quasiparticle calculations. Use EXACT_RPA_DIAG for direct full-RPA "// &
                          "diagonalization, or ANALYTIC_CONTINUATION for continuation from imaginary frequencies.", &
                          n_keywords=24, n_subsections=1, repeats=.FALSE.)

      NULLIFY (keyword, subsection)

      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Activates GW calculations.", &
                          usage="&GW .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SELF_CONSISTENCY", &
                          description="Decide the level of self-consistency of eigenvalues "// &
                          "(= quasiparticle energies = single-electron energies) in GW. "// &
                          "Updates of Kohn-Sham orbitals (for example qsGW) are not implemented. "// &
                          "For details which type of eigenvalue self-consistency might be good, "// &
                          "please consult Golze, Dvorak, Rinke, Front. Chem. 2019.", &
                          usage="SELF_CONSISTENCY evGW0", &
                          enum_c_vals=s2a("G0W0", "evGW0", "evGW"), &
                          enum_i_vals=[G0W0, evGW0, evGW], &
                          enum_desc=s2a("Use DFT eigenvalues; not update.", &
                                        "Update DFT eigenvalues in G, not in W.", &
                                        "Update DFT eigenvalues in G and W."), &
                          default_i_val=G0W0)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="COHSEX", &
                          description="Static Coulomb-hole screened-exchange (COHSEX) approximation to "// &
                          "$G_0W_0$. Only the static screened Coulomb interaction $W(\omega=0)$ is computed; "// &
                          "its correlation part $W^\text{c}(0) = W(0) - v$ gives the static correlation "// &
                          "self-energy $\Sigma^\text{c}_{mn} = \frac{1}{2}\sum_p \text{sgn}(\varepsilon_p - "// &
                          "\varepsilon_\text{F})\, W^\text{c}_{mp,pn}(\omega=0)$. The quasiparticle Hamiltonian "// &
                          "$H^\text{QP}_{mn} = \varepsilon_n^\text{DFT}\delta_{mn} + \Sigma^\text{x}_{mn} - "// &
                          "v^\text{xc}_{mn} + \Sigma^\text{c}_{mn}$ is built for the MOs selected by "// &
                          "CORR_MOS_OCC and CORR_MOS_VIRT; its occupied-virtual blocks are set to zero. "// &
                          "A subsequent BSE uses $W(\omega=0)$ and the quasiparticle energies (and MOs) "// &
                          "selected here. No RPA correlation energy is computed.", &
                          usage="COHSEX QP_UPDATE", &
                          enum_c_vals=s2a("OFF", "DIAGONAL", "QP_UPDATE"), &
                          enum_i_vals=[cohsex_off, cohsex_diagonal, cohsex_qp_update], &
                          enum_desc=s2a("No static COHSEX (default without the keyword).", &
                                        "Diagonal static COHSEX (Hedin 1965; Hybertsen and Louie 1986): the "// &
                                        "quasiparticle energies are the diagonal elements "// &
                                        "$\varepsilon_n^\text{DG} = H^\text{QP}_{nn}$. "// &
                                        "A subsequent BSE uses $\varepsilon_n^\text{DG}$ with the Kohn-Sham MOs. "// &
                                        "Default of the lone keyword.", &
                                        "Static COHSEX with quasiparticle update (Tyagi and Voora 2024): the "// &
                                        "occupied-occupied and virtual-virtual blocks of $H^\text{QP}$ are "// &
                                        "diagonalized separately, giving the canonical static COHSEX energies "// &
                                        "$\varepsilon_n^\text{CN}$ and MOs. Both $\varepsilon_n^\text{DG}$ and "// &
                                        "MOs are printed  with DFT%PRINT%MO and "// &
                                        "DFT%PRINT%MO_CUBES. A subsequent BSE uses $\varepsilon_n^\text{CN}$ "// &
                                        "with the canonical MOs."), &
                          citations=[Hedin1965, Hybertsen1986, Tyagi2024], &
                          default_i_val=cohsex_off, lone_keyword_i_val=cohsex_diagonal)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="COHSEX_SCALE_OCC", &
                          description="Scaling factor of the static COHSEX correlation self-energy in the "// &
                          "occupied-occupied block of $H^\text{QP}$.", &
                          usage="COHSEX_SCALE_OCC 0.6", &
                          citations=[Tyagi2026], &
                          default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="COHSEX_SCALE_VIRT", &
                          description="Scaling factor of the static COHSEX correlation self-energy in the "// &
                          "virtual-virtual block of $H^\text{QP}$.", &
                          usage="COHSEX_SCALE_VIRT 0.6", &
                          citations=[Tyagi2026], &
                          default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CORR_MOS_OCC", &
                          variants=["CORR_OCC"], &
                          description="Number of occupied MOs whose energies are corrected in GW. "// &
                          "Counting beginning from HOMO, e.g. 3 corrected occ. MOs correspond "// &
                          "to correction of HOMO, HOMO-1 and HOMO-2. Numerical effort and "// &
                          "storage of RI-G0W0 increase linearly with this number. In case you "// &
                          "want to correct all occ. MOs, insert either a negative number or "// &
                          "a number larger than the number of occ. MOs. Invoking CORR_MOS_OCC -2 "// &
                          "together with a BSE cutoff, sets a sufficiently large CORR_MOS_OCC "// &
                          "for the given BSE cutoff deduced from DFT eigenvalues.", &
                          usage="CORR_OCC 3", &
                          default_i_val=10)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CORR_MOS_VIRT", &
                          variants=["CORR_VIRT"], &
                          description="Number of virtual MOs whose energies are corrected by GW. "// &
                          "Counting beginning from LUMO, e.g. 3 corrected occ. MOs correspond "// &
                          "to correction of LUMO, LUMO+1 and LUMO+2. Numerical effort and "// &
                          "storage of RI-G0W0 increase linearly with this number. In case you "// &
                          "want to correct all virt. MOs, insert either a negative number or "// &
                          "a number larger than the number of virt. MOs. Invoking CORR_MOS_VIRT -2 "// &
                          "together with a BSE cutoff, sets a sufficiently large CORR_MOS_VIRT "// &
                          "for the given BSE cutoff deduced from DFT eigenvalues.", &
                          usage="CORR_VIRT 3", &
                          default_i_val=10)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NUMB_POLES", &
                          description="Number of poles for the fitting. Usually, two poles are sufficient. ", &
                          usage="NUMB_POLES 2", &
                          default_i_val=2)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="OMEGA_MAX_FIT", &
                          description="Determines fitting range for the self-energy on the imaginary axis: "// &
                          "[0, OMEGA_MAX_FIT] for virt orbitals, [-OMEGA_MAX_FIT,0] for occ orbitals. "// &
                          "Unit: Hartree. Default: 0.734996 H = 20 eV. ", &
                          usage="OMEGA_MAX_FIT 0.5", &
                          default_r_val=0.734996_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CROSSING_SEARCH", &
                          description="Determines, how the self_energy is evaluated on the real axis.", &
                          usage="CROSSING_SEARCH Z_SHOT", &
                          enum_c_vals=s2a("Z_SHOT", "NEWTON", "BISECTION"), &
                          enum_i_vals=[ri_rpa_g0w0_crossing_z_shot, &
                                       ri_rpa_g0w0_crossing_newton, ri_rpa_g0w0_crossing_bisection], &
                          enum_desc=s2a("Calculate the derivative of Sigma and out of it Z. Then extrapolate using Z.", &
                                        "Make a Newton-Raphson fix point iteration.", &
                                        "Make a bisection fix point iteration."), &
                          default_i_val=ri_rpa_g0w0_crossing_newton)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FERMI_LEVEL_OFFSET", &
                          description="Fermi level for occ. orbitals: e_HOMO + FERMI_LEVEL_OFFSET; "// &
                          "Fermi level for virt. orbitals: e_LUMO - FERMI_LEVEL_OFFSET. "// &
                          "In case e_homo + FERMI_LEVEL_OFFSET < e_lumo - FERMI_LEVEL_OFFSET, "// &
                          "we set Fermi level = (e_HOMO+e_LUMO)/2. For cubic-scaling GW, the Fermi level "// &
                          "is always equal to (e_HOMO+e_LUMO)/2 regardless of FERMI_LEVEL_OFFSET.", &
                          usage="FERMI_LEVEL_OFFSET 1.0E-2", &
                          default_r_val=2.0E-2_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="HEDIN_SHIFT", &
                          description="If true, use Hedin's shift in G0W0, evGW and evGW0 "// &
                          "(aka scGW0). Details see in Li et al. JCTC 18, 7570 "// &
                          "(2022), Figure 1. G0W0 with Hedin's shift should give "// &
                          "similar GW eigenvalues as evGW0; at a lower "// &
                          "computational cost.", &
                          usage="HEDIN_SHIFT", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EV_GW_ITER", &
                          description="Maximum number of iterations for eigenvalue "// &
                          "self-consistency cycle. The computational effort of GW scales "// &
                          "linearly with this number. In case of choosing "// &
                          "GW_SELF_CONSISTENCY EVGW, the code sets EV_GW_ITER 10.", &
                          usage="EV_GW_ITER 3", &
                          default_i_val=1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SC_GW0_ITER", &
                          description="Maximum number of iterations for GW0 "// &
                          "self-consistency cycle. The computational effort "// &
                          "of GW is not much affected by the number of scGW0 cycles. "// &
                          "In case of choosing "// &
                          "SELF_CONSISTENCY EVGW0, the code sets SC_GW0_ITER 10, whatever value is "// &
                          "given here: for another limit, set SC_GW0_ITER without SELF_CONSISTENCY. "// &
                          "With PEAK_WEIGHTED_GW, SC_GW0_ITER 1 is a one-shot calculation and a "// &
                          "value below 1 is rejected.", &
                          usage="SC_GW0_ITER 3", &
                          default_i_val=1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_ITER", &
                          description="Target accuracy for the eigenvalue self-consistency. "// &
                          "If the G0W0 HOMO-LUMO gap differs by less than the "// &
                          "target accuracy during the iteration, the eigenvalue "// &
                          "self-consistency cycle stops. With PEAK_WEIGHTED_GW the cycle stops "// &
                          "after the first cycle in which the largest absolute change of a "// &
                          "corrected orbital energy is smaller than the target accuracy (strict "// &
                          "inequality). A value without unit is read in eV.", &
                          usage="EPS_ITER [eV] 0.00136", &
                          default_r_val=cp_unit_to_cp2k(value=0.00136_dp, unit_str="eV"), &
                          unit_str="eV")

      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PRINT_EXX", &
                          description="Print exchange self-energy minus exchange correlation potential for Gamma-only "// &
                          "calculation (PRINT). For a GW calculation with k-points we use this output as "// &
                          "exchange self-energy (READ). This is a temporary solution because the hybrid MPI/OMP "// &
                          "parallelization in the HFX by Manuel Guidon conflicts with the parallelization in "// &
                          "low-scaling GW k-points which is most efficient with maximum number of MPI tasks and "// &
                          "minimum number of OMP threads. For HFX by M. Guidon, the density matrix is "// &
                          "fully replicated on every MPI rank which necessitates a high number of OMP threads per MPI "// &
                          "rank for large systems to prevent out of memory. "// &
                          "Such a high number of OMP threads would slow down the GW calculation "// &
                          "severely. Therefore, it was decided to temporarily divide the GW k-point calculation in a "// &
                          "Gamma-only HF calculation with high number of OMP threads to prevent out of memory and "// &
                          "a GW k-point calculation with 1 OMP thread per MPI rank reading the previousHF output.", &
                          usage="PRINT_EXX TRUE", &
                          enum_c_vals=s2a("TRUE", "FALSE", "READ", "SKIP_FOR_REGTEST"), &
                          enum_i_vals=[gw_print_exx, gw_no_print_exx, gw_read_exx, gw_skip_for_regtest], &
                          enum_desc=s2a("Please, put TRUE for Gamma only calculation to get the exchange self-energy. "// &
                                        "If 'SIGMA_X' and the corresponding values for the exchange-energy are written, "// &
                                        "the writing has been successful", &
                                        "FALSE is needed if you want to do nothing here.", &
                                        "Please, put READ for the k-point GW calculation to read the exact exchange. "// &
                                        "You have to provide an output file including the exact exchange. This file "// &
                                        "has to be named 'exx.dat'.", &
                                        "SKIP_FOR_REGTEST is only used for the GW k-point regtest where no exchange "// &
                                        "self-energy is computed."), &
                          default_i_val=gw_no_print_exx)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PRINT_SELF_ENERGY", &
                          description="Write the correlation self-energy and spectral function "// &
                          "to GW_level_N_self_energy.dat. Set the frequency grid with PRINT/GW_DOS/LOWER_BOUND, "// &
                          "UPPER_BOUND and a positive STEP. Orbital selection uses MIN_LEVEL_SELF_ENERGY "// &
                          "and MAX_LEVEL_SELF_ENERGY (zero maximum includes all corrected orbitals).", &
                          usage="PRINT_SELF_ENERGY", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RI_SIGMA_X", &
                          description="If true, the exchange self-energy is calculated approximatively with RI. "// &
                          "If false, the Hartree-Fock implementation in CP2K is used.", &
                          usage="RI_SIGMA_X", &
                          default_l_val=.TRUE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="IC_CORR_LIST", &
                          description="List of image charge correction from a previous calculation to be applied in G0W0 "// &
                          "or evGW. Keyword is active, if the first entry is positive (since IC corrections are positive "// &
                          "occupied MOs. The start corresponds to the first corrected GW level.", &
                          usage="IC_CORR_LIST <REAL> ... <REAL>", &
                          default_r_vals=[-1.0_dp], &
                          type_of_var=real_t, n_var=-1, unit_str="eV")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="IC_CORR_LIST_BETA", &
                          description="IC_CORR_LIST for beta spins in case of open shell calculation.", &
                          usage="IC_CORR_LIST_BETA <REAL> ... <REAL>", &
                          default_r_vals=[-1.0_dp], &
                          type_of_var=real_t, n_var=-1, unit_str="eV")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PERIODIC_CORRECTION", &
                          description="If true, the periodic correction scheme is used employing k-points. "// &
                          "Method is not recommended to use, use instead PERIODIC_LOW_SCALING which much "// &
                          "more accurate than the periodic correction.", &
                          usage="PERIODIC_CORRECTION", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="IMAGE_CHARGE_MODEL", &
                          variants=["IC"], &
                          description="If true, an image charge model is applied to mimic the renormalization of "// &
                          "electronic levels of a molecule at a metallic surface. For this calculation, the molecule "// &
                          "has to be reflected on the desired xy image plane. The coordinates of the reflected molecule "// &
                          "have to be added to the coord file as ghost atoms. For the ghost atoms, identical basis sets "// &
                          "the normal atoms have to be used.", &
                          usage="IC TRUE", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ANALYTIC_CONTINUATION", &
                          description="Defines which type of analytic continuation for the self energy is used", &
                          usage="ANALYTIC_CONTINUATION", &
                          enum_c_vals=s2a("TWO_POLE", "PADE"), &
                          enum_i_vals=[gw_two_pole_model, gw_pade_approx], &
                          enum_desc=s2a("Use 'two-pole' model.", &
                                        "Use Pade approximation."), &
                          default_i_val=gw_pade_approx)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NPARAM_PADE", &
                          description="Number of parameters for the Pade approximation "// &
                          "when using the latter for the analytic continuation of the "// &
                          "self energy. 16 parameters (corresponding to 8 poles) are "// &
                          "are recommended.", &
                          usage="NPARAM_PADE 16", &
                          default_i_val=16)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="GAMMA_ONLY_SIGMA", &
                          variants=["GAMMA"], &
                          description="If true, the correlation self-energy is only computed at the Gamma point. "// &
                          "The Gamma point itself is obtained by averaging over all kpoints of the DFT mesh.", &
                          usage="GAMMA TRUE", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="UPDATE_XC_ENERGY", &
                          description="If true, the Hartree-Fock and RPA total energy are printed and the total energy "// &
                          "is corrected using exact exchange and the RPA correlation energy.", &
                          usage="UPDATE_XC_ENERGY", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KPOINTS_SELF_ENERGY", &
                          description="Specify number of k-points for the k-point grid of the self-energy. Internally, a "// &
                          "Monkhorst-Pack grid is used. A dense k-point grid may be necessary to compute an accurate density "// &
                          "of state from GW. Large self-energy k-meshes do not cost much more computation time.", &
                          usage="KPOINTS_SELF_ENERGY  nx  ny  nz", repeats=.TRUE., &
                          n_var=3, type_of_var=integer_t, default_i_vals=[0, 0, 0])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="REGULARIZATION_MINIMAX", &
                          description="Tikhonov regularization for computing weights of the Fourier transform "// &
                          "from imaginary time to imaginary frequency and vice versa. Needed for large minimax "// &
                          "grids with 20 or more points and a small range.", &
                          usage="REGULARIZATION_MINIMAX 1.0E-6", &
                          default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SOC", &
                          description="Calculate the spin-orbit splitting of the eigenvalues/band structure "// &
                          "using the spin-orbit part of the GTH pseudos parametrized in Hartwigsen, Goedecker, "// &
                          "Hutter, Phys. Rev. B 58, 3641 (1998), Eq. 19, "// &
                          "parameters in Table I.", &
                          usage="SOC", &
                          enum_c_vals=s2a("NONE", "LDA", "PBE"), &
                          enum_i_vals=[soc_none, soc_lda, soc_pbe], &
                          enum_desc=s2a("No SOC.", &
                                        "Use parameters from LDA (PADE) pseudopotential.", &
                                        "Use parameters from PBE pseudopotential."), &
                          default_i_val=soc_none)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SOC_ENERGY_WINDOW", &
                          description="For perturbative SOC calculation, only "// &
                          "take frontier levels in an energy window "// &
                          "[E_HOMO - SOC_ENERGY_WINDOW/2 , E_LUMO + SOC_ENERGY_WINDOW/2 "// &
                          "into account for the diagonalization of H^GW,SOC.", &
                          usage="SOC_ENERGY_WINDOW 20.0_eV", &
                          default_r_val=cp_unit_to_cp2k(value=50.0_dp, unit_str="eV"), &
                          unit_str="eV")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL create_exact_rpa_diag_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_peak_weighted_gw_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! here we generate a subsection for the periodic GW correction
      CALL create_periodic_gw_correction_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! here we generate a subsection for Bethe-Salpeter
      CALL create_bse_section(subsection, run_bse_from_band_structure_section=.FALSE.)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! here we generate a subsection for image charge calculations
      CALL create_ic_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! here we generate a subsection for calculating the GW band structures
      CALL create_kpoint_set_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      ! here we generate a subsection for additional printing
      CALL create_print_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_ri_g0w0

! **************************************************************************************************
!> \brief Input for GW from direct diagonalization of the full singlet RPA problem.
! **************************************************************************************************
   SUBROUTINE create_exact_rpa_diag_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      NULLIFY (keyword)
      CALL section_create(section, __LOCATION__, name="EXACT_RPA_DIAG", &
                          description="Compute GW self-energies by full RPA diagonalization, without analytic continuation. "// &
                          "Available for closed-shell molecular, conventional one-shot GW, and for one-shot GW "// &
                          "and evGW0 together with PEAK_WEIGHTED_GW."//CHAR(10)//CHAR(10)// &
                          "**RPA excitations.** Indices $i,j$ denote occupied orbitals, $a,b$ virtual orbitals, "// &
                          "$P$ an auxiliary RI index, and $\varepsilon_p$ an SCF orbital energy. "// &
                          "Coulomb factors satisfy $(pq|rt)\approx\sum_P B_{P,pq}B_{P,rt}$. "// &
                          "With $\Delta_{ia}=\varepsilon_a-\varepsilon_i$ and "// &
                          "$K_{ia,jb}=\sum_P B_{P,ia}B_{P,jb}$, the singlet RPA matrices are"//CHAR(10)//CHAR(10)// &
                          "$$A_{ia,jb}=\Delta_{ia}\delta_{ij}\delta_{ab}+2K_{ia,jb}, "// &
                          "\qquad B^{\mathrm{RPA}}_{ia,jb}=2K_{ia,jb}.$$"//CHAR(10)//CHAR(10)// &
                          "The symmetric squared RPA matrix is diagonalized:"// &
                          CHAR(10)//CHAR(10)// &
                          "$$C_{ia,jb}=\sqrt{\Delta_{ia}}(A+B^{\mathrm{RPA}})_{ia,jb}\sqrt{\Delta_{jb}}, "// &
                          "\qquad \sum_{jb}C_{ia,jb}U_{jb,s}=\Omega_s^2U_{ia,s}.$$"//CHAR(10)//CHAR(10)// &
                          "Here $s$ labels excitations, $\Omega_s>0$, and $U$ has orthonormal columns."//CHAR(10)//CHAR(10)// &
                          "**Self-energy.** For output orbital $n$ and intermediate orbital $m$, define "// &
                          "$g_{nm,s}=\sqrt{2/\Omega_s}\sum_{P,ia}B_{P,nm}B_{P,ia}\sqrt{\Delta_{ia}}U_{ia,s}$. "// &
                          "The retarded correlation self-energy and orbital spectrum are"//CHAR(10)//CHAR(10)// &
                          "$$\Sigma_n^{c,R}(\omega)=\sum_{m,s}\frac{g_{nm,s}^2} "// &
                          "{\omega-\varepsilon_m+\tau_m\Omega_s+i\eta}, "// &
                          "\qquad A_n(\omega)=-\frac1\pi\mathrm{Im} "// &
                          "[\omega+i\eta_G-\varepsilon_n-\Delta_n^x-\Sigma_n^{c,R}(\omega)]^{-1}.$$"// &
                          CHAR(10)//CHAR(10)// &
                          "Here $\tau_m=+1$ for occupied and $-1$ for virtual orbitals, "// &
                          "$\Delta_n^x=\langle n|\Sigma_x-v_{xc}|n\rangle$, "// &
                          "$\eta$ is BROADENING_ETA and $\eta_G$ is PRINT/GW_DOS/BROADENING. "// &
                          "Frequencies are energies ($\hbar=1$). Use PRINT_SELF_ENERGY for orbital files and "// &
                          "PRINT/GW_DOS for the frequency grid and summed spectrum. CROSSING_SEARCH selects "// &
                          "Z_SHOT or NEWTON for quasiparticle energies.", &
                          n_keywords=2, n_subsections=0, repeats=.FALSE.)
      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Use direct full-RPA diagonalization for the GW self-energy.", &
                          usage="&EXACT_RPA_DIAG", default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="BROADENING_ETA", &
                          description="Positive $\eta$ in the retarded self-energy denominators shown above. "// &
                          "Smaller values resolve narrower poles and require a finer frequency grid. "// &
                          "The Green-function broadening of the printed spectra is set separately by "// &
                          "PRINT/GW_DOS/BROADENING. The spectral means of PEAK_WEIGHTED_GW use "// &
                          "BROADENING_ETA for the self-energy and for the Green function.", &
                          usage="BROADENING_ETA [eV] 0.1", &
                          default_r_val=cp_unit_to_cp2k(value=0.1_dp, unit_str="eV"), unit_str="eV")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_exact_rpa_diag_section

! **************************************************************************************************
!> \brief Input for peak-weighted GW orbital energies: one-shot, or eigenvalue self-consistent in G.
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_peak_weighted_gw_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      NULLIFY (keyword)
      CALL section_create(section, __LOCATION__, name="PEAK_WEIGHTED_GW", &
                          description="GW orbital energies as spectral means of the orbital spectral functions "// &
                          "instead of quasiparticle roots. Requires EXACT_RPA_DIAG: closed-shell molecules in a "// &
                          "non-periodic cell, conventional GW. With one cycle (SC_GW0_ITER 1, the default) the "// &
                          "means are one-shot energies (peak-weighted G0W0). With SC_GW0_ITER larger than 1 "// &
                          "they replace the orbital energies in G and the cycle is repeated (eigenvalue "// &
                          "self-consistent GW0); SELF_CONSISTENCY EVGW0 is a shortcut for SC_GW0_ITER 10."// &
                          CHAR(10)//CHAR(10)// &
                          "W0 is computed once from the SCF orbital energies: the RPA excitations "// &
                          "$\Omega_s$ and couplings $g_{nm,s}$ of EXACT_RPA_DIAG are kept fixed. In cycle $k$ "// &
                          "the self-energy poles use the current energies $E_m^{(k)}$ in G, with "// &
                          "$E_m^{(1)}=\varepsilon_m$:"//CHAR(10)//CHAR(10)// &
                          "$$\Sigma_n^{c,R,(k)}(\omega)=\sum_{m,s}\frac{g_{nm,s}^2} "// &
                          "{\omega-E_m^{(k)}+\tau_m\Omega_s+i\eta}, "// &
                          "\qquad A_n^{(k)}(\omega)=-\frac1\pi\mathrm{Im} "// &
                          "[\omega+i\eta-\varepsilon_n-\Delta_n^x-\Sigma_n^{c,R,(k)}(\omega)]^{-1}.$$"// &
                          CHAR(10)//CHAR(10)// &
                          "The bare term $\varepsilon_n+\Delta_n^x$ stays at its SCF value. One broadening "// &
                          "$\eta$ = EXACT_RPA_DIAG/BROADENING_ETA is used for the self-energy and for the Green "// &
                          "function; PRINT/GW_DOS/BROADENING only enters the summed spectrum of PRINT/GW_DOS. "// &
                          "Every corrected orbital has its own equidistant frequency grid of width "// &
                          "ENERGY_WINDOW and spacing ENERGY_STEP, including both end points. In cycle $k$ the "// &
                          "grid of orbital $n$ is centered on its energy $E_n^{(k)}$ in G, which is its SCF "// &
                          "energy $\varepsilon_n$ in the first cycle: the grid follows the orbital. With the "// &
                          "exponent $\gamma$ = EXPONENT, the trapezoidal rule on this grid gives"// &
                          CHAR(10)//CHAR(10)// &
                          "$$E_n^{(k+1)}=\frac{\int\omega\,[A_n^{(k)}(\omega)]^{\gamma}\,d\omega} "// &
                          "{\int[A_n^{(k)}(\omega)]^{\gamma}\,d\omega}.$$"//CHAR(10)//CHAR(10)// &
                          "All means of a cycle are evaluated with the same energies in G and then replace "// &
                          "the energies of the corrected orbitals together, by orbital index. Occupations are "// &
                          "never changed and energies are never reordered, also if an occupied level ends up "// &
                          "above a virtual one. Virtual orbitals that are not corrected keep their SCF "// &
                          "energies. The cycle stops after the first cycle in which the largest absolute "// &
                          "change of a corrected orbital energy is smaller than EPS_ITER (strict inequality); "// &
                          "a run that completes SC_GW0_ITER cycles without meeting this criterion is "// &
                          "reported as not converged. No quasiparticle equation is solved: CROSSING_SEARCH "// &
                          "and FERMI_LEVEL_OFFSET have no effect."//CHAR(10)//CHAR(10)// &
                          "ENERGY_WINDOW and ENERGY_STEP are numerical parameters and have to be converged. "// &
                          "The mean of a finite window is not a sum rule of the spectral function. For "// &
                          "EXPONENT 1 the integrand of the numerator decays as $1/\omega$, so that the mean "// &
                          "exists only as the limit of windows that are symmetric about the grid center. "// &
                          "With PRINT_SELF_ENERGY the "// &
                          "self-energy and the spectral function of an orbital are written for every cycle "// &
                          "on the frequency grid of its mean, for the orbitals selected by "// &
                          "PRINT/GW_DOS/MIN_LEVEL_SELF_ENERGY and MAX_LEVEL_SELF_ENERGY. The output selection "// &
                          "and the grid of PRINT/GW_DOS do not affect the means.", &
                          n_keywords=5, n_subsections=0, repeats=.FALSE.)
      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Compute peak-weighted orbital energies with EXACT_RPA_DIAG.", &
                          usage="&PEAK_WEIGHTED_GW", default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="EXPONENT", &
                          description="Positive exponent $\gamma$ of the orbital spectral function in the "// &
                          "weight of the spectral mean.", &
                          usage="EXPONENT 2.0", default_r_val=2.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_STEP", &
                          description="Spacing of the frequency grid of every corrected orbital. It has to "// &
                          "resolve the broadening EXACT_RPA_DIAG/BROADENING_ETA: the grids move with the "// &
                          "orbital energies, and with a step above about half the broadening the means "// &
                          "depend on the position of the grid and the cycles may not converge.", &
                          usage="ENERGY_STEP [eV] 0.02", &
                          default_r_val=cp_unit_to_cp2k(value=0.02_dp, unit_str="eV"), unit_str="eV")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_WINDOW", &
                          description="Full width of the frequency grid of every corrected orbital. The grid "// &
                          "extends by half this width below and above the energy of the orbital in G. "// &
                          "Has to be an even multiple of ENERGY_STEP.", &
                          usage="ENERGY_WINDOW [eV] 1000.0", &
                          default_r_val=cp_unit_to_cp2k(value=1000.0_dp, unit_str="eV"), unit_str="eV")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="PRINT_ENERGIES", &
                          description="After every cycle, write one row per corrected orbital to the file "// &
                          "GW_peak_weighted_energies.dat: the SCF energy, the energy of the orbital in G "// &
                          "at the start of the cycle (the center of its frequency grid) and the "// &
                          "peak-weighted energy computed in the cycle, in eV with 14 significant digits. "// &
                          "The energy in G is the SCF energy in the first cycle and the peak-weighted "// &
                          "energy of the cycle before in later cycles. The main output lists the "// &
                          "energies with three decimals.", &
                          usage="PRINT_ENERGIES", default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_peak_weighted_gw_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_print_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: gw_dos_section, print_key

      CPASSERT(.NOT. ASSOCIATED(section))
      NULLIFY (print_key, keyword)
      NULLIFY (gw_dos_section, keyword)
      CALL section_create(section, __LOCATION__, name="PRINT", &
                          description="Section of possible print options specific for the GW code.", &
                          n_keywords=0, n_subsections=2, repeats=.FALSE.)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "LOCAL_BANDGAP", &
                                       description="Prints a local bandgap E_gap(r), derived from the local density of "// &
                                       "states rho(r,E). Details and formulae in the SI of the periodic GW paper (2023).", &
                                       print_level=high_print_level, add_last=add_last_numeric, &
                                       filename="LOCAL_BANDGAP", &
                                       common_iter_levels=3)

      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_WINDOW", &
                          description="Energy window in the LDOS for searching the gap.", &
                          usage="ENERGY_WINDOW 6.0", &
                          default_r_val=cp_unit_to_cp2k(value=6.0_dp, unit_str="eV"), &
                          unit_str="eV")
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_SPACING", &
                          description="Energy spacing of the LDOS for searching the gap.", &
                          usage="ENERGY_SPACING 0.03", &
                          default_r_val=cp_unit_to_cp2k(value=0.03_dp, unit_str="eV"), &
                          unit_str="eV")
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LDOS_THRESHOLD_GAP", &
                          description="Relative LDOS threshold that determines the local bandgap.", &
                          usage="LDOS_THRESHOLD_GAP 0.1", &
                          default_r_val=0.1_dp)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="STRIDE", &
                          description="The stride (X,Y,Z) used to write the cube file "// &
                          "(larger values result in smaller cube files). You can provide 3 numbers (for X,Y,Z) or"// &
                          " 1 number valid for all components.", &
                          usage="STRIDE 2 2 2", n_var=-1, default_i_vals=[2, 2, 2], type_of_var=integer_t)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)

      CALL section_create(gw_dos_section, __LOCATION__, name="GW_DOS", &
                          description="Real-frequency grid and orbital selection for GW self-energy and spectral output. "// &
                          "A positive STEP writes the summed spectral function to spectral.dat.", &
                          n_keywords=6, n_subsections=0, repeats=.FALSE.)

      CALL keyword_create(keyword, __LOCATION__, name="LOWER_BOUND", &
                          description="Lower real-frequency bound for self-energy and spectral output, in eV.", &
                          usage="LOWER_BOUND -20.0", &
                          default_r_val=cp_unit_to_cp2k(value=-20.0_dp, unit_str="eV"), &
                          unit_str="eV")
      CALL section_add_keyword(gw_dos_section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="UPPER_BOUND", &
                          description="Upper real-frequency bound for self-energy and spectral output, in eV. "// &
                          "The upper endpoint is excluded.", &
                          usage="UPPER_BOUND 5.0", &
                          default_r_val=cp_unit_to_cp2k(value=0.0_dp, unit_str="eV"), &
                          unit_str="eV")
      CALL section_add_keyword(gw_dos_section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="STEP", &
                          description="Spacing of the real-frequency grid. Zero disables the grid; use a positive "// &
                          "value for PRINT_SELF_ENERGY or spectral output. Resolve the chosen broadening.", &
                          usage="STEP 0.1", &
                          default_r_val=cp_unit_to_cp2k(value=0.0_dp, unit_str="eV"), &
                          unit_str="eV")
      CALL section_add_keyword(gw_dos_section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MIN_LEVEL_SPECTRAL", &
                          description="Lowest corrected molecular orbital included in the summed spectral function.", &
                          usage="MIN_LEVEL_SPECTRAL 3", &
                          default_i_val=1)
      CALL section_add_keyword(gw_dos_section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_LEVEL_SPECTRAL", &
                          description="Highest corrected molecular orbital included in the summed spectral function. "// &
                          "Zero includes all corrected orbitals.", &
                          usage="MAX_LEVEL_SPECTRAL 6", &
                          default_i_val=0)
      CALL section_add_keyword(gw_dos_section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MIN_LEVEL_SELF_ENERGY", &
                          description="Lowest corrected molecular orbital selected for self-energy files.", &
                          usage="MIN_LEVEL_SELF_ENERGY 3", &
                          default_i_val=1)
      CALL section_add_keyword(gw_dos_section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_LEVEL_SELF_ENERGY", &
                          description="Highest corrected molecular orbital selected for self-energy files. A positive "// &
                          "value also enables these files without PRINT_SELF_ENERGY. Zero selects all "// &
                          "corrected orbitals when PRINT_SELF_ENERGY is enabled.", &
                          usage="MAX_LEVEL_SELF_ENERGY 6", &
                          default_i_val=0)
      CALL section_add_keyword(gw_dos_section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="BROADENING", &
                          description="Nonnegative Green-function broadening $\eta_G$ for the spectral function. "// &
                          "For EXACT_RPA_DIAG the total width is $\eta_G-\mathrm{Im}\Sigma_n^{c,R}$. "// &
                          "PADE uses $\eta_G+|\mathrm{Im}\Sigma_n^c|$, following the GW_DOS convention.", &
                          usage="BROADENING 0.001", &
                          default_r_val=cp_unit_to_cp2k(value=0.0_dp, unit_str="eV"), &
                          unit_str="eV")
      CALL section_add_keyword(gw_dos_section, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(section, gw_dos_section)
      CALL section_release(gw_dos_section)

   END SUBROUTINE create_print_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_periodic_gw_correction_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="PERIODIC_CORRECTION", &
                          description="Parameters influencing correction for periodic GW. Old method, "// &
                          "not recommended to use", &
                          n_keywords=12, n_subsections=1, repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KPOINTS", &
                          description="Specify number of k-points for a single k-point grid. Internally, a "// &
                          "Monkhorst-Pack grid is used. Typically, even numbers are chosen such that the Gamma "// &
                          "point is excluded from the k-point mesh.", &
                          usage="KPOINTS  nx  ny  nz", repeats=.TRUE., &
                          n_var=3, type_of_var=integer_t, default_i_vals=[16, 16, 16])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NUM_KP_GRIDS", &
                          description="Number of k-point grids around the Gamma point with different resolution. "// &
                          "E.g. for KPOINTS 4 4 4 and NUM_KP_GRIDS 3, there will be a 3x3x3 Monkhorst-Pack (MP) k-point "// &
                          "grid for the whole Brillouin zone (excluding Gamma), another 3x3x3 MP grid with smaller  "// &
                          "spacing around Gamma (again excluding Gamma) and a very fine 4x4x4 MP grid around Gamma.", &
                          usage="NUM_KP_GRIDS 5", &
                          default_i_val=1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_KPOINT", &
                          description="If the absolute value of a k-point is below EPS_KPOINT, this kpoint is "// &
                          "neglected since the Gamma point is not included in the periodic correction.", &
                          usage="EPS_KPOINT 1.0E-4", &
                          default_r_val=1.0E-05_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MO_COEFF_GAMMA", &
                          description="If true, only the MO coefficients at the Gamma point are used for the periodic  "// &
                          "correction. Otherwise, the MO coeffs are computed at every k-point which is much more "// &
                          "expensive. It should be okay to use the Gamma MO coefficients.", &
                          usage="MO_COEFF_GAMMA", &
                          default_l_val=.TRUE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="AVERAGE_DEGENERATE_LEVELS", &
                          variants=["ADL"], &
                          description="If true, the correlation self-energy of degenerate levels is averaged.", &
                          usage="AVERAGE_DEGENERATE_LEVELS", &
                          default_l_val=.TRUE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_EIGENVAL", &
                          description="Threshold for considering levels as degenerate. Unit: Hartree.", &
                          usage="EPS_EIGENVAL 1.0E-5", &
                          default_r_val=2.0E-04_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EXTRAPOLATE_KPOINTS", &
                          variants=["EXTRAPOLATE"], &
                          description="If true, extrapolates the k-point mesh. Only working if k-point mesh numbers are "// &
                          "divisible by 4, e.g. 8x8x8 or 12x12x12 is recommended.", &
                          usage="EXTRAPOLATE_KPOINTS FALSE", &
                          default_l_val=.TRUE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DO_AUX_BAS_GW", &
                          description="If true, use a different basis for the periodic correction. This can be necessary "// &
                          "in case a diffused basis is used for GW to converge the HOMO-LUMO gap. In this case, "// &
                          "numerical problems may occur due to diffuse functions in the basis. This keyword only works if "// &
                          "AUX_GW <basis set>  is specified in the kind section for every atom kind.", &
                          usage="DO_AUX_BAS_GW TRUE", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FRACTION_AUX_MOS", &
                          description="Fraction how many MOs are used in the auxiliary basis.", &
                          usage="FRACTION_AUX_MOS 0.6", &
                          default_r_val=0.5_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NUM_OMEGA_POINTS", &
                          description="Number of Clenshaw-Curtis integration points for the periodic correction in cubic- "// &
                          "scaling GW. This variable is a dummy variable for canonical N^4 GW calculations.", &
                          usage="NUM_OMEGA_POINTS 200", &
                          default_i_val=300)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_periodic_gw_correction_section

! **************************************************************************************************
!> \brief The &BSE section, built once under RI_RPA%GW and once under PROPERTIES
!> \param section the section, created here
!> \param run_bse_from_band_structure_section .TRUE. for the copy under PROPERTIES, .FALSE. for the one under RI_RPA%GW;
!>        selects the sentence of the description that names the GW behind the section
! **************************************************************************************************
   SUBROUTINE create_bse_section(section, run_bse_from_band_structure_section)
      TYPE(section_type), POINTER                        :: section
      LOGICAL, INTENT(IN) :: run_bse_from_band_structure_section

      CHARACTER(LEN=:), ALLOCATABLE                      :: where_from
      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      IF (run_bse_from_band_structure_section) THEN
         where_from = "This section runs the BSE on the quasiparticle energies, the static screened "// &
                      "interaction and the RI integrals of the low-scaling GW of PROPERTIES%BANDSTRUCTURE%GW "// &
                      "(three-center RI integrals in the atomic-orbital basis; \[Wilhelm2021\]), which must be "// &
                      "present in the same input and must not use RI_RS; its CUTOFF_RADIUS_RI and RI basis set "// &
                      "are convergence parameters of PROPERTIES%BSE as well. "// &
                      "The same section under XC%WF_CORRELATION%RI_RPA%GW "// &
                      "runs the BSE on the $O(N^4)$-scaling GW of RI_RPA%GW (molecular-orbital basis; "// &
                      "\[Wilhelm2016a\]) instead. Both sections treat non-periodic systems only."
      ELSE
         where_from = "This section runs the BSE on the $O(N^4)$-scaling GW of RI_RPA%GW (molecular-orbital "// &
                      "basis; \[Wilhelm2016a\]), which provides the quasiparticle energies and the screening. "// &
                      "The same section under PROPERTIES runs the BSE on the "// &
                      "low-scaling GW of PROPERTIES%BANDSTRUCTURE%GW (three-center RI integrals in the "// &
                      "atomic-orbital basis; \[Wilhelm2021\]) instead. Both sections treat non-periodic "// &
                      "systems only."
      END IF
      CALL section_create(section, __LOCATION__, name="BSE", &
                          description="Parameters for a calculation solving the Bethe-Salpeter equation "// &
                          "(BSE) for electronic excitations. The full BSE "// &
                          "$\left( \begin{array}{cc}A &  B\\B &  A\end{array} \right)$ "// &
                          "$\left( \begin{array}{cc}\mathbf{X}^{(n)}\\\mathbf{Y}^{(n)}\end{array} \right) = "// &
                          "\Omega^{(n)}\left(\begin{array}{cc}1&0\\0&-1\end{array}\right)$ "// &
                          "$\left(\begin{array}{cc}\mathbf{X}^{(n)}\\\mathbf{Y}^{(n)}\end{array}\right)$ "// &
                          "enables, for example, the computation of electronic excitation energies $\Omega^{(n)}$ "// &
                          "as well as optical properties. The BSE can be solved by diagonalizing "// &
                          "the full ABBA-matrix or by setting B=0, i.e. within the Tamm-Dancoff approximation (TDA). "// &
                          "Reference: Eq. (8) (the full BSE), Eq. (10) (the matrix elements A and B with the "// &
                          "singlet and triplet prefactors) and Eq. (18) (TDA) in \[Graml2026\]."// &
                          newline//newline//where_from, citations=[Wilhelm2016a, Wilhelm2021, Graml2026], &
                          n_keywords=9, n_subsections=4, repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Activates BSE calculations.", &
                          usage="&BSE .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SPIN_CONFIG", &
                          description="Choose between calculation of singlet or triplet excitation (cf. given Reference above).", &
                          usage="SPIN_CONFIG TRIPLET", &
                          enum_c_vals=s2a("SINGLET", "TRIPLET"), &
                          enum_i_vals=[bse_singlet, bse_triplet], &
                          enum_desc=s2a("Computes singlet excitations.", &
                                        "Computes triplet excitations."), &
                          default_i_val=bse_singlet)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="BSE_DIAG_METHOD", &
                          description="Method for BSE calculations. "// &
                          "Choose between full or iterative diagonalization.", &
                          usage="BSE_DIAG_METHOD FULLDIAG", &
                          enum_c_vals=s2a("FULLDIAG", "ITERDIAG"), &
                          enum_i_vals=[bse_fulldiag, bse_iterdiag], &
                          enum_desc=s2a("Fully diagonalizes the BSE matrices within the chosen level of approximation.", &
                                        "Block Davidson iteration for the lowest NUM_EXC_EN excitations, "// &
                                        "applying the BSE matrices without forming them; settings in BSE_ITERAT."), &
                          default_i_val=bse_fulldiag)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="TDA", &
                          description="Level of approximation applied to BSE calculations. "// &
                          "Choose between Tamm Dancoff approximation (TDA) and/or diagonalization of the full ABBA-matrix.", &
                          usage="TDA ON", &
                          enum_c_vals=s2a("ON", "OFF", "TDA+ABBA"), &
                          enum_i_vals=[bse_tda, bse_abba, bse_both], &
                          enum_desc=s2a("The TDA is applied, i.e. B=0.", &
                                        "The ABBA-matrix is diagonalized, i.e. the TDA is not applied.", &
                                        "The BSE is solved within the TDA (B=0) as well as for the full ABBA-matrix."), &
                          default_i_val=bse_tda)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_CUTOFF_OCC", &
                          description="Remove all orbitals with indices i,j from A_ia,jb and B_ia,jb with energy difference "// &
                          "to HOMO level larger than the given energy cutoff, i.e. "// &
             "$\varepsilon_i\in[\varepsilon_{i=\text{HOMO}}^{DFT}-E_\text{cut}^\text{occ},\varepsilon_{i=\text{HOMO}}^{DFT}]$. "// &
                          "The cutoff is applied to the DFT eigenvalues, also when the BSE takes quasiparticle "// &
                          "energies from the GW. "// &
                          "Can be used to accelerate runtime and reduce memory consumption.", &
                          usage="ENERGY_CUTOFF_OCC 10.0", unit_str="eV", &
                          type_of_var=real_t, default_r_val=-1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_CUTOFF_EMPTY", &
                          description="Remove all orbitals with indices a,b from A_ia,jb and B_ia,jb with energy difference "// &
                          "to LUMO level larger than the given energy cutoff, i.e. "// &
           "$\varepsilon_a\in[\varepsilon_{a=\text{LUMO}}^{DFT},\varepsilon_{a=\text{LUMO}}^{DFT}+E_\text{cut}^\text{empty}]$. "// &
                          "The cutoff is applied to the DFT eigenvalues, also when the BSE takes quasiparticle "// &
                          "energies from the GW. "// &
                          "Can be used to accelerate runtime and reduce memory consumption.", &
                          usage="ENERGY_CUTOFF_EMPTY 10.0", unit_str="eV", &
                          type_of_var=real_t, default_r_val=-1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MEMORY_PER_PROC", &
                          description="Memory per MPI rank in GB available to the BSE, the counterpart of "// &
                          "MEMORY_PER_PROC in the GW section. -1: detected when the BSE first needs it, as the "// &
                          "memory the rank holds plus 80 percent of the free memory of the node divided by its "// &
                          "ranks. Every memory-heavy step takes what is left after the memory the rank holds "// &
                          "at that moment: under PROPERTIES the three-center integrals are transformed in "// &
                          "batches of RI atoms that fit, down to one atom per batch; with ITERDIAG the "// &
                          "subspace ceiling and the matvec blocks are lowered to fit; with FULLDIAG the "// &
                          "memory of the BSE matrices is fixed by the active window, and the run stops before "// &
                          "the GW when it does not fit.", &
                          usage="MEMORY_PER_PROC 8.0", &
                          default_r_val=-1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="BSE_DEBUG_PRINT", &
                          description="Activates debug print statements in the BSE calculation.", &
                          usage="BSE_DEBUG_PRINT .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NUM_PRINT_EXC", &
                          description="Number of printed excitation levels with respective "// &
                          "energies and oscillator strengths. Does not affect computation time.", &
                          usage="NUM_PRINT_EXC 25", &
                          default_i_val=25)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NUM_PRINT_EXC_DESCR", &
                          description="Number of excitation levels for which the exciton "// &
                          "descriptors are computed. Negative or too large "// &
                          "NUM_PRINT_EXC_DESCR defaults to NUM_PRINT_EXC.", &
                          usage="NUM_PRINT_EXC_DESCR 5", &
                          default_i_val=0)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PRINT_DIRECTIONAL_EXC_DESCR", &
                          description="Activates printing of exciton descriptors per direction.", &
                          usage="PRINT_DIRECTIONAL_EXC_DESCR .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PRINT_DIRECTIONAL_CROSSCORRELATION", &
                          description="Prints the electron-hole crosscorrelation matrix as part of the "// &
                          "exciton descriptors per direction. Only active together with "// &
                          "PRINT_DIRECTIONAL_EXC_DESCR.", &
                          usage="PRINT_DIRECTIONAL_CROSSCORRELATION .FALSE.", &
                          default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_X", &
                          description="Threshold for printing contributions of singleparticle "// &
                          "transitions, i.e. elements of the eigenvectors $X_{ia}^{(n)}$ and $Y_{ia}^{(n)}$.", &
                          usage="EPS_X 0.1", &
                          type_of_var=real_t, default_r_val=0.1_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="USE_KS_ENERGIES", &
                          description="Uses KS energies instead of GW quasiparticle energies.", &
                          usage="USE_KS_ENERGIES .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (subsection)
      CALL create_bse_screening_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      NULLIFY (subsection)
      CALL create_bse_iterat_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      NULLIFY (subsection)
      CALL create_bse_spectrum_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      NULLIFY (subsection)
      CALL create_bse_nto_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_bse_section

   SUBROUTINE create_bse_screening_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))

      CALL section_create(section, __LOCATION__, name="SCREENING_IN_W", &
                          description="Screening $\epsilon$ applied to $W(\omega=0)=\epsilon^{-1}(\omega=0) v $ "// &
                          "in the BSE calculation. Besides default BSE, i.e. $W_0$ (screening with DFT energies), "// &
                          "a fixed $\alpha = \epsilon^{-1}(\omega)$ can be applied, which is similar to the mixing "// &
                          "parameter for hybrid functionals in LR-TDDFT. In addition, the keywords TDHF "// &
                          "(no screening - $\alpha = 1$) and RPA (infinite screening - $\alpha = 0$) can be applied.", &
                          n_keywords=2, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
         description="Shortcut for the most common functional combinations.", &
         usage="&xc_functional BLYP", &
         enum_c_vals=s2a("W_0", "TDHF", "RPA", "ALPHA"), &
         enum_i_vals=[bse_screening_w0, bse_screening_tdhf, bse_screening_rpa, bse_screening_alpha], &
         enum_desc=s2a("The Coulomb interaction is screened by applying DFT energies "// &
                       "$\varepsilon_p^{DFT}$, which is typically used for GW-BSE and "// &
                       "often labeled as $W_0$.", &
                       "The Coulomb interaction is not screened, i.e. $W_{pq,rs}(\omega=0) "// &
                       "\rightarrow v_{pq,rs}$ enters.", &
                       "Infinite screening is applied, i.e. $W_{pq,rs}(\omega=0) \rightarrow 0$.", &
                       "Arbitrary screening parameter. Specify within section."), &
         default_i_val=bse_screening_w0, &
         lone_keyword_i_val=bse_screening_w0)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ALPHA", &
                          description="Screening parameter similar to the mixing in hybrid functionals used in TDDFT. "// &
                          "$\alpha$ mimicks the screening $\epsilon^{-1}(\omega)$ and enforces $W = \alpha v$ "// &
                          "in the BSE calculation.", &
                          usage="ALPHA 0.25", &
                          type_of_var=real_t, default_r_val=-1.00_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_bse_screening_section

   SUBROUTINE create_bse_nto_section(print_key)
      TYPE(section_type), POINTER                        :: print_key

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(print_key))

      CALL cp_print_key_section_create(print_key, __LOCATION__, name="NTO_ANALYSIS", &
                                description="Perform a natural transition orbital analysis, i.e. the transition density matrix "// &
                            "$T^{(n)}=\left( \begin{array}{cc}0& {X}^{(n)}\\ \left({Y}^{(n)} \right)^T & 0\end{array} \right)$ "// &
                                       "is decomposed into its singular values "// &
                                       "$T^{(n)} = {U}^{(n)} {\Lambda^{(n)}} \left({V}^{(n)}\right)^T$ "// &
                                       "in order to compute the NTO pairs "// &
                   "$\phi_I^{(n)}(\mathbf{r}_e) = \sum_{p=1}^{N_b} \varphi_p(\mathbf{r}_e) V_{p,I}^{(n)}$ for the electron and "// &
                            "$\chi_I^{(n)}(\mathbf{r}_h) = \sum_{q=1}^{N_b} \varphi_q(\mathbf{r}_h) U_{q,I}^{(n)}$ for the hole.", &
                                       print_level=debug_print_level + 1, &  ! Corresponds to "off" as default behavior
                                       filename="BSE-NTO_ANALYSIS")        ! All other print levels will trigger the analysis
      ! cf. input/cp_output_handling.F:cp_print_key_section_create

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="EPS_NTO_EIGVAL", &
                          description="Threshold for NTO eigenvalues, i.e. only "// &
                          "${\left(\lambda_I^{(n)}\right)}^2$ > EPS_NTO_EIGVAL are considered.", &
                          usage="EPS_NTO_EIGVAL 0.01", &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=0.01_dp)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_OSC_STR", &
                          description="Threshold of oscillator strengths $f^{(n)}$ for an excitation level. "// &
                          "In case, the excitation level n has a smaller oscillator strength, the "// &
                          "NTOs for this excitation level are not printed.", &
                          usage="EPS_OSC_STR 0.01", &
                          n_var=1, &
                          type_of_var=real_t, &
                          default_r_val=-1.0_dp)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NUM_PRINT_EXC_NTOS", &
                          description="Number of excitation level $n$ up to which NTOs are printed. "// &
                          "By default, this is set to NUM_PRINT_EXC. Negative or too large "// &
                          "NUM_PRINT_EXC_NTOS defaults to NUM_PRINT_EXC.", &
                          usage="NUM_PRINT_EXC_NTOS 5", &
                          n_var=1, &
                          type_of_var=integer_t, &
                          default_i_val=-1)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="STATE_LIST", &
                          description="Specifies a list of excitation levels $n$ for which NTOs are printed. "// &
                          "Overrides NUM_PRINT_EXC_NTOS.", &
                          usage="STATE_LIST {integer} {integer} .. {integer}", &
                          n_var=-1, type_of_var=integer_t)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CUBE_FILES", &
                          description="Print NTOs on Cube Files", &
                          usage="CUBE_FILES {logical}", repeats=.FALSE., n_var=1, &
                          default_l_val=.TRUE., lone_keyword_l_val=.TRUE., type_of_var=logical_t)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="STRIDE", &
                          description="The stride (X,Y,Z) used to write the cube file "// &
                          "(larger values result in smaller cube files). Provide 3 numbers (for X,Y,Z) or"// &
                          " 1 number valid for all components.", &
                          usage="STRIDE 2 2 2", n_var=-1, default_i_vals=[2, 2, 2], type_of_var=integer_t)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="APPEND", &
                          description="append the cube files when they already exist", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_bse_nto_section

   SUBROUTINE create_bse_spectrum_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="BSE_SPECTRUM", &
                          description="Parameters influencing the output of the optical absorption spectrum, i.e. "// &
                          "the dynamical dipole polarizability tensor $\alpha_{\mu,\mu'}(\omega)$ "// &
                          "($\mu,\mu'\in\{x,y,z\}$), obtained from a BSE calculation, which is defined as "// &
                          "$ \alpha_{\mu,\mu'}(\omega) = \sum_n \frac{2 E^{(n)} d^{(n)}_{\mu} d^{(n)}_{\mu'}} "// &
                          "{(\omega+i\eta)^2-\left(\Omega^{(n)}\right)^2} $. "// &
                          "The printed file will contain the specified frequency range $\omega$ and the "// &
                          "corresponding imaginary part of the average $\bar{\alpha}(\omega)=\frac{1}{3}\mathrm{Tr} "// &
                          "\left[ \alpha_{\mu,\mu'}(\omega)\right]$ as well as of the elements of $\alpha_{\mu,\mu'}(\omega)$.", &
                          n_keywords=9, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Activates printing of optical absorption spectrum from the BSE calculation.", &
                          usage="&BSE .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FREQUENCY_STEP_SIZE", &
                          description="Step size of frequencies for the optical absorption spectrum.", &
                          usage="FREQUENCY_STEP_SIZE 0.1", unit_str="eV", &
                          type_of_var=real_t, &
                          default_r_val=cp_unit_to_cp2k(value=0.1_dp, unit_str="eV"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FREQUENCY_STARTING_POINT", &
                          description="First frequency to print in the optical absorption spectrum.", &
                          usage="FREQUENCY_STARTING_POINT 0", unit_str="eV", &
                          type_of_var=real_t, default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FREQUENCY_END_POINT", &
                          description="Last frequency to print in the optical absorption spectrum.", &
                          usage="FREQUENCY_END_POINT 0", unit_str="eV", &
                          type_of_var=real_t, &
                          default_r_val=cp_unit_to_cp2k(value=100.0_dp, unit_str="eV"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ETA_LIST", &
                          description="List of broadening of the peaks in the optical absorption spectrum.", &
                          usage="ETA_LIST 0.01 ...", unit_str="eV", &
                          default_r_vals=[cp_unit_to_cp2k(value=0.01_dp, unit_str="eV")], &
                          type_of_var=real_t, n_var=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_bse_spectrum_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_bse_iterat_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="BSE_ITERAT", &
                          description="Parameters of the iterative (block Davidson) solution of the "// &
                          "Bethe-Salpeter equation for the lowest excitations, which is invoked by "// &
                          "BSE_DIAG_METHOD ITERDIAG.", &
                          n_keywords=8, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NUM_EXC_EN", &
                          description="Number of lowest excitation energies computed and printed. "// &
                          "The absorption spectrum of BSE_SPECTRUM sums over these states only.", &
                          usage="NUM_EXC_EN 10", &
                          default_i_val=10)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NUM_BUFFER_STATES", &
                          description="States carried above NUM_EXC_EN so that a degenerate group at the "// &
                          "upper boundary converges as a whole. They are not printed and need not converge.", &
                          usage="NUM_BUFFER_STATES 4", &
                          default_i_val=4)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NUM_GUESS_TRANSITIONS", &
                          description="Number of transitions with the lowest diagonal on which A (and B) "// &
                          "are built exactly and diagonalized for the initial guess. Its eigenvalues bound "// &
                          "the true energies from above and are checked against the converged ones. "// &
                          "0: unit vectors on the lowest diagonal entries. The default is large because "// &
                          "the block is cheap against the solver's iterations and a large block also seeds "// &
                          "excitations built from transitions far up the diagonal ordering. Memory: the "// &
                          "square of this number in doubles per MPI rank.", &
                          usage="NUM_GUESS_TRANSITIONS 512", &
                          default_i_val=512)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="BLOCK_SIZE", &
                          description="Maximum number of correction vectors (and kernel applications) "// &
                          "added to the subspace per iteration. -1: 32, or the number of tracked states "// &
                          "if fewer. Measured on a 200-state nanographene: 32 within 5 % of the best "// &
                          "width, 8 twice as slow.", &
                          usage="BLOCK_SIZE 8", &
                          default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_SUBSPACE_FACTOR", &
                          description="Subspace ceiling in units of (NUM_EXC_EN+NUM_BUFFER_STATES) before a "// &
                          "thick restart, lowered to what MEMORY_PER_PROC of the BSE section leaves; -1 starts "// &
                          "from 20.", &
                          usage="MAX_SUBSPACE_FACTOR 5", &
                          default_i_val=10)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MATVEC_BLOCK_COLUMNS", &
                          description="Trial vectors the kernel applies per pass. The replicated work "// &
                          "arrays of one pass are n_arrays*N_ov*MATVEC_BLOCK_COLUMNS doubles, n_arrays 3 for "// &
                          "the TDA and 4 otherwise. Never more than the columns of the call. Measured: flat "// &
                          "from 8 to 64, up to 28x slower in the gather at 128 and above. -1: as many as "// &
                          "the memory MEMORY_PER_PROC of the BSE section leaves allows.", &
                          usage="MATVEC_BLOCK_COLUMNS 32", &
                          default_i_val=32)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_ITER", &
                          description="Maximum number of Davidson iterations. The calculation aborts if it "// &
                          "is reached before convergence.", &
                          usage="MAX_ITER 100", &
                          default_i_val=100)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CONVERGENCE_CRITERION", &
                          description="Which of EPS_ENERGY (change of each excitation energy between "// &
                          "iterations) and EPS_RES (residual norm of each state) must hold.", &
                          usage="CONVERGENCE_CRITERION AND", &
                          enum_c_vals=s2a("EN", "RES", "OR", "AND"), &
                          enum_i_vals=[bse_iter_en_cond, bse_iter_res_cond, bse_iter_or_cond, &
                                       bse_iter_and_cond], &
                          enum_desc=s2a("The energy criterion EPS_ENERGY has to hold.", &
                                        "The residual criterion EPS_RES has to hold.", &
                                        "One of the two criteria has to hold.", &
                                        "Both criteria have to hold."), &
                          default_i_val=bse_iter_and_cond)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_RES", &
                          description="Threshold on the Euclidean residual norm of every requested state "// &
                          "(atomic units). Controls the eigenvector accuracy and thereby oscillator "// &
                          "strengths and descriptors.", &
                          usage="EPS_RES 1.0E-6", &
                          type_of_var=real_t, default_r_val=1.0E-6_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_ENERGY", &
                          description="Threshold on the change of every requested excitation energy "// &
                          "between two iterations.", &
                          usage="EPS_ENERGY 1.0E-6", unit_str="eV", &
                          type_of_var=real_t, &
                          default_r_val=cp_unit_to_cp2k(value=1.0E-6_dp, unit_str="eV"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PRECONDITIONER", &
                          description="Diagonal used in the Davidson correction: the diagonal of A "// &
                          "including the kernel, or the bare quasiparticle energy differences.", &
                          usage="PRECONDITIONER FULL_DIAGONAL", &
                          enum_c_vals=s2a("FULL_DIAGONAL", "QP_DIFFERENCE"), &
                          enum_i_vals=[bse_precond_full_diag, bse_precond_qp_diff], &
                          enum_desc=s2a("Diagonal of A including the exchange and the screened term.", &
                                        "Quasiparticle energy differences."), &
                          default_i_val=bse_precond_full_diag)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ABBA_SOLVER", &
                          description="Paired solver beyond the TDA: block Davidson on (A+B)(A-B) in the "// &
                          "(A-B) inner product, or the paired-subspace Davidson of Olsen and Stratmann. "// &
                          "No automatic fallback between the two.", &
                          usage="ABBA_SOLVER MK_DAVIDSON", &
                          enum_c_vals=s2a("MK_DAVIDSON", "OLSEN_STRATMANN"), &
                          enum_i_vals=[bse_abba_mk_davidson, bse_abba_olsen_stratmann], &
                          enum_desc=s2a("Block Davidson on (A+B)(A-B) in the (A-B) inner product.", &
                                        "Paired-subspace Davidson of Olsen and Stratmann."), &
                          default_i_val=bse_abba_mk_davidson)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
   END SUBROUTINE create_bse_iterat_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_ic_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="IC", &
                          description="Parameters influencing the image charge correction. "// &
                          "The image plane is always an xy plane, so adjust the molecule according "// &
                          "to that. ", &
                          n_keywords=3, n_subsections=1, repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PRINT_IC_LIST", &
                          description="If true, the image charge correction values are printed in a list, "// &
                          "such that it can be used as input for a subsequent evGW calculation.", &
                          usage="PRINT_IC_LIST .TRUE.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_DIST", &
                          description="Threshold where molecule and image molecule have to coincide. ", &
                          usage="EPS_DIST 0.1", unit_str="angstrom", &
                          type_of_var=real_t, default_r_val=3.0E-02_dp, repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_ic_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_low_scaling(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create( &
         section, __LOCATION__, name="LOW_SCALING", &
         description="Cubic scaling RI-RPA, GW and Laplace-SOS-MP2 method using the imaginary time formalism. "// &
         "EPS_GRID in WFC_GPW section controls accuracy / req. memory for 3-center integrals. "// &
         "SORT_BASIS EXP should be specified in DFT section.", &
         n_keywords=12, n_subsections=2, repeats=.FALSE., &
         citations=[Wilhelm2016b, Wilhelm2018, Bussy2023])

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Activates cubic-scaling RPA, GW and Laplace-SOS-MP2 calculations.", &
                          usage="&LOW_SCALING .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MEMORY_CUT", &
                          description="Reduces memory for sparse tensor contractions by this factor. "// &
                          "A high value leads to some loss of performance. "// &
                          "This memory reduction factor applies to storage of the tensors 'M occ' / 'M virt' "// &
                          "but does not reduce storage of '3c ints'.", &
                          usage="MEMORY_CUT 16", &
                          default_i_val=5)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MEMORY_INFO", &
                          description="Decide whether to print memory info on the sparse matrices.", &
                          usage="MEMORY_INFO", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="EPS_FILTER", &
         description="Determines a threshold for the DBCSR based multiply. "// &
         "Normally, this EPS_FILTER determines accuracy and timing of low-scaling RPA and GW calculations.", &
         usage="EPS_FILTER 1.0E-10 ", type_of_var=real_t, &
         default_r_val=1.0E-9_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="EPS_FILTER_FACTOR", &
         description="Multiply EPS_FILTER with this factor to determine filter epsilon "// &
         "for DBCSR based multiply P(it)=(Mocc(it))^T*Mvirt(it) "// &
         "Default should be kept.", &
         type_of_var=real_t, &
         default_r_val=10.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="EPS_STORAGE_SCALING", &
         variants=["EPS_STORAGE"], &
         description="Scaling factor to scale EPS_FILTER. Storage threshold for compression "// &
         "will be EPS_FILTER*EPS_STORAGE_SCALING.", &
         default_r_val=1.0E-3_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="DO_KPOINTS", &
         description="Besides in DFT, this keyword has to be switched on if one wants to do kpoints in. "// &
         "cubic RPA.", &
         usage="DO_KPOINTS", &
         default_l_val=.FALSE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="KPOINTS", &
         description="Keyword activates periodic, low-scaling GW calculations (&LOW_SCALING section also needed). "// &
         "For periodic calculations, kpoints are used for the density response, the "// &
         "Coulomb interaction and the screened Coulomb interaction. For 2d periodic systems, e.g. xz "// &
         "periodicity, please also specify KPOINTS, e.g.  N_x  1  N_z.", &
         usage="KPOINTS  N_x  N_y  N_z", &
         n_var=3, type_of_var=integer_t, default_i_vals=[0, 0, 0])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="KPOINT_WEIGHTS_W", &
         description="For kpoints in low-scaling GW, a Monkhorst-Pack mesh is used. The screened Coulomb "// &
         "interaction W(k) needs special care near the Gamma point (e.g. in 3d, W(k) diverges at the "// &
         "Gamma point with W(k) ~ k^alpha). KPOINT_WEIGHTS_W decides how the weights of the "// &
         "Monkhorst-Pack mesh are chosen to compute W(R) = int_BZ W(k) exp(ikR) dk (BZ=Brllouin zone). ", &
         usage="KPOINT_WEIGHTS_W AUTO", &
         enum_c_vals=s2a("TAILORED", "AUTO", "UNIFORM"), &
         enum_i_vals=[kp_weights_W_tailored, kp_weights_W_auto, kp_weights_W_uniform], &
         enum_desc=s2a("Choose k-point integration weights such that the function f(k)=k^alpha is "// &
                       "exactly integrated. alpha is specified using EXPONENT_TAILORED_WEIGHTS.", &
                       "As 'TAILORED', but alpha is chosen automatically according to dimensionality "// &
                       "(3D: alpha = -2 for 3D, 2D: alpha = -1 for exchange self-energy, uniform "// &
                       "weights for correlation self-energy).", &
                       "Choose the same weight for every k-point (original Monkhorst-Pack method)."), &
         default_i_val=kp_weights_W_uniform)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="EXPONENT_TAILORED_WEIGHTS", &
         description="Gives the exponent of exactly integrated function in case 'KPOINT_WEIGHTS_W "// &
         "TAILORED' is chosen.", &
         usage="EXPONENT_TAILORED_WEIGHTS -2", &
         default_r_val=-2.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="REGULARIZATION_RI", &
         description="Parameter to reduce the expansion coefficients in RI for periodic GW. Larger parameter "// &
         "means smaller expansion coefficients that leads to a more stable calculation at the price "// &
         "of a slightly worse RI approximation. In case the parameter 0.0 is chosen, ordinary RI is used.", &
         usage="REGULARIZATION_RI 1.0E-4", &
         default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="EPS_EIGVAL_S", &
         description="Parameter to reduce the expansion coefficients in RI for periodic GW. Removes all "// &
         "eigenvectors and eigenvalues of S_PQ(k) that are smaller than EPS_EIGVAL_S. ", &
         usage="EPS_EIGVAL_S 1.0E-3", &
         default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="EPS_EIGVAL_S_GAMMA", &
         description="Parameter to reduce the expansion coefficients in RI for periodic GW. Removes all "// &
         "eigenvectors and eigenvalues of M_PQ(k=0) that are smaller than EPS_EIGVAL_S. ", &
         usage="EPS_EIGVAL_S_GAMMA 1.0E-3", &
         default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="MAKE_CHI_POS_DEFINITE", &
         description="If true, makes eigenvalue decomposition of chi(iw,k) and removes negative "// &
         "eigenvalues. May increase computational cost significantly. Only recommended to try in case "// &
         "Cholesky decomposition of epsilon(iw,k) fails.", &
         usage="MAKE_CHI_POS_DEFINITE", &
         default_l_val=.TRUE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="MAKE_OVERLAP_MAT_AO_POS_DEFINITE", &
         description="If true, makes eigenvalue decomposition of S_mu,nu(k) and removes negative "// &
         "eigenvalues. Slightly increases computational cost. Only recommended to try in case "// &
         "Cholesky decomposition of S_mu,nu(k) fails (error message: Cholesky decompose failed: "// &
         "matrix is not positive definite or ill-conditioned; when calling create_kp_and_calc_kp_orbitals).", &
         usage="MAKE_OVERLAP_MAT_AO_POS_DEFINITE", &
         default_l_val=.FALSE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="DO_EXTRAPOLATE_KPOINTS", &
         description="If true, use a larger k-mesh to extrapolate the k-point integration of W. "// &
         "For example, in 2D, when using  KPOINTS 4 4 1, an additional 6x6x1 mesh will be used to "// &
         "extrapolate the k-point integration of W with N_k^-0.5, where Nk is the number of k-points.", &
         usage="DO_EXTRAPOLATE_KPOINTS FALSE", &
         default_l_val=.TRUE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="TRUNC_COULOMB_RI_X", &
         description="If true, use the truncated Coulomb operator for the exchange-self-energy in "// &
         "periodic GW.", &
         usage="TRUNC_COULOMB_RI_X", &
         default_l_val=.TRUE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="REL_CUTOFF_TRUNC_COULOMB_RI_X", &
         description="Only active in case TRUNC_COULOMB_RI_X = True. Normally, relative cutoff = 0.5 is "// &
         "good choice; still needs to be evaluated for RI schemes. ", &
         usage="REL_CUTOFF_TRUNC_COULOMB_RI_X 0.3", &
         default_r_val=0.5_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="KEEP_QUADRATURE", &
         variants=s2a("KEEP_WEIGHTS", "KEEP_QUAD", "KEEP_WEIGHT"), &
         description="Keep the Laplace quadrature defined at the first energy evaluations throughout "// &
         "the run. Allows to have consistent force evaluations.", &
         usage="KEEP_QUADRATURE", &
         default_l_val=.TRUE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="K_MESH_G_FACTOR", &
         description="The k-mesh for the Green's function can be chosen to be larger than the k-mesh for "// &
         "W (without much higher computational cost). The factor given here multiplies the mesh for W to obtain "// &
         "the k-mesh for G. Example: factor 4, k-mesh for W: 4x4x1 -> k-mesh for G: 16x16x1 (z-dir. is "// &
         "non-periodic).", &
         default_i_val=1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="MIN_BLOCK_SIZE", &
         description="Minimum tensor block size. Adjusting this value may have minor effect on "// &
         "performance but default should be good enough.", &
         default_i_val=5)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="MIN_BLOCK_SIZE_MO", &
         description="Tensor block size for MOs. Only relevant for GW calculations. "// &
         "The memory consumption of GW scales as O(MIN_BLOCK_SIZE_MO). It is recommended to "// &
         "set this parameter to a smaller number if GW runs out of memory. "// &
         "Otherwise the default should not be changed.", &
         default_i_val=64)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (subsection)
      CALL create_low_scaling_cphf(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_low_scaling

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_wfc_gpw(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="WFC_GPW", &
                          description="Parameters for the GPW approach in Wavefunction-based Correlation methods", &
                          n_keywords=5, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="EPS_GRID", &
                          description="Determines a threshold for the GPW based integration", &
                          usage="EPS_GRID 1.0E-9 ", type_of_var=real_t, &
                          default_r_val=1.0E-8_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="EPS_FILTER", &
         description="Determines a threshold for the DBCSR based multiply (usually 10 times smaller than EPS_GRID). "// &
         "Normally, this EPS_FILTER determines accuracy and timing of cubic-scaling RPA calculation.", &
         usage="EPS_FILTER 1.0E-10 ", type_of_var=real_t, &
         default_r_val=1.0E-9_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CUTOFF", &
                          description="The cutoff of the finest grid level in the MP2 gpw integration.", &
                          usage="CUTOFF 300", type_of_var=real_t, &
                          default_r_val=300.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="REL_CUTOFF", &
                          variants=["RELATIVE_CUTOFF"], &
                          description="Determines the grid at which a Gaussian is mapped.", &
                          usage="REL_CUTOFF 50", type_of_var=real_t, &
                          default_r_val=50.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PRINT_LEVEL", &
                          variants=["IOLEVEL"], &
                          description="How much output is written by the individual groups.", &
                          usage="PRINT_LEVEL HIGH", &
                          default_i_val=silent_print_level, enum_c_vals= &
                          s2a("SILENT", "LOW", "MEDIUM", "HIGH", "DEBUG"), &
                          enum_desc=s2a("Almost no output", &
                                        "Little output", "Quite some output", "Lots of output", &
                                        "Everything is written out, useful for debugging purposes only"), &
                          enum_i_vals=[silent_print_level, low_print_level, medium_print_level, &
                                       high_print_level, debug_print_level])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="EPS_PGF_ORB_S", &
         description="Screening for overlap matrix in RI. Usually, it is best to choose this parameter "// &
         "to be very small since the inversion of overlap matrix might be ill-conditioned.", &
         usage="EPS_PGF_ORB_S 1.0E-10 ", type_of_var=real_t, &
         default_r_val=1.0E-10_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_wfc_gpw

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_cphf(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create( &
         section, __LOCATION__, name="CPHF", &
         description="Parameters influencing the solution of the Z-vector equations in MP2 gradients calculations.", &
         n_keywords=2, n_subsections=0, repeats=.FALSE., &
         citations=[DelBen2013])

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_ITER", &
                          variants=["MAX_NUM_ITER"], &
                          description="Maximum number of iterations allowed for the solution of the Z-vector equations.", &
                          usage="MAX_ITER  50", &
                          default_i_val=30)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RESTART_EVERY", &
                          description="Restart iteration every given number of steps.", &
                          usage="RESTART_EVERY 5", &
                          default_i_val=5)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SOLVER_METHOD", &
                          description="Chose solver of the z-vector equations.", &
                          usage="SOLVER_METHOD POPLE", enum_c_vals= &
                          s2a("POPLE", "CG", "RICHARDSON", "SD"), &
                          enum_desc=s2a("Pople's method (Default).", &
                                        "Conjugated gradient method (equivalent to Pople).", &
                                        "Richardson iteration", &
                                        "Steepest Descent iteration"), &
                          enum_i_vals=[z_solver_pople, z_solver_cg, z_solver_richardson, z_solver_sd], &
                          default_i_val=z_solver_pople)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_CONV", &
                          description="Convergence threshold for the solution of the Z-vector equations. "// &
                          "The Z-vector equations have the form of a linear system of equations Ax=b, "// &
                          "convergence is achieved when |Ax-b|<=EPS_CONV.", &
                          usage="EPS_CONV 1.0E-6", type_of_var=real_t, &
                          default_r_val=1.0E-4_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCALE_STEP_SIZE", &
                          description="Scaling factor of each step.", &
                          usage="SCALE_STEP_SIZE 1.0", &
                          default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ENFORCE_DECREASE", &
                          description="Restarts if residual does not decrease.", &
                          usage="ENFORCE_DECREASE T", &
                          lone_keyword_l_val=.TRUE., &
                          default_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DO_POLAK_RIBIERE", &
                          description="Use a Polak-Ribiere update of the search vector in CG instead of the Fletcher "// &
                          "Reeves update. Improves the convergence with modified step sizes. "// &
                          "Ignored with other methods than CG.", &
                          usage="DO_POLAK_RIBIERE T", &
                          lone_keyword_l_val=.TRUE., &
                          default_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RECALC_RESIDUAL", &
                          description="Recalculates residual in every step.", &
                          usage="RECALC_RESIDUAL T", &
                          lone_keyword_l_val=.TRUE., &
                          default_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_cphf

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_low_scaling_cphf(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      NULLIFY (keyword)

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="CPHF", &
                          description="Parameters influencing the solution of the Z-vector equations "// &
                          "in low-scaling Laplace-SOS-MP2 gradients calculations.", &
                          n_keywords=5, n_subsections=0, repeats=.FALSE.)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_CONV", &
                          description="Target accuracy for Z-vector euation solution.", &
                          usage="EPS_CONV 1.e-6", default_r_val=1.e-6_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_ITER", &
                          description="Maximum number of conjugate gradient iteration to be performed for one optimization.", &
                          usage="MAX_ITER 200", default_i_val=50)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="PRECONDITIONER", &
         description="Type of preconditioner to be used with all minimization schemes. "// &
         "They differ in effectiveness, cost of construction, cost of application. "// &
         "Properly preconditioned minimization can be orders of magnitude faster than doing nothing.", &
         usage="PRECONDITIONER FULL_ALL", &
         default_i_val=ot_precond_full_all, &
         enum_c_vals=s2a("FULL_ALL", "FULL_SINGLE_INVERSE", "FULL_SINGLE", "FULL_KINETIC", "FULL_S_INVERSE", &
                         "NONE"), &
         enum_desc=s2a("Most effective state selective preconditioner based on diagonalization, "// &
                       "requires the ENERGY_GAP parameter to be an underestimate of the HOMO-LUMO gap. "// &
                       "This preconditioner is recommended for almost all systems, except very large systems where "// &
                       "make_preconditioner would dominate the total computational cost.", &
                       "Based on H-eS cholesky inversion, similar to FULL_SINGLE in preconditioning efficiency "// &
                       "but cheaper to construct, "// &
                       "might be somewhat less robust. Recommended for large systems.", &
                       "Based on H-eS diagonalisation, not as good as FULL_ALL, but somewhat cheaper to apply. ", &
                       "Cholesky inversion of S and T, fast construction, robust, and relatively good, "// &
                       "use for very large systems.", &
                       "Cholesky inversion of S, not as good as FULL_KINETIC, yet equally expensive.", &
                       "skip preconditioning"), &
         enum_i_vals=[ot_precond_full_all, ot_precond_full_single_inverse, ot_precond_full_single, &
                      ot_precond_full_kinetic, ot_precond_s_inverse, ot_precond_none])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_GAP", &
                          description="Energy gap estimate [a.u.] for preconditioning", &
                          usage="ENERGY_GAP 0.1", &
                          default_r_val=0.2_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_low_scaling_cphf

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_mp2_potential(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="INTERACTION_POTENTIAL", &
                          description="Parameters the interaction potential in computing the biel integrals", &
                          n_keywords=4, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="POTENTIAL_TYPE", &
         description="Which interaction potential should be used for the electron-repulsion integrals.", &
         usage="POTENTIAL_TYPE COULOMB", &
         enum_c_vals=s2a("COULOMB", "LONGRANGE", "SHORTRANGE", "TRUNCATED", "MIX_CL", "IDENTITY"), &
         enum_i_vals=[do_potential_coulomb, &
                      do_potential_long, &
                      do_potential_short, &
                      do_potential_truncated, &
                      do_potential_mix_cl, &
                      do_potential_id], &
         enum_desc=s2a("Coulomb potential: 1/r", &
                       "Longrange Coulomb potential: $ \operatorname{erf}(wr)/r $", &
                       "Shortrange Coulomb potential: $ \operatorname{erfc}(wr)/r $", &
                       "Truncated Coulomb potential", &
                       "Mixed Coulomb/Longrange Coulomb potential", &
                       "Delta potential"), &
         default_i_val=do_potential_coulomb)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="TRUNCATION_RADIUS", &
                          variants=["CUTOFF_RADIUS"], &
                          description="Determines truncation radius for the truncated potentials. "// &
                          "Only valid when doing truncated calculations", &
                          usage="TRUNCATION_RADIUS 10.0", type_of_var=real_t, &
                          default_r_val=10.0_dp, &
                          unit_str="angstrom")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="POTENTIAL_DATA", &
         variants=["T_C_G_DATA"], &
         description="Location of the data file for evaluating the truncated Coulomb potential.", &
         usage="POTENTIAL_DATA t_c_g.dat", &
         default_c_val="t_c_g.dat")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="OMEGA", &
         description="Range separation parameter for the longrange or shortrange potential. "// &
         "Only valid when longrange or shortrange potential is requested.", &
         usage="OMEGA 0.5", type_of_var=real_t, &
         default_r_val=0.5_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="SCALE_COULOMB", &
         description="Scaling factor of (truncated) Coulomb potential in mixed (truncated) Coulomb/Longrange potential. "// &
         "Only valid when mixed potential is requested.", &
         usage="SCALE_COULOMB 0.5", type_of_var=real_t, &
         default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="SCALE_LONGRANGE", &
         description="Scaling factor of longrange Coulomb potential in mixed (truncated) Coulomb/Longrange potential. "// &
         "Only valid when mixed potential is requested.", &
         usage="SCALE_LONGRANGE 0.5", type_of_var=real_t, &
         default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_mp2_potential

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_ri_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="RI", &
                          description="Parameters influencing resolution of the identity (RI) that is "// &
                          "used in RI-MP2, RI-RPA, RI-SOS-MP2 and GW (inside RI-RPA).", &
                          n_keywords=6, n_subsections=2, repeats=.FALSE.)

      NULLIFY (subsection)
      CALL create_RI_metric_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_opt_ri_basis(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="ROW_BLOCK", &
         variants=["ROW_BLOCK_SIZE"], &
         description="Size of the row block used in the SCALAPACK block cyclic data distribution. "// &
         "Default is (ROW_BLOCK=-1) is automatic. "// &
         "A proper choice can speedup the parallel matrix multiplication in the case of RI-RPA and RI-SOS-MP2-Laplace.", &
         usage="ROW_BLOCK 512", &
         default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="COL_BLOCK", &
         variants=["COL_BLOCK_SIZE"], &
         description="Size of the column block used in the SCALAPACK block cyclic data distribution. "// &
         "Default is (COL_BLOCK=-1) is automatic. "// &
         "A proper choice can speedup the parallel matrix multiplication in the case of RI-RPA and RI-SOS-MP2-Laplace.", &
         usage="COL_BLOCK 512", &
         default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="CALC_COND_NUM", &
         variants=["CALC_CONDITION_NUMBER"], &
         description="Calculate the condition number of the (P|Q) matrix for the RI methods.", &
         usage="CALC_COND_NUM", &
         default_l_val=.FALSE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DO_SVD", &
                          description="Wether to perform a singular value decomposition instead of the Cholesky decomposition "// &
                          "of the potential operator in the RI basis. Computationally expensive but numerically more stable. "// &
                          "It reduces the computational costs of some subsequent steps. Recommended when a longrange Coulomb "// &
                          "potential is employed.", &
                          usage="DO_SVD  .TRUE.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_SVD", &
                          description="Determines the upper bound of eigenvectors to be removed during the SVD (see DO_SVD).", &
                          usage="EPS_SVD  1E-5", &
                          default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ERI_BLKSIZE", &
                          description="block sizes for tensors (only used if ERI_METHOD=MME). First value "// &
                          "is the block size for ORB basis, second value is the block size for RI_AUX basis.", &
                          usage="ERI_BLKSIZE", &
                          n_var=2, &
                          default_i_vals=[4, 16])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_ri_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_integrals_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="INTEGRALS", &
                          description="Parameters controlling how to compute integrals that are needed "// &
                          "in MP2, RI-MP2, RI-RPA, RI-SOS-MP2 and GW (inside RI-RPA).", &
                          n_keywords=2, n_subsections=3, repeats=.FALSE.)

      NULLIFY (subsection)
      CALL create_eri_mme_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_wfc_gpw(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_mp2_potential(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="ERI_METHOD", &
                          description="Method for calculating periodic electron repulsion integrals "// &
                          "(MME method is faster but experimental, forces not yet implemented). "// &
                          "Obara-Saika (OS) for the Coulomb operator can only be used for non-periodic calculations.", &
                          usage="ERI_METHOD MME", &
                          enum_c_vals=s2a("DEFAULT", "GPW", "MME", "OS"), &
                          enum_i_vals=[eri_default, do_eri_gpw, do_eri_mme, do_eri_os], &
                          enum_desc=s2a("Use default ERI method (for periodic systems: GPW, for molecules: OS, "// &
                                        "for MP2 and RI-MP2: GPW in any case).", &
                                        "Uses Gaussian Plane Wave method [DelBen2013].", &
                                        "Uses MiniMax-Ewald method (experimental, ERI_MME subsection, only for fully periodic "// &
                                        "systems with orthorhombic cells).", &
                                        "Use analytical Obara-Saika method."), &
                          default_i_val=eri_default)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SIZE_LATTICE_SUM", &
                          description="Size of sum range L. ", &
                          usage="SIZE_LATTICE_SUM  10", &
                          default_i_val=5)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_integrals_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_RI_metric_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="RI_METRIC", &
                          description="Sets up RI metric", &
                          repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="POTENTIAL_TYPE", &
         description="Decides which operator/metric is used for resolution of the identity (RI).", &
         usage="POTENTIAL_TYPE DEFAULT", &
         enum_c_vals=s2a("DEFAULT", "COULOMB", "IDENTITY", "LONGRANGE", "SHORTRANGE", "TRUNCATED"), &
         enum_i_vals=[ri_default, do_potential_coulomb, do_potential_id, do_potential_long, &
                      do_potential_short, do_potential_truncated], &
         enum_desc=s2a("Use Coulomb metric for RI-MP2 and normal-scaling RI-SOS-MP2, RI-RPA and GW. "// &
                       "Use Overlap metric for low-scaling RI-SOS-MP2, RI-RPA and GW for periodic systems. "// &
                       "Use truncated Coulomb metric for low-scaling RI-SOS-MP2, RI-RPA and GW for non-periodic systems.", &
                       "Coulomb metric: 1/r. Recommended for RI-MP2,", &
                       "Overlap metric: delta(r).", &
                       "Longrange metric: erf(omega*r)/r. Not recommended with DO_SVD .TRUE.", &
                       "Shortrange metric: erfc(omega*r)/r", &
                       "Truncated Coulomb metric: if (r &lt; R_c) 1/r else 0. More "// &
                       "accurate than IDENTITY for non-periodic systems. Recommended for low-scaling methods."), &
         default_i_val=ri_default)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="OMEGA", &
         description="The range parameter for the short/long range operator (in 1/a0).", &
         usage="OMEGA 0.5", &
         default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CUTOFF_RADIUS", &
                          description="The cutoff radius (in Angstrom) for the truncated Coulomb operator.", &
                          usage="CUTOFF_RADIUS 3.0", default_r_val=cp_unit_to_cp2k(value=3.0_dp, unit_str="angstrom"), &
                          type_of_var=real_t, unit_str="angstrom")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="T_C_G_DATA", &
         description="Location of the file t_c_g.dat that contains the data for the "// &
         "evaluation of the truncated gamma function ", &
         default_c_val="t_c_g.dat")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_RANGE", &
                          description="The threshold to determine the effective range of the short range "// &
                          "RI metric: erfc(omega*eff_range)/eff_range = EPS_RANGE", &
                          default_r_val=1.0E-08_dp, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_RI_metric_section

END MODULE input_cp2k_mp2
