!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief function that builds the hartree fock exchange section of the input
!> \par History
!>      09.2007 created
!> \author Manuel Guidon
! **************************************************************************************************
MODULE input_cp2k_hfx
   USE bibliography,                    ONLY: Guidon2008,&
                                              Guidon2009,&
                                              Lin2016ACE
   USE cp_output_handling,              ONLY: add_last_numeric,&
                                              cp_print_key_section_create,&
                                              high_print_level,&
                                              medium_print_level
   USE input_constants,                 ONLY: &
        do_potential_coulomb, do_potential_gaussian, do_potential_id, do_potential_long, &
        do_potential_mix_cl, do_potential_mix_cl_trunc, do_potential_mix_lg, do_potential_short, &
        do_potential_truncated, ehrenfest, gaussian, hfx_eri_backend_default, &
        hfx_eri_backend_hermite, hfx_eri_backend_libint, hfx_library_is_both, &
        hfx_library_is_libGint, hfx_library_is_libint, hfx_ri_do_2c_cholesky, hfx_ri_do_2c_diag, &
        hfx_ri_do_2c_iter
   USE input_cp2k_ri_rs,                ONLY: add_eps_filter_keyword,&
                                              add_restart_file_name_keyword,&
                                              add_ri_keywords,&
                                              create_ri_rs_section
   USE input_keyword_types,             ONLY: keyword_create,&
                                              keyword_release,&
                                              keyword_type
   USE input_section_types,             ONLY: section_add_keyword,&
                                              section_add_subsection,&
                                              section_create,&
                                              section_get_subsection,&
                                              section_release,&
                                              section_type
   USE input_val_types,                 ONLY: real_t
   USE kinds,                           ONLY: dp
   USE string_utilities,                ONLY: s2a
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   LOGICAL, PRIVATE, PARAMETER :: debug_this_module = .FALSE.
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'input_cp2k_hfx'
   INTEGER, PARAMETER, PUBLIC                 :: ri_mo = 1, ri_pmat = 2

   PUBLIC :: create_hfx_section

CONTAINS

! **************************************************************************************************
!> \brief creates the input section for the hf part
!> \param section the section to create
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE create_hfx_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: print_key, subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="HF", &
                          description="Controls Hartree-Fock exchange for hybrid DFT, Hartree-Fock, "// &
                          "and related post-Hartree-Fock workflows.", &
                          n_keywords=7, n_subsections=2, repeats=.TRUE., &
                          citations=[Guidon2008, Guidon2009])

      NULLIFY (keyword, print_key, subsection)

      CALL keyword_create(keyword, __LOCATION__, name="FRACTION", &
                          description="Fraction of Hartree-Fock exchange to add to the total energy. "// &
                          "1.0 implies standard Hartree-Fock if used with XC_FUNCTIONAL NONE. "// &
                          "NOTE: In a mixed potential calculation this should be set to 1.0, otherwise "// &
                          "all parts are multiplied with this factor. ", &
                          usage="FRACTION 1.0", default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="TREAT_LSD_IN_CORE", &
                          description="Determines how spin densities are taken into account. "// &
                          "If true, the beta spin density is included via a second in core call. "// &
                          "If false, alpha and beta spins are done in one shot ", &
                          usage="TREAT_LSD_IN_CORE TRUE", default_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="HFX_LIBRARY", &
         description="Which library should be used in the calculation of the HF exchange "// &
         "(Libint (cpu, default), libGint(gpu, cuda), both(debug,temporary)", &
         usage="HFX_LIBRARY libGint", &
         enum_c_vals=s2a("libint", "libGint", "both"), &
         enum_i_vals=[hfx_library_is_libint, hfx_library_is_libGint, hfx_library_is_both], &
         enum_desc=s2a("libint: use the libint library to compute the 2 electron integrals for HFX/r", &
                       "libGint: use the libGint library to accelerate the calculation of the HF "// &
                       "exchange on (cuda) GPUs /r", &
                       "both: temporary debug option, will run both libint and libGint and "// &
                       "check if the fock matrix is within tolerance"), &
         default_i_val=hfx_library_is_libint)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ERI_BACKEND", &
                          description="Backend for conventional four-center HFX integrals and derivatives "// &
                          "with HFX_LIBRARY LIBINT. K-point HFX and shell sets or operators unsupported "// &
                          "by Hermite use Libint.", &
                          usage="ERI_BACKEND DEFAULT", &
                          enum_c_vals=s2a("DEFAULT", "LIBINT", "HERMITE"), &
                          enum_i_vals=[hfx_eri_backend_default, hfx_eri_backend_libint, hfx_eri_backend_hermite], &
                          enum_desc=s2a("Use Libint for energy and the Fock matrix. Use Hermite for forces and "// &
                                        "analytical stress unless the derivative integral cache is enabled.", &
                                        "Use Libint for both integrals and derivatives.", &
                                        "Use Hermite for both integrals and derivatives. Incompatible with "// &
                                        "an active TREAT_FORCES_IN_CORE cache."), &
                          default_i_val=hfx_eri_backend_default)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PW_HFX", &
                          description="Compute the Hartree-Fock energy also in the plane wave basis. "// &
                          "The value is ignored, and intended for debugging only.", &
                          usage="PW_HFX FALSE", default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PW_HFX_BLOCKSIZE", &
                          description="Improve the performance of pw_hfx at the cost of some additional memory "// &
                          "by storing the realspace representation of PW_HFX_BLOCKSIZE states.", &
                          usage="PW_HFX_BLOCKSIZE 20", default_i_val=20)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (print_key)
      CALL cp_print_key_section_create(print_key, __LOCATION__, "HF_INFO", &
                                       description="Controls the printing basic info about hf method", &
                                       print_level=medium_print_level, add_last=add_last_numeric, filename="__STD_OUT__")
      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)

      CALL create_hf_pbc_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_hf_screening_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_hf_potential_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_hf_load_balance_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_hf_memory_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_hf_ri_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_hf_ri_rs_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_hf_ace_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_hfx_section

! **************************************************************************************************
!> \brief !****f* input_cp2k_dft/create_hf_load_balance_section [1.0] *
!>
!>      creates the input section for the hf potential part
!> \param section the section to create
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE create_hf_load_balance_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: print_key

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="LOAD_BALANCE", &
                          description="Parameters influencing the load balancing of the HF", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE., &
                          citations=[guidon2008])

      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="NBINS", &
         description="Number of bins per process used to group atom quartets.", &
         usage="NBINS 32", &
         default_i_val=64)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="BLOCK_SIZE", &
         description="Determines the blocking used for the atomic quartet loops. "// &
         "A proper choice can speedup the calculation. The default (-1) is automatic.", &
         usage="BLOCK_SIZE 4", &
         default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="RANDOMIZE", &
         description="This flag controls the randomization of the bin assignment to processes. "// &
         "For highly ordered input structures with a bad load balance, setting "// &
         "this flag to TRUE might improve.", &
         usage="RANDOMIZE TRUE", &
         default_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (print_key)
      CALL cp_print_key_section_create(print_key, __LOCATION__, "PRINT", &
                                       description="Controls the printing of info about load balance", &
                                       print_level=medium_print_level, add_last=add_last_numeric, filename="__STD_OUT__")
      CALL section_add_subsection(section, print_key)

      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, &
                          name="LOAD_BALANCE_INFO", &
                          description="Activates the printing of load balance information ", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)
      CALL section_release(print_key)

   END SUBROUTINE create_hf_load_balance_section

! **************************************************************************************************
!> \brief !****f* input_cp2k_dft/create_hf_potential_section [1.0] *
!>
!>      creates the input section for the hf potential part
!> \param section the section to create
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE create_hf_potential_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="INTERACTION_POTENTIAL", &
                          description="Defines the Coulomb, range-separated, mixed, or truncated interaction "// &
                          "operator used for Hartree-Fock exchange.", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE., &
                          citations=[guidon2008, guidon2009])

      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="POTENTIAL_TYPE", &
         description="Selects the interaction potential used for Hartree-Fock exchange. "// &
         "Periodic hybrid calculations commonly use a short-range, truncated, or mixed potential.", &
         usage="POTENTIAL_TYPE SHORTRANGE", &
         enum_c_vals=s2a("COULOMB", "SHORTRANGE", "LONGRANGE", "MIX_CL", "GAUSSIAN", &
                         "MIX_LG", "IDENTITY", "TRUNCATED", "MIX_CL_TRUNC"), &
         enum_i_vals=[do_potential_coulomb, do_potential_short, do_potential_long, &
                      do_potential_mix_cl, do_potential_gaussian, do_potential_mix_lg, &
                      do_potential_id, do_potential_truncated, do_potential_mix_cl_trunc], &
         enum_desc=s2a("Coulomb potential: $\frac{1}{r}$", &
                       "Shortrange potential: $\frac{\mathrm{erfc}(\omega \cdot r)}{r}$", &
                       "Longrange potential: $\frac{\mathrm{erf}(\omega \cdot r)}{r}$", &
                       "Mix coulomb and longrange potential: $\frac{1}{r} + \frac{\mathrm{erf}(\omega \cdot r)}{r}$", &
                       "Damped Gaussian potential: $\exp{(-\omega^2 \cdot r^2)}$", &
                       "Mix Gaussian and longrange potential: "// &
                       "$\frac{\mathrm{erf}(\omega \cdot r)}{r} + \exp{(-\omega^2 \cdot r^2)}$", &
                       "Overlap", &
                       "Truncated coulomb potential: $1/r \text{ if } (r \lt R_c) \text{ else } 0$", &
                       "Truncated Mix coulomb and longrange potential, assumes/requires that the erf has fully decayed at R_c"), &
         default_i_val=do_potential_coulomb)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="OMEGA", &
         description="Parameter $\omega$ for short/longrange interaction", &
         usage="OMEGA 0.5", &
         default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCALE_COULOMB", &
                          description="Scales Hartree-Fock contribution arising from a coulomb potential. "// &
                          "Only valid when doing a mixed potential calculation", &
                          usage="SCALE_COULOMB 1.0", default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCALE_LONGRANGE", &
                          description="Scales Hartree-Fock contribution arising from a longrange potential. "// &
                          "Only valid when doing a mixed potential calculation", &
                          usage="SCALE_LONGRANGE 1.0", default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCALE_GAUSSIAN", &
                          description="Scales Hartree-Fock contribution arising from a gaussian potential. "// &
                          "Only valid when doing a mixed potential calculation", &
                          usage="SCALE_GAUSSIAN 1.0", default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CUTOFF_RADIUS", &
                          description="Cutoff radius for the truncated $\frac{1}{r}$ potential, or screening range "// &
                          "for the short-range $\frac{\mathrm{erfc}(\omega \cdot r)}{r}$ potential. For truncated Coulomb "// &
                          "in a periodic cell, choose a radius compatible with the cell dimensions. If omitted for "// &
                          "a short-range potential, the default screening range is solved from "// &
                          "$\frac{\mathrm{erfc}(\omega \cdot r)}{r} = \epsilon_{\mathrm{schwarz}}$ "// &
                          "by Newton-Raphson method, with $\epsilon_{\mathrm{schwarz}}$ set by "// &
                          "SCREENING/EPS_SCHWARZ. With RI_RS and k-points (POTENTIAL_TYPE COULOMB, "// &
                          "SHORTRANGE or MIX_CL), CUTOFF_RADIUS is the distance beyond the overlap of "// &
                          "the basis functions up to which atom pairs enter the exchange "// &
                          "matrix $K_{\mu\nu}(\mathbf{R})$. Its default is half the shortest "// &
                          "periodic edge of the supercell of the k mesh ($N_i$ k-points along the "// &
                          "cell vector $\mathbf{a}_i$ give the edge $N_i |\mathbf{a}_i|$), "// &
                          "taken from the cell at the start of the run and kept during a "// &
                          "cell optimization.", &
                          usage="CUTOFF_RADIUS 10.0", type_of_var=real_t, & ! default_r_val=10.0_dp,&
                          unit_str="angstrom")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="T_C_G_DATA", &
         description="Location of the file t_c_g.dat that contains the data for the "// &
         "evaluation of the truncated gamma function ", &
         usage="T_C_G_DATA /data/t_c_g.dat", &
         default_c_val="t_c_g.dat")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_hf_potential_section

!****f* input_cp2k_dft/create_hf_screening_section [1.0] *

! **************************************************************************************************
!> \brief creates the input section for the hf screening part
!> \param section the section to create
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE create_hf_screening_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="SCREENING", &
                          description="Controls screening thresholds for Hartree-Fock exchange integrals.", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE., &
                          citations=[guidon2008, guidon2009])

      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="EPS_SCHWARZ", &
         description="Schwarz inequality threshold for screening near-field electronic repulsion integrals. "// &
         "Tighter values reduce screening error but increase cost.", &
         usage="EPS_SCHWARZ 1.0E-6", &
         default_r_val=1.0E-10_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="EPS_SCHWARZ_FORCES", &
         description="Schwarz threshold used for force-related electronic repulsion integrals. "// &
         "This is approximately the force accuracy and should normally be similar to EPS_SCF. "// &
         "Defaults to EPS_SCHWARZ for four-center exchange with k-points and to 100*EPS_SCHWARZ otherwise.", &
         usage="EPS_SCHWARZ_FORCES 1.0E-5", &
         default_r_val=1.0E-6_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="SCREEN_P_FORCES", &
         description="Screens the electronic repulsion integrals for the forces "// &
         "using the density matrix. Will be disabled for the "// &
         "response part of forces in MP2/RPA/TDDFT. "// &
         "This results in a significant speedup for large systems, "// &
         "but might require a somewhat tigher EPS_SCHWARZ_FORCES.", &
         usage="SCREEN_P_FORCES TRUE", &
         default_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="SCREEN_ON_INITIAL_P", &
                          description="Screen on an initial density matrix. For the first MD step"// &
                          " this matrix must be provided by a Restart File.", &
                          usage="SCREEN_ON_INITIAL_P  TRUE", default_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="P_SCREEN_CORRECTION_FACTOR", &
                          description="Recalculates integrals on the fly if the actual density matrix is"// &
                          " larger by a given factor than the initial one. If the factor is set"// &
                          " to 0.0_dp, this feature is disabled.", &
                          usage="P_SCREEN_CORRECTION_FACTOR  0.0_dp", default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_hf_screening_section

! **************************************************************************************************
!> \brief creates the input section for the hf-pbc part
!> \param section the section to create
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE create_hf_pbc_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="PERIODIC", &
                          description="Sets up periodic boundary condition parameters if requested ", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE., &
                          citations=[guidon2008, guidon2009])
      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="NUMBER_OF_SHELLS", &
         description="Number of shells taken into account for periodicity. "// &
         "By default, cp2k tries to automatically evaluate this number. "// &
         "This algorithm might be to conservative, resulting in some overhead. "// &
         "You can try to adjust this number in order to make a calculation cheaper. ", &
         usage="NUMBER_OF_SHELLS 2", &
         default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_hf_pbc_section

! **************************************************************************************************
!> \brief creates the input section for the hf-memory part
!> \param section the section to create
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE create_hf_memory_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="MEMORY", &
                          description="Sets up memory parameters for the storage of the ERI's if requested ", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE., &
                          citations=[guidon2008])
      NULLIFY (keyword)
      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="EPS_STORAGE_SCALING", &
         variants=["EPS_STORAGE"], &
         description="Scaling factor to scale eps_schwarz. Storage threshold for compression "// &
         "will be EPS_SCHWARZ*EPS_STORAGE_SCALING.", &
         usage="EPS_STORAGE 1.0E-2", &
         default_r_val=1.0E0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="MAX_MEMORY", &
         description="Defines the maximum amount of memory [MiB] to be consumed by the full HFX module. "// &
         "All temporary buffers and helper arrays are subtracted from this number. "// &
         "What remains will be used for storage of integrals. NOTE: This number "// &
         "is assumed to represent the memory available to one MPI process. "// &
         "When running a threaded version, cp2k automatically takes care of "// &
         "distributing the memory among all the threads within a process.", &
         usage="MAX_MEMORY 256", &
         default_i_val=512)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="STORAGE_LOCATION", &
         description="Loaction where ERI's are stored if MAX_DISK_SPACE /=0 "// &
         "Expects a path to a directory. ", &
         usage="STORAGE_LOCATION /data/scratch", &
         default_c_val=".")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="MAX_DISK_SPACE", &
         description="Defines the maximum amount of disk space [MiB] used to store precomputed "// &
         "compressed four-center integrals. If 0, nothing is stored to disk", &
         usage="MAX_DISK_SPACE 256", &
         default_i_val=0)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="TREAT_FORCES_IN_CORE", &
                          description="Determines whether the derivative ERI's should be stored to RAM or not. "// &
                          "Only meaningful when performing Ehrenfest MD. "// &
                          "Memory usage is defined via MAX_MEMORY, i.e. the memory is shared wit the energy ERI's.", &
                          usage="TREAT_FORCES_IN_CORE TRUE", default_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_hf_memory_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_hf_ri_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: print_key, subsection

      NULLIFY (keyword, print_key, subsection)

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="RI", &
                          description="Parameters for RI methods in HFX, including RI-HFXk with "// &
                          "k-point sampling. All keywords relevant to RI-HFXk have an "// &
                          "alias starting with KP_")

      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="controls the activation of RI", &
                          usage="&RI T", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_FILTER", &
                          description="Filter threshold for DBT tensor contraction.", &
                          variants=["KP_EPS_FILTER"], &
                          default_r_val=1.0E-09_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_FILTER_2C", &
                          description="Filter threshold for 2c integrals. Default should be kept.", &
                          default_r_val=1.0E-12_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="EPS_STORAGE_SCALING", &
                          description="Scaling factor to scale EPS_FILTER for storage of 3-center integrals. Storage threshold "// &
                          "will be EPS_FILTER*EPS_STORAGE_SCALING.", &
                          default_r_val=0.01_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_FILTER_MO", &
                          description="Filter threshold for contraction of 3-center integrals with MOs. "// &
                          "Default should be kept.", &
                          default_r_val=1.0E-12_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="OMEGA", &
                          description="The range parameter for the short range operator (in 1/a0). "// &
                          "Default is OMEGA from INTERACTION_POTENTIAL. ", &
                          variants=["KP_OMEGA"], &
                          default_r_val=0.0_dp, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CUTOFF_RADIUS", &
                          description="Cutoff radius for a truncated Coulomb fitting metric or screening range "// &
                          "for a short-range fitting metric. The truncated metric defaults to the "// &
                          "exchange radius. The short-range metric defaults to the range set by EPS_SCHWARZ.", &
                          variants=["KP_CUTOFF_RADIUS"], &
                          default_r_val=0.0_dp, &
                          repeats=.FALSE., &
                          unit_str="angstrom")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCALE_COULOMB", &
                          description="Scales Hartree-Fock contribution arising from a coulomb potential. "// &
                          "Only valid when doing a mixed potential calculation. "// &
                          "Default is SCALE_COULOMB from INTERACTION_POTENTIAL", &
                          usage="SCALE_COULOMB 1.0", default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCALE_LONGRANGE", &
                          description="Scales Hartree-Fock contribution arising from a longrange potential. "// &
                          "Only valid when doing a mixed potential calculation. "// &
                          "Default if SCALE_LONGRANGE from INTERACTION_POTENTIAL", &
                          usage="SCALE_LONGRANGE 1.0", default_r_val=1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KP_NGROUPS", &
                          description="The number of MPI subgroup that work in parallel during the SCF. "// &
                          "The default value is 1. Using N subgroups should speed up the "// &
                          "calculation by a factor ~N, at the cost of N times more memory usage.", &
                          variants=["NGROUPS"], &
                          usage="KP_NGROUPS {int}", &
                          repeats=.FALSE., &
                          default_i_val=1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KP_USE_DELTA_P", &
                          description="This kweyword controls whether the KS matrix at each SCF cycle "// &
                          "is built by adding the contribution of the denisty difference (wrt to previous step) "// &
                          "to the KS matrix of the previous step. As the SCF converges, the density fluctuations "// &
                          "get smaller and sparsity increases, leading to faster SCF steps. Not always "// &
                          "numerically stable => turn off if SCF struggles to converge.", &
                          variants=s2a("USE_DELTA_P", "KP_USE_P_DIFF", "USE_P_DIFF"), &
                          usage="KP_USE_DELTA_P {logical}", &
                          repeats=.FALSE., &
                          default_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KP_STACK_SIZE", &
                          description="When doing contraction over periodic cells of the type: "// &
                          "T_mu^a,nu^b,P^c = (mu^a nu^b | Q^d) * (Q^d | P^c), with "// &
                          "a,b,c,d labeling cells, there are in principle Ncells "// &
                          "contractions taking place. Because a smaller number of "// &
                          "contractions involving larger tensors is more efficient, "// &
                          "the tensors can be stacked along the d direction. STCK_SIZE "// &
                          "controls the size of this stack. Larger stacks are more efficient, "// &
                          "but required more memory.", &
                          variants=["STACK_SIZE"], &
                          usage="KP_STACK_SIZE {int}", &
                          repeats=.FALSE., &
                          default_i_val=16)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KP_RI_BUMP_FACTOR", &
                          variants=s2a("RI_BUMP", "BUMP", "BUMP_FACTOR"), &
                          description="In KP-RI-HFX, the extended RI basis set has a bump radius. "// &
                          "All basis elements within that radius contribute with full weight. "// &
                          "All basis elements beyond that radius have decaying weight, from "// &
                          "1 at the bump radius, to zero at the RI extension radius. The "// &
                          "bump radius is calculated as a fraction of the RI extension radius: "// &
                          "bump radius = KP_RI_NUMP_FACTOR * RI extension radius", &
                          default_r_val=0.85_dp, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RI_METRIC", &
                          description="The type of RI operator. "// &
                          "Default is POTENTIAL_TYPE from INTERACTION_POTENTIAL. "// &
                          "The standard "// &
                          "Coulomb operator cannot be used in periodic systems.", &
                          usage="RI_METRIC {string}", &
                          repeats=.FALSE., &
                          variants=["KP_RI_METRIC"], &
                          default_i_val=0, &
                          enum_c_vals=s2a("HFX", "COULOMB", "IDENTITY", "TRUNCATED", "SHORTRANGE"), &
                          enum_desc=s2a("Same as HFX operator", &
                                        "Standard Coulomb operator: 1/r", &
                                        "Overlap", &
                                        "Truncated Coulomb operator: 1/r if (r<R_c), 0 otherwise ", &
                                        "Short range: erfc(omega*r)/r"), &
                          enum_i_vals=[0, do_potential_coulomb, do_potential_id, do_potential_truncated, &
                                       do_potential_short])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="2C_MATRIX_FUNCTIONS", &
                          description="Methods for matrix inverse and matrix square root.", &
                          default_i_val=hfx_ri_do_2c_cholesky, &
                          enum_c_vals=s2a("DIAG", "CHOLESKY", "ITER"), &
                          enum_desc=s2a("Diagonalization with eigenvalue quenching: stable", &
                                        "Cholesky: not stable in case of ill-conditioned RI basis", &
                                        "Iterative algorithms: linear scaling "// &
                                        "Hotelling's method for inverse and Newton-Schulz iteration for matrix square root"), &
                          enum_i_vals=[hfx_ri_do_2c_diag, hfx_ri_do_2c_cholesky, hfx_ri_do_2c_iter])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_EIGVAL", &
                          description="Throw away linear combinations of RI basis functions with a small eigenvalue, "// &
                          "this is applied only if 2C_MATRIX_FUNCTIONS DIAG", &
                          default_r_val=1.0e-7_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CHECK_2C_MATRIX", &
                          description="Report accuracy for the inverse/sqrt of the 2-center integral matrix.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, &
         name="CALC_COND_NUM", &
         variants=["CALC_CONDITION_NUMBER"], &
         description="Calculate the condition number of integral matrices.", &
         usage="CALC_COND_NUM", &
         default_l_val=.FALSE., &
         lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SQRT_ORDER", &
                          description="Order of the iteration method for the calculation of "// &
                          "the sqrt of 2-center integral matrix.", &
                          default_i_val=3)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_LANCZOS", &
                          description="Threshold used for lanczos estimates.", &
                          default_r_val=1.0E-3_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_PGF_ORB", &
                          description="Sets precision of the integral tensors.", &
                          variants=["KP_EPS_PGF_ORB"], &
                          default_r_val=1.0E-5_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_ITER_LANCZOS", &
                          description="Maximum number of lanczos iterations.", &
                          usage="MAX_ITER_LANCZOS ", default_i_val=500)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RI_FLAVOR", &
                          description="Flavor of RI: how to contract 3-center integrals", &
                          enum_c_vals=s2a("MO", "RHO"), &
                          enum_desc=s2a("with MO coefficients", "with density matrix"), &
                          enum_i_vals=[ri_mo, ri_pmat], &
                          default_i_val=ri_pmat)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MIN_BLOCK_SIZE", &
                          description="Minimum tensor block size.", &
                          default_i_val=4)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_BLOCK_SIZE_MO", &
                          description="Maximum tensor block size for MOs.", &
                          default_i_val=64)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MEMORY_CUT", &
                          description="Memory reduction factor. This keyword controls the batching of tensor "// &
                          "contractions into smaller, more manageable chunks. The details vary "// &
                          "depending on the RI_FLAVOR.", &
                          default_i_val=3)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FLAVOR_SWITCH_MEMORY_CUT", &
                          description="Memory reduction factor to be applied upon RI_FLAVOR switching "// &
                          "from MO to RHO. The RHO flavor typically requires more memory, "// &
                          "and depending on the ressources available, a higher MEMORY_CUT.", &
                          default_i_val=3)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL section_create(subsection, __LOCATION__, name="PRINT", &
                          description="Section of possible print options in the RI-HFX code.", &
                          n_keywords=0, n_subsections=1, repeats=.FALSE.)

      CALL keyword_create(keyword, __LOCATION__, name="KP_RI_PROGRESS_BAR", &
                          variants=s2a("PROGRESS_BAR", "PROGRESS", "KP_PROGRESS", "KP_PROGRESS_BAR"), &
                          description="Whether a progress bar for individual SCF steps should be printed. "// &
                          "In RI-HFXk, an expensive triple loop runs over periodic images and "// &
                          "atomic pairs. This printing option tracks the progress of this loop "// &
                          "in real time. Note that some work also takes place before the loop "// &
                          "starts, and the time spent doing it depends on the value of "// &
                          "KP_STACK_SIZE (larger = faster, but more memory used).", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      !TODO: add a incentive to restart from GGA calculation? Test that it improves things
      CALL keyword_create(keyword, __LOCATION__, name="KP_RI_MEMORY_ESTIMATE", &
                          variants=s2a("MEMORY_ESTIMATE"), &
                          description="Calculate and print a rough upper bound estimate of the memory "// &
                          "required to run a RI-HFXk ENERGY calculation. Note that a fair "// &
                          "amount of computing must take place before this estimate can be "// &
                          "produced. If the calculation runs out of memory beforehand, "// &
                          "use more resources, or change the value of memory related keywords "// &
                          "(e.g. KP_NGROUPS, interaction potential parameters, KP_STACK_SIZE). "// &
                          "The estimate is more accurate when restarting from a (GGA) wavefunction. "// &
                          "Calculations involving forces will require more memory than this estimate.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(subsection, keyword)
      CALL keyword_release(keyword)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "RI_INFO", &
                                       description="Controls the printing of DBCSR tensor log in RI HFX.", &
                                       print_level=high_print_level, add_last=add_last_numeric, filename="__STD_OUT__")
      CALL section_add_subsection(subsection, print_key)
      CALL section_release(print_key)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "RI_DENSITY_COEFFS", &
                                       description="Controls the printing of the projection of the elecontric "// &
                                       "density on the RI_HFX basis. n(r) = sum_s c_s*phi_RI_s(r), "// &
                                       "where c_s = sum_pqr P_pq (pq|r) (r|s)^-1 and | is the RI_METRIC", &
                                       print_level=high_print_level, filename="RI_DENSITY_COEFFS", &
                                       common_iter_levels=3)

      CALL keyword_create(keyword, __LOCATION__, name="MULTIPLY_BY_RI_2C_INTEGRALS", &
                          variants=s2a("MULT_BY_RI", "MULT_BY_S", "MULT_BY_RI_INTS"), &
                          description="Whether the RI density coefficients to be printed should "// &
                          "be pre-multiplied by the RI_METRIC 2c-integrals: (r|s)*C_s. "// &
                          "Not compatible with the SKIP_RI_METRIC keyword.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SKIP_RI_METRIC", &
                          variants=s2a("SKIP_INVERSE", "SKIP_2C_INTS", "SKIP_2C_INTEGRALS"), &
                          description="Skip the calculation, inversion, and contraction of the 2-center RI "// &
                          "metric integrals. The printed coefficients are only the contraction of the "// &
                          "density matrix with the 3-center integrals, i.e. c_r = sum_pq P_pq (pq|r) "// &
                          "Allows for memory savings when printing the RI density coefficients.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FILE_FORMAT", &
                          description="Format of file containing density fitting coefficients: "// &
                          "BASIC(default)-original format; EXTENDED-format with basis set info.", &
                          default_c_val="BASIC")
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)

      CALL section_add_subsection(subsection, print_key)
      CALL section_release(print_key)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "RI_METRIC_2C_INTS", &
                                       description="Controls the printing of RI 2-center integrals for the "// &
                                       "HFX potential.", &
                                       print_level=high_print_level, filename="RI_2C_INTS", &
                                       common_iter_levels=3)
      CALL section_add_subsection(subsection, print_key)
      CALL section_release(print_key)

      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_hf_ri_section

! **************************************************************************************************
!> \brief Creates the section of the Hartree-Fock exchange with the real-space resolution of the
!>        identity (RI-RS): the RI-RS grid, the AUTO_RI basis and the RI metric
!> \param section DFT%XC%HF%RI_RS input section
! **************************************************************************************************
   SUBROUTINE create_hf_ri_rs_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: auto_ri_section

      CALL create_ri_rs_section(section)
      CALL add_eps_filter_keyword(section)
      CALL add_ri_keywords(section)
      CALL add_restart_file_name_keyword(section, "HF_RI_RS")

      ! Only HFX rebuilds the AUTO_RI basis during the SCF.
      auto_ri_section => section_get_subsection(section, "AUTO_RI")
      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="REBUILD_INTERVAL", &
                          description="Number N of SCF steps after which the AUTO_RI basis "// &
                          "is built again from the current density matrix; the default 0 "// &
                          "builds it once, from the density matrix of the SCF guess. One uses "// &
                          "N > 0 when the SCF guess is far from the converged density, so "// &
                          "that the RI basis fits orbitals close to the converged ones. A "// &
                          "rebuild computes again the RI-RS fit coefficients $Z_{\ell P}$ and "// &
                          "the Coulomb interaction of the grid points, with DFT%KPOINTS on the "// &
                          "same RI-RS grid; without DFT%KPOINTS it repeats the whole set-up of "// &
                          "the geometry. Rebuilds happen only in the SCF of the first geometry "// &
                          "and stop once the SCF error is below REBUILD_EPS_SCF_FACTOR times "// &
                          "EPS_SCF; later geometries and runs that read RESTART_FILE_NAME use "// &
                          "the last basis. Often simpler: start from a converged PBE "// &
                          "calculation (SCF_GUESS RESTART), whose orbitals are close to the "// &
                          "hybrid ones, and keep N = 0.", &
                          usage="REBUILD_INTERVAL 10", default_i_val=0)
      CALL section_add_keyword(auto_ri_section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="REBUILD_EPS_SCF_FACTOR", &
                          description="Factor f: REBUILD_INTERVAL builds "// &
                          "the AUTO_RI basis again only while the SCF error is above f times "// &
                          "EPS_SCF. One uses it so that the SCF can converge: every rebuild "// &
                          "changes the RI basis and with it the exchange energy by a small "// &
                          "step, so the SCF converges only once the basis is fixed.", &
                          usage="REBUILD_EPS_SCF_FACTOR 1000", default_r_val=1000.0_dp)
      CALL section_add_keyword(auto_ri_section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_hf_ri_rs_section

   ! ACE Keyword section

   SUBROUTINE create_hf_ace_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, &
                          name="ACE", &
                          description="Parameters for the Adaptively Compressed Exchange (ACE) "// &
                          "operator. ACE replaces the full exchange matrix with a "// &
                          "low-rank projector K_ACE = -W*W^T after an initial "// &
                          "full HFX build, reducing cost of subsequent SCF steps. "// &
                          "NOTE: ACE requires diagonalization-based SCF. "// &
                          "It is incompatible with orbital transformation (OT) methods "// &
                          "because OT does not construct MO coefficients.", &
                          n_keywords=2, &
                          n_subsections=0, &
                          repeats=.FALSE., &
                          citations=[Lin2016ACE])

      NULLIFY (keyword)

      ! --- ACTIVE ---
      CALL keyword_create(keyword, __LOCATION__, &
                          name="ACTIVE", &
                          description="Enable the ACE approximation for HFX. "// &
                          "When .TRUE., the exchange matrix is replaced by "// &
                          "the ACE projector after the first full build.", &
                          usage="ACTIVE .TRUE.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! --- REBUILD_FREQUENCY ---
      CALL keyword_create(keyword, __LOCATION__, &
                          name="REBUILD_FREQUENCY", &
                          description="Rebuild the ACE projectors W every N SCF steps. "// &
                          "N=1 means rebuild every step (identical to full HFX, "// &
                          "use for testing only). N=10-20 is typical for production. "// &
                          "Projectors are always rebuilt when the structure changes.", &
                          usage="REBUILD_FREQUENCY 20", &
                          default_i_val=20)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_hf_ace_section

END MODULE input_cp2k_hfx
