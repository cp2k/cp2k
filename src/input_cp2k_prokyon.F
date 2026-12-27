!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief  Creates the Prokyon input section
!> \author Hossam Elgabarty (hossam.elgabarty@upb.de), Omid Shayestehpour
!> \date   2025-09-20
! **************************************************************************************************
MODULE input_cp2k_prokyon

   USE cp_units,                        ONLY: cp_unit_to_cp2k
   USE input_keyword_types,             ONLY: keyword_create,&
                                              keyword_release,&
                                              keyword_type
   USE input_section_types,             ONLY: section_add_keyword,&
                                              section_add_subsection,&
                                              section_create,&
                                              section_release,&
                                              section_type
   USE input_val_types,                 ONLY: integer_t,&
                                              lchar_t,&
                                              real_t
   USE kinds,                           ONLY: dp,&
                                              int_4
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   LOGICAL, PRIVATE, PARAMETER :: debug_this_module = .FALSE.
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'input_cp2k_prokyon'

   PUBLIC :: create_otf_mlff_section

CONTAINS

! **************************************************************************************************
!> \brief Creates the input section OTF_MLFF, which controls Prokyon
!> \param section the section to create
!> \date 2025-09-20
!> \author Hossam Elgabarty (hossam.elgabarty@upb.de)
! **************************************************************************************************
   SUBROUTINE create_otf_mlff_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: sub_section

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="OTF_MLFF", &
                          description="On-the-fly training of a machine-learning force field with the Prokyon"// &
                          " library. Once the model is reliable, it replaces most of the reference"// &
                          " (electronic structure) steps."// &
                          " The keywords listed here do not cover all input options of Prokyon."// &
                          " The others can be set in a Prokyon input file, see INPUT_FILE. For the"// &
                          " complete list of input options, see"// &
                          " [Prokyon's documentation](https://brehm-group.github.io/prokyon/guide/input.html)."// &
                          " Model parameters that are not set here are taken from the Prokyon input"// &
                          " file or from the defaults of Prokyon."// &
                          " Electronic properties, for example charges, dipole moments or cube files,"// &
                          " are only calculated in reference steps.", &
                          repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="_SECTION_PARAMETERS_", &
                          description="Activate on-the-fly machine learning", &
                          usage="&OTF_MLFF T", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="TRAIN", &
                          description="Train the model on the fly. If set to .FALSE., all energies and forces"// &
                          " are predicted with the model from the restart file, without reference steps"// &
                          " or further training. This implies RESTART.", &
                          usage="TRAIN F", &
                          default_l_val=.TRUE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RESTART", &
                          description="Continue with the model from the restart file, see RESTART_FILE."// &
                          " The training is resumed, unless TRAIN is set to .FALSE.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PREDICT_ENERGY", &
                          description="Use the ML model to predict the energy. If .FALSE., the model is"// &
                          " trained on and predicts only the forces, and the energy of predicted"// &
                          " steps is set to zero. Geometry and cell optimizations are then only"// &
                          " possible with the optimizers FIRE and FIRE2.", &
                          default_l_val=.TRUE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_OFFSET", &
                          description="Use the sum of the isolated-atom energies as energy offset. If"// &
                          " .FALSE., the offset is taken from the Prokyon input file (energy_offset) or"// &
                          " chosen by Prokyon in the first reference step. A restarted model keeps its"// &
                          " offset.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PREDICT_STRESS", &
                          description="Use the ML model to predict the stress tensor. Required if "// &
                          "STRESS_TENSOR is ANALYTICAL, for example in NPT or "// &
                          "CELL_OPT runs.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NOISE_E", &
                          description="Energy noise per atom", &
                          usage="NOISE_E {REAL}", &
                          default_r_val=cp_unit_to_cp2k(value=0.05_dp, unit_str="kjmol"), &
                          unit_str="kjmol")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NOISE_F", &
                          description="Force noise per Cartesian component", &
                          usage="NOISE_F {REAL}", &
                          default_r_val=cp_unit_to_cp2k(value=5.0_dp, unit_str="kjmol*angstrom^-1"), &
                          unit_str="kjmol*angstrom^-1")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NOISE_S", &
                          description="Stress tensor noise", &
                          usage="NOISE_S {REAL}", &
                          default_r_val=cp_unit_to_cp2k(value=0.005_dp, unit_str="kjmol*angstrom^-3"), &
                          unit_str="kjmol*angstrom^-3")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ZBL_REPULSION", &
                          description="Ziegler-Biersack-Littmark (ZBL) nuclear repulsion at "// &
                          "short distances. Subtracted from the reference forces, "// &
                          "energies and stress tensors before training, added back to "// &
                          "the predictions.", &
                          default_l_val=.TRUE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_MEMORY", &
                          description="Memory limit in GiB from which Prokyon derives FRAME_CAP. Ignored if"// &
                          " FRAME_CAP is not -1. Set it if the job may use less memory than the compute"// &
                          " node has, because Prokyon only knows the installed memory of the node."// &
                          " 0 = not set.", &
                          usage="MAX_MEMORY 50.0", &
                          type_of_var=real_t, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FRAME_CAP", &
                          description="Maximum number of reference frames kept, together with their sparse"// &
                          " atom environments. -1 = automatic: from MAX_MEMORY; without it, about 200,000"// &
                          " atoms in all kept frames, but at most 75% of the installed memory;"// &
                          " 0 = no cap; otherwise at least 2.", &
                          usage="FRAME_CAP 1000", &
                          default_i_val=-1_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FRAME_BUFFER", &
                          description="Number of frames above FRAME_CAP that triggers their removal down"// &
                          " to FRAME_CAP. Must be at least 1.", &
                          usage="FRAME_BUFFER 20", &
                          default_i_val=20_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="REF_THRESH", &
                          description="Force uncertainty threshold to trigger a reference calculation."// &
                          " The value depends on the employed trigger metric (set in the Prokyon"// &
                          " input file). The default metric is RMS_LOCAL (see Prokyon documentation).", &
                          usage="REF_THRESH 10.0", &
                          default_r_val=cp_unit_to_cp2k(value=10.0_dp, &
                                                        unit_str="kjmol*angstrom^-1"), &
                          unit_str="kjmol*angstrom^-1", &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="REF_INTERVAL", &
                          description="Interval between reference steps while RMS_LOCAL stays at REF_THRESH.", &
                          usage="REF_INTERVAL 15", &
                          default_i_val=15_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="REF_EXPONENT", &
                          description="For RMS_LOCAL trigger metric: Exponent of the sum; "// &
                          "0 gives equidistant reference steps at each REF_INTERVAL", &
                          usage="REF_EXPONENT 8.0", &
                          default_r_val=8.0_dp, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="REF_HISTORY", &
                          description="Number of past reference steps used to fit scaling factors", &
                          usage="REF_HISTORY 5", &
                          default_i_val=5_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="HIGH_ERR_NENVS", &
                          description="Maximum number of atom environments with a force error above"// &
                          " HIGH_ERR_THRESH that are added to each kernel in a reference step, in"// &
                          " addition to those selected by ENV_THRESH. 0 switches this off.", &
                          usage="HIGH_ERR_NENVS 5", &
                          default_i_val=0_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="HIGH_ERR_THRESH", &
                          description="Force error above which atom environments are added, see"// &
                          " HIGH_ERR_NENVS. Not used if HIGH_ERR_NENVS is 0.", &
                          usage="HIGH_ERR_THRESH 20.0", &
                          default_r_val=cp_unit_to_cp2k(value=20.0_dp, &
                                                        unit_str="kjmol*angstrom^-1"), &
                          unit_str="kjmol*angstrom^-1", &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      ! CALL keyword_create(keyword, __LOCATION__, name="USE_QS_KIND", &
      !                     description="Use the atom kind string as written in the coordinates file to"//&
      !                     " define the chemical species. This allows e.g. treating different sets of carbon atoms"//&
      !                     " as different atomic species. The default behavior is to use the chemical element.", &
      !                     default_l_val=.FALSE., &
      !                     lone_keyword_l_val=.TRUE.)
      ! CALL section_add_keyword(section, keyword)
      ! CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PURGE_WFN_HISTORY", &
                          description="Purge the wave function history if this number of consecutive"// &
                          " steps is performed with the ML model.", &
                          default_i_val=10_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="REF_INITIAL", &
                          description="Force this number of training steps"// &
                          " before attempting any predictions", &
                          usage="REF_INITIAL {INTEGER}", &
                          default_i_val=2_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RESTART_FILE", &
                          description="Name of the restart file. The default is PROJECT_NAME-prokyon.restart."// &
                          " It is read if RESTART is set, and written during the training. Without"// &
                          " RESTART, a new file is started and an existing one is renamed.", &
                          usage="RESTART_FILE <FILENAME>", &
                          repeats=.FALSE., &
                          default_lc_val="", &
                          type_of_var=lchar_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="INPUT_FILE", &
                          description="Optional: Prokyon input file.", &
                          usage="INPUT_FILE <FILENAME>", &
                          repeats=.FALSE., &
                          default_lc_val="", &
                          type_of_var=lchar_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="OUTPUT_FILE", &
                          description="Name of the Prokyon log file. The default is"// &
                          " PROJECT_NAME-prokyon.log. It contains all messages of Prokyon. Errors and"// &
                          " warnings are also printed in the CP2K output, the other messages only if"// &
                          " PRINT_LEVEL is HIGH or DEBUG. With DEBUG, the log also contains all data"// &
                          " exchanged with CP2K and becomes long.", &
                          usage="OUTPUT_FILE <FILENAME>", &
                          repeats=.FALSE., &
                          default_lc_val="", &
                          type_of_var=lchar_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_THREADS", &
                          description="Maximum number of OpenMP threads used inside Prokyon. A warning is"// &
                          " printed if it is not set, because 1 thread can be slow. max_threads in the"// &
                          " Prokyon input file is ignored.", &
                          usage="MAX_THREADS {INTEGER}", &
                          default_i_val=1_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="OPTIMIZE_HYPS", &
                          description="Perform a hyperparameter optimization after this number of"// &
                          " reference steps. Several numbers in increasing order can be given."// &
                          " 0 switches the optimization off.", &
                          usage="OPTIMIZE_HYPS 10 20 50", &
                          n_var=-1, default_i_vals=[10_int_4], &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (sub_section)
      CALL create_kernel_section(sub_section)
      CALL section_add_subsection(section, sub_section)
      CALL section_release(sub_section)

   END SUBROUTINE create_otf_mlff_section

! **************************************************************************************************
!> \brief Creates the input section KERNEL, which adds a kernel to the ML model
!> \param section the section to create
! **************************************************************************************************
   SUBROUTINE create_kernel_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: sub_section

      CPASSERT(.NOT. ASSOCIATED(section))
      !ToDo provide reference(s) for the descriptors and the kernel
      CALL section_create(section, __LOCATION__, name="KERNEL", &
                          description="Adds a normalized dot product kernel to the ML model. Can be"// &
                          " repeated to combine several kernels, each with its own descriptor."// &
                          " All kernels in the Prokyon input file are then ignored. Without this"// &
                          " section, the kernels are taken from the Prokyon input file or from the"// &
                          " defaults of Prokyon, which are one kernel with a B2 descriptor and one"// &
                          " with a B1 descriptor.", &
                          n_keywords=6, n_subsections=1, repeats=.TRUE.)

      NULLIFY (keyword, sub_section)

      CALL keyword_create(keyword, __LOCATION__, name="POWER", &
                          description="Exponent of the kernel", &
                          usage="POWER 2", &
                          default_i_val=2_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SIGMA", &
                          description="Signal amplitude of the kernel. This is only the starting value if"// &
                          " the hyperparameters are optimized (see OPTIMIZE_HYPS). The default is"// &
                          " 200 kJ/mol for B1 and 100 kJ/mol for B2 and B3.", &
                          usage="SIGMA 100.0", &
                          type_of_var=real_t, &
                          unit_str="kjmol", &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ENV_THRESH", &
                          description="Force uncertainty threshold for adding the atom environments of a"// &
                          " reference step to this kernel. The default is 20 kJ/mol/angstrom for B1,"// &
                          " 10 for B2 and 15 for B3.", &
                          usage="ENV_THRESH 10.0", &
                          type_of_var=real_t, &
                          unit_str="kjmol*angstrom^-1", &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ENV_BUFFER", &
                          description="Number of new atom environments in this kernel after which redundant"// &
                          " ones are removed with a CUR sparsification. NENVS_AVG and NENVS_MIN set how"// &
                          " many are kept.", &
                          usage="ENV_BUFFER 400", &
                          default_i_val=400_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NENVS_AVG", &
                          description="Average number of atom environments per element that are kept in the"// &
                          " CUR sparsification. More are kept for elements with many atoms and fewer for"// &
                          " elements with few atoms. If set to 0, NENVS_MIN is used for all elements."// &
                          " The default is 1200 for B1, 2400 for B2 and 1500 for B3.", &
                          usage="NENVS_AVG 2400", &
                          type_of_var=integer_t, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NENVS_MIN", &
                          description="Number of atom environments that are kept at least for each element"// &
                          " in the CUR sparsification. The default is 400 for B1, 800 for B2 and 500 for"// &
                          " B3.", &
                          usage="NENVS_MIN 800", &
                          type_of_var=integer_t, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL create_descriptor_section(sub_section)
      CALL section_add_subsection(section, sub_section)
      CALL section_release(sub_section)

   END SUBROUTINE create_kernel_section

! **************************************************************************************************
!> \brief Creates the input section DESCRIPTOR, which sets the descriptor of a kernel
!> \param section the section to create
! **************************************************************************************************
   SUBROUTINE create_descriptor_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="DESCRIPTOR", &
                          description="Atomic cluster expansion (ACE) descriptor of the kernel. This section"// &
                          " is required for each kernel.", &
                          n_keywords=6, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)

      CALL keyword_create(keyword, __LOCATION__, name="TYPE", &
                          description="Type of the descriptor: B1 (two-body), B2 (three-body) or"// &
                          " B3 (four-body)", &
                          usage="TYPE B2", &
                          default_c_val="B2", &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LMAX", &
                          description="Maximum angular momentum. Not allowed for B1, which has no angular part.", &
                          usage="LMAX 3", &
                          default_i_val=3_int_4, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CUTOFF_MODE", &
                          description="UNIFORM: one cutoff for all elements. NEIGHBOR: one cutoff for each"// &
                          " element as a neighbor.", &
                          usage="CUTOFF_MODE NEIGHBOR", &
                          default_c_val="UNIFORM", &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CUTOFF", &
                          description="Cutoff radius of the descriptor. CUTOFF_MODE NEIGHBOR needs one value"// &
                          " per element, in the order in which the elements first appear in the"// &
                          " coordinates. The default is 7.0 angstrom for B1, 3.8 for B2 and 2.8 for B3.", &
                          usage="CUTOFF 3.8", &
                          type_of_var=real_t, n_var=-1, &
                          unit_str="angstrom", &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NBAS_RAD_MODE", &
                          description="UNIFORM: the same number of radial basis functions for all elements."// &
                          " NEIGHBOR: one number for each element as a neighbor.", &
                          usage="NBAS_RAD_MODE NEIGHBOR", &
                          default_c_val="UNIFORM", &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="NBAS_RAD", &
                          description="Number of radial basis functions. NBAS_RAD_MODE NEIGHBOR needs one"// &
                          " value per element, in the same order as for CUTOFF. The default is 12 for B1,"// &
                          " 8 for B2 and 6 for B3.", &
                          usage="NBAS_RAD 8", &
                          type_of_var=integer_t, n_var=-1, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_descriptor_section

END MODULE input_cp2k_prokyon
