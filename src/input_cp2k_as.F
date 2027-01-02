!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief function that build the active space section of the input
!> \par History
!>      10.2005 moved out of input_cp2k [fawzi]
!>      07.2024 moved out of input_cp2k_dft [JGH]
!> \author fawzi
! **************************************************************************************************
MODULE input_cp2k_as
   USE cp_output_handling,              ONLY: cp_print_key_section_create,&
                                              debug_print_level,&
                                              high_print_level,&
                                              low_print_level,&
                                              medium_print_level,&
                                              silent_print_level
   USE input_constants,                 ONLY: &
        avas_selection, casci_canonical, eri_method_full_gpw, eri_method_gpw_ht, &
        eri_operator_coulomb, eri_operator_erf, eri_operator_erfc, eri_operator_gaussian, &
        eri_operator_lr_trunc, eri_operator_trunc, eri_operator_yukawa, fci_solver, gaussian, &
        gto_cartesian, gto_spherical, iao_projection, manual_selection, mao_projection, no_solver, &
        socket_solver, wannier_projection
   USE input_cp2k_loc,                  ONLY: create_localize_section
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
   USE qs_density_mixing_types,         ONLY: create_mixing_section
   USE string_utilities,                ONLY: s2a
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'input_cp2k_as'

   INTEGER, PARAMETER, PUBLIC :: ao_export = 1, ao_fock = 2, ao_force = 3

   PUBLIC :: create_active_space_section, create_ao_response_section

CONTAINS

! **************************************************************************************************
!> \brief      Create CP2K input section for the calculation of an active space Hamiltonian
!> \param section ...
!> \par History:
!>      - Creation 06.04.2016
!> \author     JHU
! **************************************************************************************************
   SUBROUTINE create_active_space_section(section)

      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: print_key, subsection

      CPASSERT(.NOT. ASSOCIATED(section))

      CALL section_create(section, __LOCATION__, name="ACTIVE_SPACE", &
                          description="Define parameters and method to calculate an electronic active space", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword, subsection, print_key)

      CALL keyword_create(keyword, __LOCATION__, &
                          name="_SECTION_PARAMETERS_", &
                          description="Controls the activation of the ACTIVE_SPACE section", &
                          usage="&ACTIVE_SPACE ON", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ACTIVE_ELECTRONS", &
                          description="Active electrons. Omit for projection-based orbital selection.", &
                          usage="ACTIVE_ELECTRONS 4", n_var=1, default_i_val=-1, type_of_var=integer_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ACTIVE_ORBITALS", &
                          description="Active orbitals. Omit for projection-based orbital selection.", &
                          usage="ACTIVE_ORBITALS 2", n_var=1, default_i_val=-1, type_of_var=integer_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ACTIVE_ORBITAL_INDICES", &
                          description="The indices of the active orbitals. Requires ORBITAL_SELECTION MANUAL! "// &
                          "Need to be as many indices as active orbitals times the number of spin "// &
                          "channels (2 if ROKS or UKS/LSD else 1). The indices refer to the canonical "// &
                          "SCF orbitals ordered by energy: if the SCF orbitals are not canonical (e.g. OT), "// &
                          "they are first rotated into canonical orbitals, so the indices do not refer to "// &
                          "the original OT orbitals. With OT%ON_THE_FLY_LOC the indices refer to the "// &
                          "localized orbitals.", &
                          usage="ACTIVE_ORBITAL_INDICES 2 3 {...}", n_var=-1, default_i_vals=[-1], &
                          type_of_var=integer_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "FCIDUMP", &
                                       description="Controls the writing of a file in FCIDUMP format.", &
                                       print_level=high_print_level, filename="")
      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)

      CALL cp_print_key_section_create(print_key, __LOCATION__, "MOLDEN", &
                                       description="Writes the orbitals of the active space Hamiltonian in "// &
                                       "Molden format: the inactive orbitals first, then the active orbitals "// &
                                       "in the orbital order of the FCIDUMP file. These are exactly the "// &
                                       "orbitals used for the integrals, also for ORBITAL_SELECTION MANUAL.", &
                                       print_level=high_print_level, filename="ACTIVE_SPACE")
      CALL keyword_create(keyword, __LOCATION__, name="UNIT", &
                          description="Unit for coordinates and cell in the MOLDEN file.", &
                          usage="UNIT ANGSTROM", &
                          enum_c_vals=s2a("BOHR", "ANGSTROM"), &
                          enum_desc=s2a("Write in Bohr (AU)", "Write in Angstrom"), &
                          enum_i_vals=[1, 2], &
                          default_i_val=1)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="WRITE_CELL", &
                          description="Controls whether the [Cell] block is written to the MOLDEN file.", &
                          usage="WRITE_CELL T", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="WRITE_PSEUDO", &
                          description="Controls whether the [Pseudo] block is written to the MOLDEN file.", &
                          usage="WRITE_PSEUDO T", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="MARK_GHOST", &
                          description="Controls whether ghost atoms are marked in the [Atoms] block by "// &
                          "setting their atomic number to zero.", &
                          usage="MARK_GHOST T", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="NDIGITS", &
                          description="Specifies the number of significant digits retained. "// &
                          "The default keeps full precision for use in other programs.", &
                          usage="NDIGITS {int}", &
                          default_i_val=15)
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="GTO_KIND", &
                          description="Representation of Gaussian-type orbitals", &
                          default_i_val=gto_spherical, &
                          enum_c_vals=s2a("CARTESIAN", "SPHERICAL"), &
                          enum_desc=s2a( &
                          "Cartesian Gaussian orbitals. Use with caution", &
                          "Spherical Gaussian orbitals. Incompatible with VMD"), &
                          enum_i_vals=[gto_cartesian, gto_spherical])
      CALL section_add_keyword(print_key, keyword)
      CALL keyword_release(keyword)
      CALL section_add_subsection(section, print_key)
      CALL section_release(print_key)

      CALL keyword_create(keyword, __LOCATION__, name="ORBITAL_SELECTION", &
                          description="Method used to select active space orbitals. CANONICAL and MANUAL "// &
                          "use the canonical SCF orbitals unchanged; non-canonical SCF orbitals (e.g. "// &
                          "from OT) are first rotated once into canonical orbitals, separately within the "// &
                          "occupied and the unoccupied orbitals. Not done for ROKS and for OT%ON_THE_FLY_LOC, "// &
                          "where CANONICAL is not possible. Projection methods determine the number of "// &
                          "active electrons and orbitals from PROJECTION_THRESHOLD. Use integer occupations "// &
                          "without a KPOINTS section. In UKS both spin channels must yield equal active "// &
                          "and inactive dimensions. For high-spin ROKS, AVAS and WANNIER_PROJECTION "// &
                          "keep the singly occupied orbitals active.", &
                          usage="ORBITAL_SELECTION CANONICAL", &
                          default_i_val=casci_canonical, &
                          enum_c_vals=s2a("CANONICAL", "WANNIER_PROJECTION", "MAO", "MANUAL", "AVAS", "IAO"), &
                          enum_i_vals=[casci_canonical, wannier_projection, mao_projection, manual_selection, &
                                       avas_selection, iao_projection], &
                          enum_desc=s2a("Select orbitals using energy ordering of canonical orbitals", &
                                        "Project atomic trials onto the selected AVAS spaces at Gamma and "// &
                                        "orthogonalize them without iterative localization", &
                                        "Project onto the modified atomic orbitals of the target atoms (set KIND%MAO)", &
                                        "Select canonical orbitals by their indices given in ACTIVE_ORBITAL_INDICES", &
                                        "Atomic valence active space using STO-6G target shells", &
                                        "Project onto the intrinsic atomic orbitals of the target atoms"))

      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PROJECTION_THRESHOLD", &
                          description="Keep eigenvectors of the atomic projector with eigenvalues strictly "// &
                          "above this value, separately for occupied and virtual orbitals. "// &
                          "The threshold must be between zero and one (exclusive).", &
                          usage="PROJECTION_THRESHOLD 0.2", default_r_val=0.2_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SUBSPACE_ATOM", &
                          description="One-based atom indices defining the projection targets.", &
                          usage="SUBSPACE_ATOM 1 4", default_i_vals=[-1], n_var=-1, &
                          type_of_var=integer_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SUBSPACE_SHELL", &
                          description="STO-6G shells for AVAS and WANNIER_PROJECTION. Give one shell list "// &
                          "for all atoms or one per atom in SUBSPACE_ATOM order. MAO and IAO use all "// &
                          "functions of each selected atom instead.", &
                          usage="SUBSPACE_SHELL 3d4s 2p", default_c_vals=["X"], n_var=-1, &
                          type_of_var=char_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SCF_EMBEDDING", &
                          description="Whether to turn on the self-consistent embedding scheme", &
                          default_l_val=.FALSE., lone_keyword_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="QCSCHEMA", &
                          description="Name of the QCSchema file, may include a path", &
                          usage="QCSCHEMA <FILENAME>", &
                          type_of_var=lchar_t, repeats=.FALSE., &
                          default_lc_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="AS_SOLVER", &
                          description="The active space solver for the embedding approach", &
                          usage="AS_SOLVER FCI", &
                          default_i_val=no_solver, &
                          enum_c_vals=s2a("NONE", "SOCKET", "QISKIT", "FCI"), &
                          enum_i_vals=[no_solver, socket_solver, socket_solver, fci_solver], &
                          enum_desc=s2a("NO solver, used to produce FCIDUMP/QCSchema files", &
                                        "External solver connected via the SOCKET section. Start the client separately.", &
                                        "Alias for SOCKET for backwards compatibility.", &
                                        "LibFCI full-CI active space solver"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FCI_ENSEMBLE", &
                          description="Use zero-temperature ensemble FCI for RKS singlets, fixed-Ms UKS "// &
                          "or high-spin ROKS (projected onto S = Ms). "// &
                          "Requires LibFCI built with ensemble support, AS_SOLVER FCI, SCF_EMBEDDING and positive EPS_RDM. "// &
                          "The solver determines the weights and density updates. Omit MIXING and ALPHA. "// &
                          "EPS_FCI applies only to the iterative single-state solver.", &
                          usage="FCI_ENSEMBLE T", type_of_var=logical_t, default_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_FCI_GAP", &
                          description="Maximum energy difference from the lowest state in the spin sector in hartree "// &
                          "for the ground-state manifold in FCI_ENSEMBLE.", &
                          usage="EPS_FCI_GAP 1.0E-10", type_of_var=real_t, default_r_val=1.0E-10_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_FCI", &
                          description="Squared residual norm (energy variance) threshold, in hartree squared, "// &
                          "for AS_SOLVER FCI. This controls the inner FCI solver, not the embedding iterations. "// &
                          "Loose values can give inaccurate one-particle density matrices.", &
                          usage="EPS_FCI 1.0E-20", type_of_var=real_t, default_r_val=1.0E-20_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_ITER", &
                          description="Energy convergence threshold of the DFT embedding scheme.", &
                          usage="EPS_ITER 1.0E-6 ", type_of_var=real_t, &
                          default_r_val=1.0E-6_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_RDM", &
                          description="For SCF_EMBEDDING, require the maximum absolute difference between the "// &
                          "solver and input active-space one-particle density matrices before mixing, over all "// &
                          "elements and spin channels, to be at most EPS_RDM in addition to EPS_ITER. "// &
                          "Set to zero to use only the energy criterion.", &
                          usage="EPS_RDM 1.0E-6", type_of_var=real_t, default_r_val=1.0E-6_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ALPHA", &
                          description="Fraction of new density to be mixed with previous one in SCF embedding. "// &
                          "Kept for backwards compatibility; prefer ACTIVE_SPACE%MIXING%ALPHA.", &
                          usage="ALPHA 0.25", type_of_var=real_t, &
                          default_r_val=0.8_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_ITER", &
                          description="Max number of iterations for the DFT embedding scheme.", &
                          usage="MAX_ITER 50", type_of_var=integer_t, &
                          default_i_val=50)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL create_print_orb_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_eri_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_eri_gpw(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_localize_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_mixing_section(subsection, active_space=.TRUE.)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_socket_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      CALL create_xc_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_active_space_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_socket_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="SOCKET", &
                          description="Parameters to set up the socket communicating to the external active space solver.", &
                          n_keywords=3, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="INET", &
                          description="Use an INET socket rather than a UNIX socket.", &
                          usage="INET <LOGICAL>", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PORT", &
                          description="Port number for the socket client.", &
                          usage="port <INTEGER>", &
                          default_i_val=12345)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="HOST", &
                          description="Host name for the socket client.", &
                          usage="host <HOSTNAME>", &
                          default_c_val="embedding_socket")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_socket_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_print_orb_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="PRINT_ORBITAL_CUBES", &
                          description="Controls printing of active orbital cube files.", &
                          n_keywords=5, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="FILENAME", &
                          description="Body of Filename for the cube files.", &
                          usage="FILENAME {name}", default_c_val="ActiveOrbital", &
                          type_of_var=char_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="ALIST", &
                          description="List of alpha orbitals to be printed. -1 defaults to all values", &
                          usage="ALIST {1 2 3 ...}", n_var=-1, default_i_vals=[-1], &
                          lone_keyword_i_val=-1, type_of_var=integer_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="BLIST", &
                          description="List of beta orbitals to be printed. -1 defaults to all values", &
                          usage="BLIST {1 2 3 ...}", n_var=-1, default_i_vals=[-1], &
                          lone_keyword_i_val=-1, type_of_var=integer_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="STRIDE", &
                          description="The stride (X,Y,Z) used to write the cube file"// &
                          " (larger values result in smaller cube files)."// &
                          " You can provide 3 numbers (for X,Y,Z) or 1 number valid for all components", &
                          usage="STRIDE {2 2 2}", n_var=-1, default_i_vals=[2, 2, 2], &
                          type_of_var=integer_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="STOP_AFTER_CUBES", &
                          description="Whether to stop the computation after printing the cubes.", &
                          default_l_val=.FALSE., lone_keyword_l_val=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_print_orb_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_eri_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="ERI", &
                          description="Parameters for the electron repulsion integrals.", &
                          n_keywords=5, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="METHOD", &
                          description="Method used in ERI calculation.", &
                          usage="METHOD FULL_GPW", &
                          enum_c_vals=s2a("FULL_GPW", "GPW_HALF_TRANSFORM"), &
                          enum_i_vals=[eri_method_full_gpw, eri_method_gpw_ht], &
                          enum_desc=s2a("Use the GPW approach with MOs", &
                                        "Use the GPW approach for half-transformed MO ERIs"), &
                          default_i_val=eri_method_full_gpw)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="OPERATOR", &
                          description="Operator used in ERI calculation.", &
                          usage="OPERATOR LONGRANGE", &
                          enum_c_vals=s2a("COULOMB", "YUKAWA", "LONGRANGE", &
                                          "SHORTRANGE", "GAUSSIAN", "TRUNCATED", "LR_TRUNC"), &
                          enum_i_vals=[eri_operator_coulomb, eri_operator_yukawa, &
                                       eri_operator_erf, eri_operator_erfc, eri_operator_gaussian, &
                                       eri_operator_trunc, eri_operator_lr_trunc], &
                          enum_desc=s2a("Coulomb operator: $\frac{1}{r}$", &
                                        "Yukawa operator: $\frac{\exp{(-\omega \cdot r)}}{r}$", &
                                        "Longrange operator: $\frac{\mathrm{erf}(\omega \cdot r)}{r}$", &
                                        "Shortrange operator: $\frac{\mathrm{erfc}(\omega \cdot r)}{r}$", &
                                        "Gaussian operator: exp(-omega*R2)/R", &
                                        "Truncated Coulomb operator: $\frac{1}{r} \text{ if } (r \lt R_c) \text{ else } 0$", &
                                        "Truncated longrange operator: "// &
                                        "$\frac{\mathrm{erf}(\omega \cdot r)}{r} \text{ if } (r \lt R_c) \text{ else } 0$"), &
                          default_i_val=eri_operator_coulomb)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PERIODICITY", &
                          description="Periodicity used for operators in ERI calculation.", &
                          usage="PERIODICITY 1 1 1", n_var=-1, default_i_vals=[0, 0, 0], &
                          type_of_var=integer_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="OMEGA", &
                          description="Range-separation parameter $\omega$ for ERI operator.", &
                          usage="OMEGA 0.25", type_of_var=real_t, &
                          default_r_val=0.4_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CUTOFF_RADIUS", &
                          description="Cutoff radius (in Angstroms) $R_c$ for the truncated "// &
                          "$\frac{1}{r}$ and longrange potentials. "// &
                          "Only valid when doing truncated calculations.", &
                          usage="CUTOFF_RADIUS 10.0", type_of_var=real_t, &
                          unit_str="angstrom", default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="EPS_INTEGRAL", &
         description="Accuracy of ERIs that will be stored.", &
         usage="EPS_INTEGRAL 1.0E-10 ", type_of_var=real_t, &
         default_r_val=1.0E-12_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_eri_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_eri_gpw(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="ERI_GPW", &
                          description="Parameters for the GPW approach to electron repulsion integrals.", &
                          n_keywords=5, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="EPS_GRID", &
                          description="Determines a threshold for the GPW based integration", &
                          usage="EPS_GRID 1.0E-9 ", type_of_var=real_t, &
                          default_r_val=1.0E-8_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_FILTER", &
                          description="Determines a threshold for the sparse matrix multiplications if METHOD "// &
                          "GPW_HALF_TRANSFORM is used", &
                          usage="EPS_FILTER 1.0E-9 ", type_of_var=real_t, &
                          default_r_val=1.0E-9_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CUTOFF", &
                          description="The cutoff of the finest grid level in the GPW integration.", &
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

      CALL keyword_create(keyword, __LOCATION__, name="STORE_WFN", &
                          variants=["STORE_WAVEFUNCTION"], &
                          description="Store wavefunction in real space representation for integration.", &
                          usage="STORE_WFN  T", type_of_var=logical_t, &
                          default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="GROUP_SIZE", &
                          description="Sets the size of a subgroup for ERI calculation, "// &
                          "each of which with a full set of work grids, arrays or orbitals "// &
                          "depending on the method of grids (work grids, arrays, orbitals). "// &
                          "Small numbers reduce communication but increase the memory demands. "// &
                          "A negative number indicates all processes (default).", &
                          usage="GROUP_SIZE 2", type_of_var=integer_t, &
                          default_i_val=-1)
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

   END SUBROUTINE create_eri_gpw

! **************************************************************************************************
!> \brief Define the interface for fixed-density molecular response calculations.
!> \param section Input section to create.
! **************************************************************************************************
   SUBROUTINE create_ao_response_section(section)
      TYPE(section_type), POINTER :: section
      TYPE(keyword_type), POINTER :: keyword

      NULLIFY (keyword)
      CALL section_create(section, __LOCATION__, name="AO_RESPONSE", &
                          description="Export molecular GPW or GAPW reference data or evaluate fixed-density "// &
                          "response terms for an external driver. FOCK and FORCE replace the SCF density. "// &
                          "The resulting energies and forces are not stationary observables.", &
                          n_keywords=5, n_subsections=0, repeats=.FALSE.)

      CALL keyword_create(keyword, __LOCATION__, name="TASK", &
                          description="Use ENERGY for EXPORT or FOCK and ENERGY_FORCE for FORCE.", &
                          usage="TASK EXPORT", default_i_val=ao_export, &
                          enum_c_vals=s2a("EXPORT", "FOCK", "FORCE"), &
                          enum_desc=s2a("Write overlap, Fock and density matrices", &
                                        "Rebuild Fock matrices at supplied densities", &
                                        "Use a supplied density and energy-weighted density for forces"), &
                          enum_i_vals=[ao_export, ao_fock, ao_force])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="INPUT_FILE_NAME", &
                          description="Formatted CP2K_DENSITY_V1 file required by FOCK and FORCE.", &
                          usage="INPUT_FILE_NAME density.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="OUTPUT_FILE_NAME", &
                          description="New file for CP2K_AO_V1 (EXPORT) or CP2K_FOCK_V1 matrices.", &
                          usage="OUTPUT_FILE_NAME matrices.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="GRID_FILE_NAME", &
                          description="Also export active MO coefficients, AO values and derivatives, and "// &
                          "Coulomb pair potentials on the FULL_GPW grid. Requires EXPORT, manual orbital "// &
                          "selection and one MPI rank. This file can be large.", &
                          usage="GRID_FILE_NAME grid.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FIELD_FILE_NAME", &
                          description="Fourier modes and field coefficients for projected embedding response. "// &
                          "Requires spin-paired GPW with semilocal XC and EXTERNAL_POTENTIAL FUNCTION 0*X. "// &
                          "For FOCK and FORCE the first supplied density defines the XC linearization point.", &
                          usage="FIELD_FILE_NAME field.dat", default_c_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
   END SUBROUTINE create_ao_response_section

END MODULE input_cp2k_as
