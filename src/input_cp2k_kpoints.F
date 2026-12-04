!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief function that build the kpoints section of the input
!> \par History
!>      init [07.2014]
!> \author JGH
! **************************************************************************************************
MODULE input_cp2k_kpoints
   USE bibliography,                    ONLY: LuttingerKohn1955,&
                                              MacDonald1978,&
                                              Monkhorst1976,&
                                              Quan2026
   USE cp_units,                        ONLY: cp_unit_to_cp2k
   USE input_constants,                 ONLY: rskp_backend_fft,&
                                              rskp_backend_gemm
   USE input_keyword_types,             ONLY: keyword_create,&
                                              keyword_release,&
                                              keyword_type
   USE input_section_types,             ONLY: section_add_keyword,&
                                              section_create,&
                                              section_type
   USE input_val_types,                 ONLY: char_t,&
                                              enum_t,&
                                              integer_t,&
                                              real_t
   USE kinds,                           ONLY: default_path_length,&
                                              dp
   USE string_utilities,                ONLY: newline,&
                                              s2a
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'input_cp2k_kpoints'

   INTEGER, PARAMETER                      :: use_real_wfn = 101, &
                                              use_complex_wfn = 100, &
                                              use_k290_kpoint_symmetry = 200, &
                                              use_spglib_kpoint_symmetry = 201, &
                                              use_k290_kpoint_backend = 300, &
                                              use_spglib_kpoint_backend = 301

   PUBLIC :: create_kpoints_section
   PUBLIC :: create_kpoint_set_section
   PUBLIC :: create_unfolding_section
   PUBLIC :: create_effective_mass_section
   PUBLIC :: use_real_wfn, use_complex_wfn
   PUBLIC :: use_k290_kpoint_symmetry, use_spglib_kpoint_symmetry
   PUBLIC :: use_k290_kpoint_backend, use_spglib_kpoint_backend

CONTAINS

! **************************************************************************************************
!> \brief Creates the Kpoints section
!>  SECTION: &kpoint... &end
!>      SCHEME [None, Gamma, Monkhorst-Pack, MacDonald, General]
!>        { nx ny nz }
!>        { nx ny nz  sx sy sz }
!>      KPOINT           x1 y1 z1 w1
!>      SYMMETRY         [on, off]
!>      WAVEFUNCTION     [real, complex]
!>      FULL_GRID        [on, off]
!>      RSKP_TRANSFORM   [gemm, fft]
!>      INVERSION_SYMMETRY_ONLY [on, off]
!>      DEBUG_FULL_KPOINT_SYMMETRY [on, off]
!>      SYMMETRY_BACKEND [K290, SPGLIB]
!>      SYMMETRY_REDUCTION_METHOD [K290, SPGLIB]
!>      VERBOSE          [on, off]
!>      EPS_SYMMETRY     value
!>      PARALLEL_GROUP_SIZE   [-1,0,n]
!>
!> \param section the section to create
!> \author JGH
! **************************************************************************************************
   SUBROUTINE create_kpoints_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="KPOINTS", &
                          description="Controls Brillouin-zone sampling with k-points.", &
                          n_keywords=1, n_subsections=0, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="SCHEME", &
                          description="K-point generation scheme. Available options are:"//newline// &
                          "- `NONE`"//newline// &
                          "- `GAMMA`"//newline// &
                          "- `MONKHORST-PACK`"//newline// &
                          "- `MACDONALD`"//newline// &
                          "- `GENERAL`"//newline// &
                          newline// &
                          "For `MONKHORST-PACK` the number of k points in all 3 dimensions has to"// &
                          " be supplied along with the keyword. For `MACDONALD` also the list of shifts."// &
                          " E.g. `MONKHORST-PACK 12 12 8`, `MACDONALD 4 4 4 0.25 0.25 0.25`."// &
                          " `GENERAL` uses explicitly listed k-points. If symmetry reduction is requested,"// &
                          " the explicit set must be equally weighted and closed under the selected operations.", &
                          usage="SCHEME {KPMETHOD} {integer} {integer} ..", &
                          citations=[Monkhorst1976, MacDonald1978], &
                          n_var=-1, type_of_var=char_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="GAMMA_CENTERED", &
                          description="Generate a gamma-centered variant of the "// &
                          "Monkhorst-Pack or MacDonald mesh. This shifts the original mesh so "// &
                          "it can include the Gamma point, and makes sense only when an "// &
                          "even number of subdivisions is used. For MacDonald meshes, the "// &
                          "explicit shift is applied after the gamma-centering shift.", &
                          usage="GAMMA_CENTERED <LOGICAL>", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="KPOINT", &
                          description="Specify kpoint coordinates and weight. ", &
                          usage="KPOINT x  y  z  w", repeats=.TRUE., &
                          n_var=4, type_of_var=real_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="UNITS", &
                          description="Special k-points are defined either in units"// &
                          " of reciprocal lattice vectors or in Cartesian coordinates in units of 2Pi/len."// &
                          " B_VECTOR: in multiples of the reciprocal lattice vectors (b)."// &
                          " CART_ANGSTROM: In units of 2*Pi/Angstrom."// &
                          " CART_BOHR: In units of 2*Pi/Bohr.", &
                          usage="UNITS <value>", type_of_var=char_t, default_c_val="B_VECTOR")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SYMMETRY", &
                          description="Use symmetry to reduce the number of kpoints.", &
                          usage="SYMMETRY <LOGICAL>", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="FULL_GRID", &
                          description="Use the full, non-symmetry-reduced k-point grid.", &
                          usage="FULL_GRID <LOGICAL>", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RSKP_TRANSFORM", &
                          description="Select the backend for bulk real-space/k-point transforms, including RI-RS GW. "// &
                          "GEMM contracts captured image panels with Bloch phases in k-point batches. "// &
                          "FFT uses supported regular grids; forward transforms also accept subsets. "// &
                          "Inverse FFT accepts weighted regular-grid subsets "// &
                          "without spatial rotations. Explicit single-point and property Fourier calls "// &
                          "are independent of this setting. Unsupported forced FFT configurations abort.", &
                          usage="RSKP_TRANSFORM GEMM", type_of_var=enum_t, &
                          enum_c_vals=s2a("GEMM", "FFT"), &
                          enum_i_vals=[rskp_backend_gemm, rskp_backend_fft], &
                          enum_desc=s2a("Use sparse phase GEMMs.", "Use regular-grid lattice FFTs."), &
                          default_i_val=rskp_backend_gemm)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="INVERSION_SYMMETRY_ONLY", &
                          description="Restrict k-point reduction to k-space inversion "// &
                          "(time-reversal) symmetry.", &
                          usage="INVERSION_SYMMETRY_ONLY <LOGICAL>", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="DEBUG_FULL_KPOINT_SYMMETRY", &
                          description="Use full atomic k-point symmetry also for DEBUG finite-difference "// &
                          "points. This is enabled by default so analytical and finite-difference "// &
                          "evaluations use the symmetry of their current geometry. Disable it to restrict "// &
                          "DEBUG finite-difference energies to inversion/time-reversal symmetry.", &
                          usage="DEBUG_FULL_KPOINT_SYMMETRY <LOGICAL>", &
                          default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SYMMETRY_BACKEND", &
                          description="Select the backend used to provide and apply atomic "// &
                          "k-point symmetry operations. K290 is the established default. "// &
                          "SPGLIB uses the symmetry operations returned by SPGLIB, including "// &
                          "their fractional translations. This applies to Monkhorst-Pack, MacDonald, and "// &
                          "closed GENERAL k-point sets. If "// &
                          "SYMMETRY_REDUCTION_METHOD is not specified, it follows the selected backend.", &
                          usage="SYMMETRY_BACKEND K290", type_of_var=enum_t, &
                          enum_c_vals=s2a("K290", "SPGLIB"), &
                          enum_i_vals=[use_k290_kpoint_backend, use_spglib_kpoint_backend], &
                          enum_desc=s2a("Use the existing K290 k-point symmetry backend.", &
                                        "Use SPGLIB symmetry operations as k-point symmetry backend."), &
                          default_i_val=use_k290_kpoint_backend)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SYMMETRY_REDUCTION_METHOD", &
                          description="Select the method used to reduce Monkhorst-Pack and MacDonald "// &
                          "k-point meshes when atomic symmetry is enabled. K290 is the established "// &
                          "default. SPGLIB uses the symmetry operations returned by SPGLIB for the "// &
                          "k-point reduction. GENERAL k-point lists can be reduced when the explicit set is "// &
                          "equally weighted and closed under the selected operations. With "// &
                          "SYMMETRY_BACKEND K290 this can be used as a comparison mode using K290 "// &
                          "operations for SPGLIB-generated mappings.", &
                          usage="SYMMETRY_REDUCTION_METHOD K290", type_of_var=enum_t, &
                          enum_c_vals=s2a("K290", "SPGLIB"), &
                          enum_i_vals=[use_k290_kpoint_symmetry, use_spglib_kpoint_symmetry], &
                          enum_desc=s2a("Use the existing K290 k-point symmetry reduction method.", &
                                        "Use SPGLIB symmetry operations for k-point reduction."), &
                          default_i_val=use_k290_kpoint_symmetry)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="VERBOSE", &
                          description="Verbose output information.", &
                          usage="VERBOSE <LOGICAL>", &
                          default_l_val=.FALSE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="EPS_SYMMETRY", variants=["EPS_GEO"], &
                          description="Accuracy in k-point symmetry determination."//newline// &
                          "K290 applies this value in lattice and fractional-coordinate checks. "// &
                          "SPGLIB uses a Cartesian distance tolerance in bohr. The same numerical "// &
                          "value is therefore not an equivalent geometric tolerance for both backends."//newline// &
                          "EPS_GEO is accepted as an alias.", &
                          usage="EPS_SYMMETRY <real>", &
                          default_r_val=1.0e-6_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="PARALLEL_GROUP_SIZE", &
                          description="Number of MPI processes to be used for a single k-point."// &
                          " This number must divide the total number of processes."// &
                          " The number of groups must not exceed the number of kpoints."// &
                          " Kpoints are distributed as evenly as possible among the groups."// &
                          " Value=-1 (smallest possible number of processes per group, satisfying the constraints)."// &
                          " Value=0 (all processes)."// &
                          " Value=n (exactly n processes).", &
                          usage="PARALLEL_GROUP_SIZE <integer>", &
                          default_i_val=-1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="WAVEFUNCTIONS", &
                          description="Select whether real or complex wavefunctions should be used "// &
                          "when allowed by the k-point set. REAL wavefunctions can only represent "// &
                          "Gamma or special k-points and symmetry operations with real Bloch phases. "// &
                          "Use COMPLEX for general atomic k-point symmetries with nontrivial phases.", &
                          usage="WAVEFUNCTIONS REAL", &
                          default_i_val=use_complex_wfn, &
                          enum_c_vals=s2a("REAL", "COMPLEX"), &
                          enum_desc=s2a("Use real wavefunctions (if possible by kpoints specified).", &
                                        "Use complex wavefunctions (default)."), &
                          enum_i_vals=[use_real_wfn, use_complex_wfn])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_kpoints_section

! **************************************************************************************************
!> \brief ...
!> \param section ...
!> \param section_name ...
!> \author JGH
! **************************************************************************************************
   SUBROUTINE create_kpoint_set_section(section, section_name)
      TYPE(section_type), POINTER                        :: section
      CHARACTER(LEN=*), OPTIONAL                         :: section_name

      CHARACTER(LEN=default_path_length)                 :: my_section_name
      TYPE(keyword_type), POINTER                        :: keyword

      IF (PRESENT(section_name)) THEN
         my_section_name = section_name
      ELSE
         my_section_name = "KPOINT_SET"
      END IF

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name=my_section_name, &
                          description="Specifies a k-point line to be calculated.", &
                          n_keywords=0, n_subsections=0, repeats=.TRUE.)
      ! keywords
      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="SPECIAL_POINT", &
                          description="Name and coordinates of a special k-point", &
                          usage="SPECIAL_POINT GAMMA 0.0 0.0 0.0", n_var=-1, type_of_var=char_t, repeats=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      !
      CALL keyword_create(keyword, __LOCATION__, name="NPOINTS", &
                          description="Number of k-points along the line.", &
                          default_i_val=0)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      !
      CALL keyword_create(keyword, __LOCATION__, name="UNITS", &
                          description="Special k-points are defined either in units"// &
                          " of reciprocal lattice vectors or in Cartesian coordinates in units of 2Pi/len."// &
                          " B_VECTOR: in multiples of the reciprocal lattice vectors (b)."// &
                          " CART_ANGSTROM: In units of 2*Pi/Angstrom."// &
                          " CART_BOHR: In units of 2*Pi/Bohr.", &
                          usage="UNITS <value>", type_of_var=char_t, default_c_val="B_VECTOR")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_kpoint_set_section

! **************************************************************************************************
!> \brief Unfolding subsection of &BAND_STRUCTURE: projection of supercell bands onto a
!>        primitive-cell k-path (Quan et al., PRB 113, 085112 (2026))
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_unfolding_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="UNFOLDING", &
                          description="Unfold the supercell band structure onto a primitive"// &
                          " cell. When this section is enabled, SPECIAL_POINTs give"// &
                          " primitive-cell k coordinates. CP2K diagonalizes the unique folded"// &
                          " supercell K-points and writes the total spectral weight in column 4"// &
                          " of the band structure file (followed by per-group weights when"// &
                          " multiple ATOMS groups are defined).", &
                          n_keywords=0, n_subsections=0, repeats=.FALSE., &
                          citations=[Quan2026])
      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="TRANSFORMATION_MATRIX", &
                          description="Integer $3 \times 3$ matrix $\mathbf{M}$ relating the"// &
                          " supercell vectors $\mathbf{A}_1, \mathbf{A}_2, \mathbf{A}_3$ in"// &
                          " [CELL](#CP2K_INPUT.FORCE_EVAL.SUBSYS.CELL) (after"// &
                          " MULTIPLE_UNIT_CELL, if any) to the target primitive-cell vectors"// &
                          " $\mathbf{a}_1, \mathbf{a}_2, \mathbf{a}_3$:"// &
                          " $[\mathbf{A}_1\ \mathbf{A}_2\ \mathbf{A}_3] ="// &
                          " [\mathbf{a}_1\ \mathbf{a}_2\ \mathbf{a}_3]\,\mathbf{M}$, so"// &
                          " column $j$ of $\mathbf{M}$ gives the expansion coefficients"// &
                          " $\mathbf{A}_j = \sum_{i=1}^{3} M_{ij}\mathbf{a}_i$. Give the nine"// &
                          " entries row by row."//newline//newline// &
                          "Example: a hexagonal primitive cell"// &
                          " ($\gamma = 120^\circ$) and its orthorhombic supercell"// &
                          " $\mathbf{A}_1 = \mathbf{a}_1$,"// &
                          " $\mathbf{A}_2 = \mathbf{a}_1 + 2\mathbf{a}_2$,"// &
                          " $\mathbf{A}_3 = \mathbf{a}_3$ give"// &
                          " $\mathbf{M} = \begin{bmatrix} 1 & 1 & 0 \\ 0 & 2 & 0"// &
                          " \\ 0 & 0 & 1 \end{bmatrix}$ ($m = |\det\mathbf{M}| = 2$), entered"// &
                          " as `1 1 0 0 2 0 0 0 1`. This column-vector convention matches"// &
                          " VESTA and Phonopy, and is the transpose of row-vector conventions"// &
                          " such as ASE and pymatgen. To verify $\mathbf{M}$, compare the"// &
                          " primitive cell vectors printed in the `UNFOLD_BAND|` summary with"// &
                          " the intended primitive cell; for a defect-free supercell the"// &
                          " number of incomplete sets must be zero.", &
                          usage="TRANSFORMATION_MATRIX 1 1 0 0 2 0 0 0 1", &
                          type_of_var=integer_t, n_var=9, &
                          default_i_vals=[1, 0, 0, 0, 1, 0, 0, 0, 1])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="ATOMS", &
                          description="Select which supercell atoms are unfolded. Repeat the"// &
                          " keyword to define disjoint atom groups; equivalent primitive-cell"// &
                          " sites (see SYMM_TOL) are identified independently within each"// &
                          " group."//newline//newline// &
                          "- Absent: all atoms are unfolded together as a single group."//newline// &
                          "- Given once: only the listed atoms are unfolded; unlisted atoms"// &
                          " are excluded from the weights (e.g., a film on an incommensurate"// &
                          " substrate)."//newline// &
                          "- Given $G \ge 2$ times: each group is unfolded independently."// &
                          " Column 4 holds the combined weight and columns 5 to $4+G$ hold"// &
                          " the per-group weights (e.g., layer-resolved weights in a"// &
                          " heterostructure). Atoms not listed in any group are excluded."// &
                          " With $\mathbf{M} = \mathbf{I}$ this reduces to Loewdin-projected"// &
                          " (fat) bands per group.", &
                          usage="ATOMS 1..24", n_var=-1, type_of_var=integer_t, repeats=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="SYMM_TOL", &
                          description="Cartesian tolerance used to identify equivalent sites:"// &
                          " sets of supercell atoms that are images of the same"// &
                          " primitive-cell site under primitive lattice translations. Atoms"// &
                          " are matched by element (with GHOST kinds treated as their base"// &
                          " element), and equivalent atoms must share the same basis set. In"// &
                          " an ideal supercell each set contains $m = |\det\mathbf{M}|$ atoms;"// &
                          " a vacancy leaves an incomplete set with fewer members. The"// &
                          " tolerance must be positive and smaller than half the smallest"// &
                          " primitive-cell plane distance (checked at runtime), with a"// &
                          " $0.5\,\mathrm{\AA}$ default suited to typical thermal"// &
                          " displacements. Check the `UNFOLD_BAND|` summary in the output: if"// &
                          " large relaxations split equivalent atoms into unexpected"// &
                          " incomplete sets (leaving uncancelled folded bands), increase"// &
                          " SYMM_TOL; if nearby inequivalent sites trigger an"// &
                          " assignment-conflict or ambiguity abort, decrease SYMM_TOL or"// &
                          " separate them with ATOMS.", &
                          usage="SYMM_TOL 0.5", unit_str="angstrom", &
                          default_r_val=cp_unit_to_cp2k(0.5_dp, "angstrom"))
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_unfolding_section

! **************************************************************************************************
!> \brief Effective mass subsection of &BAND_STRUCTURE: analytical band velocities and
!>        effective mass tensors from k-derivatives of the converged Hamiltonian
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_effective_mass_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="EFFECTIVE_MASS", &
                          description="Analytical band velocities and effective-mass tensors"// &
                          " from first and second Cartesian k-derivatives of the converged"// &
                          " real-space H and S matrices in the full overlap metric."// &
                          " Supports GPW/GAPW/GAPW_XC (Gamma or k-point SCF), plus k-point"// &
                          " DFT+U (Mulliken and analytical Lowdin S^(1/2) derivatives),"// &
                          " k-point RI-HFX/ADMM (purification NONE/NONE_DM), and k-point"// &
                          " DFTB/xTB. The full AO spectrum is diagonalized (no ADDED_MOS"// &
                          " needed). Degenerate bands within EPS_DEGENERACY use a"// &
                          " Luttinger-Kohn k.p subspace reduction along canonical directions.", &
                          n_keywords=0, n_subsections=0, repeats=.FALSE., &
                          citations=[LuttingerKohn1955])
      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="AUTO_EXTREMA", &
                          description="Locate VBM and CBM candidates across the SCF k-points"// &
                          " and EXTREMA_SEARCH_MESH, then evaluate their velocities and"// &
                          " effective masses (in addition to any explicit KPOINTs).", &
                          default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="REFINE_EXTREMA", &
                          description="Polish AUTO_EXTREMA VBM/CBM seeds off the mesh using"// &
                          " damped spectral Newton steps until band velocity vanishes;"// &
                          " explicit KPOINTs are never moved.", &
                          default_l_val=.TRUE., lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="EXTREMA_SEARCH_MESH", &
                          description="Uniform fractional k-mesh (time-reversal partners"// &
                          " skipped) seeding AUTO_EXTREMA VBM/CBM candidates. Set 1 1 1"// &
                          " to seed from the SCF k-points only.", &
                          usage="EXTREMA_SEARCH_MESH 4 4 4", n_var=3, type_of_var=integer_t, &
                          repeats=.FALSE., default_i_vals=[4, 4, 4])
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="KPOINT", &
                          description="Explicit k-point coordinates (repeatable) in UNITS.", &
                          usage="KPOINT 0.0 0.0 0.0", n_var=3, type_of_var=real_t, &
                          repeats=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="UNITS", &
                          description="Coordinate units for KPOINT: B_VECTOR (fractional"// &
                          " reciprocal lattice units), CART_BOHR (1/Bohr), or CART_ANGSTROM (1/Angstrom).", &
                          usage="UNITS B_VECTOR", type_of_var=char_t, default_c_val="B_VECTOR")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="BAND_INDICES", &
                          description="1-based AO band indices evaluated at each explicit"// &
                          " KPOINT; defaults to bands within ENERGY_WINDOW around VBM/CBM.", &
                          usage="BAND_INDICES 4 5", n_var=-1, type_of_var=integer_t, &
                          repeats=.FALSE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="ENERGY_WINDOW", &
                          description="Half-width around VBM/CBM selecting bands at explicit"// &
                          " KPOINTs when BAND_INDICES is omitted (0.0 selects VBM/CBM only).", &
                          usage="ENERGY_WINDOW 0.5", unit_str="hartree", default_r_val=0.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)
      CALL keyword_create(keyword, __LOCATION__, name="EPS_DEGENERACY", &
                          description="Adjacent-gap threshold grouping eigenvalues into one"// &
                          " degenerate Luttinger-Kohn subspace.", &
                          usage="EPS_DEGENERACY 1.0E-5", unit_str="hartree", default_r_val=1.0E-5_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_effective_mass_section

END MODULE input_cp2k_kpoints
