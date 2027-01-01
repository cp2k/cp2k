!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Input of the real-space resolution of the identity (RI-RS), shared by GW in
!>        PROPERTIES%BANDSTRUCTURE%GW, RPA in DFT%XC%WF_CORRELATION%RI_RS_RPA and DFT%XC%HF
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE input_cp2k_ri_rs
!&<
   USE bibliography,                    ONLY: Duchemin2019,&
                                              Duchemin2021,&
                                              Kaltak2020,&
                                              Tyagi2026b
   USE cp_units,                        ONLY: cp_unit_to_cp2k
   USE input_constants,                 ONLY: ri_rs_d_lP_analytic,&
                                              ri_rs_d_lP_auto,&
                                              ri_rs_d_lP_numeric
   USE input_keyword_types,             ONLY: keyword_create,&
                                              keyword_release,&
                                              keyword_type
   USE input_section_types,             ONLY: section_add_keyword,&
                                              section_add_subsection,&
                                              section_create,&
                                              section_release,&
                                              section_type
   USE input_val_types,                 ONLY: real_t
   USE kinds,                           ONLY: dp
   USE string_utilities,                ONLY: s2a
!&>
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'input_cp2k_ri_rs'

   ! MAX_CHANGE_DENSITY_MATRIX: largest measured changes were below 0.02 for hybrid functional calculations that
   ! start from PBE orbitals, and 0.27 to 4.6 after SCF_GUESS ATOMIC
   REAL(KIND=dp), PARAMETER, PRIVATE :: max_change_density_matrix_default = 0.1_dp

   PUBLIC :: add_eps_filter_keyword, &
             add_frozen_core_keywords, &
             add_minimax_keywords, &
             add_restart_file_name_keyword, &
             add_ri_keywords, &
             create_ri_rs_rpa_section, &
             create_ri_rs_section

CONTAINS

! **************************************************************************************************
!> \brief Adds the keywords of the frozen core of all-electron calculations
!> \param section GW or RI_RS_RPA input section
! **************************************************************************************************
   SUBROUTINE add_frozen_core_keywords(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="FROZEN_CORE_BELOW_VBM", &
                          description="Energy that defines the core bands in all-electron "// &
                          "RI-RS GW and RPA with k-points: every occupied band more than "// &
                          "this energy below the valence band maximum (the Fermi level with "// &
                          "SCF%SMEAR) at every k-point is a core band. Core bands are left out "// &
                          "of the polarizability and the correlation self-energy and enter "// &
                          "only the exchange self-energy and the exact-exchange energy. The AO "// &
                          "basis is split into core and valence functions "// &
                          "(SEPARATE_CORE_VALENCE_BASIS); the core functions never enter the "// &
                          "RI-RS grid, and the exchange terms with a core function are "// &
                          "computed with compensation Gaussians and atom-centred grids. Without "// &
                          "core functions every AO function stays on the RI-RS grid. The default "// &
                          "-1 switches the frozen core off.", &
                          usage="FROZEN_CORE_BELOW_VBM [eV] 300", &
                          default_r_val=cp_unit_to_cp2k(value=-1.0_dp, unit_str="eV"), &
                          type_of_var=real_t, unit_str="eV")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="SEPARATE_CORE_VALENCE_BASIS", &
                          description="Gaussian exponent in bohr^-2 that splits the AO basis "// &
                          "into core functions (all exponents of a contracted "// &
                          "function above this value) and valence functions (all "// &
                          "exponents at or below it). All-electron GW and RPA with "// &
                          "FROZEN_CORE_BELOW_VBM need this split, because the "// &
                          "real-space grid of RI-RS can only represent the "// &
                          "valence functions. Give one value for all angular "// &
                          "momenta or one value per angular momentum l = 0, 1, 2, "// &
                          "...; the last value holds for all higher l. A "// &
                          "contracted function with exponents on both sides stops "// &
                          "the calculation. A value above the largest AO exponent keeps every "// &
                          "function on the RI-RS grid.", &
                          usage="SEPARATE_CORE_VALENCE_BASIS 30.0", &
                          n_var=-1, default_r_vals=[10.0_dp], type_of_var=real_t)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE add_frozen_core_keywords

! **************************************************************************************************
!> \brief Adds the keywords of the minimax imaginary-time and imaginary-frequency grids
!> \param section GW or RI_RS_RPA input section
! **************************************************************************************************
   SUBROUTINE add_minimax_keywords(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="NUM_TIME_FREQ_POINTS", &
                          description="Number of discrete points for the imaginary-time "// &
                          "grid and the imaginary-frequency grid. The more points, the more "// &
                          "precise is the calculation. Typically, 10 points are good "// &
                          "for 0.1 eV precision of band structures and molecular energy "// &
                          "levels, 20 points for 0.03 eV precision, "// &
                          "and 30 points for 0.01 eV precision, see Table I in "// &
                          "\[Wilhelm2021\]. The computation time of RPA and GW "// &
                          "increases linearly with `NUM_TIME_FREQ_POINTS`.", &
                          usage="NUM_TIME_FREQ_POINTS 30", &
                          default_i_val=30)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="REGULARIZATION_MINIMAX", &
                          description="Parameter to regularize the Fourier transformation with minimax grids. "// &
                          "In case the parameter 0.0 is chosen, no regularization is performed.", &
                          usage="REGULARIZATION_MINIMAX 1.0E-4", &
                          default_r_val=-1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE add_minimax_keywords

! **************************************************************************************************
!> \brief Adds the keyword EPS_FILTER, the threshold of sparse matrix operations
!> \param section GW or RI_RS_RPA input section
! **************************************************************************************************
   SUBROUTINE add_eps_filter_keyword(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="EPS_FILTER", &
                          description="Threshold for sparse operations on spatially local "// &
                          "matrices, including DBCSR matrix multiplication. EPS_FILTER "// &
                          "usually controls the accuracy and runtime of low-scaling RPA and GW: "// &
                          "a smaller value increases numerical precision and computational "// &
                          "cost. In DFT%XC%HF%RI_RS it sets the accuracy of the forces and the "// &
                          "stress: for Si with the 3x3x3 k mesh, the stress agrees with "// &
                          "finite differences of the energy to 0.1 bar with 1.0E-8 and to "// &
                          "30 bar with 1.0E-4.", &
                          usage="EPS_FILTER 1.0E-6", &
                          default_r_val=1.0E-8_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE add_eps_filter_keyword

! **************************************************************************************************
!> \brief Adds the keyword RESTART_FILE_NAME of the RI-RS grid and the AUTO_RI basis of the first
!>        geometry of a run
!> \param section RI_RS_RPA or DFT%XC%HF%RI_RS input section
!> \param method RI_RS_RPA or HF_RI_RS, part of the name of the restart file
! **************************************************************************************************
   SUBROUTINE add_restart_file_name_keyword(section, method)
      TYPE(section_type), POINTER                        :: section
      CHARACTER(LEN=*), INTENT(IN)                       :: method

      TYPE(keyword_type), POINTER                        :: keyword

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="RESTART_FILE_NAME", &
                          description="Name of a restart file with the RI-RS grid and the "// &
                          "AUTO_RI basis of the first geometry of an earlier run. One uses "// &
                          "it so that a restarted geometry optimization, cell optimization "// &
                          "or molecular dynamics run, or all points of an equation of state, "// &
                          "use the same grid and RI basis: their energies then lie on one "// &
                          "energy surface, to which the forces and the stress belong. A run "// &
                          "that reads the file skips the grid optimization and the AUTO_RI "// &
                          "selection and treats its first geometry as a later geometry of "// &
                          "the run that wrote the file. A run without RESTART_FILE_NAME "// &
                          "writes the file <PROJECT>-"//method//".restart at its first "// &
                          "geometry; a Hartree-Fock run writes it again when AUTO_RI optimizes the RI "// &
                          "basis a second time. The file holds the RI-RS grid points relative to their "// &
                          "atoms and as fractional coordinates, the way the integrals "// &
                          "$d_{\ell P}$ are computed (D_LP_COMPUTATION) and the AUTO_RI "// &
                          "contraction of the RI basis. It has to come from the same atoms "// &
                          "in the same order with the same basis sets, AUTO_RI settings and "// &
                          "RI_CUTOFF_ATTENUATION. In "// &
                          "Hartree-Fock calculations, this keyword needs k-points.", &
                          usage="RESTART_FILE_NAME Si-"//method//".restart", default_lc_val="")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE add_restart_file_name_keyword

! **************************************************************************************************
!> \brief Adds the keywords of the resolution of the identity: regularization and RI metric
!> \param section GW or RI_RS_RPA input section
! **************************************************************************************************
   SUBROUTINE add_ri_keywords(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="REGULARIZATION_RI", &
                          description="Regularization applied to the RI fitting matrix "// &
                          "$M_{PQ}$ of RPA, GW and RI-RS Hartree-Fock exchange "// &
                          "(DFT%XC%HF%RI_RS). RI-RS uses the smooth regularized inverse with "// &
                          "the eigenvalues "// &
                          "λ/(λ² + μ²) of M⁻¹, μ = this value times the mean eigenvalue λ of "// &
                          "$M$. A negative value selects the context-dependent default: "// &
                          "1.0E-4 for periodic RI-RS GW with k-points, 1.0E-6 for all other RI-RS "// &
                          "calculations (molecular RI-RS GW, periodic RI-RS RPA, "// &
                          "DFT%XC%HF%RI_RS) and for the periodic large-cell Gamma-point GW, RI-RS "// &
                          "and tensor-based (which uses the same smooth inverse), zero for other "// &
                          "molecules and 1.0E-2 for other periodic systems.", &
                          usage="REGULARIZATION_RI 1.0E-4", &
                          default_r_val=-1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="RI_CUTOFF_ATTENUATION", &
                          description="Positive attenuation omega (in inverse bohr) of the RI "// &
                          "metric erfc(omega*r)/r. The smaller omega, the closer the RI metric "// &
                          "is to the Coulomb interaction and the smaller is the error of the "// &
                          "resolution of the identity, but the more three-center integrals are "// &
                          "needed. A value of zero or below selects the default: "// &
                          "0.2 bohr^-1 for molecules, 0.3 bohr^-1 for RI-RS with k-points "// &
                          "and 0.8 bohr^-1 for periodic calculations at the Gamma point. Not "// &
                          "used by tensor-based GW (no RI_RS) for molecules and with k-points.", &
                          usage="RI_CUTOFF_ATTENUATION 0.3", default_r_val=-1.0_dp, &
                          type_of_var=real_t, unit_str="bohr^-1")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE add_ri_keywords

! **************************************************************************************************
!> \brief Creates the automatic RI basis set optimization section.
!> \param section AUTO_RI input section
! **************************************************************************************************
   SUBROUTINE create_auto_ri_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="AUTO_RI", &
                          description="Optimizes an RI basis for RI-RS RPA and GW, for molecules "// &
                          "and for periodic systems with k-points or at the Gamma point, and for "// &
                          "RI-RS Hartree-Fock exchange (DFT%XC%HF%RI_RS), with pseudopotentials "// &
                          "and with all electrons. The basis is fitted to the products of two "// &
                          "orbitals. Products of two occupied orbitals have the weight 1; products "// &
                          "with one or two empty orbitals have a smaller weight, which decreases "// &
                          "with the kinetic energy of the empty orbitals. RPA and GW use the "// &
                          "orbitals of the converged SCF. DFT%XC%HF%RI_RS uses the orbitals with "// &
                          "which the SCF starts: always start a hybrid functional calculation "// &
                          "from the converged orbitals of a PBE calculation (SCF_GUESS RESTART). "// &
                          "The RI basis then fits well and is optimized only once; after "// &
                          "SCF_GUESS ATOMIC it is optimized again during the SCF "// &
                          "(MAX_CHANGE_DENSITY_MATRIX).", &
                          n_keywords=4, n_subsections=0, repeats=.FALSE.)
      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, name="RI_AO_RATIO", &
                          description="Ratio between the numbers of optimized RI and AO basis "// &
                          "functions. For example, RI_AO_RATIO 3 requires an RI basis with "// &
                          "three times as many functions as the AO basis. Compare values such "// &
                          "as 1, 1.5, 2, 3 and 4 until the RPA or GW energies, or with "// &
                          "DFT%XC%HF%RI_RS the band gaps and lattice constants, are converged. "// &
                          "Larger values increase time and memory, but also increase the "// &
                          "numerical accuracy. With SEPARATE_CORE_VALENCE_BASIS, only the "// &
                          "valence functions of the AO basis count, because products with core "// &
                          "functions do not need the RI basis.", &
                          default_r_val=3.0_dp, usage="RI_AO_RATIO 3")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="LMAX", &
                          description="Largest angular momentum l of the Gaussian functions from "// &
                          "which AUTO_RI selects the RI basis. The default -1 takes, for every "// &
                          "element, the largest l of its AO basis plus 2 (l = 6 if f orbitals are occupied), "// &
                          "but at most the largest l that libint was compiled with; CP2K prints "// &
                          "a warning when libint limits it. A fixed value (e.g. LMAX 5) sets the "// &
                          "same largest l for all elements and gives the same results on all "// &
                          "CP2K installations, also when their libint has a different largest l; "// &
                          "CP2K stops if the value is larger than the largest l of libint. If a "// &
                          "Hartree-Fock SCF with AUTO_RI comes before GW or RPA, all of them "// &
                          "select from the functions of the Hartree-Fock section.", &
                          default_i_val=-1, usage="LMAX 5")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_ATOMS_OPTIMIZATION", &
                          description="Largest number of atoms whose orbitals are used to optimize the "// &
                          "RI functions of one atom, this atom included. With 1, the RI functions "// &
                          "are optimized for the orbitals of the atom alone, which is fast. With "// &
                          "more atoms, also the orbitals of the nearest neighbors are used, which "// &
                          "is in most cases more accurate, but takes more time; neighbors at the "// &
                          "same distance are taken all together or not at all, also those in "// &
                          "other cells, and atoms farther away than 1.4 times the distance to the "// &
                          "nearest neighbor are never used. All RI functions stay centered on their atom. The default "// &
                          "-1 takes the atom alone up to RI_AO_RATIO 3.1, and the atom with its "// &
                          "nearest neighbors for larger values of RI_AO_RATIO. If the RI basis is "// &
                          "read from RESTART_FILE_NAME, the keyword has no effect.", &
                          default_i_val=-1, usage="MAX_ATOMS_OPTIMIZATION 1")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="MAX_CHANGE_DENSITY_MATRIX", &
                          description="Only for DFT%XC%HF%RI_RS: the RI basis is optimized once more "// &
                          "if the density matrix of an atom changes by more than this value during "// &
                          "the SCF of the first geometry. The value is approximately the number of electrons of "// &
                          "the atom that have moved to other orbitals. With the default value, an "// &
                          "SCF that starts from converged PBE orbitals normally keeps its first RI "// &
                          "basis. The new optimization takes time, because the RI-RS grid and the "// &
                          "fit coefficients have to be computed again. With a very large value, the RI basis is "// &
                          "never optimized again.", &
                          default_r_val=max_change_density_matrix_default, usage="MAX_CHANGE_DENSITY_MATRIX 0.5")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_auto_ri_section

! **************************************************************************************************
!> \brief creates the input section collecting all parameters of the real-space resolution of
!>        the identity (RI-RS) used in RPA, GW and Hartree-Fock exchange
!> \param section section to create
! **************************************************************************************************
   SUBROUTINE create_ri_rs_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="RI_RS", &
                          description="Real-Space Resolution of Identity (RI-RS) method. This "// &
                          "approximation replaces the conventional 3-center RI integrals "// &
                          "$(\mu\nu|P)$ by a factorized representation on an atom-centered "// &
                          "real-space grid with points $\mathbf{r}_\ell$: "// &
                          "$(\mu\nu|P) \approx \sum_\ell \varphi_\mu(\mathbf{r}_\ell) "// &
                          "\varphi_\nu(\mathbf{r}_\ell) Z_{\ell P}$. "// &
                          "The coefficients $Z_{\ell P}$ combine the numerical integration "// &
                          "weights and the Coulomb potential of the auxiliary basis function "// &
                          "$P$ evaluated at grid point $\mathbf{r}_\ell$. To reduce the "// &
                          "computational cost, only grid points within the sphere $B^P$ around "// &
                          "atom $P$ are included, i.e. the points with "// &
                          "$|\mathbf{r}_\ell - \mathbf{R}_P| < R_c + r_P$. "// &
                          "Here, $r_P$ is the effective radius of the most diffuse RI "// &
                          "auxiliary Gaussian on atom $P$, at which the basis function "// &
                          "magnitude falls below a threshold $\delta$ "// &
                          "(currently controlled through EPS_FILTER). "// &
                          "This locality approximation yields a sparse representation of the "// &
                          "3-center integrals and enables reduced computational cost. "// &
                          "See details in \[Duchemin2019\]. "// &
                          "In DFT%XC%HF this section selects RI-RS Hartree-Fock exchange. "// &
                          "With DFT%KPOINTS it requires POTENTIAL_TYPE COULOMB, SHORTRANGE or "// &
                          "MIX_CL, AUTO_RI and a regular mesh, including SCHEME GAMMA or "// &
                          "MONKHORST-PACK 1 1 1. For slabs (PERIODIC XY, XZ or YZ), use a single "// &
                          "unshifted point along the nonperiodic direction. Analytic stress is "// &
                          "available in the periodic plane. Without DFT%KPOINTS it runs for "// &
                          "molecules and at the Gamma point of periodic cells.", &
                          citations=[Duchemin2019, Duchemin2021, Tyagi2026b], &
                          n_keywords=12, n_subsections=2, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, &
                          name="_SECTION_PARAMETERS_", &
                          description="Enables RI-RS for GW or Hartree-Fock exchange. "// &
                          "The linearized RT-BSE with KERNEL_RI DEFAULT follows the GW setting. "// &
                          "RI_RS_RPA always uses RI-RS and reads its settings here.", &
                          usage="&RI_RS .TRUE.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="TIKHONOV", &
                          description="Regularization parameter $\alpha$ used to stabilize "// &
                          "the inversion of the grid-overlap matrix "// &
                          "$D$ in the RI-RS method. "// &
                          "See Equation (9) in \[Duchemin2019\]. A negative value selects "// &
                          "the context-dependent default: 1.0E-6 for RI-RS RPA, GW and "// &
                          "DFT%XC%HF%RI_RS with k-points and 1.0E-8 otherwise.", &
                          usage="TIKHONOV 1.0E-8", &
                          default_r_val=-1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="GRID_SELECT", &
                          description="Selection of the atom-centered grid type used "// &
                          "in RI-RS optimized by Duchemin and Blase. "// &
                          "(1) def2-TZVPP: Available for elements up to the fourth row "// &
                          "of the periodic table (see \[Duchemin2021\]). "// &
                          "(2) cc-pVTZ: Available for H, C, N, and O atoms "// &
                          "(see \[Duchemin2019\]). "// &
                          "(3) User-provided grids: per-element grid files supplied by the "// &
                          "user, read as ri_rs_grid/<Element><suffix> in the same format as "// &
                          "the built-in sets, with the suffix _rirs.ion. "// &
                          "GRID_SELECT has no effect with a GRID_OPTIMIZATION section, "// &
                          "which builds the grid itself.", &
                          usage="GRID_SELECT 1", &
                          default_i_val=1)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="D_LP_COMPUTATION", &
                          description="Computation of "// &
                          "$d_{\ell P} = \sum_{\mu\nu} \varphi_\mu(\mathbf{r}_\ell) "// &
                          "\varphi_\nu(\mathbf{r}_\ell) (\mu\nu|P)$ in periodic RI-RS with "// &
                          "k-point sampling.", &
                          usage="D_LP_COMPUTATION AUTO", &
                          enum_c_vals=s2a("AUTO", "ANALYTIC", "NUMERIC"), &
                          enum_i_vals=[ri_rs_d_lP_auto, ri_rs_d_lP_analytic, ri_rs_d_lP_numeric], &
                          enum_desc=s2a("Uses the faster method estimated to fit in memory. "// &
                                        "If neither fits, uses the one with the lower estimated peak. "// &
                                        "If available memory is unknown, compares only the estimated times.", &
                                        "Analytic three-center integrals $(\mu\nu|P)$ with "// &
                                        "lattice sums; integrals related by a space-group "// &
                                        "operation are computed once.", &
                                        "Numerical integration on a uniform real-space grid. "// &
                                        "Its forces and stress approach those of ANALYTIC "// &
                                        "when EPS_FILTER is lowered. "// &
                                        "Not feasible for all-electron basis sets."), &
                          default_i_val=ri_rs_d_lP_auto)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CUTOFF_RADIUS_RL_AO", &
                          description="Real-space cutoff radius (in Angstrom) for evaluating "// &
                          "the AO basis functions on the RI-RS grid. The default value -1 takes the "// &
                          "radius from the extent of the most diffuse AO Gaussian on each atom, "// &
                          "which can be too conservative. A smaller radius can save computation "// &
                          "time, but a too small radius leads to unconverged results.", &
                          usage="CUTOFF_RADIUS_RL_AO 8.0", &
                          default_r_val=cp_unit_to_cp2k(value=-1.0_dp, unit_str="angstrom"), &
                          type_of_var=real_t, unit_str="angstrom")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create(keyword, __LOCATION__, name="CUTOFF_RADIUS_RL_W", &
                          description="Real-space cutoff radius (in Angstrom) of the point-wise "// &
                          "products in the RI-RS GW polarizability chi(r,r') = G(r,r') G(r',r) and "// &
                          "self-energy Sigma(r,r') = G(r,r') W(r,r'): only pairs of grid blocks whose "// &
                          "centres are closer than this radius enter. The Green's function G(r,r') "// &
                          "decays to zero when r and r' are far apart, so the products are only "// &
                          "needed for |r-r'| below this radius, which saves computation time. "// &
                          "This helps only for very large systems and requires knowing the distance "// &
                          "beyond which G(r,r') is zero. Expert keyword: keep the default -1 "// &
                          "(no cutoff) without such knowledge of the system. GW only: "// &
                          "RI_RS_RPA requires -1 and DFT%XC%HF%RI_RS aborts if "// &
                          "CUTOFF_RADIUS_RL_W is set.", &
                          usage="CUTOFF_RADIUS_RL_W 20.0", &
                          default_r_val=cp_unit_to_cp2k(value=-1.0_dp, unit_str="angstrom"), &
                          type_of_var=real_t, unit_str="angstrom")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      NULLIFY (subsection)
      CALL create_ri_rs_grid_optimization_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

      NULLIFY (subsection)
      CALL create_auto_ri_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_ri_rs_section

! **************************************************************************************************
!> \brief Creates the RI-RS grid optimization section.
!> \param section ...
! **************************************************************************************************
   SUBROUTINE create_ri_rs_grid_optimization_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword

      NULLIFY (keyword)
      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create( &
         section, __LOCATION__, name="GRID_OPTIMIZATION", repeats=.FALSE., &
         description="Optimizes RI-RS grid using small local atomic environments. For every atom "// &
         "in the structure, a cluster is formed from all atoms whose distance from the centre atom "// &
         "is smaller than CUTOFF_ATOMIC_CLUSTER. The grid points are optimized such that the "// &
         "corresponding RI-RS three-centre integrals reproduce the analytic integrals: "// &
         "For a cluster $C_I$, the normalized squared RI-RS error is "// &
         "$E_I = \frac{1}{N_I} \sum_{P \in I} \sum_{\mu\nu \in C_I} \left|(\mu\nu|P) - "// &
         "\sum_{\mathbf{r}_{A\ell} \in C_I} \phi_\mu(\mathbf{r}_{A\ell}) "// &
         "\phi_\nu(\mathbf{r}_{A\ell}) Z_{A\ell P}\right|^2$, where $P$ runs over the RI functions "// &
         "of the centre atom $I$ only. The total objective is "// &
         "the average over all local clusters, $E_\mathrm{loc} = \frac{1}{N_\mathrm{at}} "// &
         "\sum_{I=1}^{N_\mathrm{at}} E_I$. Starting points are generated on radial-Lebedev grids "// &
         "and selected by diagonal Cholesky decomposition in independent atomic clusters. "// &
         "If the selection reaches numerical rank before the requested grid size, unused points "// &
         "in the central atom's Voronoi cell are added by geometric maximin distance. "// &
         "Before Voronoi filtering, the candidate grid contains at least "// &
         "max(30, 2 RS_AO_RATIO) times the number of AO functions. RS_AO_RATIO sets the "// &
         "number of grid points per atom. "// &
         "The optimization adapts the grid to the chemical environment and composition of the "// &
         "structure and can permit substantially smaller grids. Compact grids often work well for "// &
         "small basis sets, but RS_AO_RATIO "// &
         "should be tuned and converged for the chosen basis sets and chemical system.")

      CALL keyword_create( &
         keyword, __LOCATION__, name="RS_AO_RATIO", &
         description="Number of real-space grid points $\mathbf{r}_\ell$ per AO basis function. "// &
         "For every atom A, the number of real-space grid points is $N_\mathbf{r}^A=\alpha\, "// &
         "N_\mathrm{AO}^A$, where $\alpha$ is RS_AO_RATIO and $N_\mathrm{AO}^A$ is the number of "// &
         "AO basis functions of atom A. A negative value is the default and sets $\alpha=7$, except "// &
         "for periodic RPA, GW and DFT%XC%HF%RI_RS with k-points and the augmented MOLOPT "// &
         "basis sets, where $\alpha$ ranges from 7 to 14: the smaller the basis set, the "// &
         "larger $\alpha$. For forces and stress of RI_RS_RPA and DFT%XC%HF%RI_RS, the "// &
         "default is $\alpha=16$.", &
         usage="RS_AO_RATIO 7", default_r_val=-1.0_dp)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="CUTOFF_ATOMIC_CLUSTER", &
         description="Radius of the atom-centred cluster used to optimize the grid points. "// &
         "All atoms within this distance of the centre atom are included. "// &
         "A negative value selects the automatic cluster: the centre atom and its whole first shell "// &
         "of nearest neighbours; further whole shells of equidistant atoms within 1.4 times the "// &
         "nearest-neighbour distance are added in order of distance as long as the cluster has at "// &
         "most 8 atoms, centre atom included. For a centre atom other than hydrogen, the "// &
         "nearest-neighbour distance is measured to the nearest atom other than hydrogen, so that "// &
         "an atom bonded to hydrogen keeps its heavy neighbours in the cluster.", &
         usage="CUTOFF_ATOMIC_CLUSTER -1", type_of_var=real_t, &
         default_r_val=cp_unit_to_cp2k(value=-1.0_dp, unit_str="angstrom"), &
         unit_str="angstrom")
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL keyword_create( &
         keyword, __LOCATION__, name="MAX_ITER", &
         description="Maximum number of objective-and-gradient evaluations in the single "// &
         "cooperative Cartesian grid optimization. The optimization runs until this number; "// &
         "20 evaluations leave G0W0 gaps of hydrogen-terminated Si nanocrystals up to 0.3 eV off; "// &
         "with 200 they agree with a dense reference grid to a few meV.", &
         usage="MAX_ITER 200", default_i_val=200)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

   END SUBROUTINE create_ri_rs_grid_optimization_section

! **************************************************************************************************
!> \brief Creates the RI-RS RPA section: RPA correlation energy and exact exchange of the SCF
!>        orbitals with RI-RS, on the full k-point mesh of DFT%KPOINTS or at the Γ-point
!> \param section RI_RS_RPA input section
! **************************************************************************************************
   SUBROUTINE create_ri_rs_rpa_section(section)
      TYPE(section_type), POINTER                        :: section

      TYPE(keyword_type), POINTER                        :: keyword
      TYPE(section_type), POINTER                        :: subsection

      CPASSERT(.NOT. ASSOCIATED(section))
      CALL section_create(section, __LOCATION__, name="RI_RS_RPA", &
                          description="RPA total energy computed with the real-space "// &
                          "resolution of the identity (RI-RS): $E^\text{RPA} = E^\text{DFT} - "// &
                          "E^\text{xc} + E^\text{EXX} + E_\text{c}^\text{RPA}$. The exact "// &
                          "exchange energy $E^\text{EXX}$ and the RPA correlation energy "// &
                          "$E_\text{c}^\text{RPA}$ are evaluated with the SCF orbitals on the "// &
                          "k-point mesh of DFT%KPOINTS, or without DFT%KPOINTS for molecules and at "// &
                          "the Gamma point of periodic cells (energies only). With "// &
                          "SCF%SMEAR METHOD FERMI_DIRAC (metals), the RPA grand potential at the "// &
                          "electronic temperature of the smearing is computed with the Fermi-Dirac "// &
                          "occupations of all bands (energies only).", &
                          citations=[Duchemin2019, Duchemin2021, Kaltak2020, Tyagi2026b], &
                          n_keywords=10, n_subsections=1, repeats=.FALSE.)

      NULLIFY (keyword)
      CALL keyword_create(keyword, __LOCATION__, &
                          name="_SECTION_PARAMETERS_", &
                          description="Activates the RI-RS RPA calculation.", &
                          default_l_val=.FALSE., &
                          lone_keyword_l_val=.TRUE.)
      CALL section_add_keyword(section, keyword)
      CALL keyword_release(keyword)

      CALL add_minimax_keywords(section)
      CALL add_eps_filter_keyword(section)
      CALL add_ri_keywords(section)

      CALL add_frozen_core_keywords(section)

      CALL add_restart_file_name_keyword(section, "RI_RS_RPA")

      NULLIFY (subsection)
      CALL create_ri_rs_section(subsection)
      CALL section_add_subsection(section, subsection)
      CALL section_release(subsection)

   END SUBROUTINE create_ri_rs_rpa_section

END MODULE input_cp2k_ri_rs
