!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief All-electron exchange of periodic RI-RS GW, RPA and Hartree-Fock with k-points: the terms
!>        of the exchange self-energy Σˣ_n(k), or of the exchange matrix Σˣ_μν(k) of the AO
!>        functions, with a steep (core) AO function.
!>
!>        Every AO function is split exactly, ϕ_μ = v_μ + h_μ, into a diffuse part v_μ, a
!>        weighted least-squares fit of ϕ_μ by all diffuse primitives (exponents up to
!>        SEPARATE_CORE_VALENCE_BASIS) of its set and l, and a steep part h_μ = ϕ_μ - v_μ
!>        (split_ao_functions_into_diffuse_and_steep_parts), so a band is
!>        ψ_n(k) = Σ_μ C_μn(k) (v_μ + h_μ). The functions of this module are these parts: the
!>        diffuse parts ("valence functions") and the steep parts ("steep functions"), each with the
!>        coefficient C_μn(k) of its AO function μ.
!>        The exchange between the valence parts of the bands is computed with RI-RS
!>        (compute_Sigma_x_from_V in GW, exchange_on_grid in Hartree-Fock); every pair density
!>        with a steep function of atom a is split into compensation Gaussians with its multipoles
!>        l <= 3, which interact with the valence pair densities through the RI-RS Coulomb potential
!>        and with each other in reciprocal space, and a remainder treated on a radial grid around
!>        atom a (add_sigma_x_of_steep_functions).
!>        A product h_μ h_ν of two atoms a and b belongs to both: ½ h_μ h_ν is computed around a and
!>        ½ h_μ h_ν around b. Around a, the functions of all other atoms are therefore v_ν + ½ h_ν
!>        (values_of_functions_around_atom). Approximation: the remainders of a and b have
!>        only multipoles above l = 3, and the interaction between them is left out. For N₂ with an
!>        uncontracted basis set, the error of the exchange energy is below 1 meV.
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_steep_exchange
   USE ai_onecenter,                         ONLY: sg_overlap
   USE basis_set_types,                      ONLY: gto_basis_set_type
   USE cell_types,                           ONLY: pbc
   USE cp_array_utils,                       ONLY: cp_2d_r_p_type,&
                                                   cp_3d_c_p_type
   USE gamma,                                ONLY: fgamma_0
   USE gaunt_coefficients,                   ONLY: real_gaunt_coefficients
   USE kinds,                                ONLY: dp,&
                                                   int_8
   USE kpoint_coulomb_2c,                    ONLY: basis_fourier_transforms
   USE kpoint_lattice_fft,                   ONLY: cell_to_k_grid_fft,&
                                                   cell_to_k_grid_prepare,&
                                                   cell_to_k_grid_release,&
                                                   cell_to_k_grid_work_type,&
                                                   k_grid_to_cell_execute,&
                                                   k_grid_to_cell_prepare,&
                                                   k_grid_to_cell_release,&
                                                   k_grid_to_cell_work_type
   USE lebedev,                              ONLY: get_number_of_lebedev_grid,&
                                                   lebedev_grid
   USE mathconstants,                        ONLY: dfac,&
                                                   fourpi,&
                                                   gaussi,&
                                                   pi,&
                                                   twopi,&
                                                   z_mone,&
                                                   z_one,&
                                                   z_zero
   USE mathlib,                              ONLY: diamat_all,&
                                                   gauss_legendre,&
                                                   inv_3x3
   USE message_passing,                      ONLY: mp_para_env_type
   USE orbital_pointers,                     ONLY: init_orbital_pointers
   USE qs_environment_types,                 ONLY: get_qs_env,&
                                                   qs_environment_type
   USE qs_kind_types,                        ONLY: get_qs_kind,&
                                                   qs_kind_type
   USE ri_rs_ao_on_grid,                     ONLY: evaluate_ao_basis_on_grid
   USE ri_rs_kp_X_ll_fft,                    ONLY: ll_images_batch,&
                                                   nearest_cells,&
                                                   prepare_nearest_cell_search
   USE ri_rs_kp_metric_and_coulomb_matrices, ONLY: atom_contractions
   USE ri_rs_kp_orbitals_on_grid,            ONLY: ao_bloch_sums_on_grid,&
                                                   mo_coefficients_of_rank
   USE ri_rs_kp_types,                       ONLY: compensation_coulomb_type,&
                                                   nearest_cell_search_type,&
                                                   one_centre_expansion_type,&
                                                   steep_exchange_type
   USE ri_rs_regularized_metric_inverse,     ONLY: regularized_inverse_eigenvalues,&
                                                   regularized_metric_inverse_adjoint,&
                                                   similarity_transform
   USE spherical_harmonics,                  ONLY: y_lm
   USE util,                                 ONLY: get_limit

!$ USE omp_lib, ONLY: omp_get_max_threads
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_steep_exchange'

   PUBLIC :: add_sigma_x_of_steep_functions, compensation_potential_adjoint, &
             coulomb_of_ri_functions_and_compensation_gaussians, &
             coulomb_potential_at_grid_points, exchange_grid_blocks_and_columns, &
             zero_K_factor_of_second_moment

   ! compensation charges of the pair densities with a steep function: l <= 3, (l, m) per atom
   INTEGER, PARAMETER, PRIVATE                          :: l_max_compensation = 3, &
                                                           n_lm_compensation = (l_max_compensation + 1)**2
   ! rows of a steep function h in the matrices of compensation_compensation_exchange: h and its pairs (c, h)
   INTEGER, PARAMETER, PRIVATE                          :: n_rows_per_h = 1 + n_lm_compensation
   INTEGER, PARAMETER, PRIVATE :: l_of_lm_compensation(n_lm_compensation) = &
                                  [0, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3]
   ! largest l and number of radial points of the one-centre expansion around an atom
   INTEGER, PARAMETER, PRIVATE                          :: l_one_centre = 6, n_radial_one_centre = 150
   ! Limit the number of elements per rank and batch of the one-centre transforms.
   INTEGER, PARAMETER, PRIVATE                          :: bloch_batch_elements = 10000000
   ! exponent of the compensation Gaussians (bohr⁻²)
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: compensation_exponent = 4.0_dp
   ! K = q + G with |K| below this (bohr⁻¹) is the q = 0, G = 0 term, left out of the K sums
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: K_zero_threshold = 1.0E-10_dp
   ! K sums over two compensation Gaussians end at K² = 76 α: exp(-K²/2α) < 1E-16, K^(2l) not counted
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: K2_max_per_exponent_two_gaussians = 76.0_dp
   ! K sums over one compensation Gaussian end at K² = 148 α: exp(-K²/4α) < 1E-16, K^l not counted
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: K2_max_per_exponent_one_gaussian = 148.0_dp
   ! step (bohr⁻¹) of the central differences of the solid harmonics, exact for any step
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: solid_harmonics_step = 1.0_dp
   ! 2 N_i s_i (mesh size N_i, shift s_i) of a Monkhorst-Pack mesh is an integer up to this
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: mesh_shift_tolerance = 1.0E-6_dp
   ! number of points x = cos θ of the integral over erf(ω d)/d, proportional to ω r_max: at equal
   ! radii r the integrand varies over an angle of about 1/(ω r)
   INTEGER, PARAMETER, PRIVATE                          :: n_x_min = 48, n_x_per_width = 12
   ! the Lebedev grid of the atomic grid is exact up to 2 l_max plus this
   INTEGER, PARAMETER, PRIVATE                          :: l_extra_lebedev = 9
   ! exponent η (bohr⁻²) of the Ewald sum of the Madelung constant, which does not depend on η; the
   ! sums end where erfc(√η L)/L < 1E-16 (√η L > sqrt_eta_L_max) and exp(-G²/4η) < 1E-16
   ! (G²/4η > G2_per_4eta_max)
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: ewald_exponent = 0.05_dp, &
                                                           sqrt_eta_L_max = 6.3_dp, &
                                                           G2_per_4eta_max = 37.0_dp
   ! first and last radius of the atomic grid (bohr)
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: r_min = 1.0E-6_dp, r_max = 5.0_dp
   ! radial functions of the one-centre expansion: eigenvalues of their overlap matrix below this
   ! fraction of the largest one are left out
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: radial_overlap_threshold = 1.0E-15_dp
   ! a steep function is linearly dependent on others if its remainder has a norm below the square root
   ! of this, relative to its own norm: the contracted functions of one atom often have the same steep
   ! primitives with proportional coefficients, and the files give these with about 12 digits
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: linear_dependence_threshold = 1.0E-12_dp
   ! expanded functions y' of one task of add_exchange_y_steep_y_prime_expanded
   INTEGER, PARAMETER, PRIVATE                          :: n_y_prime_per_block = 4
   ! correction of the trapezoidal sum at the kink of the radial Coulomb kernel, see
   ! atom_grid_and_coulomb_kernel: coefficients of λ h², λ³ h⁴ and λ h⁴ G''
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: kink_h2 = 1.0_dp/6.0_dp, &
                                                           kink_h4 = 1.0_dp/360.0_dp, &
                                                           kink_h4_curvature = 1.0_dp/120.0_dp
   ! second moment (bohr²) ∫ r² g(r) d³r of a compensation Gaussian with unit charge, 3/(2α)
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: compensation_second_moment = &
                                                           1.5_dp/compensation_exponent
   ! largest distance (bohr) of two positions of the same atom
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: same_atom_distance = 1.0E-6_dp

CONTAINS

! **************************************************************************************************
!> \brief Adds to the RI-RS exchange of the valence functions all terms of Σˣ_n(k) with a steep
!>        (core) AO function, from the density matrix of all occupied bands,
!>        P(k') = Σ_m C_m(k') C_m(k')†.
!>
!>        A pair density ρ = ψ*_mk' ψ_nk is ρᵛ + Σ_a ρˢ_a: ρᵛ has two valence functions, ρˢ_a at
!>        least one steep function h_μ of atom a and as the second function h_ν or v_ν of atom a or
!>        v_ν + ½ h_ν of another atom (½ because h_μ h_ν is part of both ρˢ_a and ρˢ_b). ρˢ_a is split into compensation Gaussians
!>        ĝ_a = Σ_c Q^c g_c (c = (a, l <= 3, m), unit multipole, exponent compensation_exponent)
!>        with the multipoles Q^c = ∫ r^l Y_lm ρˢ_a, and the remainder ρˢ_a - ĝ_a without
!>        multipoles up to l = 3. With ρ̃ = ρᵛ + Σ_a ĝ_a,
!>
!>           (ρ|ρ) ≈ (ρᵛ|ρᵛ) + 2 Re (ρᵛ|ĝ) + (ĝ|ĝ) + Σ_a [(ρ|ρ)_a - (ρ̃|ρ̃)_a].
!>
!>        The subscript a of the last terms means: both densities expanded around atom a, where ρ̃ is
!>        built from the expanded functions v_μ and v_μ + ½ h_μ. Left out is the interaction of the
!>        remainders of two different atoms, which have only multipoles above l = 3.
!>        (ρᵛ|ρᵛ): RI-RS, compute_Sigma_x_from_V.
!>        Σ_a [(ρ|ρ)_a - (ρ̃|ρ̃)_a]: one_centre_exchange_and_multipoles.
!>        (ĝ|ĝ): compensation_compensation_exchange. 2 Re (ρᵛ|ĝ): valence_compensation_exchange.
!>
!>        Hartree-Fock gives the density matrix itself, P_μν(k') = Σ_m D_μm(k') D_νm(k')*
!>        (density_matrix_orbitals), and needs the matrix Σˣ_μν(k) of the AO functions μ, ν instead
!>        of the bands (sigma_x_matrices). The interaction is a/r + b erf(ω r)/r of steep_env.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param potential_of_compensation W_lc(q): grid point l of this rank, compensation Gaussian c, q
!>        of the mesh
!> \param first_own_point first grid point l of this rank
!> \param sigma_x_bands Σˣ_n(k) of the RI-RS exchange of the valence functions; the terms with steep
!>        functions are added
!> \param sigma_x_matrices forces and Hartree-Fock: Σˣ_pq(k) of the terms with steep functions
!>        without the q → 0 head is added; indexed (p, q, k of this rank, spin). p, q are bands, or
!>        AO functions if density_matrix_orbitals is present. Of the K = 0 component, the
!>        occupied-occupied block contains only half in the RPA forces: the energy of orthonormal
!>        bands has no explicit overlap matrix
!> \param virial forces: -dE/dε of this rank is added (the q → 0 head E_head = -(s/2) v_M N_occ on
!>        rank 0)
!> \param dE_dR forces: dE/dR_A of this rank through the steep terms at fixed orbitals is added
!> \param xi_own forces: dE/dϕ_μ(k, r_l) of 2 Re (ρᵛ|ĝ) of the grid points of this rank, valence
!>        functions μ, all k, spin (valence_compensation_exchange)
!> \param potential_adjoint forces: dE/dW_lc(q) of the grid points of this rank, all q
!> \param density_matrix_orbitals Hartree-Fock: D_μm(k'), indexed (μ, m, k' of this rank, spin), in
!>        place of the occupied bands of steep_env
!> \param second_moments Hartree-Fock: M_μν(k) = Σ_a ∫ d³r |r - R_a|² [ρˢ_a - ĝ_a] of the pair
!>        densities ρ = ϕ*_μk ϕ_νk, for the k of this rank. The caller, which has the overlap S,
!>        subtracts the K = 0 component; without second_moments it is subtracted here. Forces of
!>        Hartree-Fock: m_nm(k) = Σ_μν D_μn(k)* M_μν(k) D_νm(k)
!> \param orbital_overlap forces of Hartree-Fock (one spin per call):
!>        Σ_μν D_μn(k)* S_μν(k) D_νm(k) for the k of this rank; dE_dR and virial then
!>        contain the K = 0 component at fixed S
!> \param energy_of_two_charges band k points of Hartree-Fock: interaction of two unit charges in
!>        every cell R that is added to W_lc(R) and W_cc'(R) (the q → 0 term of the 1/q² singularity)
!> \param grid_charges charges q_l of all RI-RS grid points, with energy_of_two_charges
!> \param density_matrix_signs signs s_m(k) = ±1 of density_matrix_orbitals, indexed (m, local k, spin):
!>        P(k) = Σ_m D_m(k) s_m(k) D_m(k)†; without it all are 1. Not for forces
! **************************************************************************************************
   SUBROUTINE add_sigma_x_of_steep_functions(steep_env, potential_of_compensation, &
                                             first_own_point, sigma_x_bands, sigma_x_matrices, &
                                             virial, dE_dR, xi_own, potential_adjoint, &
                                             density_matrix_orbitals, second_moments, &
                                             orbital_overlap, energy_of_two_charges, grid_charges, &
                                             density_matrix_signs)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN) :: potential_of_compensation(:, :, :)
      INTEGER, INTENT(IN)                                :: first_own_point
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: sigma_x_bands(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: sigma_x_matrices(:, :, :, :)
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: virial(3, 3), dE_dR(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: xi_own(:, :, :, :), &
                                                            potential_adjoint(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL :: density_matrix_orbitals(:, :, :, :)
      COMPLEX(KIND=dp), INTENT(OUT), OPTIONAL            :: second_moments(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: orbital_overlap(:, :, :)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: energy_of_two_charges, grid_charges(:), &
                                                            density_matrix_signs(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_sigma_x_of_steep_functions'

      COMPLEX(KIND=dp), ALLOCATABLE :: coeff_occ(:, :, :), matrices(:, :, :), &
         multipole_adjoint(:, :, :), multipole_all_occ(:, :, :), multipole_occ(:, :, :), &
         multipole_own(:, :, :), own_coeff(:, :, :, :), steep_coeff(:, :, :), &
         steep_coeff_occ(:, :, :)
      INTEGER :: c, handle, i, i_atom, i_function, i_own, ispin, n_atom, n_ch, n_comp, n_function, &
         n_h, n_kp, n_kp_scf, n_mo, n_occ, n_own, n_own_scf, q_mesh_shift(3)
      INTEGER, ALLOCATABLE :: ao_of_function(:), ch_comp(:), ch_function(:), ch_steep(:), &
         first_function_of_atom(:), function_of_expanded_ao(:), independent_functions(:), &
         steep_functions(:), valence_functions(:)
      LOGICAL, ALLOCATABLE                               :: is_independent(:), is_steep(:)
      REAL(KIND=dp)                                      :: energy_two_charges, zero_K_factor
      REAL(KIND=dp), ALLOCATABLE :: charge_interaction(:, :), charges(:), &
         coulomb_adjoint(:, :, :), energy_of_charges(:, :), expansion_coeff(:, :), &
         orbital_sign(:, :), sigma(:, :)
      TYPE(compensation_coulomb_type), POINTER           :: coulomb
      TYPE(cp_3d_c_p_type), ALLOCATABLE                  :: one_centre_adjoint(:)
      TYPE(mp_para_env_type), POINTER                    :: env
      TYPE(one_centre_expansion_type), ALLOCATABLE       :: force_expansions(:)
      REAL(KIND=dp) :: atom_positions(3, steep_env%ri_rs%n_atom)

      CALL timeset(routineN, handle)

      env => steep_env%para_env
      n_atom = steep_env%ri_rs%n_atom
      n_mo = steep_env%n_ao
      IF (PRESENT(orbital_overlap)) n_mo = SIZE(density_matrix_orbitals, 2)
      n_comp = n_lm_compensation*n_atom
      n_kp = steep_env%nkp
      n_kp_scf = steep_env%n_density_kpoints
      DO i_atom = 1, n_atom
         atom_positions(:, i_atom) = pbc(steep_env%ri_rs%particle_set(i_atom)%r, &
                                         steep_env%ri_rs%cell)
      END DO
      ! v_M of the Γ-centred q = k - k' and of the q mesh of the RI-RS terms (shifted for even N)
      q_mesh_shift(:) = shift_parity_of_mesh(steep_env%mesh, steep_env%ri_rs_kp%qpoints%xkp(:, 1))
      CALL check_kpoints_of_steep_functions(steep_env, forces=PRESENT(dE_dR))
      ! Coulomb matrices of the compensation Gaussians and Madelung constants, once per geometry
      IF (ASSOCIATED(steep_env%compensation_coulomb)) THEN
         coulomb => steep_env%compensation_coulomb
      ELSE
         ALLOCATE (coulomb)
      END IF
      IF (.NOT. ALLOCATED(coulomb%matrix_of_cells)) THEN
         CALL coulomb_matrices_of_compensation_gaussians(steep_env, atom_positions, q_mesh_shift, coulomb)
      END IF

      ! The real-space one-centre terms contain the K = q + G = 0 component of the remainder
      ! ρˢ_a - ĝ_a, 4π (a + b)/K² (-K²/6) M = -(2π/3) (a + b) M with its second moment M, for the
      ! interaction a/r + b erf(ω r)/r. On a Γ-centred q mesh K = 0 is left out of all other terms,
      ! so it is subtracted:
      !
      !      Σˣ_pq(k) = Σˣ_pq(k) - 2π (a + b)/(3 Ω N_k) [(S P M)_pq(k) + (M P S)_pq(k)]
      !
      zero_K_factor = 0.0_dp
      IF (ALL(q_mesh_shift == 0)) THEN
         zero_K_factor = zero_K_factor_of_second_moment(steep_env)
      END IF

      ! valence and steep functions of the atoms, the AO function μ of each, and the pairs
      ! (compensation Gaussian c of atom a, steep function h of atom a)
      CALL valence_and_steep_functions(steep_env, ao_of_function, is_steep, &
                                       first_function_of_atom, function_of_expanded_ao)
      n_function = SIZE(ao_of_function)
      ALLOCATE (steep_functions(COUNT(is_steep)), valence_functions(COUNT(.NOT. is_steep)))
      steep_functions(:) = PACK([(i, i=1, n_function)], is_steep)
      valence_functions(:) = PACK([(i, i=1, n_function)],.NOT. is_steep)
      ! the pairs (c, h) are needed only for linearly independent h
      CALL linearly_independent_steep_functions(steep_env, is_independent, expansion_coeff)
      n_h = COUNT(is_independent)
      ALLOCATE (independent_functions(n_h))
      independent_functions(:) = PACK(steep_functions, is_independent)
      CALL pairs_of_compensation_gaussians_and_steep_functions(first_function_of_atom, independent_functions, &
                                                               ch_function, ch_comp, ch_steep)
      n_ch = SIZE(ch_function)

      ! C_μn(k) of the AO function μ of each valence and steep function; in Hartree-Fock δ_μν, the
      ! coefficients of the AO functions ν themselves, for its matrix, and D_μn(k) for its forces
      IF (PRESENT(orbital_overlap)) THEN
         ALLOCATE (own_coeff(n_function, n_mo, (n_kp - env%mepos + env%num_pe - 1)/env%num_pe, &
                             steep_env%n_spin))
         own_coeff(:, :, :, :) = &
            density_matrix_orbitals(ao_of_function, :, :, :)
      ELSE IF (PRESENT(density_matrix_orbitals)) THEN
         ALLOCATE (own_coeff(n_function, n_mo, (n_kp - env%mepos + env%num_pe - 1)/env%num_pe, &
                             steep_env%n_spin), SOURCE=z_zero)
         DO i_function = 1, n_function
            own_coeff(i_function, ao_of_function(i_function), :, :) = z_one
         END DO
      ELSE
         CALL mo_coefficients_of_rank(steep_env%para_env, steep_env%cfm_mo_coeff_kp, own_coeff, &
                                      ao_of_function)
      END IF
      n_own = SIZE(own_coeff, 3)
      ALLOCATE (sigma(n_mo, n_kp), multipole_own(n_ch, n_mo, n_own))
      ! Σˣ_pq(k) only in force and Hartree-Fock runs; a zero-size array otherwise
      IF (PRESENT(sigma_x_matrices)) THEN
         ALLOCATE (matrices(n_mo, n_mo, n_own))
      ELSE
         ALLOCATE (matrices(0, 0, 0))
      END IF

      ! the q → 0 head takes v_M of the shifted mesh: the charges Q_c = ∫ g_c d³r of the compensation
      ! Gaussians interact in addition with v_M - v_M^shifted in every cell R
      energy_two_charges = 0.0_dp
      IF (PRESENT(energy_of_two_charges)) energy_two_charges = energy_of_two_charges
      ALLOCATE (charges(n_comp), energy_of_charges(n_comp, n_comp))
      charges(:) = charges_of_compensation_gaussians(atom_positions)
      DO c = 1, n_comp
         energy_of_charges(:, c) = (coulomb%madelung - coulomb%madelung_shifted + energy_two_charges)*charges(c)*charges
      END DO
      ! the same energy of the charges q_l of the grid points of this rank with those of ĝ
      ALLOCATE (charge_interaction(SIZE(potential_of_compensation, 1), n_comp), SOURCE=0.0_dp)
      IF (energy_two_charges /= 0.0_dp) THEN
         DO c = 1, n_comp
            charge_interaction(:, c) = energy_two_charges*charges(c)* &
                                       grid_charges(first_own_point:first_own_point + &
                                                    SIZE(potential_of_compensation, 1) - 1)
         END DO
      END IF
      IF (PRESENT(dE_dR)) ALLOCATE (coulomb_adjoint(n_comp, n_comp, PRODUCT(steep_env%mesh)), SOURCE=0.0_dp)

      DO ispin = 1, steep_env%n_spin
         IF (PRESENT(density_matrix_orbitals)) THEN
            n_occ = SIZE(density_matrix_orbitals, 2)
         ELSE
            n_occ = steep_env%n_occ(ispin)
         END IF
         sigma = 0.0_dp
         multipole_own = z_zero
         IF (PRESENT(sigma_x_matrices)) matrices(:, :, :) = z_zero
         IF (PRESENT(second_moments)) second_moments(:, :, :) = z_zero
         ! no exchange without an occupied orbital of this spin
         IF (n_occ == 0) CYCLE
         n_own_scf = (n_kp_scf - env%mepos + env%num_pe - 1)/env%num_pe
         ALLOCATE (coeff_occ(n_function, n_occ, n_own_scf), steep_coeff_occ(n_h, n_occ, n_own_scf), &
                   steep_coeff(n_h, n_mo, n_own))
         ALLOCATE (multipole_occ(n_ch, n_occ, n_own_scf), SOURCE=z_zero)
         ALLOCATE (orbital_sign(n_occ, n_own_scf), SOURCE=1.0_dp)
         IF (PRESENT(density_matrix_signs)) orbital_sign(:, :) = density_matrix_signs(:, :, ispin)
         IF (PRESENT(dE_dR)) THEN
            ALLOCATE (multipole_all_occ(n_ch, n_occ, n_own_scf), &
                      multipole_adjoint(n_ch, n_function, n_own), SOURCE=z_zero)
            ALLOCATE (one_centre_adjoint(n_atom), force_expansions(n_atom))
         END IF
         IF (PRESENT(density_matrix_orbitals)) THEN
            coeff_occ(:, :, :) = density_matrix_orbitals(ao_of_function, :, :, ispin)
         ELSE
            coeff_occ(:, :, :) = own_coeff(:, 1:n_occ, 1:n_own_scf, ispin)
         END IF

         ! Σ_μ h_μ C_μn(k) = Σ_h h C_hn(k), the sum over h with the linearly independent functions only
         DO i_own = 1, n_own
            steep_coeff(:, :, i_own) = MATMUL(expansion_coeff, own_coeff(steep_functions, :, i_own, ispin))
         END DO
         DO i_own = 1, n_own_scf
            steep_coeff_occ(:, :, i_own) = MATMUL(expansion_coeff, coeff_occ(steep_functions, :, i_own))
         END DO

         CALL one_centre_exchange_and_multipoles(steep_env, atom_positions, is_steep, &
                                                 first_function_of_atom, function_of_expanded_ao, &
                                                 own_coeff(:, :, :, ispin), coeff_occ, orbital_sign, &
                                                 ch_function, ch_comp, sigma, &
                                                 matrices, multipole_occ, multipole_own, &
                                                 zero_K_factor, multipole_all_occ, &
                                                 one_centre_adjoint, force_expansions, virial, &
                                                 second_moments, orbital_overlap)
         ! the adjoints are allocated only for forces (absent otherwise)
         CALL compensation_compensation_exchange(steep_env, atom_positions, coulomb%madelung_shifted, &
                                                 own_coeff(:, :, :, ispin), coeff_occ, orbital_sign, &
                                                 steep_coeff, steep_coeff_occ, multipole_occ, multipole_own, &
                                                 function_of_expanded_ao, ch_comp, ch_steep, &
                                                 coulomb%matrix_of_cells, energy_of_charges, &
                                                 sigma, &
                                                 matrices, multipole_all_occ, multipole_adjoint, &
                                                 coulomb_adjoint)
         CALL valence_compensation_exchange(steep_env, atom_positions, potential_of_compensation, &
                                            first_own_point, own_coeff(:, :, :, ispin), coeff_occ, orbital_sign, &
                                            steep_coeff, steep_coeff_occ, multipole_occ, multipole_own, &
                                            valence_functions, ch_comp, ch_steep, ispin, &
                                            charge_interaction, &
                                            sigma, matrices, multipole_all_occ, &
                                            xi_own, potential_adjoint, multipole_adjoint)
         IF (PRESENT(dE_dR)) THEN
            CALL forces_of_one_centre_expansions(steep_env, atom_positions, is_steep, &
                                                 first_function_of_atom, function_of_expanded_ao, &
                                                 ch_function, ch_comp, &
                                                 multipole_adjoint, one_centre_adjoint, &
                                                 force_expansions, dE_dR, virial)
            DO i_atom = 1, n_atom
               IF (ASSOCIATED(one_centre_adjoint(i_atom)%array)) DEALLOCATE (one_centre_adjoint(i_atom)%array)
            END DO
            DEALLOCATE (force_expansions, multipole_all_occ, multipole_adjoint, one_centre_adjoint)
         END IF
         DEALLOCATE (coeff_occ, multipole_occ, orbital_sign, steep_coeff, steep_coeff_occ)

         CALL env%sum(sigma)
         IF (PRESENT(sigma_x_matrices)) THEN
            sigma_x_matrices(:, :, :, ispin) = sigma_x_matrices(:, :, :, ispin) + matrices
         END IF
         ! E_head = -(s/2) v_M n_occ of this spin, once over the ranks; the caller has this term in
         ! Hartree-Fock
         IF (PRESENT(virial) .AND. env%mepos == 0 .AND. .NOT. PRESENT(density_matrix_orbitals)) THEN
            virial(:, :) = virial + 0.5_dp*steep_env%exchange_prefactor*REAL(n_occ, dp)* &
                           coulomb%madelung_shifted_strain
         END IF
         IF (PRESENT(sigma_x_bands)) THEN
            sigma_x_bands(:, :, ispin) = sigma_x_bands(:, :, ispin) + sigma
         END IF

      END DO
      IF (PRESENT(dE_dR)) THEN
         CALL env%sum(coulomb_adjoint)
         CALL forces_of_compensation_coulomb_matrices(steep_env, atom_positions, coulomb_adjoint, &
                                                      dE_dR, virial)
         ! strain derivative of the energy (v_M - v_M^shifted) Q_c Q_d of the charges in every cell R
         IF (env%mepos == 0) THEN
            virial(:, :) = virial - DOT_PRODUCT(charges, MATMUL(SUM(coulomb_adjoint, DIM=3), charges))* &
                           (coulomb%madelung_strain - coulomb%madelung_shifted_strain)
         END IF
      END IF

      IF (.NOT. ASSOCIATED(steep_env%compensation_coulomb)) DEALLOCATE (coulomb)

      CALL timestop(handle)

   END SUBROUTINE add_sigma_x_of_steep_functions

! **************************************************************************************************
!> \brief Aborts for occupations and k points for which the terms of the steep functions are not coded.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param forces forces and stress are computed
! **************************************************************************************************
   SUBROUTINE check_kpoints_of_steep_functions(steep_env, forces)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      LOGICAL, INTENT(IN)                                :: forces

      LOGICAL                                            :: band_kpoints

      band_kpoints = steep_env%nkp /= steep_env%n_density_kpoints
      ! every band below the Fermi level is taken as fully occupied
      IF (steep_env%temperature > 0.0_dp) THEN
         CALL cp_abort(__LOCATION__, &
                       "Core functions (SEPARATE_CORE_VALENCE_BASIS) need an SCF without Fermi-Dirac smearing")
      END IF
      IF (band_kpoints .AND. forces) THEN
         CALL cp_abort(__LOCATION__, &
                       "RI_RS_RPA forces with core functions: remove the band-structure "// &
                       "k-points (KPOINT_SET) of PROPERTIES%BANDSTRUCTURE")
      END IF

   END SUBROUTINE check_kpoints_of_steep_functions

! **************************************************************************************************
!> \brief Pairs (compensation Gaussian c of atom a, steep function h of atom a): all c of the first h, then
!>        all c of the second h, ...
!> \param first_function_of_atom first function of each atom
!> \param independent_functions linearly independent steep functions h
!> \param ch_function function h of each pair
!> \param ch_comp compensation Gaussian c of each pair
!> \param ch_steep index of h in independent_functions
! **************************************************************************************************
   SUBROUTINE pairs_of_compensation_gaussians_and_steep_functions(first_function_of_atom, independent_functions, &
                                                                  ch_function, ch_comp, ch_steep)
      INTEGER, INTENT(IN)                                :: first_function_of_atom(:), &
                                                            independent_functions(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: ch_function(:), ch_comp(:), ch_steep(:)

      INTEGER                                            :: c, i_atom, i_ch, i_h, n_ch

      n_ch = n_lm_compensation*SIZE(independent_functions)
      ALLOCATE (ch_function(n_ch), ch_comp(n_ch), ch_steep(n_ch))
      i_ch = 0
      DO i_h = 1, SIZE(independent_functions)
         i_atom = COUNT(first_function_of_atom <= independent_functions(i_h))
         DO c = 1, n_lm_compensation
            i_ch = i_ch + 1
            ch_function(i_ch) = independent_functions(i_h)
            ch_steep(i_ch) = i_h
            ch_comp(i_ch) = n_lm_compensation*(i_atom - 1) + c
         END DO
      END DO

   END SUBROUTINE pairs_of_compensation_gaussians_and_steep_functions

! **************************************************************************************************
!> \brief Charges Q_c = ∫ g_c(r) d³r of the compensation Gaussians: their Fourier transform at K = 0.
!> \param atom_positions R_a, in the cell
!> \return Q_c
! **************************************************************************************************
   FUNCTION charges_of_compensation_gaussians(atom_positions) RESULT(charges)
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      REAL(KIND=dp) :: charges(n_lm_compensation*SIZE(atom_positions, 2))

      COMPLEX(KIND=dp) :: g_tilde(n_lm_compensation*SIZE(atom_positions, 2))

      CALL compensation_gaussians_fourier([0.0_dp, 0.0_dp, 0.0_dp], atom_positions, compensation_exponent, g=g_tilde)
      charges(:) = REAL(g_tilde, KIND=dp)

   END FUNCTION charges_of_compensation_gaussians

! **************************************************************************************************
!> \brief Functions of this module, ordered by atom: the valence functions v_μ of the atom, then
!>        its steep functions h_μ (split_ao_functions_into_diffuse_and_steep_parts), with the AO
!>        function μ of each.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param ao_of_function AO function μ of each function
!> \param is_steep steep functions
!> \param first_function_of_atom first function of each atom; entry n_atom + 1 is the number of
!>        functions + 1
!> \param function_of_expanded_ao function with the coefficient C_μn(k) of v_μ + ½ h_μ for every AO
!>        function μ: v_μ, or h_μ if μ has no diffuse part (values_of_functions_around_atom)
! **************************************************************************************************
   SUBROUTINE valence_and_steep_functions(steep_env, ao_of_function, is_steep, &
                                          first_function_of_atom, function_of_expanded_ao)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: ao_of_function(:)
      LOGICAL, ALLOCATABLE, INTENT(OUT)                  :: is_steep(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: first_function_of_atom(:), &
                                                            function_of_expanded_ao(:)

      INTEGER                                            :: i, i_atom, n_function
      LOGICAL, ALLOCATABLE                               :: steep_of_atom(:), valence_of_atom(:)

      n_function = SIZE(steep_env%valence_aos) + SIZE(steep_env%steep_aos)
      ALLOCATE (ao_of_function(n_function), is_steep(n_function), &
                first_function_of_atom(steep_env%ri_rs%n_atom + 1), &
                valence_of_atom(SIZE(steep_env%valence_aos)), &
                steep_of_atom(SIZE(steep_env%steep_aos)))
      n_function = 0
      DO i_atom = 1, steep_env%ri_rs%n_atom
         first_function_of_atom(i_atom) = n_function + 1
         ASSOCIATE (first => steep_env%i_ao_start_from_atom(i_atom), &
                    last => steep_env%i_ao_end_from_atom(i_atom))
            valence_of_atom(:) = steep_env%valence_aos >= first .AND. steep_env%valence_aos <= last
            ao_of_function(n_function + 1:n_function + COUNT(valence_of_atom)) = &
               PACK(steep_env%valence_aos, valence_of_atom)
            is_steep(n_function + 1:n_function + COUNT(valence_of_atom)) = .FALSE.
            n_function = n_function + COUNT(valence_of_atom)
            steep_of_atom(:) = steep_env%steep_aos >= first .AND. steep_env%steep_aos <= last
            ao_of_function(n_function + 1:n_function + COUNT(steep_of_atom)) = &
               PACK(steep_env%steep_aos, steep_of_atom)
            is_steep(n_function + 1:n_function + COUNT(steep_of_atom)) = .TRUE.
            n_function = n_function + COUNT(steep_of_atom)
         END ASSOCIATE
      END DO
      first_function_of_atom(steep_env%ri_rs%n_atom + 1) = n_function + 1
      ALLOCATE (function_of_expanded_ao(steep_env%n_ao))
      ! v_μ comes before h_μ and is set last
      DO i = n_function, 1, -1
         function_of_expanded_ao(ao_of_function(i)) = i
      END DO

   END SUBROUTINE valence_and_steep_functions

! **************************************************************************************************
!> \brief Chooses linearly independent steep functions h_a such that every steep function is
!>
!>           h_μ = Σ_a X_aμ h_a.
!>
!>        X is not zero only for functions of the same atom, l and m, and the same for all m. The functions
!>        of an atom and l are chosen one after the other, each time the one with the largest remainder
!>        h_μ - Σ_a X_aμ h_a. X = (S_aa')⁻¹ S_a'μ with the overlap S of the steep functions, by
!>        Gauss-Jordan elimination: after it, S_aμ contains X_aμ and S_μμ the squared norm of the remainder.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param is_independent h_μ is one of the h_a, for the functions μ of steep_aos
!> \param expansion_coeff X_aμ
! **************************************************************************************************
   SUBROUTINE linearly_independent_steep_functions(steep_env, is_independent, expansion_coeff)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      LOGICAL, ALLOCATABLE, INTENT(OUT)                  :: is_independent(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: expansion_coeff(:, :)

      INTEGER                                            :: first, i, i_atom, ikind, iset, ishell, &
                                                            j, l, last, m, n_shell
      INTEGER, ALLOCATABLE                               :: first_sgf(:), set_of_shell(:), &
                                                            shell_in_set(:)
      LOGICAL, ALLOCATABLE                               :: is_chosen(:)
      REAL(KIND=dp)                                      :: pivot
      REAL(KIND=dp), ALLOCATABLE                         :: all_coeff(:, :), norm(:), overlap(:, :), &
                                                            row(:), S(:, :)
      TYPE(gto_basis_set_type), POINTER                  :: basis

      ALLOCATE (all_coeff(SIZE(steep_env%steep_aos), SIZE(steep_env%steep_aos)), SOURCE=0.0_dp)
      ALLOCATE (is_independent(SIZE(steep_env%steep_aos)), SOURCE=.FALSE.)
      last = 0
      DO i_atom = 1, steep_env%ri_rs%n_atom
         ikind = steep_env%ri_rs%particle_set(i_atom)%atomic_kind%kind_number
         basis => steep_env%basis_set_AO_steep(ikind)%gto_basis_set
         IF (.NOT. ASSOCIATED(basis)) CYCLE
         ! the steep functions of the atom are first + 1, ..., last in steep_aos
         first = last
         last = first + basis%nsgf
         DO l = 0, MAXVAL(basis%lmax)
            n_shell = COUNT([((ishell <= basis%nshell(iset) .AND. basis%l(ishell, iset) == l, &
                               ishell=1, SIZE(basis%l, 1)), iset=1, basis%nset)])
            ALLOCATE (first_sgf(n_shell), is_chosen(n_shell), norm(n_shell), row(n_shell), S(n_shell, n_shell), &
                      set_of_shell(n_shell), shell_in_set(n_shell))
            i = 0
            DO iset = 1, basis%nset
               DO ishell = 1, basis%nshell(iset)
                  IF (basis%l(ishell, iset) /= l) CYCLE
                  i = i + 1
                  set_of_shell(i) = iset
                  shell_in_set(i) = ishell
                  first_sgf(i) = basis%first_sgf(ishell, iset)
               END DO
            END DO
            DO j = 1, n_shell
               DO i = 1, n_shell
                  ASSOCIATE (iset => set_of_shell(i), jset => set_of_shell(j))
                     ASSOCIATE (n_i => basis%npgf(iset), n_j => basis%npgf(jset))
                        ALLOCATE (overlap(n_i, n_j))
                        CALL sg_overlap(overlap, l, basis%zet(1:n_i, iset), basis%zet(1:n_j, jset))
                        S(i, j) = DOT_PRODUCT(basis%gcc(1:n_i, shell_in_set(i), iset), &
                                              MATMUL(overlap, basis%gcc(1:n_j, shell_in_set(j), jset)))
                        DEALLOCATE (overlap)
                     END ASSOCIATE
                  END ASSOCIATE
               END DO
            END DO
            ! norm of the functions without their factor norm_cgf, which X_aμ has to contain
            norm(:) = [(SQRT(S(i, i)), i=1, n_shell)]
            DO j = 1, n_shell
               S(:, j) = S(:, j)/(norm(:)*norm(j))
            END DO
            norm(:) = norm*basis%norm_cgf([(basis%first_cgf(shell_in_set(i), set_of_shell(i)), i=1, n_shell)])
            is_chosen(:) = .FALSE.
            DO
               i = MAXLOC([(S(j, j), j=1, n_shell)], MASK=.NOT. is_chosen, DIM=1)
               IF (i == 0) EXIT
               IF (S(i, i) < linear_dependence_threshold) EXIT
               is_chosen(i) = .TRUE.
               pivot = S(i, i)
               row(:) = S(i, :)/pivot
               DO j = 1, n_shell
                  IF (j == i) CYCLE
                  S(j, :) = S(j, :) - S(j, i)*row
                  S(j, i) = -row(j)
               END DO
               S(i, :) = row
               S(i, i) = 1.0_dp/pivot
            END DO
            DO j = 1, n_shell
               DO i = 1, n_shell
                  IF (.NOT. is_chosen(i)) CYCLE
                  DO m = 0, 2*l
                     IF (is_chosen(j)) THEN
                        all_coeff(first + first_sgf(i) + m, first + first_sgf(j) + m) = MERGE(1.0_dp, 0.0_dp, i == j)
                     ELSE
                        all_coeff(first + first_sgf(i) + m, first + first_sgf(j) + m) = S(i, j)*norm(j)/norm(i)
                     END IF
                     is_independent(first + first_sgf(i) + m) = .TRUE.
                  END DO
               END DO
            END DO
            DEALLOCATE (first_sgf, is_chosen, norm, row, S, set_of_shell, shell_in_set)
         END DO
      END DO
      ALLOCATE (expansion_coeff(COUNT(is_independent), SIZE(steep_env%steep_aos)))
      expansion_coeff(:, :) = all_coeff(PACK([(i, i=1, SIZE(is_independent))], is_independent), :)

   END SUBROUTINE linearly_independent_steep_functions

! **************************************************************************************************
!> \brief One-centre terms Σ_a [(ρ|ρ)_a - (ρ̃|ρ̃)_a] of add_sigma_x_of_steep_functions and the
!>        multipoles of the pair densities with a steep function.
!>
!>        The functions y_μ = v_μ of atom a and y_μ = v_μ + ½ h_μ of all other atoms, called
!>        expanded functions here, are expanded around atom a, y_μ(r) = Σ_lm f_μ,lm(r) Y_lm(r̂)
!>        (l <= l_one_centre, radial functions in an orthonormal basis on a logarithmic grid). The
!>        one-centre coefficients of the bands are G(k) = [F(k) C(k); H C(k)],
!>        F(k) = Σ_R e^{ik·R} F_R of the expanded functions, H of the steep functions of atom a.
!>        The exchange X is built once from the local density matrix
!>        D = 1/N_k Σ_k' Re G_occ(k') G_occ(k')† and Σ_n(k) = Re [G(k)† X G(k)]_nn. All sums over k
!>        are matrix products over batches of k.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param atom_positions positions of the atoms, in the cell
!> \param is_steep steep functions
!> \param first_function_of_atom first function of each atom
!> \param function_of_expanded_ao functions expanded around atom a, the columns of expanded_cells
!> \param own_coeff C(k) of the k of this rank
!> \param coeff_occ C_occ(k'), k' of the mesh of this rank
!> \param orbital_sign s_m(k) = ±1 of the occupied orbitals in the density matrix, indexed (m, k of
!>        this rank)
!> \param ch_function steep function h of the pair (c, h)
!> \param ch_comp compensation Gaussian c of the pair (c, h)
!> \param sigma_one_centre Σ_n(k), k of this rank
!> \param matrices Σ_pq(k) = [G(k)† X G(k)]_pq is added, k of this rank (forces; zero size else)
!> \param multipole_occ Σ_λ Q^c_hλ C_λm(k') of the expanded functions λ, k' of this rank
!> \param multipole_own Σ_λ Q^c_hλ C_λn(k), all λ, k of this rank
!> \param zero_K_factor 2π (a + b)/(3 Ω N_k), the factor of the K = 0 component of
!>        a/r + b erf(ω r)/r; 0: not subtracted
!> \param multipole_all_occ Σ_λ Q^c_hλ C_λm(k'), all λ, k' of this rank (forces)
!> \param one_centre_adjoint forces: dE/dF_cλ(k) of E = s/2 Tr[D X(D)] for every atom, k of this
!>        rank, is added: 2s/N_k Σ_(n occupied) [(X - zero_K_factor W) G(k)]*_cn C_λn(k)
!> \param force_expansions forces: expansions of the AO functions around every atom with steep
!>        functions, without their coefficients expanded_cells
!> \param virial -dE/dε of the factor 1/Ω of the K = 0 component is added
!> \param second_moments M_pq(k) = G(k)† W G(k) of all atoms is added (second_moment_operator)
!> \param orbital_overlap see add_sigma_x_of_steep_functions
! **************************************************************************************************
   SUBROUTINE one_centre_exchange_and_multipoles(steep_env, atom_positions, is_steep, &
                                                 first_function_of_atom, function_of_expanded_ao, &
                                                 own_coeff, coeff_occ, orbital_sign, ch_function, ch_comp, &
                                                 sigma_one_centre, matrices, multipole_occ, &
                                                 multipole_own, zero_K_factor, multipole_all_occ, &
                                                 one_centre_adjoint, force_expansions, virial, &
                                                 second_moments, orbital_overlap)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      LOGICAL, INTENT(IN)                                :: is_steep(:)
      INTEGER, INTENT(IN)                                :: first_function_of_atom(:), &
                                                            function_of_expanded_ao(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: own_coeff(:, :, :), coeff_occ(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: orbital_sign(:, :)
      INTEGER, INTENT(IN)                                :: ch_function(:), ch_comp(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: sigma_one_centre(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: matrices(:, :, :), &
                                                            multipole_occ(:, :, :), &
                                                            multipole_own(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: zero_K_factor
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: multipole_all_occ(:, :, :)
      TYPE(cp_3d_c_p_type), INTENT(INOUT), OPTIONAL      :: one_centre_adjoint(:)
      TYPE(one_centre_expansion_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: force_expansions(:)
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: virial(3, 3)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: second_moments(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: orbital_overlap(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'one_centre_exchange_and_multipoles'

      COMPLEX(KIND=dp), ALLOCATABLE :: c_local(:, :), c_signed(:, :), density_k(:, :), &
         exchange_g(:, :), exchange_local(:, :), g(:, :), moment_bands(:, :), moment_g(:, :), &
         moment_local(:, :), operator_c(:, :), x_f(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE, TARGET              :: f_k_batch(:, :, :), q_k_batch(:, :, :)
      COMPLEX(KIND=dp), DIMENSION(:, :, :), POINTER      :: atom_adjoint, f_k, q_k
      INTEGER :: cols_per_block, first_col, first_k, handle, i, i_atom, i_k, i_kp, i_local, i_occ, &
         l, last_k, n_c, n_ch_atom, n_cols, n_expanded, n_function, n_k, n_k_batch, n_kp_mesh, &
         n_kp_scf, n_local, n_mo, n_occ, n_own, n_steep, n_threads, n_x, rows_per_rank
      INTEGER, ALLOCATABLE                               :: atom_ch(:), local_functions(:)
      LOGICAL                                            :: forces, keep_expanded_k
      LOGICAL, ALLOCATABLE                               :: is_steep_of_atom(:)
      REAL(KIND=dp)                                      :: adjoint_scale, zero_K_energy
      REAL(KIND=dp), ALLOCATABLE :: density_matrix(:, :), density_steep(:, :), exchange(:, :), &
         f_split(:, :), g_signed_split(:, :), g_split(:, :), moment_operator(:, :), &
         multipole_operator(:, :), x_f_split(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env
      TYPE(one_centre_expansion_type), POINTER           :: expansion

      CALL timeset(routineN, handle)

      env => steep_env%para_env
      n_function = SIZE(is_steep)
      n_expanded = SIZE(function_of_expanded_ao)
      n_mo = SIZE(own_coeff, 2)
      n_occ = SIZE(coeff_occ, 2)
      n_kp_mesh = steep_env%ri_rs_kp%nkp
      n_kp_scf = steep_env%n_density_kpoints
      n_own = SIZE(own_coeff, 3)
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      forces = PRESENT(one_centre_adjoint)
      ! SCF steps of Hartree-Fock: F(k) does not change, the k of this rank are those of the mesh
      keep_expanded_k = ASSOCIATED(steep_env%one_centre_expansions) .AND. .NOT. forces .AND. &
                        steep_env%nkp == n_kp_scf
      adjoint_scale = 2.0_dp*steep_env%exchange_prefactor/REAL(n_kp_mesh, dp)
      NULLIFY (atom_adjoint)
      ALLOCATE (is_steep_of_atom(n_function))
      DO i_atom = 1, steep_env%ri_rs%n_atom
         is_steep_of_atom(:) = .FALSE.
         ASSOCIATE (first => first_function_of_atom(i_atom), &
                    last => first_function_of_atom(i_atom + 1) - 1)
            is_steep_of_atom(first:last) = is_steep(first:last)
         END ASSOCIATE
         IF (.NOT. ANY(is_steep_of_atom)) CYCLE
         IF (forces) THEN
            expansion => force_expansions(i_atom)
         ELSE IF (ASSOCIATED(steep_env%one_centre_expansions)) THEN
            expansion => steep_env%one_centre_expansions(i_atom)
         ELSE
            ALLOCATE (expansion)
         END IF
         IF (.NOT. ALLOCATED(expansion%radial_basis)) THEN
            CALL one_centre_expansion_of_ao_functions( &
               steep_env, i_atom, atom_positions(:, i_atom), first_function_of_atom(i_atom), &
               l_one_centre, n_radial_one_centre, forces, expansion%radius, &
               expansion%coulomb_kernel, expansion%gaunt, expansion%n_rad, &
               expansion%radial_basis, expansion%steep_functions, expansion%used_cells, &
               expansion%expanded_cells, expansion%grid_points, expansion%y_lm_weighted, &
               expansion%first_shell)
            ! only the forces need the atomic grid
            IF (.NOT. forces) DEALLOCATE (expansion%grid_points, expansion%y_lm_weighted)
            CALL distribute_one_centre_rows(env, steep_env%ri_rs_kp%ao_image_cells, &
                                            expansion%used_cells, expansion%expanded_cells, &
                                            expansion%cells)
         END IF
         ! local functions: n_c for the expanded functions, then the steep functions of the atom
         n_c = SUM([(2*l + 1, l=0, l_one_centre)]*expansion%n_rad(:, 1))
         n_steep = SIZE(expansion%steep_functions)
         n_x = n_c + n_steep
         n_local = n_expanded + n_steep
         ALLOCATE (local_functions(n_local))
         local_functions(:) = [function_of_expanded_ao, expansion%steep_functions]
         ! Q^c_hx of the pairs (c, h) of this atom as columns
         ALLOCATE (atom_ch(COUNT(is_steep_of_atom(ch_function))))
         atom_ch(:) = PACK([(i, i=1, SIZE(ch_function))], is_steep_of_atom(ch_function))
         n_ch_atom = SIZE(atom_ch)
         CALL multipole_operator_in_one_centre_functions( &
            expansion%n_rad, expansion%radial_basis, expansion%radius, expansion%gaunt, &
            expansion%steep_functions, ch_function(atom_ch), &
            MODULO(ch_comp(atom_ch) - 1, n_lm_compensation) + 1, multipole_operator)
         IF (keep_expanded_k .AND. .NOT. ALLOCATED(expansion%expanded_k)) THEN
            CALL bloch_sums_on_k_owners(env, steep_env%xkp(:, 1:n_kp_scf), expansion%cells, &
                                        expansion%expanded_cells, n_c, expansion%expanded_k)
            CALL multipoles_of_local_functions(multipole_operator, expansion%expanded_k, &
                                               expansion%multipole_k)
         END IF
         ! A round starts at rank zero. Bound the local row block and the phase table as well
         ! as the full matrices received by the cyclic k owners.
         rows_per_rank = (n_c + env%num_pe - 1)/env%num_pe
         n_k_batch = env%num_pe*MAX(1, bloch_batch_elements/env%num_pe/ &
                                    MAX(SIZE(expansion%cells, 2), rows_per_rank*n_expanded))

         ! D = 1/N_k Σ_k' Re Σ_m s_m G_m(k') G_m(k')†, G(k') = [F(k') C_v(k'); C_s(k')] the occupied
         ! orbitals in the local functions, C_v and C_s the coefficients of the expanded functions and of
         ! the steep functions of the atom, s_m the sign of each orbital; G of the k' of a batch on the
         ! OpenMP threads, then the product of the batch with blocks of columns of D, upper triangle
         ALLOCATE (density_matrix(n_x, n_x), density_steep(n_x, n_steep), SOURCE=0.0_dp)
         cols_per_block = (n_c + 4*n_threads - 1)/(4*n_threads)
         DO first_k = 1, n_kp_scf, n_k_batch
            last_k = MIN(n_kp_scf, first_k + n_k_batch - 1)
            ! number of k' of this rank in the batch
            n_k = (last_k - first_k - env%mepos + env%num_pe)/env%num_pe
            IF (keep_expanded_k) THEN
               i_local = (first_k - 1)/env%num_pe
               f_k => expansion%expanded_k(:, :, i_local + 1:i_local + n_k)
               q_k => expansion%multipole_k(:, :, i_local + 1:i_local + n_k)
            ELSE
               CALL bloch_sums_on_k_owners(env, steep_env%xkp(:, first_k:last_k), expansion%cells, &
                                           expansion%expanded_cells, n_c, f_k_batch)
               CALL multipoles_of_local_functions(multipole_operator, f_k_batch, q_k_batch)
               f_k => f_k_batch
               q_k => q_k_batch
            END IF
            IF (n_k == 0) CYCLE
            ALLOCATE (g_split(n_c, 2*n_occ*n_k), g_signed_split(n_c, 2*n_occ*n_k))
            !$OMP PARALLEL DEFAULT(NONE) &
            !$OMP SHARED(atom_ch, coeff_occ, env, f_k, first_k, g_signed_split, g_split, local_functions) &
            !$OMP SHARED(multipole_all_occ, multipole_occ, n_c, n_ch_atom, n_k, n_local, n_occ) &
            !$OMP SHARED(n_steep, n_expanded, orbital_sign, q_k) &
            !$OMP SHARED(n_x) &
            !$OMP PRIVATE(c_local, c_signed, density_k, g, i, i_local, i_occ, operator_c) &
            !$OMP REDUCTION(+:density_steep)
            ALLOCATE (c_local(n_local, n_occ), c_signed(n_local, n_occ), density_k(n_x, n_steep), g(n_c, n_occ), &
                      operator_c(n_ch_atom, n_occ))
            !$OMP DO SCHEDULE(DYNAMIC)
            DO i_k = 1, n_k
               i = 2*n_occ*(i_k - 1)
               i_local = (first_k - 1)/env%num_pe + i_k
               c_local(:, :) = coeff_occ(local_functions, :, i_local)
               DO i_occ = 1, n_occ
                  c_signed(:, i_occ) = orbital_sign(i_occ, i_local)*c_local(:, i_occ)
               END DO
               CALL zgemm('N', 'N', n_c, n_occ, n_expanded, z_one, f_k(:, :, i_k), n_c, &
                          c_local, n_local, z_zero, g, n_c)
               DO i_occ = 1, n_occ
                  g_split(:, i + i_occ) = REAL(g(:, i_occ), KIND=dp)
                  g_split(:, i + n_occ + i_occ) = AIMAG(g(:, i_occ))
                  g_signed_split(:, i + i_occ) = orbital_sign(i_occ, i_local)*REAL(g(:, i_occ), KIND=dp)
                  g_signed_split(:, i + n_occ + i_occ) = orbital_sign(i_occ, i_local)*AIMAG(g(:, i_occ))
               END DO
               CALL zgemm('N', 'C', n_c, n_steep, n_occ, z_one, g, n_c, c_signed(n_expanded + 1, 1), n_local, &
                          z_zero, density_k, n_x)
               CALL zgemm('N', 'C', n_steep, n_steep, n_occ, z_one, c_local(n_expanded + 1, 1), n_local, &
                          c_signed(n_expanded + 1, 1), n_local, z_zero, density_k(n_c + 1, 1), n_x)
               density_steep(:, :) = density_steep + REAL(density_k, KIND=dp)
               ! Σ_(λ expanded) Q^c_hλ(k') C_λm(k')
               CALL zgemm('N', 'N', n_ch_atom, n_occ, n_expanded, z_one, q_k(:, :, i_k), n_ch_atom, &
                          c_local, n_local, z_zero, operator_c, n_ch_atom)
               multipole_occ(atom_ch, :, i_local) = operator_c
               IF (PRESENT(multipole_all_occ)) THEN
                  CALL zgemm('N', 'N', n_ch_atom, n_occ, n_local, z_one, q_k(:, :, i_k), n_ch_atom, &
                             c_local, n_local, z_zero, operator_c, n_ch_atom)
                  multipole_all_occ(atom_ch, :, i_local) = operator_c
               END IF
            END DO
            !$OMP END DO
            DEALLOCATE (c_local, c_signed, density_k, g, operator_c)
            !$OMP END PARALLEL
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
            !$OMP SHARED(cols_per_block, density_matrix, g_signed_split, g_split, n_c, n_k, n_kp_mesh) &
            !$OMP SHARED(n_occ, n_x) &
            !$OMP PRIVATE(n_cols)
            DO first_col = 1, n_c, cols_per_block
               n_cols = MIN(cols_per_block, n_c - first_col + 1)
               CALL dgemm('N', 'T', first_col + n_cols - 1, n_cols, 2*n_occ*n_k, &
                          1.0_dp/REAL(n_kp_mesh, dp), g_signed_split, n_c, g_split(first_col, 1), n_c, &
                          1.0_dp, density_matrix(1, first_col), n_x)
            END DO
            !$OMP END PARALLEL DO
            DEALLOCATE (g_signed_split, g_split)
         END DO
         density_matrix(:, n_c + 1:) = density_steep/REAL(n_kp_mesh, dp)
         CALL env%sum(density_matrix)
         DO i = 1, n_x
            density_matrix(i + 1:, i) = density_matrix(i, i + 1:)
         END DO
         CALL exchange_in_one_centre_functions(steep_env, l_one_centre, expansion%n_rad, &
                                               expansion%radial_basis, expansion%radius, &
                                               expansion%coulomb_kernel, expansion%gaunt, &
                                               density_matrix, exchange)

         ! Σ_n(k) = [C(k)† A(k)† X A(k) C(k)]_nn: first X F(k) with real and imaginary part of F as
         ! columns of one real matrix, blocks of columns on the OpenMP threads, then the small
         ! matrices A† X A between the expanded and steep functions
         IF (zero_K_factor /= 0.0_dp) THEN
            CALL second_moment_operator(expansion%n_rad, expansion%radial_basis, expansion%radius, &
                                        moment_operator)
         END IF
         zero_K_energy = 0.0_dp
         IF (forces) THEN
            IF (.NOT. ASSOCIATED(one_centre_adjoint(i_atom)%array)) THEN
               ALLOCATE (one_centre_adjoint(i_atom)%array(n_c, n_function, n_own))
               one_centre_adjoint(i_atom)%array(:, :, :) = z_zero
            END IF
            atom_adjoint => one_centre_adjoint(i_atom)%array
         END IF
         DO first_k = 1, steep_env%nkp, n_k_batch
            last_k = MIN(steep_env%nkp, first_k + n_k_batch - 1)
            n_k = (last_k - first_k - env%mepos + env%num_pe)/env%num_pe
            IF (keep_expanded_k) THEN
               i_local = (first_k - 1)/env%num_pe
               f_k => expansion%expanded_k(:, :, i_local + 1:i_local + n_k)
               q_k => expansion%multipole_k(:, :, i_local + 1:i_local + n_k)
            ELSE
               CALL bloch_sums_on_k_owners(env, steep_env%xkp(:, first_k:last_k), expansion%cells, &
                                           expansion%expanded_cells, n_c, f_k_batch)
               CALL multipoles_of_local_functions(multipole_operator, f_k_batch, q_k_batch)
               f_k => f_k_batch
               q_k => q_k_batch
            END IF
            IF (n_k == 0) CYCLE
            ALLOCATE (f_split(n_c, 2*n_expanded*n_k), x_f_split(n_x, 2*n_expanded*n_k))
            cols_per_block = (2*n_expanded*n_k + 4*n_threads - 1)/(4*n_threads)
            !$OMP PARALLEL DEFAULT(NONE) &
            !$OMP SHARED(cols_per_block, exchange, f_k, f_split, n_c, n_k, n_expanded, n_x, x_f_split) &
            !$OMP PRIVATE(i, n_cols)
            !$OMP DO SCHEDULE(STATIC)
            DO i_k = 1, n_k
               i = 2*n_expanded*(i_k - 1)
               f_split(:, i + 1:i + n_expanded) = REAL(f_k(:, :, i_k), KIND=dp)
               f_split(:, i + n_expanded + 1:i + 2*n_expanded) = AIMAG(f_k(:, :, i_k))
            END DO
            !$OMP END DO
            !$OMP DO SCHEDULE(DYNAMIC)
            DO first_col = 1, 2*n_expanded*n_k, cols_per_block
               n_cols = MIN(cols_per_block, 2*n_expanded*n_k - first_col + 1)
               CALL dgemm('N', 'N', n_x, n_cols, n_c, 1.0_dp, exchange, n_x, f_split(1, first_col), n_c, &
                          0.0_dp, x_f_split(1, first_col), n_x)
            END DO
            !$OMP END DO
            !$OMP END PARALLEL
            !$OMP PARALLEL DEFAULT(NONE) &
            !$OMP SHARED(adjoint_scale, atom_adjoint, atom_ch, env, exchange, f_k, first_k, forces) &
            !$OMP SHARED(local_functions, matrices, moment_operator, multipole_own, n_c, n_ch_atom) &
            !$OMP SHARED(n_function, n_k, n_local, n_mo, n_occ, n_steep, n_expanded, n_x) &
            !$OMP SHARED(orbital_overlap, own_coeff, q_k, second_moments, sigma_one_centre) &
            !$OMP SHARED(x_f_split, zero_K_factor) &
            !$OMP PRIVATE(c_local, exchange_g, exchange_local, i, i_kp, i_local, moment_bands) &
            !$OMP PRIVATE(moment_g, moment_local, operator_c, x_f) REDUCTION(+:zero_K_energy)
            ALLOCATE (c_local(n_local, n_mo), exchange_g(n_c, n_mo), exchange_local(n_local, n_local), &
                      moment_bands(n_mo, n_mo), moment_g(n_c, n_mo), moment_local(n_local, n_local), &
                      operator_c(MAX(n_local, n_ch_atom), n_mo), x_f(n_x, n_expanded))
            !$OMP DO SCHEDULE(DYNAMIC)
            DO i_k = 1, n_k
               i_local = (first_k - 1)/env%num_pe + i_k
               i_kp = first_k + env%mepos + (i_k - 1)*env%num_pe
               i = 2*n_expanded*(i_k - 1)
               c_local(:, :) = own_coeff(local_functions, :, i_local)
               x_f(:, :) = CMPLX(x_f_split(:, i + 1:i + n_expanded), &
                                 x_f_split(:, i + n_expanded + 1:i + 2*n_expanded), KIND=dp)
               ! A† X A = [F† X_cc F, (X_sc F)†; X_sc F, X_ss], c local functions of the
               ! expanded functions, s steep functions
               CALL zgemm('C', 'N', n_expanded, n_expanded, n_c, z_one, f_k(:, :, i_k), n_c, &
                          x_f, n_x, z_zero, exchange_local, n_local)
               exchange_local(n_expanded + 1:, :n_expanded) = x_f(n_c + 1:, :)
               exchange_local(:n_expanded, n_expanded + 1:) = CONJG(TRANSPOSE(x_f(n_c + 1:, :)))
               exchange_local(n_expanded + 1:, n_expanded + 1:) = exchange(n_c + 1:, n_c + 1:)
               CALL zgemm('N', 'N', n_local, n_mo, n_local, z_one, exchange_local, n_local, &
                          c_local, n_local, z_zero, operator_c, SIZE(operator_c, 1))
               sigma_one_centre(:, i_kp) = sigma_one_centre(:, i_kp) + &
                                           REAL(SUM(CONJG(c_local)*operator_c(:n_local, :), DIM=1), KIND=dp)
               IF (SIZE(matrices) > 0) THEN
                  CALL zgemm('C', 'N', n_mo, n_mo, n_local, z_one, c_local, n_local, operator_c, &
                             SIZE(operator_c, 1), z_one, matrices(:, :, i_local), n_mo)
               END IF
               ! forces: rows c of X A C
               IF (forces) THEN
                  CALL zgemm('N', 'N', n_c, n_mo, n_expanded, z_one, x_f, n_x, c_local, n_local, &
                             z_zero, exchange_g, n_c)
                  CALL zgemm('N', 'N', n_c, n_mo, n_steep, z_one, &
                             CMPLX(exchange(:n_c, n_c + 1:), KIND=dp), n_c, &
                             c_local(n_expanded + 1, 1), n_local, z_one, exchange_g, n_c)
               END IF
               ! K = 0 component: M_pq(k) = Σ_xy G_xp(k)* W_xy G_yq(k) of this atom; with the
               ! coefficients of the bands, S P projects on the occupied bands
               IF (zero_K_factor /= 0.0_dp) THEN
                  ! A† W A, W_cc = 0
                  moment_local(:n_expanded, :n_expanded) = z_zero
                  CALL zgemm('C', 'N', n_expanded, n_steep, n_c, z_one, f_k(:, :, i_k), n_c, &
                             CMPLX(moment_operator(:n_c, n_c + 1:), KIND=dp), n_c, z_zero, &
                             moment_local(1, n_expanded + 1), n_local)
                  moment_local(n_expanded + 1:, :n_expanded) = &
                     CONJG(TRANSPOSE(moment_local(:n_expanded, n_expanded + 1:)))
                  moment_local(n_expanded + 1:, n_expanded + 1:) = moment_operator(n_c + 1:, n_c + 1:)
                  CALL zgemm('N', 'N', n_local, n_mo, n_local, z_one, moment_local, n_local, &
                             c_local, n_local, z_zero, operator_c, SIZE(operator_c, 1))
                  CALL zgemm('C', 'N', n_mo, n_mo, n_local, z_one, c_local, n_local, operator_c, &
                             SIZE(operator_c, 1), z_zero, moment_bands, n_mo)
                  ! forces: rows c of W A C
                  IF (forces) THEN
                     CALL zgemm('N', 'N', n_c, n_mo, n_steep, z_one, &
                                CMPLX(moment_operator(:n_c, n_c + 1:), KIND=dp), n_c, &
                                c_local(n_expanded + 1, 1), n_local, z_zero, moment_g, n_c)
                  END IF
                  IF (PRESENT(second_moments)) THEN
                     second_moments(:, :, i_local) = second_moments(:, :, i_local) + moment_bands
                     ! forces of Hartree-Fock: dE/dG* of the energy
                     !
                     !   -s/N_k Σ_k 2π/(3 Ω N_k) Σ_mn [D(k)† S(k) D(k)]_mn M_nm(k)
                     !
                     IF (PRESENT(orbital_overlap)) THEN
                        zero_K_energy = zero_K_energy - zero_K_factor* &
                                        REAL(SUM(TRANSPOSE(orbital_overlap(:, :, i_local))* &
                                                 moment_bands), dp)
                        CALL zgemm('N', 'N', n_c, n_mo, n_mo, CMPLX(-zero_K_factor, KIND=dp), &
                                   moment_g, n_c, orbital_overlap(:, :, i_local), n_mo, z_one, &
                                   exchange_g, n_c)
                     END IF
                  ELSE
                     DO i = 1, n_occ
                        sigma_one_centre(i, i_kp) = sigma_one_centre(i, i_kp) &
                                                    - 2.0_dp*zero_K_factor* &
                                                    REAL(moment_bands(i, i), dp)
                        zero_K_energy = zero_K_energy - zero_K_factor*REAL(moment_bands(i, i), dp)
                        ! forces: the energy -zero_K_factor Σ_n M_nn of orthonormal bands has no
                        ! explicit overlap S, whose derivative would be a second term: the
                        ! occupied-occupied block M_pq is subtracted once, the occupied-empty block
                        ! and its adjoint once each
                        IF (SIZE(matrices) > 0) THEN
                           matrices(:, i, i_local) = matrices(:, i, i_local) - &
                                                     zero_K_factor*moment_bands(:, i)
                           matrices(i, n_occ + 1:, i_local) = &
                              matrices(i, n_occ + 1:, i_local) - &
                              zero_K_factor*moment_bands(i, n_occ + 1:)
                        END IF
                     END DO
                     ! dE/dG* of -s/N_k Σ_kn zero_K_factor M_nn(k), with the factor adjoint_scale
                     IF (forces) THEN
                        exchange_g(:, 1:n_occ) = exchange_g(:, 1:n_occ) - &
                                                 zero_K_factor*moment_g(:, 1:n_occ)
                     END IF
                  END IF
               END IF
               IF (forces) THEN
                  CALL zgemm('N', 'T', n_c, n_function, n_occ, CMPLX(adjoint_scale, KIND=dp), &
                             CONJG(exchange_g(:, 1:n_occ)), n_c, own_coeff(:, :, i_local), &
                             n_function, &
                             z_one, atom_adjoint(:, :, i_local), n_c)
               END IF
               ! Σ_λ Q^c_hλ C_λn(k) of the expanded and the steep functions λ
               CALL zgemm('N', 'N', n_ch_atom, n_mo, n_local, z_one, q_k(:, :, i_k), n_ch_atom, &
                          c_local, n_local, z_zero, operator_c, SIZE(operator_c, 1))
               multipole_own(atom_ch, :, i_local) = operator_c(:n_ch_atom, :)
            END DO
            !$OMP END DO
            DEALLOCATE (c_local, exchange_g, exchange_local, moment_bands, moment_g, moment_local, &
                        operator_c, x_f)
            !$OMP END PARALLEL
            DEALLOCATE (f_split, x_f_split)
         END DO
         DEALLOCATE (atom_ch, density_matrix, density_steep, exchange, local_functions, multipole_operator)
         IF (ALLOCATED(moment_operator)) DEALLOCATE (moment_operator)
         ! E = s/N_k Σ_kn (-2π/(3 Ω N_k) M_nn(k)) and dE/dε = -E δ_ab from 1/Ω; virial = -dE/dε
         IF (PRESENT(virial)) THEN
            DO i = 1, 3
               virial(i, i) = virial(i, i) + 0.5_dp*adjoint_scale*zero_K_energy
            END DO
         END IF
         IF (forces) THEN
            ! the forces need the grid, the radial basis and the coefficients of the steep functions
            DEALLOCATE (expansion%cells, expansion%coulomb_kernel, expansion%expanded_cells)
         ELSE IF (.NOT. ASSOCIATED(steep_env%one_centre_expansions)) THEN
            DEALLOCATE (expansion)
         END IF
      END DO

      CALL timestop(handle)

   END SUBROUTINE one_centre_exchange_and_multipoles

! **************************************************************************************************
!> \brief Forces and stress through the radial functions f_λR,b(r_i) of the functions λ of all
!>        atoms around an atom a with steep functions (radial_functions_of_cell). They enter
!>
!>           the multipoles   Q_jλ(k) = Σ_R e^{ik·R} Σ_bi M_j(b, i) f_λR,b(r_i),
!>                            M_j(b, i) = Σ_a' ∫Y_a'Y_bY_c log_step r_i^(3+l) f_h,a'(r_i),
!>           the coefficients F_cλ(k) = Σ_R e^{ik·R} Σ_i u_n(r_i) f_λR,b(r_i), c = (b, n),
!>
!>        of the one-centre expansion (u_n: radial basis). From dE = Re Σ_k [Σ_jλ G^Q_jλ dQ_jλ +
!>        Σ_cλ G^F_cλ dF_cλ] and the points p = R_a + r_i r̂ of the atom grid,
!>
!>           dE = Σ_R Σ_pλ Φ_R(p, λ) ∇ϕ_λ(p - R_λ - R)·(dR_a - dR_λ - dR),
!>           Φ_R(p, λ) = Σ_b 4π w_p Y_b(r̂_p) Ψ_R(b, i_p, λ),
!>           Ψ_R(b, i, λ) = Re Σ_k e^{ik·R} [Σ_j M_j(b, i) G^Q_jλ(k) + Σ_n u_n(r_i) G^F_(b,n)λ(k)].
!>
!>        The steep functions of atom a move with the atom.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param atom_positions positions of the atoms, in the cell
!> \param is_steep steep functions
!> \param first_function_of_atom first function of each atom
!> \param function_of_expanded_ao functions expanded around atom a, in the order of the AO functions
!> \param ch_function steep function h of the pair (c, h)
!> \param ch_comp compensation Gaussian c of the pair (c, h)
!> \param multipole_adjoint G^Q_jλ(k), k of this rank
!> \param one_centre_adjoint G^F_cλ(k) of every atom with steep functions, k of this rank
!> \param expansions expansions of the AO functions around every atom with steep functions
!> \param dE_dR dE/dR_A of this rank is added, indexed (Cartesian direction, atom)
!> \param virial -dE/dε of this rank is added
! **************************************************************************************************
   SUBROUTINE forces_of_one_centre_expansions(steep_env, atom_positions, is_steep, &
                                              first_function_of_atom, function_of_expanded_ao, &
                                              ch_function, ch_comp, &
                                              multipole_adjoint, one_centre_adjoint, expansions, &
                                              dE_dR, virial)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      LOGICAL, INTENT(IN)                                :: is_steep(:)
      INTEGER, INTENT(IN)                                :: first_function_of_atom(:), &
                                                            function_of_expanded_ao(:), &
                                                            ch_function(:), ch_comp(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: multipole_adjoint(:, :, :)
      TYPE(cp_3d_c_p_type), INTENT(IN)                   :: one_centre_adjoint(:)
      TYPE(one_centre_expansion_type), INTENT(IN)        :: expansions(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_of_one_centre_expansions'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: adjoint_k(:, :, :)
      INTEGER :: a, b, c, first_point, first_row, handle, i, i_atom, i_local, i_radial, i_used, j, &
         l_a, l_c, mu_atom, n_a, n_angular, n_c, n_ch_atom, n_expanded, n_function, n_grid_radial, &
         n_own, n_points
      INTEGER, ALLOCATABLE                               :: atom_ch(:), cells(:, :), first_of(:, :)
      LOGICAL, ALLOCATABLE                               :: is_steep_of_atom(:)
      REAL(KIND=dp)                                      :: g(3), log_step, separation(3)
      REAL(KIND=dp), ALLOCATABLE :: adjoint_R(:, :, :), dphi(:, :, :), grid_weight(:, :), &
         own_k_frac(:, :), phi(:, :), psi_radial(:, :), radial_map(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => steep_env%para_env
      n_function = SIZE(is_steep)
      n_own = SIZE(multipole_adjoint, 3)
      ALLOCATE (own_k_frac(3, n_own))
      own_k_frac(:, :) = &
         steep_env%xkp(:, [(env%mepos + 1 + (i_local - 1)*env%num_pe, i_local=1, n_own)])
      n_a = (l_one_centre + 1)**2
      n_grid_radial = n_a*n_radial_one_centre
      ALLOCATE (is_steep_of_atom(n_function))
      n_expanded = SIZE(function_of_expanded_ao)
      DO i_atom = 1, steep_env%ri_rs%n_atom
         is_steep_of_atom(:) = .FALSE.
         ASSOCIATE (first => first_function_of_atom(i_atom), &
                    last => first_function_of_atom(i_atom + 1) - 1)
            is_steep_of_atom(first:last) = is_steep(first:last)
         END ASSOCIATE
         IF (.NOT. ANY(is_steep_of_atom)) CYCLE
         ASSOCIATE (radius => expansions(i_atom)%radius, gaunt => expansions(i_atom)%gaunt, &
                    n_rad => expansions(i_atom)%n_rad, &
                    steep_functions => expansions(i_atom)%steep_functions, &
                    radial_basis => expansions(i_atom)%radial_basis, &
                    cell_3c => expansions(i_atom)%used_cells, &
                    grid_points => expansions(i_atom)%grid_points, &
                    y_lm_weighted => expansions(i_atom)%y_lm_weighted, &
                    first_shell => expansions(i_atom)%first_shell)
            n_angular = SIZE(y_lm_weighted, 2)
            n_points = n_radial_one_centre*n_angular
            log_step = LOG(radius(2)/radius(1))
            CALL first_local_functions(n_rad, first_of)
            n_c = first_of(n_a + 1, 1) - 1
            ALLOCATE (atom_ch(COUNT(is_steep_of_atom(ch_function))))
            atom_ch(:) = PACK([(i, i=1, SIZE(ch_function))], is_steep_of_atom(ch_function))
            n_ch_atom = SIZE(atom_ch)

            ! radial_map = [M_j(b, i) of the pairs j = (c, h) of this atom, u_n(r_i) of c = (b, n)],
            ! rows b + n_a (i - 1)
            ALLOCATE (radial_map(n_grid_radial, n_ch_atom + n_c))
            radial_map = 0.0_dp
            DO j = 1, n_ch_atom
               i = n_c + FINDLOC(steep_functions, ch_function(atom_ch(j)), DIM=1)
               a = COUNT(first_of(:, 2) <= i)
               l_a = INT(SQRT(REAL(a - 1, dp)))
               c = MODULO(ch_comp(atom_ch(j)) - 1, n_lm_compensation) + 1
               l_c = INT(SQRT(REAL(c - 1, dp)))
               DO i_radial = 1, n_radial_one_centre
                  radial_map(n_a*(i_radial - 1) + 1:n_a*i_radial, j) = &
                     log_step*radius(i_radial)**(3 + l_c)* &
                     radial_basis(i_radial, i - first_of(a, 2) + 1, l_a, 2)*gaunt(a, 1:n_a, c)
               END DO
            END DO
            DO a = 1, n_a
               l_a = INT(SQRT(REAL(a - 1, dp)))
               DO i = 1, n_rad(l_a, 1)
                  radial_map(a:n_grid_radial:n_a, n_ch_atom + first_of(a, 1) + i - 1) &
                     = radial_basis(:, i, l_a, 1)
               END DO
            END DO

            ! Re Σ_k e^{ik·R} [G^Q(k); G^F(k)] of the cells R of this rank with AO functions on the
            ! atom grid
            ALLOCATE (cells(3, SIZE(cell_3c)), adjoint_k(n_ch_atom + n_c, n_expanded, n_own))
            cells(:, :) = steep_env%ri_rs_kp%ao_image_cells(:, cell_3c)
            adjoint_k(1:n_ch_atom, :, :) = multipole_adjoint(atom_ch, function_of_expanded_ao, :)
            adjoint_k(n_ch_atom + 1:, :, :) = z_zero
            IF (ASSOCIATED(one_centre_adjoint(i_atom)%array)) THEN
               adjoint_k(n_ch_atom + 1:, :, :) = &
                  one_centre_adjoint(i_atom)%array(:, function_of_expanded_ao, :)
            END IF
            CALL cell_sums_of_distributed_kpoints(env, own_k_frac, adjoint_k, cells, adjoint_R)

            ALLOCATE (psi_radial(n_grid_radial, n_expanded))
            DO i_used = 1, SIZE(cells, 2)
               first_point = (first_shell(cell_3c(i_used)) - 1)*n_angular + 1
               first_row = (first_shell(cell_3c(i_used)) - 1)*n_a + 1
               CALL dgemm('N', 'N', n_grid_radial - first_row + 1, n_expanded, n_ch_atom + n_c, &
                          1.0_dp, radial_map(first_row, 1), n_grid_radial, &
                          adjoint_R(:, :, i_used), n_ch_atom + n_c, 0.0_dp, &
                          psi_radial(first_row, 1), n_grid_radial)
               DO mu_atom = 1, steep_env%ri_rs%n_atom
                  ASSOCIATE (first => steep_env%i_ao_start_from_atom(mu_atom), &
                             n_ao_atom => steep_env%i_ao_end_from_atom(mu_atom) - &
                             steep_env%i_ao_start_from_atom(mu_atom) + 1)
                     ALLOCATE (phi(first_point:n_points, n_ao_atom), dphi(3, first_point:n_points, n_ao_atom), &
                               grid_weight(first_point:n_points, n_ao_atom))
                     CALL values_of_functions_around_atom(steep_env, i_atom, mu_atom, grid_points(:, first_point:), &
                                                          cell_3c(i_used), phi, dphi)
                     ! Φ(p, λ) = Σ_b 4π w_p Y_b(r̂_p) Ψ(b, i_p, λ)
                     DO i_radial = first_shell(cell_3c(i_used)), n_radial_one_centre
                        CALL dgemm('T', 'N', n_angular, n_ao_atom, n_a, 1.0_dp, &
                                   y_lm_weighted, SIZE(y_lm_weighted, 1), &
                                   psi_radial(n_a*(i_radial - 1) + 1, first), n_grid_radial, 0.0_dp, &
                                   grid_weight((i_radial - 1)*n_angular + 1, 1), SIZE(grid_weight, 1))
                     END DO
                     DO b = 1, 3
                        g(b) = SUM(dphi(b, :, :)*grid_weight)
                     END DO
                     DEALLOCATE (dphi, grid_weight, phi)
                  END ASSOCIATE
                  dE_dR(:, i_atom) = dE_dR(:, i_atom) + g
                  dE_dR(:, mu_atom) = dE_dR(:, mu_atom) - g
                  separation(:) = atom_positions(:, i_atom) - atom_positions(:, mu_atom) - &
                                  MATMUL(steep_env%ri_rs%cell%hmat, REAL(cells(:, i_used), dp))
                  DO b = 1, 3
                     virial(:, b) = virial(:, b) - g*separation(b)
                  END DO
               END DO
            END DO
         END ASSOCIATE
         DEALLOCATE (adjoint_k, adjoint_R, atom_ch, cells, first_of, psi_radial, radial_map)
      END DO

      CALL timestop(handle)

   END SUBROUTINE forces_of_one_centre_expansions

! **************************************************************************************************
!> \brief (ĝ|ĝ) of add_sigma_x_of_steep_functions and the q → 0 head of the whole pair densities.
!>
!>        The charge of compensation Gaussian c in the pair density ψ*_mk' ψ_nk is
!>
!>           Z_c(m, n) = Σ_(h of the atom of c) [A_hm(k')* B_(ch)n(k) + A_(ch)m(k')* B_hn(k)].
!>
!>        The rows r of A and B are the steep functions h and the pairs (c, h):
!>
!>           A_hm(k') = C_hm(k'),   A_(ch)m(k') = [Q^c C_occ(k')]_hm   (expanded functions at k'),
!>           B_hn(k)  = C_hn(k),    B_(ch)n(k)  = [Q^c C(k)]_hn        (all functions at k).
!>
!>        The exchange matrix contains the Coulomb matrix W_cd(k - k') of the compensation Gaussians
!>        and the density matrix P_rs(k') = Σ_m A_rm(k') A_sm(k')*. The sum over k' is a convolution
!>        on the k mesh, a product for every cell R of the k mesh:
!>
!>           P_rs(R) = 1/N_k Σ_k' e^{-ik'·R} P_rs(k'),   W_cd(R) = 1/N_k Σ_q e^{-iq·R} W_cd(q),
!>
!>           T_(ch)(dj)(R) = W_cd(R) P_hj(R),         T_(ch)j(R) = Σ_d W_cd(R) P_h(dj)(R),
!>           T_h(dj)(R) = Σ_c W_cd(R) P_(ch)j(R),     T_hj(R) = Σ_cd W_cd(R) P_(ch)(dj)(R),
!>
!>           T_rs(k) = Σ_R e^{ik·R} T_rs(R),   Σ_pq(k) = -Σ_rs B_rp(k)* T_rs(k) B_sq(k).
!>
!>        P(R), W(R) and T(R) are real because of time reversal, P(-k) = P(k)*. For k off the k mesh
!>        (band path) the sum over R takes the cells nearest to R_a - R_b.
!>        The columns s are computed in blocks, and the elements (r, s) of a block are distributed
!>        over the ranks. T(k) is Hermitian: with the rows r of the blocks up to that of s, and the
!>        factor ½ for the rows of the block itself,
!>
!>           Σ(k) = -[X(k) + X(k)†],   X_pq(k) = Σ_s [B† T]_ps(k) B_sq(k).
!>
!>        The forces need all rows.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param atom_positions R_a, in the cell
!> \param madelung v_M of the Born-von Kármán supercell for the q mesh of the RI-RS terms
!> \param own_coeff C(k) of the k of this rank
!> \param coeff_occ C_occ(k'), k' of the mesh of this rank
!> \param orbital_sign s_m(k) = ±1 of the occupied orbitals in the density matrix, indexed (m, k of
!>        this rank)
!> \param steep_coeff C_hn(k) of the linearly independent steep functions h, k of this rank
!> \param steep_coeff_occ C_hm(k') of the occupied bands, k' of the mesh of this rank
!> \param multipole_occ Σ_(λ expanded) Q^c_hλ C_λm(k'), k' of the mesh of this rank
!> \param multipole_own Σ_λ Q^c_hλ C_λn(k) of the k of this rank
!> \param function_of_expanded_ao functions λ of multipole_occ
!> \param ch_comp compensation Gaussian c of the pair (c, h)
!> \param ch_steep index of h in steep_coeff
!> \param coulomb_cells W_cd(R), the Coulomb matrix of the compensation Gaussians
!> \param energy_of_charges interaction of the charges of c and d, added to W_cd(R) in every cell R
!> \param sigma_compensation (ĝ|ĝ) part and q → 0 head (occupied bands) of Σ_n(k), k of this rank
!> \param matrices Σ_pq(k) is added, k of this rank (zero size if only the bands are needed)
!> \param multipole_all_occ forces: Σ_λ Q^c_hλ C_λm(k), all λ, occupied bands, k of this rank
!> \param multipole_adjoint forces: dE/dQ^c_hλ(k) of E = s/(2N_k) Σ_k Σ_(n occupied) Σ_nn(k),
!>        k of this rank, is added
!> \param coulomb_adjoint forces: Y_cd(R) with dE = Σ_R Σ_cd Y_cd(R) dW_cd(R) (rank-partial sums), is
!>        added
! **************************************************************************************************
   SUBROUTINE compensation_compensation_exchange(steep_env, atom_positions, madelung, own_coeff, &
                                                 coeff_occ, orbital_sign, steep_coeff, steep_coeff_occ, &
                                                 multipole_occ, multipole_own, &
                                                 function_of_expanded_ao, ch_comp, ch_steep, &
                                                 coulomb_cells, energy_of_charges, sigma_compensation, &
                                                 matrices, multipole_all_occ, multipole_adjoint, &
                                                 coulomb_adjoint)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :), madelung
      COMPLEX(KIND=dp), INTENT(IN)                       :: own_coeff(:, :, :), coeff_occ(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: orbital_sign(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: steep_coeff(:, :, :), &
                                                            steep_coeff_occ(:, :, :), &
                                                            multipole_occ(:, :, :), &
                                                            multipole_own(:, :, :)
      INTEGER, INTENT(IN)                                :: function_of_expanded_ao(:), ch_comp(:), &
                                                            ch_steep(:)
      REAL(KIND=dp), INTENT(IN)                          :: coulomb_cells(:, :, :), &
                                                            energy_of_charges(:, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: sigma_compensation(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: matrices(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: multipole_all_occ(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: multipole_adjoint(:, :, :)
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: coulomb_adjoint(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compensation_compensation_exchange'
      REAL(KIND=dp), PARAMETER                           :: elements_per_rank = 1.0E7_dp

      COMPLEX(KIND=dp), ALLOCATABLE                      :: bt(:, :, :), half_exchange(:, :, :), &
                                                            t_own(:, :, :)
      INTEGER :: first_h, first_half_row, handle, i, i_ch, i_kp, last_h, last_row_h, mesh(3), &
         my_cols(2), my_rows(2), n_h, n_h_per_block, n_kp_mesh, n_kp_scf, n_occ
      INTEGER, ALLOCATABLE                               :: atom_of_h(:), bvk_cells(:, :), &
                                                            col_limits(:, :), pair_index(:, :), &
                                                            row_limits(:, :)
      REAL(KIND=dp)                                      :: adjoint_factor
      REAL(KIND=dp), ALLOCATABLE                         :: occ_cells(:, :, :), p_cells(:, :, :), &
                                                            t_cells(:, :, :)
      TYPE(cell_to_k_grid_work_type)                     :: cells_to_k
      TYPE(k_grid_to_cell_work_type)                     :: k_to_cells
      TYPE(mp_para_env_type), POINTER                    :: env

! elements T_rs(k) that a rank holds at once; six arrays of this size exist

      CALL timeset(routineN, handle)

      env => steep_env%para_env
      mesh = steep_env%mesh
      n_h = SIZE(steep_coeff, 1)
      n_occ = SIZE(coeff_occ, 2)
      n_kp_mesh = steep_env%ri_rs_kp%nkp
      n_kp_scf = steep_env%n_density_kpoints
      adjoint_factor = -steep_env%exchange_prefactor/REAL(n_kp_mesh, dp)

      ! atom of h and index of the pair (c, h) in ch_comp and ch_steep
      ALLOCATE (atom_of_h(n_h), pair_index(n_lm_compensation, n_h))
      DO i_ch = 1, SIZE(ch_comp)
         atom_of_h(ch_steep(i_ch)) = (ch_comp(i_ch) - 1)/n_lm_compensation + 1
         pair_index(MODULO(ch_comp(i_ch) - 1, n_lm_compensation) + 1, ch_steep(i_ch)) = i_ch
      END DO

      ALLOCATE (bvk_cells(3, n_kp_mesh))
      DO i = 1, n_kp_mesh
         bvk_cells(:, i) = cell_of_class(i, mesh)
      END DO
      CALL k_grid_to_cell_prepare(k_to_cells, steep_env%xkp(:, 1:n_kp_scf), mesh, bvk_cells, &
                                  weights=[(1.0_dp/REAL(n_kp_mesh, dp), i=1, n_kp_scf)], &
                                  allow_incomplete=.TRUE.)
      CALL cell_to_k_grid_prepare(cells_to_k, bvk_cells, steep_env%xkp(:, 1:n_kp_scf), mesh)

      ALLOCATE (half_exchange(SIZE(matrices, 1), SIZE(matrices, 2), SIZE(matrices, 3)), SOURCE=z_zero)
      ! the k of one rank, or its share of the pairs (r, s) for all k, whichever needs more memory
      n_h_per_block = MAX(1, INT(elements_per_rank/(REAL(n_h, dp)*REAL(n_rows_per_h, dp)**2* &
                                                    REAL((steep_env%nkp + env%num_pe - 1)/env%num_pe, dp))))
      DO first_h = 1, n_h, n_h_per_block
         last_h = MIN(first_h + n_h_per_block - 1, n_h)
         last_row_h = last_h
         first_half_row = n_rows_per_h*(first_h - 1) + 1
         IF (PRESENT(multipole_adjoint)) THEN
            last_row_h = n_h
            first_half_row = 1
         END IF
         CALL distribute_pairs_of_steep_functions(last_row_h, first_h, last_h, env%num_pe, row_limits, col_limits)
         my_rows(:) = row_limits(:, env%mepos)
         my_cols(:) = col_limits(:, env%mepos)

         ! P_rs(R) = 1/N_k Σ_k' e^{-ik'·R} Σ_m A_rm(k') s_m A_sm(k')*, s_m = ±1
         CALL steep_density_matrix_in_cells(env, k_to_cells, n_kp_scf, n_kp_mesh, row_limits, col_limits, &
                                            [first_h, last_h], pair_index, steep_coeff_occ, &
                                            multipole_occ, orbital_sign, p_cells)

         ! T_(ch)(dj)(R) = W_cd(R) P_hj(R), ..., T_hj(R) = Σ_cd W_cd(R) P_(ch)(dj)(R)
         CALL coulomb_times_steep_density_matrix(my_rows, my_cols, atom_of_h, coulomb_cells, &
                                                 energy_of_charges, p_cells, t_cells)

         ! T_rs(k) = Σ_R e^{ik·R} T_rs(R)
         CALL bloch_sums_on_ranks_of_k(steep_env, cells_to_k, bvk_cells, atom_positions, atom_of_h, &
                                       row_limits, col_limits, first_h, last_h, t_cells, t_own)

         ! [B† T]_ps(k) = Σ_r B_rp(k)* T_rs(k), T(k) with the factors ½
         t_own(first_half_row:, :, :) = 0.5_dp*t_own(first_half_row:, :, :)
         CALL adjoint_rows_times_matrix(pair_index, steep_coeff, multipole_own, t_own, bt)

         ! X_pq(k) = Σ_s [B† T]_ps(k) B_sq(k), Σ_nn(k) = -2 Re X_nn(k)
         CALL add_half_exchange_of_compensation(env, [first_h, last_h], pair_index, steep_coeff, &
                                                multipole_own, bt, sigma_compensation, half_exchange)

         IF (PRESENT(multipole_adjoint)) THEN
            ! dE/dQ^c_hλ(k), from B: -s/N_k Σ_n [B† T]_n(ch)(k) C_λn(k), n occupied
            CALL add_multipole_adjoint(2.0_dp*adjoint_factor, [first_h, last_h], pair_index, [(i, i=1, SIZE(own_coeff, 1))], &
                                       own_coeff(:, 1:n_occ, :), bt(1:n_occ, :, :), multipole_adjoint)

            ! O_rs(R) = 1/N_k Σ_k e^{-ik·R} Σ_n B_rn(k) B_sn(k)*, n occupied
            CALL steep_density_matrix_in_cells(env, k_to_cells, n_kp_scf, n_kp_mesh, row_limits, col_limits, &
                                               [first_h, last_h], pair_index, steep_coeff_occ, &
                                               multipole_all_occ, orbital_sign, occ_cells)

            ! dE/dQ^c_hλ(k'), from A: the same steps with O instead of P, λ expanded
            CALL coulomb_times_steep_density_matrix(my_rows, my_cols, atom_of_h, coulomb_cells, &
                                                    energy_of_charges, occ_cells, t_cells)
            CALL bloch_sums_on_ranks_of_k(steep_env, cells_to_k, bvk_cells, atom_positions, atom_of_h, &
                                          row_limits, col_limits, first_h, last_h, t_cells, t_own)
            CALL adjoint_rows_times_matrix(pair_index, steep_coeff_occ, multipole_occ, t_own, bt)
            CALL add_multipole_adjoint(adjoint_factor, [first_h, last_h], pair_index, &
                                       function_of_expanded_ao, &
                                       coeff_occ(function_of_expanded_ao, :, :), bt, &
                                       multipole_adjoint)

            ! Y_cd(R) = -s/2 Σ_hj [P_hj O_(ch)(dj) + P_h(dj) O_(ch)j + P_(ch)j O_h(dj) + P_(ch)(dj) O_hj](R)
            CALL add_products_of_steep_density_matrices(-0.5_dp*steep_env%exchange_prefactor, my_rows, my_cols, &
                                                        atom_of_h, p_cells, occ_cells, coulomb_adjoint)
         END IF
      END DO

      CALL k_grid_to_cell_release(k_to_cells)
      CALL cell_to_k_grid_release(cells_to_k)
      ! Σ_pq(k) = -[X_pq(k) + X_qp(k)*]
      DO i = 1, SIZE(matrices, 3)
         matrices(:, :, i) = matrices(:, :, i) - half_exchange(:, :, i) - CONJG(TRANSPOSE(half_exchange(:, :, i)))
      END DO

      ! q → 0 head of the Coulomb interaction of the whole pair densities (charge δ_mn at q = 0):
      ! the constant v_M/N of V(R) in every cell gives -v_M to every occupied band at every k,
      ! also at k of the band path that are not in the mesh
      DO i_kp = env%mepos + 1, steep_env%nkp, env%num_pe
         sigma_compensation(1:n_occ, i_kp) = sigma_compensation(1:n_occ, i_kp) - madelung
      END DO

      CALL timestop(handle)

   END SUBROUTINE compensation_compensation_exchange

! **************************************************************************************************
!> \brief Pairs (h, j) of steep functions of each rank, h = 1, ..., n_h and j = first_h, ..., last_h:
!>        a rectangle of rows h and columns j, from the grid of n_ranks = n_rank_rows x n_rank_cols
!>        ranks for which the largest rectangle is smallest.
!> \param n_h number of steep functions
!> \param first_h first column j
!> \param last_h last column j
!> \param n_ranks number of ranks
!> \param row_limits first and last h of each rank
!> \param col_limits first and last j of each rank
! **************************************************************************************************
   SUBROUTINE distribute_pairs_of_steep_functions(n_h, first_h, last_h, n_ranks, row_limits, col_limits)
      INTEGER, INTENT(IN)                                :: n_h, first_h, last_h, n_ranks
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: row_limits(:, :), col_limits(:, :)

      INTEGER                                            :: i_rank, largest, n_cols, n_rank_cols, &
                                                            n_rank_rows, n_trial, smallest

      n_cols = last_h - first_h + 1
      n_rank_cols = 1
      smallest = HUGE(0)
      DO n_trial = 1, n_ranks
         IF (MODULO(n_ranks, n_trial) /= 0) CYCLE
         largest = ((n_cols + n_trial - 1)/n_trial)*((n_h + n_ranks/n_trial - 1)/(n_ranks/n_trial))
         IF (largest < smallest) THEN
            smallest = largest
            n_rank_cols = n_trial
         END IF
      END DO
      n_rank_rows = n_ranks/n_rank_cols
      ALLOCATE (row_limits(2, 0:n_ranks - 1), col_limits(2, 0:n_ranks - 1))
      DO i_rank = 0, n_ranks - 1
         row_limits(:, i_rank) = get_limit(n_h, n_rank_rows, i_rank/n_rank_cols)
         col_limits(:, i_rank) = first_h - 1 + get_limit(n_cols, n_rank_cols, MODULO(i_rank, n_rank_cols))
      END DO

   END SUBROUTINE distribute_pairs_of_steep_functions

! **************************************************************************************************
!> \brief Number of matrix columns computed by one OpenMP thread at once: all columns of a k if this rank
!>        has at least as many k as threads, otherwise blocks of columns, so that no thread is idle.
!> \param n_cols number of columns
!> \param n_own number of k of this rank
!> \return columns per block
! **************************************************************************************************
   FUNCTION columns_per_openmp_block(n_cols, n_own) RESULT(cols_per_block)
      INTEGER, INTENT(IN)                                :: n_cols, n_own
      INTEGER                                            :: cols_per_block

      INTEGER                                            :: blocks_per_k, n_threads

      n_threads = 1
!$    n_threads = omp_get_max_threads()
      blocks_per_k = (n_threads + MAX(1, n_own) - 1)/MAX(1, n_own)
      cols_per_block = MAX(1, (n_cols + blocks_per_k - 1)/blocks_per_k)

   END FUNCTION columns_per_openmp_block

! **************************************************************************************************
!> \brief Rows r of A(k) or B(k) of compensation_compensation_exchange: for every steep function h
!>        the coefficients C_hm(k), then those of its pairs (c, h), [Q^c C(k)]_hm.
!> \param h_limits first and last h
!> \param pair_index index of the pair (c, h) in the multipoles, consecutive for the c of one h
!> \param coeff C_hm(k) of the steep functions h and of one k
!> \param multipole Q^c C(k) of the same k
!> \param rows the rows of the steep functions h
! **************************************************************************************************
   SUBROUTINE rows_of_steep_functions(h_limits, pair_index, coeff, multipole, rows)
      INTEGER, INTENT(IN)                                :: h_limits(2), pair_index(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: coeff(:, :), multipole(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: rows(:, :)

      INTEGER                                            :: first, h, m

      DO m = 1, SIZE(rows, 2)
         DO h = h_limits(1), h_limits(2)
            first = n_rows_per_h*(h - h_limits(1)) + 1
            rows(first, m) = coeff(h, m)
            rows(first + 1:first + n_lm_compensation, m) = &
               multipole(pair_index(1, h):pair_index(n_lm_compensation, h), m)
         END DO
      END DO

   END SUBROUTINE rows_of_steep_functions

! **************************************************************************************************
!> \brief Density matrix of the steep functions h and their pairs (c, h) in the cells of the k mesh,
!>
!>           P_rs(R) = 1/N_k Σ_k e^{-ik·R} Σ_m A_rm(k) A_sm(k)*
!>
!>        The rank that owns k computes the matrix products and sends the pairs (r, s) to their ranks.
!>        BLAS runs on one thread: different k, or blocks of columns s if this rank has fewer k than
!>        threads, on the OpenMP threads.
!> \param env MPI ranks
!> \param k_to_cells prepared Fourier transform from the k mesh to its cells R
!> \param n_kp_scf number of k of the density matrix
!> \param n_cells number of cells R, one of every class R + N L of the k mesh
!> \param row_limits first and last steep function of the rows r of each rank
!> \param col_limits first and last steep function of the columns s of each rank
!> \param h_limits first and last steep function of the block of columns
!> \param pair_index index of the pair (c, h) in the multipoles
!> \param coeff C_hm(k), k of this rank
!> \param multipole [Q^c C(k)]_hm, k of this rank
!> \param orbital_sign s_m(k) = ±1 of the orbitals in the density matrix, indexed (m, k of this rank)
!> \param p_cells P_rs(R) of the pairs of this rank, indexed (r and s, 1, R)
! **************************************************************************************************
   SUBROUTINE steep_density_matrix_in_cells(env, k_to_cells, n_kp_scf, n_cells, row_limits, col_limits, &
                                            h_limits, pair_index, coeff, multipole, &
                                            orbital_sign, p_cells)
      TYPE(mp_para_env_type), POINTER                    :: env
      TYPE(k_grid_to_cell_work_type), INTENT(INOUT)      :: k_to_cells
      INTEGER, INTENT(IN)                                :: n_kp_scf, n_cells, row_limits(:, 0:), &
                                                            col_limits(:, 0:), h_limits(2), &
                                                            pair_index(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: coeff(:, :, :), multipole(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: orbital_sign(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: p_cells(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'steep_density_matrix_in_cells'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: a_cols(:, :), a_rows(:, :), &
                                                            p_k(:, :, :), p_own(:, :, :)
      INTEGER                                            :: cols_per_block, first, handle, i_own, &
                                                            last_row_h, m, n, n_cols, n_occ, &
                                                            n_own, n_rows

      CALL timeset(routineN, handle)

      last_row_h = MAXVAL(row_limits(2, :))
      n_rows = n_rows_per_h*last_row_h
      n_cols = n_rows_per_h*(h_limits(2) - h_limits(1) + 1)
      n_occ = SIZE(coeff, 2)
      n_own = SIZE(coeff, 3)
      cols_per_block = columns_per_openmp_block(n_cols, n_own)
      ALLOCATE (p_own(n_rows, n_cols, n_own))
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(coeff, cols_per_block, h_limits, last_row_h, multipole, n_cols, n_occ, n_own, n_rows) &
      !$OMP SHARED(orbital_sign, p_own, pair_index) PRIVATE(a_cols, a_rows, m, n)
      ALLOCATE (a_rows(n_rows, n_occ), a_cols(n_cols, n_occ))
      !$OMP DO SCHEDULE(STATIC) COLLAPSE(2)
      DO i_own = 1, n_own
         DO first = 1, n_cols, cols_per_block
            n = MIN(cols_per_block, n_cols - first + 1)
            CALL rows_of_steep_functions([1, last_row_h], pair_index, coeff(:, :, i_own), &
                                         multipole(:, :, i_own), a_rows)
            CALL rows_of_steep_functions(h_limits, pair_index, coeff(:, :, i_own), &
                                         multipole(:, :, i_own), a_cols)
            DO m = 1, n_occ
               a_cols(:, m) = orbital_sign(m, i_own)*a_cols(:, m)
            END DO
            CALL zgemm('N', 'C', n_rows, n, n_occ, z_one, a_rows, n_rows, a_cols(first, 1), n_cols, &
                       z_zero, p_own(1, first, i_own), n_rows)
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (a_rows, a_cols)
      !$OMP END PARALLEL
      CALL send_kpoints_to_ranks_of_pairs(env, row_limits, col_limits, h_limits(1), n_kp_scf, p_own, p_k)
      DEALLOCATE (p_own)
      ALLOCATE (p_cells(SIZE(p_k, 1), 1, n_cells))
      CALL k_grid_to_cell_execute(k_to_cells, p_k, values_real=p_cells)

      CALL timestop(handle)

   END SUBROUTINE steep_density_matrix_in_cells

! **************************************************************************************************
!> \brief Coulomb matrix W of the compensation Gaussians times the density matrix P of the steep
!>        functions h, j and their pairs (c, h), (d, j), for every cell R of the k mesh:
!>
!>           T_(ch)(dj)(R) = W_cd(R) P_hj(R),         T_(ch)j(R) = Σ_d W_cd(R) P_h(dj)(R),
!>           T_h(dj)(R) = Σ_c W_cd(R) P_(ch)j(R),     T_hj(R) = Σ_cd W_cd(R) P_(ch)(dj)(R)
!>
!> \param row_limits first and last h
!> \param col_limits first and last j
!> \param atom_of_h atom of each steep function
!> \param coulomb_cells W_cd(R)
!> \param energy_of_charges ...
!> \param p_cells P(R): first index 0 for the function h, c for the pair (c, h), likewise d and j
!> \param t_cells T(R), indexed (r and s, 1, R) as P(R) of steep_density_matrix_in_cells
! **************************************************************************************************
   SUBROUTINE coulomb_times_steep_density_matrix(row_limits, col_limits, atom_of_h, coulomb_cells, &
                                                 energy_of_charges, p_cells, t_cells)
      INTEGER, INTENT(IN)                                :: row_limits(2), col_limits(2), &
                                                            atom_of_h(:)
      REAL(KIND=dp), INTENT(IN)                          :: coulomb_cells(:, :, :), &
                                                            energy_of_charges(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET      :: p_cells(:, :, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), TARGET    :: t_cells(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'coulomb_times_steep_density_matrix'

      INTEGER                                            :: c, d, first_c, first_d, h, handle, &
                                                            i_cell, j
      REAL(KIND=dp)                                      :: w
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: p(:, :, :, :), t(:, :, :, :)

      CALL timeset(routineN, handle)

      ALLOCATE (t_cells(SIZE(p_cells, 1), 1, SIZE(p_cells, 3)), SOURCE=0.0_dp)
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(atom_of_h, col_limits, coulomb_cells, energy_of_charges, p_cells, row_limits, t_cells) &
      !$OMP PRIVATE(c, d, first_c, first_d, h, i_cell, j, p, t, w)
      DO i_cell = 1, SIZE(p_cells, 3)
         p(0:n_lm_compensation, row_limits(1):row_limits(2), 0:n_lm_compensation, &
           col_limits(1):col_limits(2)) => p_cells(:, 1, i_cell)
         t(0:n_lm_compensation, row_limits(1):row_limits(2), 0:n_lm_compensation, &
           col_limits(1):col_limits(2)) => t_cells(:, 1, i_cell)
         DO j = col_limits(1), col_limits(2)
            first_d = n_lm_compensation*(atom_of_h(j) - 1)
            DO h = row_limits(1), row_limits(2)
               first_c = n_lm_compensation*(atom_of_h(h) - 1)
               DO d = 1, n_lm_compensation
                  DO c = 1, n_lm_compensation
                     w = coulomb_cells(first_c + c, first_d + d, i_cell) + &
                         energy_of_charges(first_c + c, first_d + d)
                     t(c, h, d, j) = w*p(0, h, 0, j)
                     t(c, h, 0, j) = t(c, h, 0, j) + w*p(0, h, d, j)
                     t(0, h, d, j) = t(0, h, d, j) + w*p(c, h, 0, j)
                     t(0, h, 0, j) = t(0, h, 0, j) + w*p(c, h, d, j)
                  END DO
               END DO
            END DO
         END DO
      END DO
      !$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE coulomb_times_steep_density_matrix

! **************************************************************************************************
!> \brief Products of two density matrices P and O of the steep functions and their pairs, summed
!>        over the steep functions h, j of two atoms, for every cell R of the k mesh:
!>
!>           Y_cd(R) = f Σ_hj [P_hj O_(ch)(dj) + P_h(dj) O_(ch)j + P_(ch)j O_h(dj) + P_(ch)(dj) O_hj](R)
!>
!> \param factor f
!> \param row_limits first and last h
!> \param col_limits first and last j
!> \param atom_of_h atom of each steep function
!> \param p_cells P(R), indexed as in coulomb_times_steep_density_matrix
!> \param occ_cells O(R)
!> \param coulomb_adjoint Y(R) is added
! **************************************************************************************************
   SUBROUTINE add_products_of_steep_density_matrices(factor, row_limits, col_limits, atom_of_h, p_cells, &
                                                     occ_cells, coulomb_adjoint)
      REAL(KIND=dp), INTENT(IN)                          :: factor
      INTEGER, INTENT(IN)                                :: row_limits(2), col_limits(2), &
                                                            atom_of_h(:)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN), TARGET      :: p_cells(:, :, :), occ_cells(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: coulomb_adjoint(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_products_of_steep_density_matrices'

      INTEGER                                            :: c, d, first_c, first_d, h, handle, &
                                                            i_cell, j
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: o(:, :, :, :), p(:, :, :, :)

      CALL timeset(routineN, handle)

      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(atom_of_h, col_limits, coulomb_adjoint, factor, occ_cells, p_cells, row_limits) &
      !$OMP PRIVATE(c, d, first_c, first_d, h, i_cell, j, o, p)
      DO i_cell = 1, SIZE(p_cells, 3)
         p(0:n_lm_compensation, row_limits(1):row_limits(2), 0:n_lm_compensation, &
           col_limits(1):col_limits(2)) => p_cells(:, 1, i_cell)
         o(0:n_lm_compensation, row_limits(1):row_limits(2), 0:n_lm_compensation, &
           col_limits(1):col_limits(2)) => occ_cells(:, 1, i_cell)
         DO j = col_limits(1), col_limits(2)
            first_d = n_lm_compensation*(atom_of_h(j) - 1)
            DO h = row_limits(1), row_limits(2)
               first_c = n_lm_compensation*(atom_of_h(h) - 1)
               DO d = 1, n_lm_compensation
                  DO c = 1, n_lm_compensation
                     coulomb_adjoint(first_c + c, first_d + d, i_cell) = &
                        coulomb_adjoint(first_c + c, first_d + d, i_cell) + factor* &
                        (p(0, h, 0, j)*o(c, h, d, j) + p(0, h, d, j)*o(c, h, 0, j) + &
                         p(c, h, 0, j)*o(0, h, d, j) + p(c, h, d, j)*o(0, h, 0, j))
                  END DO
               END DO
            END DO
         END DO
      END DO
      !$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE add_products_of_steep_density_matrices

! **************************************************************************************************
!> \brief T_rs(k) = Σ_R e^{ik·R} T_rs(R) of a block of columns s on the rank that owns k. Every rank
!>        transforms its elements (r, s) for all k and sends them to the owners of k.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param cells_to_k prepared Fourier transform from the cells R to the k mesh
!> \param bvk_cells cells R of the k mesh
!> \param atom_positions R_a, in the cell
!> \param atom_of_h atom of each steep function
!> \param row_limits first and last steep function of the rows r of each rank
!> \param col_limits first and last steep function of the columns s of each rank
!> \param first_h first steep function of the block of columns
!> \param last_h last steep function of the block of columns
!> \param t_cells T_rs(R) of this rank, indexed (r and s, 1, R), deallocated on exit
!> \param t_own T_rs(k), all rows r, columns s of the block, k of this rank
! **************************************************************************************************
   SUBROUTINE bloch_sums_on_ranks_of_k(steep_env, cells_to_k, bvk_cells, atom_positions, atom_of_h, &
                                       row_limits, col_limits, first_h, last_h, t_cells, t_own)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      TYPE(cell_to_k_grid_work_type), INTENT(INOUT)      :: cells_to_k
      INTEGER, INTENT(IN)                                :: bvk_cells(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      INTEGER, INTENT(IN)                                :: atom_of_h(:), row_limits(:, 0:), &
                                                            col_limits(:, 0:), first_h, last_h
      REAL(KIND=dp), ALLOCATABLE, INTENT(INOUT)          :: t_cells(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: t_own(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bloch_sums_on_ranks_of_k'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: t_band(:, :, :), t_k(:, :, :)
      INTEGER                                            :: first_row, handle, i, i_col, n_col, &
                                                            n_elements, n_kp, n_kp_scf, n_row
      INTEGER, ALLOCATABLE                               :: atom_of_row(:)
      TYPE(mp_para_env_type), POINTER                    :: env
      TYPE(nearest_cell_search_type)                     :: search

      CALL timeset(routineN, handle)

      env => steep_env%para_env
      n_kp = steep_env%nkp
      n_kp_scf = steep_env%n_density_kpoints
      n_elements = SIZE(t_cells, 1)

      ALLOCATE (t_k(n_elements, 1, n_kp))
      CALL cell_to_k_grid_fft(t_cells, bvk_cells, steep_env%xkp(:, 1:n_kp_scf), steep_env%mesh, &
                              t_k(:, :, 1:n_kp_scf), work=cells_to_k)
      IF (n_kp > n_kp_scf .AND. n_elements > 0) THEN
         ! k off the k mesh: the cells R nearest to R_a - R_b; P(R) changes its sign from R to
         ! R + N_i a_i if the k mesh is shifted
         n_row = n_rows_per_h*(row_limits(2, env%mepos) - row_limits(1, env%mepos) + 1)
         n_col = n_rows_per_h*(col_limits(2, env%mepos) - col_limits(1, env%mepos) + 1)
         ALLOCATE (atom_of_row(n_rows_per_h*SIZE(atom_of_h)))
         atom_of_row(:) = [(atom_of_h((i - 1)/n_rows_per_h + 1), i=1, SIZE(atom_of_row))]
         first_row = n_rows_per_h*(row_limits(1, env%mepos) - 1)
         i_col = n_rows_per_h*(col_limits(1, env%mepos) - 1)
         CALL prepare_nearest_cell_search(search, steep_env%ri_rs%cell%hmat, steep_env%ri_rs%cell%perd, &
                                          steep_env%mesh)
         ALLOCATE (t_band(n_row, n_col, n_kp - n_kp_scf))
         CALL bloch_sums_of_nearest_cells(steep_env, search, &
                                          atom_positions(:, atom_of_row(first_row + 1:first_row + n_row)), &
                                          atom_positions(:, atom_of_row(i_col + 1:i_col + n_col)), &
                                          CMPLX(RESHAPE(t_cells, [n_row, n_col, SIZE(bvk_cells, 2)]), KIND=dp), &
                                          steep_env%xkp(:, n_kp_scf + 1:n_kp), &
                                          shift_parity_of_mesh(steep_env%mesh, steep_env%xkp(:, 1)), t_band)
         t_k(:, :, n_kp_scf + 1:n_kp) = RESHAPE(t_band, [n_elements, 1, n_kp - n_kp_scf])
         DEALLOCATE (t_band)
      END IF
      DEALLOCATE (t_cells)

      CALL send_pairs_to_ranks_of_k(env, row_limits, col_limits, first_h, last_h, t_k, t_own)

      CALL timestop(handle)

   END SUBROUTINE bloch_sums_on_ranks_of_k

! **************************************************************************************************
!> \brief Numbers of elements (r, s, k) that every rank of the pairs (r, s) has in common with every
!>        rank MODULO(k - 1, n_ranks) of k: this rank as rank of its pairs and as rank of its k.
!> \param env MPI ranks
!> \param row_limits first and last steep function of the rows r of each rank
!> \param col_limits first and last steep function of the columns s of each rank
!> \param n_kp number of k
!> \param counts_pairs elements (own pairs, k of the other rank)
!> \param displs_pairs their first position - 1
!> \param counts_k elements (pairs of the other rank, own k)
!> \param displs_k their first position - 1
! **************************************************************************************************
   SUBROUTINE elements_of_pairs_and_kpoints(env, row_limits, col_limits, n_kp, counts_pairs, &
                                            displs_pairs, counts_k, displs_k)
      TYPE(mp_para_env_type), POINTER                    :: env
      INTEGER, INTENT(IN)                                :: row_limits(:, 0:), col_limits(:, 0:), &
                                                            n_kp
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: counts_pairs(:), displs_pairs(:), &
                                                            counts_k(:), displs_k(:)

      INTEGER                                            :: i_rank
      INTEGER, ALLOCATABLE                               :: n_k_of_rank(:), n_pairs_of_rank(:)

      ALLOCATE (n_k_of_rank(0:env%num_pe - 1), n_pairs_of_rank(0:env%num_pe - 1), &
                counts_pairs(0:env%num_pe - 1), displs_pairs(0:env%num_pe - 1), &
                counts_k(0:env%num_pe - 1), displs_k(0:env%num_pe - 1))
      n_k_of_rank(:) = [((n_kp - i_rank + env%num_pe - 1)/env%num_pe, i_rank=0, env%num_pe - 1)]
      n_pairs_of_rank(:) = n_rows_per_h**2*(row_limits(2, :) - row_limits(1, :) + 1)* &
                           (col_limits(2, :) - col_limits(1, :) + 1)
      counts_pairs(:) = n_pairs_of_rank(env%mepos)*n_k_of_rank
      counts_k(:) = n_pairs_of_rank*n_k_of_rank(env%mepos)
      displs_pairs(0) = 0
      displs_k(0) = 0
      DO i_rank = 1, env%num_pe - 1
         displs_pairs(i_rank) = displs_pairs(i_rank - 1) + counts_pairs(i_rank - 1)
         displs_k(i_rank) = displs_k(i_rank - 1) + counts_k(i_rank - 1)
      END DO

   END SUBROUTINE elements_of_pairs_and_kpoints

! **************************************************************************************************
!> \brief Sends T_rs(k) from the ranks of the pairs (r, s), which have all k, to the ranks of k,
!>        which have all pairs.
!> \param env MPI ranks
!> \param row_limits first and last steep function of the rows r of each rank
!> \param col_limits first and last steep function of the columns s of each rank
!> \param first_h first steep function of the block of columns
!> \param last_h last steep function of the block of columns
!> \param t_pairs T_rs(k), indexed (r and s of this rank, 1, k), deallocated on exit
!> \param t_own T_rs(k), indexed (r, s, k of this rank)
! **************************************************************************************************
   SUBROUTINE send_pairs_to_ranks_of_k(env, row_limits, col_limits, first_h, last_h, t_pairs, t_own)
      TYPE(mp_para_env_type), POINTER                    :: env
      INTEGER, INTENT(IN)                                :: row_limits(:, 0:), col_limits(:, 0:), &
                                                            first_h, last_h
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: t_pairs(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: t_own(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: received(:), sent(:)
      INTEGER                                            :: first, first_row, i, i_col, i_kp, i_own, &
                                                            i_rank, n_col, n_elements, n_kp, &
                                                            n_own, n_row
      INTEGER, ALLOCATABLE                               :: counts_k(:), counts_pairs(:), &
                                                            displs_k(:), displs_pairs(:)

      n_elements = SIZE(t_pairs, 1)
      n_kp = SIZE(t_pairs, 3)
      n_own = (n_kp - env%mepos + env%num_pe - 1)/env%num_pe
      CALL elements_of_pairs_and_kpoints(env, row_limits, col_limits, n_kp, counts_pairs, &
                                         displs_pairs, counts_k, displs_k)
      ALLOCATE (sent(n_elements*n_kp))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(displs_pairs, env, n_elements, n_kp, sent, t_pairs) PRIVATE(first)
      DO i_kp = 1, n_kp
         first = displs_pairs(MODULO(i_kp - 1, env%num_pe)) + n_elements*((i_kp - 1)/env%num_pe)
         sent(first + 1:first + n_elements) = t_pairs(:, 1, i_kp)
      END DO
      !$OMP END PARALLEL DO
      DEALLOCATE (t_pairs)
      ALLOCATE (received(SUM(counts_k)))
      CALL env%alltoall(sent, counts_pairs, displs_pairs, received, counts_k, displs_k)
      DEALLOCATE (sent)

      ALLOCATE (t_own(n_rows_per_h*MAXVAL(row_limits(2, :)), n_rows_per_h*(last_h - first_h + 1), n_own))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) COLLAPSE(2) &
      !$OMP SHARED(col_limits, displs_k, env, first_h, n_own, received, row_limits, t_own) &
      !$OMP PRIVATE(first, first_row, i, i_col, n_col, n_row)
      DO i_own = 1, n_own
         DO i_rank = 0, env%num_pe - 1
            n_row = n_rows_per_h*(row_limits(2, i_rank) - row_limits(1, i_rank) + 1)
            n_col = n_rows_per_h*(col_limits(2, i_rank) - col_limits(1, i_rank) + 1)
            first_row = n_rows_per_h*(row_limits(1, i_rank) - 1)
            DO i = 1, n_col
               i_col = n_rows_per_h*(col_limits(1, i_rank) - first_h) + i
               first = displs_k(i_rank) + n_row*(n_col*(i_own - 1) + i - 1)
               t_own(first_row + 1:first_row + n_row, i_col, i_own) = received(first + 1:first + n_row)
            END DO
         END DO
      END DO
      !$OMP END PARALLEL DO

   END SUBROUTINE send_pairs_to_ranks_of_k

! **************************************************************************************************
!> \brief Sends P_rs(k) from the ranks of k, which have all pairs (r, s), to the ranks of the pairs,
!>        which have all k: the reverse of send_pairs_to_ranks_of_k.
!> \param env MPI ranks
!> \param row_limits first and last steep function of the rows r of each rank
!> \param col_limits first and last steep function of the columns s of each rank
!> \param first_h first steep function of the block of columns
!> \param n_kp number of k
!> \param p_own P_rs(k), indexed (r, s, k of this rank)
!> \param p_pairs P_rs(k), indexed (r and s of this rank, 1, k)
! **************************************************************************************************
   SUBROUTINE send_kpoints_to_ranks_of_pairs(env, row_limits, col_limits, first_h, n_kp, p_own, &
                                             p_pairs)
      TYPE(mp_para_env_type), POINTER                    :: env
      INTEGER, INTENT(IN)                                :: row_limits(:, 0:), col_limits(:, 0:), &
                                                            first_h, n_kp
      COMPLEX(KIND=dp), INTENT(IN)                       :: p_own(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: p_pairs(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: received(:), sent(:)
      INTEGER                                            :: first, first_row, i, i_col, i_kp, i_own, &
                                                            i_rank, n_col, n_elements, n_row
      INTEGER, ALLOCATABLE                               :: counts_k(:), counts_pairs(:), &
                                                            displs_k(:), displs_pairs(:)

      CALL elements_of_pairs_and_kpoints(env, row_limits, col_limits, n_kp, counts_pairs, &
                                         displs_pairs, counts_k, displs_k)
      ALLOCATE (sent(SUM(counts_k)))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) COLLAPSE(2) &
      !$OMP SHARED(col_limits, displs_k, env, first_h, p_own, row_limits, sent) &
      !$OMP PRIVATE(first, first_row, i, i_col, n_col, n_row)
      DO i_own = 1, SIZE(p_own, 3)
         DO i_rank = 0, env%num_pe - 1
            n_row = n_rows_per_h*(row_limits(2, i_rank) - row_limits(1, i_rank) + 1)
            n_col = n_rows_per_h*(col_limits(2, i_rank) - col_limits(1, i_rank) + 1)
            first_row = n_rows_per_h*(row_limits(1, i_rank) - 1)
            DO i = 1, n_col
               i_col = n_rows_per_h*(col_limits(1, i_rank) - first_h) + i
               first = displs_k(i_rank) + n_row*(n_col*(i_own - 1) + i - 1)
               sent(first + 1:first + n_row) = p_own(first_row + 1:first_row + n_row, i_col, i_own)
            END DO
         END DO
      END DO
      !$OMP END PARALLEL DO
      ALLOCATE (received(SUM(counts_pairs)))
      CALL env%alltoall(sent, counts_k, displs_k, received, counts_pairs, displs_pairs)
      DEALLOCATE (sent)
      n_elements = SUM(counts_pairs)/n_kp
      ALLOCATE (p_pairs(n_elements, 1, n_kp))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(displs_pairs, env, n_elements, n_kp, p_pairs, received) PRIVATE(first)
      DO i_kp = 1, n_kp
         first = displs_pairs(MODULO(i_kp - 1, env%num_pe)) + n_elements*((i_kp - 1)/env%num_pe)
         p_pairs(:, 1, i_kp) = received(first + 1:first + n_elements)
      END DO
      !$OMP END PARALLEL DO

   END SUBROUTINE send_kpoints_to_ranks_of_pairs

! **************************************************************************************************
!> \brief [B† T]_ps(k) = Σ_r B_rp(k)* T_rs(k) for the k of this rank, with the rows r of T. BLAS runs on
!>        one thread: different k, or blocks of columns s if this rank has fewer k than threads, on
!>        the OpenMP threads.
!> \param pair_index index of the pair (c, h) in the multipoles
!> \param coeff C_hp(k) of the steep functions h
!> \param multipole Q^c C(k), the rows B_(ch)p of the pairs
!> \param t_own T_rs(k)
!> \param bt [B† T]_ps(k)
! **************************************************************************************************
   SUBROUTINE adjoint_rows_times_matrix(pair_index, coeff, multipole, t_own, bt)
      INTEGER, INTENT(IN)                                :: pair_index(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: coeff(:, :, :), multipole(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: t_own(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: bt(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'adjoint_rows_times_matrix'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: b(:, :)
      INTEGER                                            :: cols_per_block, first, handle, i_own, &
                                                            n_cols, n_mo, n_own, n_rows

      CALL timeset(routineN, handle)

      n_rows = SIZE(t_own, 1)
      n_cols = SIZE(t_own, 2)
      n_own = SIZE(t_own, 3)
      n_mo = SIZE(coeff, 2)
      cols_per_block = columns_per_openmp_block(n_cols, n_own)
      ALLOCATE (bt(n_mo, n_cols, n_own))
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(bt, coeff, cols_per_block, multipole, n_cols, n_mo, n_own, n_rows, pair_index, t_own) &
      !$OMP PRIVATE(b)
      ALLOCATE (b(n_rows, n_mo))
      !$OMP DO SCHEDULE(STATIC) COLLAPSE(2)
      DO i_own = 1, n_own
         DO first = 1, n_cols, cols_per_block
            CALL rows_of_steep_functions([1, n_rows/n_rows_per_h], pair_index, coeff(:, :, i_own), &
                                         multipole(:, :, i_own), b)
            CALL zgemm('C', 'N', n_mo, MIN(cols_per_block, n_cols - first + 1), n_rows, z_one, &
                       b, n_rows, t_own(1, first, i_own), n_rows, z_zero, bt(1, first, i_own), n_mo)
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (b)
      !$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE adjoint_rows_times_matrix

! **************************************************************************************************
!> \brief X_pq(k) = Σ_s [B† T]_ps(k) B_sq(k) of a block of columns s, k of this rank; the exchange is
!>        Σ(k) = -[X(k) + X(k)†].
!> \param env all ranks; k belongs to the rank MODULO(k - 1, n_ranks)
!> \param h_limits first and last steep function of the columns s
!> \param pair_index index of the pair (c, h) in the multipoles
!> \param steep_coeff C_hq(k) of the steep functions h
!> \param multipole_own Q^c C(k), the rows B_(ch)q of the pairs
!> \param bt [B† T]_ps(k)
!> \param sigma_compensation Σ_nn(k) = -2 Re X_nn(k) is added
!> \param half_exchange X_pq(k) is added (zero size if only the bands are needed)
! **************************************************************************************************
   SUBROUTINE add_half_exchange_of_compensation(env, h_limits, pair_index, steep_coeff, &
                                                multipole_own, bt, sigma_compensation, half_exchange)
      TYPE(mp_para_env_type), INTENT(IN)                 :: env
      INTEGER, INTENT(IN)                                :: h_limits(2), pair_index(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: steep_coeff(:, :, :), &
                                                            multipole_own(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: bt(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: sigma_compensation(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: half_exchange(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_half_exchange_of_compensation'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: b(:, :, :)
      INTEGER                                            :: bands_per_thread, first, handle, i_kp, &
                                                            i_own, n, n_cols, n_mo, n_own, &
                                                            n_threads

      CALL timeset(routineN, handle)

      n_mo = SIZE(bt, 1)
      n_cols = SIZE(bt, 2)
      n_own = SIZE(bt, 3)
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      bands_per_thread = (n_mo + n_threads - 1)/n_threads
      ALLOCATE (b(n_cols, n_mo, n_own))
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(b, bands_per_thread, bt, env, h_limits, half_exchange, multipole_own) &
      !$OMP SHARED(n_cols, n_mo, n_own, pair_index, sigma_compensation, steep_coeff) &
      !$OMP PRIVATE(first, i_kp, i_own, n)
      !$OMP DO SCHEDULE(STATIC)
      DO i_own = 1, n_own
         i_kp = env%mepos + 1 + (i_own - 1)*env%num_pe
         CALL rows_of_steep_functions(h_limits, pair_index, steep_coeff(:, :, i_own), &
                                      multipole_own(:, :, i_own), b(:, :, i_own))
         DO n = 1, n_mo
            sigma_compensation(n, i_kp) = sigma_compensation(n, i_kp) - &
                                          2.0_dp*REAL(SUM(bt(n, :, i_own)*b(:, n, i_own)), KIND=dp)
         END DO
      END DO
      !$OMP END DO
      IF (SIZE(half_exchange) > 0) THEN
         !$OMP DO SCHEDULE(DYNAMIC) COLLAPSE(2)
         DO i_own = 1, n_own
            DO first = 1, n_mo, bands_per_thread
               CALL zgemm('N', 'N', n_mo, MIN(bands_per_thread, n_mo - first + 1), n_cols, z_one, &
                          bt(1, 1, i_own), n_mo, b(1, first, i_own), n_cols, z_one, &
                          half_exchange(1, first, i_own), n_mo)
            END DO
         END DO
         !$OMP END DO
      END IF
      !$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE add_half_exchange_of_compensation

! **************************************************************************************************
!> \brief Derivative of the energy with respect to the multipoles Q^c_hλ(k) of a block of steep
!>        functions h, k of this rank,
!>
!>           dE/dQ^c_hλ(k) = f Σ_n [B† T]_n(ch)(k) C_λn(k)
!>
!> \param factor f
!> \param h_limits first and last steep function h of the columns of B† T
!> \param pair_index index of the pair (c, h) in the multipoles
!> \param functions functions λ
!> \param coeff C_λn(k) of the functions λ
!> \param bt [B† T]_ns(k)
!> \param multipole_adjoint dE/dQ^c_hλ(k) is added
! **************************************************************************************************
   SUBROUTINE add_multipole_adjoint(factor, h_limits, pair_index, functions, coeff, bt, multipole_adjoint)
      REAL(KIND=dp), INTENT(IN)                          :: factor
      INTEGER, INTENT(IN)                                :: h_limits(2), pair_index(:, :), &
                                                            functions(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: coeff(:, :, :), bt(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: multipole_adjoint(:, :, :)

      INTEGER                                            :: first, h, i_own

      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) COLLAPSE(2) &
      !$OMP SHARED(bt, coeff, factor, functions, h_limits, multipole_adjoint, pair_index) PRIVATE(first)
      DO i_own = 1, SIZE(bt, 3)
         DO h = h_limits(1), h_limits(2)
            first = n_rows_per_h*(h - h_limits(1)) + 1
            multipole_adjoint(pair_index(:, h), functions, i_own) = &
               multipole_adjoint(pair_index(:, h), functions, i_own) + &
               factor*TRANSPOSE(MATMUL(coeff(:, :, i_own), bt(:, first + 1:first + n_lm_compensation, i_own)))
         END DO
      END DO
      !$OMP END PARALLEL DO

   END SUBROUTINE add_multipole_adjoint

! **************************************************************************************************
!> \brief 2 Re (ρᵛ|ĝ) of add_sigma_x_of_steep_functions,
!>
!>           -2 Re Σ_l ψᵛ_n(k, r_l)* Σ_R e^{ik·R} Σ_c W_lc(R) [t1_lh(R) (Q^c C(k))_hn + t2_l,ch(R)
!>           C_hn(k)],
!>
!>        t1_lh(k') = Σ_m ψᵛ_m(k', r_l) C_hm(k')*, t2_l,ch(k') = Σ_m ψᵛ_m(k', r_l) [Q^c
!>        C_occ(k')]_hm*,
!>        t(R) = 1/N_k Σ_k' e^{-ik'·R} t(k'), W_lc(R) = 1/N_q Σ_q e^{-iq·R} W_lc(q), W_lc(q) the
!>        potential
!>        of g_c at the RI-RS grid point l. Each MPI rank has a block of grid points and computes
!>        s_l(k) of all k there. With ψᵛ_n(k, r_l) = Σ_μ ϕ_μ(k, r_l) C_μn(k) the sum over l becomes
!>        z_μ(k) = Σ_l ϕ_μ(k, r_l)* s_l(k): s_l(k) and ϕ_μ(k, r_l) of all grid points are sent to the
!>        rank that owns k, which computes z(k) and contracts it with C(k).
!>        BLAS runs on one thread: the products are split into blocks of columns on the OpenMP
!>        threads.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param atom_positions R_a, in the cell
!> \param potential_of_compensation W_lc(q) of the grid points of this rank
!> \param first_own_point first grid point of this rank
!> \param own_coeff C(k) of the k of this rank
!> \param coeff_occ C_occ(k'), k' of the mesh of this rank
!> \param orbital_sign s_m(k) = ±1 of the occupied orbitals in the density matrix, indexed (m, k of
!>        this rank)
!> \param steep_coeff C_hn(k) of the linearly independent steep functions h, k of this rank
!> \param steep_coeff_occ C_hm(k') of the occupied bands, k' of the mesh of this rank
!> \param multipole_occ Σ_(λ expanded) Q^c_hλ C_λm(k'), k' of the mesh of this rank
!> \param multipole_own Σ_λ Q^c_hλ C_λn(k) of the k of this rank
!> \param valence_functions valence functions
!> \param ch_comp compensation Gaussian c of the pair (c, h)
!> \param ch_steep index of h in steep_coeff
!> \param ispin spin of the orbitals and of xi_own
!> \param charge_interaction added to W_lc(R) of every cell R, indexed (l of this rank, c)
!> \param sigma_valence_compensation 2 Re (ρᵛ|ĝ) part of Σ_n(k), k of this rank
!> \param matrices Σ_pq(k) = -[C(k)† Y(k) + Y(k)† C(k)]_pq, Y = z(k) B(k), is added, k of this rank
!>        (forces; zero size else)
!> \param multipole_all_occ Σ_λ Q^c_hλ C_λm(k), all λ, occupied bands, k of this rank (forces)
!> \param xi_own forces: Ξ_lμ(k) = dE/dϕ_μ(k, r_l) of E = s/(2N_k) Σ_kn Σ_n(k) through both pair
!>        densities, -s/N_k [S(k)* C_v,occ(k)ᵀ]_lμ, S(k) = s(k) B_occ(k), is added for the grid points
!>        of this rank, the valence functions μ and all k, indexed (l, μ, k, spin)
!> \param potential_adjoint forces: dE/dW_lc(q) of the grid points of this rank is added
!> \param multipole_adjoint forces: dE/dQ^c_hλ(k) through both pair densities, -2s/N_k [P(k) z1(k)]ᵀ
!>        with P = C_occ C_occ†, is added, k of this rank
! **************************************************************************************************
   SUBROUTINE valence_compensation_exchange(steep_env, atom_positions, potential_of_compensation, &
                                            first_own_point, own_coeff, coeff_occ, orbital_sign, &
                                            steep_coeff, steep_coeff_occ, multipole_occ, multipole_own, &
                                            valence_functions, ch_comp, ch_steep, &
                                            ispin, charge_interaction, &
                                            sigma_valence_compensation, matrices, &
                                            multipole_all_occ, xi_own, potential_adjoint, &
                                            multipole_adjoint)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN) :: potential_of_compensation(:, :, :)
      INTEGER, INTENT(IN)                                :: first_own_point
      COMPLEX(KIND=dp), INTENT(IN)                       :: own_coeff(:, :, :), coeff_occ(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: orbital_sign(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: steep_coeff(:, :, :), &
                                                            steep_coeff_occ(:, :, :), &
                                                            multipole_occ(:, :, :), &
                                                            multipole_own(:, :, :)
      INTEGER, INTENT(IN)                                :: valence_functions(:), ch_comp(:), &
                                                            ch_steep(:), ispin
      REAL(KIND=dp), INTENT(IN)                          :: charge_interaction(:, :)
      REAL(KIND=dp), INTENT(INOUT) :: sigma_valence_compensation(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: matrices(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: multipole_all_occ(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: xi_own(:, :, :, :), &
                                                            potential_adjoint(:, :, :), &
                                                            multipole_adjoint(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'valence_compensation_exchange'
      REAL(KIND=dp), PARAMETER :: elements_per_batch = 1.0E7_dp, s_elements_per_block = 6.0E6_dp

      COMPLEX(KIND=dp), ALLOCATABLE :: b(:, :), b_all_occ(:, :, :), b_occ(:, :, :), beta(:, :, :), &
         beta_k(:, :, :), beta_points(:, :, :), block_buffer(:), c_valence(:, :), &
         coeff_valence_occ(:, :, :), column_buffer(:), g_q(:, :, :), occ_z(:, :), &
         phi_own_k(:, :, :), psi(:, :), s(:, :, :), s_occ(:, :), s_own_k(:, :, :), &
         s_points(:, :, :), t(:, :, :), t_own_k(:, :, :), xi_k(:, :, :), xi_points(:, :, :), &
         y(:, :), z(:, :, :)
      INTEGER :: c, col, cols_per_block, first_h, first_l, handle, i_atom, i_cell, i_ch, i_kp, &
         i_local, last_l, m, mesh(3), n, n_batch, n_cells_bvk, n_ch, n_comp, n_grid, n_h, &
         n_h_per_block, n_kp, n_kp_scf, n_mo, n_occ, n_own, n_own_points, n_own_scf, n_steep, &
         n_threads, n_valence, row, rows_per_thread, shift_parity(3)
      INTEGER, ALLOCATABLE                               :: bvk_cells(:, :), ch_of_block(:), &
                                                            comp_of_block(:), owner_of_k(:), &
                                                            steep_of_block(:)
      LOGICAL                                            :: forces, keep_functions
      REAL(KIND=dp)                                      :: energy_scale
      REAL(KIND=dp), ALLOCATABLE :: column_positions(:, :), g_R(:, :, :), gamma_R(:, :, :), &
         image_sign(:, :, :), potential_R(:, :, :), t_R(:, :, :), u(:, :, :)
      TYPE(cell_to_k_grid_work_type)                     :: cells_to_k, cells_to_q
      TYPE(k_grid_to_cell_work_type)                     :: k_to_cells, q_to_cells
      TYPE(mp_para_env_type), POINTER                    :: env
      TYPE(nearest_cell_search_type)                     :: search

! s_l(k) of s_elements_per_block complex numbers (0.1 GB) of one rank at once; it is held up to four
! times: grid points of this rank, k of this rank and the send and receive buffers

      CALL timeset(routineN, handle)

      env => steep_env%para_env
      n_valence = SIZE(valence_functions)
      n_mo = SIZE(own_coeff, 2)
      n_occ = SIZE(coeff_occ, 2)
      n_kp_scf = steep_env%n_density_kpoints
      n_kp = steep_env%nkp
      n_own = SIZE(own_coeff, 3)
      n_own_points = SIZE(potential_of_compensation, 1)
      n_comp = SIZE(potential_of_compensation, 2)
      n_grid = SIZE(steep_env%ri_rs%grid_points, 2)
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      ALLOCATE (owner_of_k(n_kp))
      owner_of_k(:) = [(MODULO(i_kp - 1, env%num_pe), i_kp=1, n_kp)]

      ! one cell R, 0 <= R_i < N_i, of every class R + N L; Fourier phases between them and the k mesh
      mesh = steep_env%mesh
      n_cells_bvk = PRODUCT(mesh)
      ALLOCATE (bvk_cells(3, n_cells_bvk))
      DO i_cell = 1, n_cells_bvk
         bvk_cells(:, i_cell) = cell_of_class(i_cell, mesh)
      END DO
      ! A mesh shifted by half a spacing (even Monkhorst-Pack) makes W_lc(R) e^{ik·R} t(R) change
      ! sign under R → R + N_i a_i: each grid point takes the cell nearest to it.
      shift_parity(:) = shift_parity_of_mesh(mesh, steep_env%ri_rs_kp%qpoints%xkp(:, 1))
      CALL k_grid_to_cell_prepare(q_to_cells, steep_env%ri_rs_kp%qpoints%xkp(:, 1:n_cells_bvk), mesh, bvk_cells)
      CALL k_grid_to_cell_prepare(k_to_cells, steep_env%xkp(:, 1:n_kp_scf), mesh, bvk_cells, &
                                  weights=[(1.0_dp/REAL(n_cells_bvk, dp), i_kp=1, n_kp_scf)], &
                                  allow_incomplete=.TRUE.)
      CALL cell_to_k_grid_prepare(cells_to_k, bvk_cells, steep_env%xkp(:, 1:n_kp_scf), mesh)
      ! E = s/(2N_k) Σ_kn Σ_n(k) = -s/N_k Re Σ_kn Σ_l ψᵛ_n(k, r_l)* S_ln(k)
      forces = PRESENT(xi_own)
      IF (forces) THEN
         CALL cell_to_k_grid_prepare(cells_to_q, bvk_cells, steep_env%ri_rs_kp%qpoints%xkp(:, 1:n_cells_bvk), mesh)
      END IF
      energy_scale = steep_env%exchange_prefactor/REAL(n_cells_bvk, dp)
      n_own_scf = SIZE(coeff_occ, 3)
      ALLOCATE (coeff_valence_occ(n_valence, n_occ, n_own_scf))
      coeff_valence_occ(:, :, :) = coeff_occ(valence_functions, :, :)
      IF (n_kp > n_kp_scf .OR. ANY(shift_parity == 1)) THEN
         CALL prepare_nearest_cell_search(search, steep_env%ri_rs%cell%hmat, steep_env%ri_rs%cell%perd, mesh)
      END IF

      ! ϕ_μ(k, r_l) of the valence functions at all grid points for the k of this rank
      ! SCF steps of Hartree-Fock: the same functions, grid points and k in every step
      keep_functions = ASSOCIATED(steep_env%compensation_coulomb) .AND. .NOT. forces .AND. n_kp == n_kp_scf
      IF (keep_functions) CALL MOVE_ALLOC(steep_env%compensation_coulomb%valence_functions_at_grid, phi_own_k)
      IF (.NOT. ALLOCATED(phi_own_k)) THEN
         CALL ao_bloch_sums_on_grid(steep_env%ri_rs_kp, phi_own_k, &
                                    xkp=steep_env%xkp(:, [(i_kp, i_kp=env%mepos + 1, n_kp, env%num_pe)]))
      END IF
      IF (forces) ALLOCATE (xi_k(n_grid, n_valence, n_own), SOURCE=z_zero)
      rows_per_thread = (n_grid + n_threads - 1)/n_threads

      ! blocks of steep functions h with their pairs (c, h): s_l(k) of all steep functions at once can
      ! need more memory than an MPI rank has; the same blocks on all ranks
      n_h_per_block = MAX(1, INT(s_elements_per_block/ &
                                 (REAL(1 + n_lm_compensation, dp)* &
                                  MAX(REAL((n_grid + env%num_pe - 1)/env%num_pe, dp)*REAL(n_kp, dp), &
                                      REAL(n_grid, dp)*REAL((n_kp + env%num_pe - 1)/env%num_pe, dp)))))
      DO first_h = 1, SIZE(steep_coeff, 1), n_h_per_block
         n_h = MIN(n_h_per_block, SIZE(steep_coeff, 1) - first_h + 1)
         n_ch = COUNT(ch_steep >= first_h .AND. ch_steep < first_h + n_h)
         ALLOCATE (ch_of_block(n_ch), comp_of_block(n_ch), steep_of_block(n_ch), &
                   column_positions(3, n_h + n_ch))
         ch_of_block(:) = PACK([(i_ch, i_ch=1, SIZE(ch_steep))], &
                               ch_steep >= first_h .AND. ch_steep < first_h + n_h)
         n_steep = n_h + n_ch
         comp_of_block(:) = ch_comp(ch_of_block)
         steep_of_block(:) = ch_steep(ch_of_block) - first_h + 1
         DO i_ch = 1, n_ch
            i_atom = (comp_of_block(i_ch) - 1)/n_lm_compensation + 1
            column_positions(:, i_ch) = atom_positions(:, i_atom)
            column_positions(:, n_ch + steep_of_block(i_ch)) = atom_positions(:, i_atom)
         END DO
         ! B_occ(k) = [C_h,occ(k); Q^c C_occ(k)] of the density matrix, Q^c of the expanded functions;
         ! forces: the same of all functions
         ALLOCATE (b_occ(n_steep, n_occ, n_own_scf))
         b_occ(1:n_h, :, :) = steep_coeff_occ(first_h:first_h + n_h - 1, :, :)
         b_occ(n_h + 1:, :, :) = multipole_occ(ch_of_block, :, :)
         IF (forces) THEN
            ALLOCATE (b_all_occ(n_steep, n_occ, n_own_scf))
            b_all_occ(1:n_ch, :, :) = multipole_all_occ(ch_of_block, :, :)
            b_all_occ(n_ch + 1:, :, :) = b_occ(1:n_h, :, :)
         END IF
         n_batch &
            = MAX(1, &
                  MIN(n_own_points, &
                      INT(elements_per_batch/(REAL(MAX(n_steep, n_valence), &
                                                   dp)*REAL(MAX(n_kp, n_cells_bvk), dp)))))
         ALLOCATE (image_sign(n_batch, SIZE(atom_positions, 2), n_cells_bvk))
         ALLOCATE (potential_R(n_batch, n_comp, n_cells_bvk), t(n_batch, n_steep, n_kp_scf), &
                   t_R(n_batch, n_steep, n_cells_bvk), u(n_batch, n_steep, n_cells_bvk), &
                   s(n_batch, n_steep, n_kp))
         IF (forces) THEN
            ALLOCATE (beta(n_batch, n_steep, n_kp_scf), gamma_R(n_batch, n_steep, n_cells_bvk), &
                      g_R(n_batch, n_comp, n_cells_bvk), g_q(n_batch, n_comp, n_cells_bvk), &
                      beta_k(n_grid, n_steep, n_own_scf), beta_points(n_own_points, n_steep, n_kp_scf))
         END IF
         ! t(k') = [t1, t2] of all grid points and the k' of this rank
         ! forces: β(k) = ψ(k)* B_occ(k)ᵀ, B_occ of all functions
         ALLOCATE (t_own_k(n_grid, n_steep, n_own_scf))
         !$OMP PARALLEL DEFAULT(NONE) &
         !$OMP SHARED(b_all_occ, b_occ, beta_k, coeff_valence_occ, forces, n_grid, n_occ, n_own_scf) &
         !$OMP SHARED(n_steep, n_valence, orbital_sign, phi_own_k, rows_per_thread, t_own_k) &
         !$OMP PRIVATE(i_local, m, n, psi, row)
         ALLOCATE (psi(rows_per_thread, n_occ))
         !$OMP DO SCHEDULE(STATIC) COLLAPSE(2)
         DO i_local = 1, n_own_scf
            DO row = 1, n_grid, rows_per_thread
               n = MIN(rows_per_thread, n_grid - row + 1)
               CALL zgemm('N', 'N', n, n_occ, n_valence, z_one, phi_own_k(row, 1, i_local), n_grid, &
                          coeff_valence_occ(1, 1, i_local), n_valence, z_zero, psi, rows_per_thread)
               DO m = 1, n_occ
                  psi(1:n, m) = orbital_sign(m, i_local)*psi(1:n, m)
               END DO
               CALL zgemm('N', 'C', n, n_steep, n_occ, z_one, psi, rows_per_thread, &
                          b_occ(1, 1, i_local), n_steep, z_zero, t_own_k(row, 1, i_local), n_grid)
               IF (forces) THEN
                  psi(1:n, :) = CONJG(psi(1:n, :))
                  CALL zgemm('N', 'T', n, n_steep, n_occ, z_one, psi, rows_per_thread, &
                             b_all_occ(1, 1, i_local), n_steep, z_zero, beta_k(row, 1, i_local), n_grid)
               END IF
            END DO
         END DO
         !$OMP END DO
         DEALLOCATE (psi)
         !$OMP END PARALLEL
         ! then of the grid points of this rank and all k'; s_points holds t(k') until s(k) replaces it
         ALLOCATE (s_points(n_own_points, n_steep, n_kp))
         CALL exchange_grid_blocks_and_columns(env, owner_of_k(1:n_kp_scf), t_own_k, &
                                               s_points(:, :, 1:n_kp_scf), to_blocks=.TRUE., &
                                               column_buffer=column_buffer, block_buffer=block_buffer)
         DEALLOCATE (t_own_k)
         IF (forces) THEN
            CALL exchange_grid_blocks_and_columns(env, owner_of_k, beta_k, beta_points, to_blocks=.TRUE., &
                                                  column_buffer=column_buffer, block_buffer=block_buffer)
            DEALLOCATE (beta_k)
         END IF
         DO first_l = first_own_point, first_own_point + n_own_points - 1, n_batch
            last_l = MIN(first_own_point + n_own_points - 1, first_l + n_batch - 1)
            n = last_l - first_l + 1
            row = first_l - first_own_point + 1
            ! W_lc(R) of the grid points of this batch
            potential_R(n + 1:, :, :) = 0.0_dp
            CALL k_grid_to_cell_execute(q_to_cells, &
                                        potential_of_compensation(first_l - first_own_point + 1: &
                                                                  last_l - first_own_point + 1, :, :), &
                                        values_real=potential_R(1:n, :, :))
            ! W_lc(R + N L) = (-1)^(L·shift_parity) W_lc(R): the cell nearest to r_l - R_a counts
            image_sign(:, :, :) = 1.0_dp
            IF (ANY(shift_parity == 1)) THEN
               CALL sign_of_nearest_cells(steep_env, search, steep_env%ri_rs%grid_points(:, first_l:last_l), &
                                          atom_positions, shift_parity, image_sign(1:n, :, :))
            END IF
            DO i_cell = 1, n_cells_bvk
               DO c = 1, n_comp
                  potential_R(1:n, c, i_cell) = potential_R(1:n, c, i_cell) + &
                                                charge_interaction(first_l - first_own_point + 1: &
                                                                   last_l - first_own_point + 1, c)
                  potential_R(:, c, i_cell) = image_sign(:, (c - 1)/n_lm_compensation + 1, i_cell)*potential_R(:, c, i_cell)
               END DO
            END DO
            ! t(R), real because of time reversal; rows after n stay zero
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) SHARED(n, n_kp_scf, row, s_points, t)
            DO i_kp = 1, n_kp_scf
               t(1:n, :, i_kp) = s_points(row:row + n - 1, :, i_kp)
               t(n + 1:, :, i_kp) = z_zero
            END DO
            !$OMP END PARALLEL DO
            CALL k_grid_to_cell_execute(k_to_cells, t, values_real=t_R)
            ! u1_l,ch(R) = W_lc(R) t1_lh(R), u2_lh(R) = Σ_c W_lc(R) t2_l,ch(R)
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
            !$OMP SHARED(comp_of_block, steep_of_block, n_cells_bvk, n_ch, n_h, potential_R, t_R, u) PRIVATE(i_ch)
            DO i_cell = 1, n_cells_bvk
               u(:, n_ch + 1:, i_cell) = 0.0_dp
               DO i_ch = 1, n_ch
                  u(:, i_ch, i_cell) = potential_R(:, comp_of_block(i_ch), i_cell)*t_R(:, steep_of_block(i_ch), &
                                                                                       i_cell)
                  u(:, n_ch + steep_of_block(i_ch), i_cell) = u(:, n_ch + steep_of_block(i_ch), i_cell) &
                                                              + potential_R(:, comp_of_block(i_ch), i_cell) &
                                                              *t_R(:, n_h + i_ch, i_cell)
               END DO
            END DO
            !$OMP END PARALLEL DO
            ! s(k) = Σ_R e^{ik·R} u(R) for all k: first the k mesh,
            ! where all cells R + N L have the same e^{ik·R} u(R)
            CALL cell_to_k_grid_fft(u, bvk_cells, steep_env%xkp(:, 1:n_kp_scf), mesh, &
                                    s(:, :, 1:n_kp_scf), work=cells_to_k)
            ! k off the mesh (band path): the cells nearest to r_l - R_a
            IF (n_kp > n_kp_scf) THEN
               CALL bloch_sums_of_nearest_cells(steep_env, search, &
                                                steep_env%ri_rs%grid_points(:, first_l:last_l), &
                                                column_positions, CMPLX(u, KIND=dp), steep_env%xkp(:, n_kp_scf + 1:n_kp), &
                                                shift_parity_of_mesh(mesh, steep_env%xkp(:, 1)), &
                                                s(:, :, n_kp_scf + 1:))
            END IF
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) SHARED(n, n_kp, row, s, s_points)
            DO i_kp = 1, n_kp
               s_points(row:row + n - 1, :, i_kp) = s(1:n, :, i_kp)
            END DO
            !$OMP END PARALLEL DO
            IF (.NOT. forces) CYCLE
            ! dE/dW_lc(R) = -s/N_k Σ_(h of c) [t1_lh(R) γ1_l,ch(R) + t2_l,ch(R) γ2_lh(R)],
            ! γ(R) = Σ_k e^{ik·R} β(k)
            beta(n + 1:, :, :) = z_zero
            beta(1:n, :, :) = REAL(n_cells_bvk, dp)*CONJG(beta_points(row:row + n - 1, :, :))
            CALL k_grid_to_cell_execute(k_to_cells, beta, values_real=gamma_R)
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
            !$OMP SHARED(comp_of_block, steep_of_block, energy_scale, g_R, gamma_R, n_cells_bvk, n_ch, n_h, t_R) &
            !$OMP PRIVATE(i_ch)
            DO i_cell = 1, n_cells_bvk
               g_R(:, :, i_cell) = 0.0_dp
               DO i_ch = 1, n_ch
                  g_R(:, comp_of_block(i_ch), i_cell) = g_R(:, comp_of_block(i_ch), i_cell) - energy_scale* &
                                                        (t_R(:, steep_of_block(i_ch), i_cell)*gamma_R(:, i_ch, i_cell) + &
                                                         t_R(:, n_h + i_ch, i_cell)*gamma_R(:, n_ch + steep_of_block(i_ch), i_cell))
               END DO
            END DO
            !$OMP END PARALLEL DO
            DO i_cell = 1, n_cells_bvk
               DO c = 1, n_comp
                  g_R(:, c, i_cell) = image_sign(:, (c - 1)/n_lm_compensation + 1, i_cell)*g_R(:, c, i_cell)
               END DO
            END DO
            ! dE/dW_lc(q) = Σ_R e^{-iq·R}/N_q dE/dW_lc(R)
            CALL cell_to_k_grid_fft(g_R, bvk_cells, steep_env%ri_rs_kp%qpoints%xkp(:, 1:n_cells_bvk), mesh, g_q, &
                                    work=cells_to_q)
            potential_adjoint(row:row + n - 1, :, :) = potential_adjoint(row:row + n - 1, :, :) + &
                                                       CONJG(g_q(1:n, :, :))/REAL(n_cells_bvk, dp)
         END DO
         ! z(k) = Σ_l ϕ(k, r_l)* s_l(k) on the rank that owns k, blocks of columns on the threads
         ALLOCATE (s_own_k(n_grid, n_steep, n_own))
         CALL exchange_grid_blocks_and_columns(env, owner_of_k, s_own_k, s_points, to_blocks=.FALSE., &
                                               column_buffer=column_buffer, block_buffer=block_buffer)
         DEALLOCATE (s_points)
         ALLOCATE (z(n_valence, n_steep, n_own))
         cols_per_block = (n_steep + n_threads - 1)/n_threads
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) COLLAPSE(2) &
         !$OMP SHARED(cols_per_block, n_grid, n_own, n_steep, n_valence, phi_own_k, s_own_k, z)
         DO i_local = 1, n_own
            DO col = 1, n_steep, cols_per_block
               CALL zgemm('C', 'N', n_valence, MIN(cols_per_block, n_steep - col + 1), n_grid, z_one, &
                          phi_own_k(1, 1, i_local), n_grid, s_own_k(1, col, i_local), n_grid, z_zero, &
                          z(1, col, i_local), n_valence)
            END DO
         END DO
         !$OMP END PARALLEL DO
         IF (forces) THEN
            ! Ξ(k) += -s/N_k [s(k) B_occ(k)]* C_v,occ(k)ᵀ
            !$OMP PARALLEL DEFAULT(NONE) &
            !$OMP SHARED(b_all_occ, coeff_valence_occ, energy_scale, n_grid, n_occ, n_own, n_steep) &
            !$OMP SHARED(n_valence, rows_per_thread, s_own_k, xi_k) PRIVATE(i_local, n, row, s_occ)
            ALLOCATE (s_occ(rows_per_thread, n_occ))
            !$OMP DO SCHEDULE(STATIC) COLLAPSE(2)
            DO i_local = 1, n_own
               DO row = 1, n_grid, rows_per_thread
                  n = MIN(rows_per_thread, n_grid - row + 1)
                  CALL zgemm('N', 'N', n, n_occ, n_steep, z_one, s_own_k(row, 1, i_local), n_grid, &
                             b_all_occ(1, 1, i_local), n_steep, z_zero, s_occ, rows_per_thread)
                  s_occ(1:n, :) = CONJG(s_occ(1:n, :))
                  CALL zgemm('N', 'T', n, n_valence, n_occ, CMPLX(-energy_scale, 0.0_dp, KIND=dp), s_occ, &
                             rows_per_thread, coeff_valence_occ(1, 1, i_local), n_valence, z_one, &
                             xi_k(row, 1, i_local), n_grid)
               END DO
            END DO
            !$OMP END DO
            DEALLOCATE (s_occ)
            !$OMP END PARALLEL
            DEALLOCATE (b_all_occ, beta_points)
         END IF
         DEALLOCATE (s_own_k)

         ! -2 Re Σ_μ C_μn(k)* [z1(k) Q^c C(k) + z2(k) C_h(k)]_μn
         ALLOCATE (b(n_steep, n_mo), y(n_valence, n_mo), c_valence(n_valence, n_mo))
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(ch_of_block, env, first_h, multipole_own, n_ch, n_valence, n_h) &
         !$OMP SHARED(n_mo, n_own, n_steep) &
         !$OMP SHARED(own_coeff, steep_coeff) &
         !$OMP SHARED(matrices, sigma_valence_compensation) &
         !$OMP SHARED(valence_functions, z) PRIVATE(b, c_valence, i_kp, y)
         DO i_local = 1, n_own
            i_kp = env%mepos + 1 + (i_local - 1)*env%num_pe
            b(1:n_ch, :) = multipole_own(ch_of_block, :, i_local)
            b(n_ch + 1:, :) = steep_coeff(first_h:first_h + n_h - 1, :, i_local)
            CALL zgemm('N', 'N', n_valence, n_mo, n_steep, z_one, z(1, 1, i_local), n_valence, b, n_steep, &
                       z_zero, y, n_valence)
            c_valence(:, :) = own_coeff(valence_functions, :, i_local)
            sigma_valence_compensation(:, i_kp) = sigma_valence_compensation(:, i_kp) - &
                                                  2.0_dp*REAL(SUM(CONJG(c_valence)*y, &
                                                                  DIM=1), KIND=dp)
            IF (SIZE(matrices) > 0) THEN
               CALL zgemm('C', 'N', n_mo, n_mo, n_valence, z_mone, c_valence, &
                          n_valence, y, n_valence, z_one, matrices(:, :, i_local), n_mo)
               CALL zgemm('C', 'N', n_mo, n_mo, n_valence, z_mone, y, n_valence, &
                          c_valence, n_valence, z_one, matrices(:, :, i_local), n_mo)
            END IF
         END DO
         !$OMP END PARALLEL DO
         IF (forces) THEN
            ! dE/dQ(k) = -2s/N_k [C_occ C_occ† z1(k)]ᵀ
            ALLOCATE (occ_z(n_occ, n_ch))
            DO i_local = 1, n_own
               c_valence(:, :) = own_coeff(valence_functions, :, i_local)
               CALL zgemm('C', 'N', n_occ, n_ch, n_valence, z_one, c_valence, n_valence, &
                          z(1, 1, i_local), n_valence, z_zero, occ_z, n_occ)
               multipole_adjoint(ch_of_block, :, i_local) = multipole_adjoint(ch_of_block, :, i_local) - &
                                                        2.0_dp*energy_scale*TRANSPOSE(MATMUL(own_coeff(:, 1:n_occ, i_local), occ_z))
            END DO
            DEALLOCATE (beta, g_q, g_R, gamma_R, occ_z)
         END IF
         DEALLOCATE (b, b_occ, c_valence, ch_of_block, column_positions, comp_of_block, steep_of_block, &
                     image_sign, potential_R, s, t, t_R, u, y, z)
      END DO
      IF (forces) THEN
         ALLOCATE (xi_points(n_own_points, n_valence, n_kp))
         CALL exchange_grid_blocks_and_columns(env, owner_of_k, xi_k, xi_points, to_blocks=.TRUE., &
                                               column_buffer=column_buffer, block_buffer=block_buffer)
         xi_own(:, :, :, ispin) = xi_own(:, :, :, ispin) + xi_points
      END IF
      CALL k_grid_to_cell_release(q_to_cells)
      CALL k_grid_to_cell_release(k_to_cells)
      CALL cell_to_k_grid_release(cells_to_k)
      IF (forces) CALL cell_to_k_grid_release(cells_to_q)
      IF (keep_functions) CALL MOVE_ALLOC(phi_own_k, steep_env%compensation_coulomb%valence_functions_at_grid)

      CALL timestop(handle)

   END SUBROUTINE valence_compensation_exchange

! **************************************************************************************************
!> \brief Ranks that compute the quantities of the solved q points and their partners -q: the
!>        owner of q, MOD(q, P).
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param owner_of_q rank of every q of the mesh
! **************************************************************************************************
   SUBROUTINE owners_of_q_and_minus_q(steep_env, owner_of_q)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: owner_of_q(:)

      INTEGER                                            :: i_q, n_q
      INTEGER, ALLOCATABLE                               :: claims_of_q(:)

      n_q = steep_env%ri_rs_kp%nkp
      ALLOCATE (owner_of_q(n_q), claims_of_q(n_q), SOURCE=0)
      DO i_q = 1, n_q
         IF (.NOT. is_q_of_this_rank(steep_env, i_q)) CYCLE
         owner_of_q(i_q) = steep_env%para_env%mepos
         claims_of_q(i_q) = 1
         IF (steep_env%ri_rs_kp%index_of_minus_q(i_q) /= i_q) THEN
            owner_of_q(steep_env%ri_rs_kp%index_of_minus_q(i_q)) = steep_env%para_env%mepos
            claims_of_q(steep_env%ri_rs_kp%index_of_minus_q(i_q)) = 1
         END IF
      END DO
      CALL steep_env%para_env%sum(owner_of_q)
      CALL steep_env%para_env%sum(claims_of_q)
      CPASSERT(ALL(claims_of_q == 1))

   END SUBROUTINE owners_of_q_and_minus_q

! **************************************************************************************************
!> \brief True for a solved q point (stored, -q gives the complex conjugate) of this rank.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param i_q index of q in the q mesh
!> \return q is computed by this rank
! **************************************************************************************************
   LOGICAL FUNCTION is_q_of_this_rank(steep_env, i_q)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      INTEGER, INTENT(IN)                                :: i_q

      is_q_of_this_rank = steep_env%ri_rs_kp%local_index_of_q(i_q) /= 0 .AND. &
                          MODULO(i_q, steep_env%para_env%num_pe) == steep_env%para_env%mepos

   END FUNCTION is_q_of_this_rank

! **************************************************************************************************
!> \brief Coulomb potential at the RI-RS grid points of functions f from the fit coefficients
!>        a(q) = M(q)⁻¹ (φ|v|f)(q) of their potential,
!>
!>           W_lf(q) = Σ_P Z_lP(q) a_Pf(q).
!>
!>        The functions are real in real space, W_f(-q) = W_f(q)*. W is computed for the q of this
!>        rank and all grid points and sent (all-to-all) to the ranks that own blocks of grid points:
!>        every rank receives W of its grid points for all q.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param potential_fit a_Pf(q) of the stored q points, indexed (P, function, local q)
!> \param first_own_point first grid point of this rank
!> \param potential_own W_lf(q) of the grid points first_own_point, ... of this rank
! **************************************************************************************************
   SUBROUTINE coulomb_potential_at_grid_points(steep_env, potential_fit, first_own_point, &
                                               potential_own)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: potential_fit(:, :, :)
      INTEGER, INTENT(OUT)                               :: first_own_point
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: potential_own(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'coulomb_potential_at_grid_points'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: block_buffer(:), column_buffer(:), &
                                                            potential(:, :, :)
      INTEGER                                            :: handle, i_own, i_q, i_z, n_grid, n_q
      INTEGER, ALLOCATABLE                               :: first_point(:), own_q(:), owner_of_q(:)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => steep_env%para_env
      n_grid = steep_env%ri_rs%n_grid_points
      n_q = steep_env%ri_rs_kp%nkp
      CALL owners_of_q_and_minus_q(steep_env, owner_of_q)
      ALLOCATE (own_q(COUNT(owner_of_q == env%mepos)))
      own_q(:) = PACK([(i_q, i_q=1, n_q)], owner_of_q == env%mepos)

      ! W(q) of the own q for all grid points
      ALLOCATE (potential(n_grid, SIZE(potential_fit, 2), SIZE(own_q)))
      DO i_own = 1, SIZE(own_q)
         i_q = own_q(i_own)
         IF (.NOT. is_q_of_this_rank(steep_env, i_q)) CYCLE
         i_z = steep_env%ri_rs_kp%local_index_of_q(i_q)
         potential(:, :, i_own) = MATMUL(steep_env%ri_rs_kp%Z_lP_q(:, :, i_z), &
                                         potential_fit(:, :, i_z))
         IF (steep_env%ri_rs_kp%index_of_minus_q(i_q) /= i_q) THEN
            potential(:, :, FINDLOC(own_q, steep_env%ri_rs_kp%index_of_minus_q(i_q), 1)) = &
               CONJG(potential(:, :, i_own))
         END IF
      END DO

      ALLOCATE (first_point(env%num_pe + 1))
      first_point(:) = first_grid_point_of_ranks(n_grid, env%num_pe)
      first_own_point = first_point(env%mepos + 1)
      ALLOCATE (potential_own(first_point(env%mepos + 2) - first_own_point, SIZE(potential_fit, 2), n_q))
      CALL exchange_grid_blocks_and_columns(env, owner_of_q, potential, potential_own, to_blocks=.TRUE., &
                                            column_buffer=column_buffer, block_buffer=block_buffer)

      CALL timestop(handle)

   END SUBROUTINE coulomb_potential_at_grid_points

! **************************************************************************************************
!> \brief Derivatives of E through W_lc(q) = Σ_P Z_lP(q) a_Pc(q), a = M(q)⁺ U(q), U = (φ|v|g_c)(q)
!>        of coulomb_potential_at_grid_points. With dE = Re Σ_q Σ_lc A_lc(q) dW_lc(q) over the mesh
!>        and A_eff = A(q) + A(-q)* of a solved q of weight w (2 if -q ≠ q, else 1), Λ = Zᵀ A_eff:
!>
!>           dE/dZ:  R(q) += N_k/(2w) [A_eff aᵀ]*,        (dE = 1/N_k Σ_q w 2 Re Σ R* dZ)
!>           dE/dM:  Γ(q) += N_k/w F[X],  X = (Λ Uᵀ)ᵀ,   (dE = 1/N_k Σ_q w Re Tr[Γ dM])
!>           dE/dU:  Y = (M⁺)* Λ, dE = Re Σ_q Σ_Pc Y_Pc dU_Pc,
!>
!>        F the derivative of the regularized inverse (regularized_metric_inverse_adjoint). The U
!>        term gives forces and stress in coulomb_of_ri_functions_and_compensation_gaussians.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param qs_env AO and RI basis sets and atoms
!> \param potential_fit a(q) of the solved q of this rank, indexed (P, c, local q)
!> \param potential_adjoint A_lc(q) of the grid points of this rank, all q
!> \param chi_z_adjoint R(q), (l, P, local q)
!> \param gamma_metric Γ(q), (P, Q, local q)
!> \param dE_dR dE/dR_A of this rank is added
!> \param virial -dE/dε of this rank is added
! **************************************************************************************************
   SUBROUTINE compensation_potential_adjoint(steep_env, qs_env, potential_fit, potential_adjoint, &
                                             chi_z_adjoint, gamma_metric, dE_dR, virial)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: potential_fit(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: potential_adjoint(:, :, :), &
                                                            chi_z_adjoint(:, :, :), &
                                                            gamma_metric(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compensation_potential_adjoint'

      COMPLEX(KIND=dp), ALLOCATABLE :: adjoint_eigenbasis(:, :), adjoint_fit(:, :, :), &
         adjoint_of_q(:, :, :), block_buffer(:), column_buffer(:), coulomb(:, :, :), &
         lambda_fit(:, :, :), metric_adjoint(:, :), product_matrix(:, :)
      INTEGER                                            :: handle, i_minus_q, i_own, i_q, i_z, j, &
                                                            n_q, n_RI
      INTEGER, ALLOCATABLE                               :: own_q(:), owner_of_q(:)
      REAL(KIND=dp)                                      :: n_k
      REAL(KIND=dp), ALLOCATABLE                         :: f_lambda(:), weight(:)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => steep_env%para_env
      n_q = steep_env%ri_rs_kp%nkp
      n_k = REAL(n_q, dp)
      n_RI = steep_env%ri_rs_kp%n_RI
      CALL owners_of_q_and_minus_q(steep_env, owner_of_q)
      ALLOCATE (own_q(COUNT(owner_of_q == env%mepos)))
      own_q(:) = PACK([(i_q, i_q=1, n_q)], owner_of_q == env%mepos)
      ALLOCATE (adjoint_of_q(steep_env%ri_rs%n_grid_points, SIZE(potential_adjoint, 2), &
                             SIZE(own_q)))
      CALL exchange_grid_blocks_and_columns(env, owner_of_q, adjoint_of_q, potential_adjoint, &
                                            to_blocks=.FALSE., &
                                            column_buffer=column_buffer, block_buffer=block_buffer)

      ALLOCATE (lambda_fit, adjoint_fit, MOLD=potential_fit)
      ALLOCATE (weight(SIZE(potential_fit, 3)), f_lambda(n_RI), &
                product_matrix(n_RI, SIZE(potential_fit, 2)))
      adjoint_fit(:, :, :) = z_zero
      DO i_own = 1, SIZE(own_q)
         i_q = own_q(i_own)
         IF (.NOT. is_q_of_this_rank(steep_env, i_q)) CYCLE
         i_z = steep_env%ri_rs_kp%local_index_of_q(i_q)
         weight(i_z) = 1.0_dp
         IF (steep_env%ri_rs_kp%index_of_minus_q(i_q) /= i_q) THEN
            weight(i_z) = 2.0_dp
            i_minus_q = FINDLOC(own_q, steep_env%ri_rs_kp%index_of_minus_q(i_q), 1)
            adjoint_of_q(:, :, i_own) = adjoint_of_q(:, :, i_own) + &
                                        CONJG(adjoint_of_q(:, :, i_minus_q))
         END IF
         chi_z_adjoint(:, :, i_z) = chi_z_adjoint(:, :, i_z) + n_k/(2.0_dp*weight(i_z))* &
                                    CONJG(MATMUL(adjoint_of_q(:, :, i_own), TRANSPOSE(potential_fit(:, :, i_z))))
         lambda_fit(:, :, i_z) = MATMUL(TRANSPOSE(steep_env%ri_rs_kp%Z_lP_q(:, :, i_z)), &
                                        adjoint_of_q(:, :, i_own))
         ! Y = (M⁺)* Λ = V* f(λ) Vᵀ Λ
         ASSOCIATE (V => steep_env%ri_rs_kp%metric_vectors(:, :, i_z))
            f_lambda(:) = regularized_inverse_eigenvalues( &
                          steep_env%ri_rs_kp%metric_eigenvalues(:, i_z), &
                          steep_env%ri_rs_kp%regularization_RI)
            product_matrix(:, :) = MATMUL(TRANSPOSE(V), lambda_fit(:, :, i_z))
            DO j = 1, SIZE(product_matrix, 2)
               product_matrix(:, j) = f_lambda*product_matrix(:, j)
            END DO
            adjoint_fit(:, :, i_z) = MATMUL(CONJG(V), product_matrix)
         END ASSOCIATE
      END DO
      DEALLOCATE (adjoint_of_q)

      CALL coulomb_of_ri_functions_and_compensation_gaussians(steep_env, qs_env, coulomb, &
                                                              adjoint_fit, dE_dR, virial)
      ALLOCATE (metric_adjoint(n_RI, n_RI), adjoint_eigenbasis(n_RI, n_RI))
      DO i_q = 1, n_q
         IF (.NOT. is_q_of_this_rank(steep_env, i_q)) CYCLE
         i_z = steep_env%ri_rs_kp%local_index_of_q(i_q)
         ! G = (Λ Uᵀ)ᵀ in the eigenbasis of M
         metric_adjoint(:, :) = TRANSPOSE(MATMUL(lambda_fit(:, :, i_z), TRANSPOSE(coulomb(:, :, i_z))))
         ASSOCIATE (V => steep_env%ri_rs_kp%metric_vectors(:, :, i_z))
            CALL similarity_transform(V, .TRUE., metric_adjoint, adjoint_eigenbasis)
            CALL regularized_metric_inverse_adjoint(steep_env%ri_rs_kp%metric_eigenvalues(:, i_z), &
                                                    steep_env%ri_rs_kp%regularization_RI, &
                                                    adjoint_eigenbasis, metric_adjoint)
            adjoint_eigenbasis(:, :) = metric_adjoint
            CALL similarity_transform(V, .FALSE., adjoint_eigenbasis, metric_adjoint)
         END ASSOCIATE
         gamma_metric(:, :, i_z) = gamma_metric(:, :, i_z) + n_k/weight(i_z)*metric_adjoint
      END DO

      CALL timestop(handle)

   END SUBROUTINE compensation_potential_adjoint

! **************************************************************************************************
!> \brief First grid point of the block of RI-RS grid points of every rank, and n_grid + 1.
!> \param n_grid number of grid points
!> \param n_rank number of ranks
!> \return first grid point of ranks 0, ..., n_rank - 1, then n_grid + 1
! **************************************************************************************************
   PURE FUNCTION first_grid_point_of_ranks(n_grid, n_rank) RESULT(first_point)
      INTEGER, INTENT(IN)                                :: n_grid, n_rank
      INTEGER                                            :: first_point(n_rank + 1)

      INTEGER                                            :: i_rank

      first_point(:) = [(1 + INT(INT(n_grid, int_8)*i_rank/n_rank), i_rank=0, n_rank)]

   END FUNCTION first_grid_point_of_ranks

! **************************************************************************************************
!> \brief Moves an array of grid points l, functions f and columns j (k or q points) between two
!>        distributions by an all-to-all: the owner of j holds all grid points of its columns, in
!>        ascending j; a rank of the block of grid points of first_grid_point_of_ranks holds its
!>        grid points of all columns.
!> \param env MPI ranks
!> \param owner_of_column rank that owns column j
!> \param columns (l, f, own column), all grid points; filled if to_blocks is false
!> \param blocks (own l, f, j); filled if to_blocks is true
!> \param to_blocks direction
!> \param column_buffer memory for the values of columns that are sent or received, kept by the caller between
!>        its calls, allocated here
!> \param block_buffer the same for the values of blocks
! **************************************************************************************************
   SUBROUTINE exchange_grid_blocks_and_columns(env, owner_of_column, columns, blocks, to_blocks, &
                                               column_buffer, block_buffer)
      TYPE(mp_para_env_type), POINTER                    :: env
      INTEGER, INTENT(IN)                                :: owner_of_column(:)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: columns(:, :, :), blocks(:, :, :)
      LOGICAL, INTENT(IN)                                :: to_blocks
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(INOUT)       :: column_buffer(:), block_buffer(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_grid_blocks_and_columns'

      INTEGER                                            :: handle, i_f, i_own, i_rank, j, n_f, &
                                                            n_own, n_rows, packed
      INTEGER, ALLOCATABLE                               :: block_counts(:), block_displs(:), &
                                                            column_counts(:), column_displs(:), &
                                                            first_point(:)

      CALL timeset(routineN, handle)

      n_f = SIZE(columns, 2)
      ALLOCATE (first_point(env%num_pe + 1))
      first_point(:) = first_grid_point_of_ranks(SIZE(columns, 1), env%num_pe)
      n_own = first_point(env%mepos + 2) - first_point(env%mepos + 1)
      CPASSERT(SIZE(blocks, 1) == n_own)
      n_own = COUNT(owner_of_column == env%mepos)
      CPASSERT(SIZE(columns, 3) == n_own)
      ! per rank: its grid points of the own columns, and the own grid points of its columns
      ALLOCATE (column_counts(0:env%num_pe - 1), column_displs(0:env%num_pe - 1), &
                block_counts(0:env%num_pe - 1), block_displs(0:env%num_pe - 1))
      DO i_rank = 0, env%num_pe - 1
         column_counts(i_rank) = (first_point(i_rank + 2) - first_point(i_rank + 1))*n_f*SIZE(columns, 3)
         block_counts(i_rank) = SIZE(blocks, 1)*n_f*COUNT(owner_of_column == i_rank)
      END DO
      column_displs(0) = 0
      block_displs(0) = 0
      DO i_rank = 1, env%num_pe - 1
         column_displs(i_rank) = column_displs(i_rank - 1) + column_counts(i_rank - 1)
         block_displs(i_rank) = block_displs(i_rank - 1) + block_counts(i_rank - 1)
      END DO
      ! Newly allocated memory has to be registered with the network in every call, which makes large
      ! messages between nodes up to ten times slower. The buffers of the previous call are used again if they fit.
      IF (ALLOCATED(column_buffer)) THEN
         IF (SIZE(column_buffer) < SUM(column_counts) .OR. SIZE(block_buffer) < SUM(block_counts)) THEN
            DEALLOCATE (column_buffer, block_buffer)
         END IF
      END IF
      IF (.NOT. ALLOCATED(column_buffer)) THEN
         ALLOCATE (column_buffer(SUM(column_counts)), block_buffer(SUM(block_counts)))
      END IF

      IF (to_blocks) THEN
         packed = 0
         DO i_rank = 0, env%num_pe - 1
            n_rows = first_point(i_rank + 2) - first_point(i_rank + 1)
            DO i_own = 1, SIZE(columns, 3)
               DO i_f = 1, n_f
                  column_buffer(packed + 1:packed + n_rows) &
                     = columns(first_point(i_rank + 1):first_point(i_rank + 2) - 1, i_f, i_own)
                  packed = packed + n_rows
               END DO
            END DO
         END DO
         CALL env%alltoall(column_buffer, column_counts, column_displs, block_buffer, block_counts, &
                           block_displs)
      END IF
      packed = 0
      DO i_rank = 0, env%num_pe - 1
         DO j = 1, SIZE(owner_of_column)
            IF (owner_of_column(j) /= i_rank) CYCLE
            DO i_f = 1, n_f
               IF (to_blocks) THEN
                  blocks(:, i_f, j) = block_buffer(packed + 1:packed + SIZE(blocks, 1))
               ELSE
                  block_buffer(packed + 1:packed + SIZE(blocks, 1)) = blocks(:, i_f, j)
               END IF
               packed = packed + SIZE(blocks, 1)
            END DO
         END DO
      END DO
      IF (.NOT. to_blocks) THEN
         CALL env%alltoall(block_buffer, block_counts, block_displs, column_buffer, column_counts, &
                           column_displs)
         packed = 0
         DO i_rank = 0, env%num_pe - 1
            n_rows = first_point(i_rank + 2) - first_point(i_rank + 1)
            DO i_own = 1, SIZE(columns, 3)
               DO i_f = 1, n_f
                  columns(first_point(i_rank + 1):first_point(i_rank + 2) - 1, i_f, i_own) &
                     = column_buffer(packed + 1:packed + n_rows)
                  packed = packed + n_rows
               END DO
            END DO
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE exchange_grid_blocks_and_columns

! **************************************************************************************************
!> \brief F(k) = Σ_R e^{ik·R} F_R for a list of k, as two real matrix products with cos(2π k·R) and
!>        sin(2π k·R), blocks of k on the OpenMP threads.
!> \param k_frac k in fractional coordinates
!> \param cells cells R
!> \param f_cells F_R
!> \param f_k F(k)
! **************************************************************************************************
   SUBROUTINE bloch_sums_of_cells(k_frac, cells, f_cells, f_k)
      REAL(KIND=dp), INTENT(IN)                          :: k_frac(:, :)
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: f_cells(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: f_k(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bloch_sums_of_cells'

      INTEGER                                            :: first_k, handle, k_per_thread, n_cells, &
                                                            n_elements, n_k, n_k_block, n_threads
      REAL(KIND=dp), ALLOCATABLE                         :: cos_phase(:, :), f_im(:, :), f_re(:, :), &
                                                            phase(:, :), sin_phase(:, :)

      CALL timeset(routineN, handle)

      n_elements = SIZE(f_cells, 1)*SIZE(f_cells, 2)
      n_cells = SIZE(cells, 2)
      n_k = SIZE(k_frac, 2)
      IF (n_elements == 0 .OR. n_k == 0) THEN
         ALLOCATE (f_k(SIZE(f_cells, 1), SIZE(f_cells, 2), n_k))
         CALL timestop(handle)
         RETURN
      END IF
      ALLOCATE (phase(n_cells, n_k), cos_phase(n_cells, n_k), sin_phase(n_cells, n_k))
      phase(:, :) = twopi*MATMUL(TRANSPOSE(REAL(cells, dp)), k_frac)
      cos_phase(:, :) = COS(phase)
      sin_phase(:, :) = SIN(phase)
      ALLOCATE (f_re(n_elements, n_k), f_im(n_elements, n_k))
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      k_per_thread = (n_k + n_threads - 1)/n_threads
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(cos_phase, f_cells, f_im, f_re, k_per_thread, n_cells, n_elements, n_k) &
      !$OMP SHARED(sin_phase) PRIVATE(n_k_block)
      DO first_k = 1, n_k, k_per_thread
         n_k_block = MIN(k_per_thread, n_k - first_k + 1)
         CALL dgemm('N', 'N', n_elements, n_k_block, n_cells, 1.0_dp, f_cells, n_elements, &
                    cos_phase(:, first_k), &
                    MAX(1, n_cells), 0.0_dp, f_re(:, first_k), n_elements)
         CALL dgemm('N', 'N', n_elements, n_k_block, n_cells, 1.0_dp, f_cells, n_elements, &
                    sin_phase(:, first_k), &
                    MAX(1, n_cells), 0.0_dp, f_im(:, first_k), n_elements)
      END DO
      !$OMP END PARALLEL DO
      ALLOCATE (f_k(SIZE(f_cells, 1), SIZE(f_cells, 2), n_k))
      f_k(:, :, :) = RESHAPE(CMPLX(f_re, f_im, KIND=dp), [SIZE(f_cells, 1), SIZE(f_cells, 2), n_k])

      CALL timestop(handle)

   END SUBROUTINE bloch_sums_of_cells

! **************************************************************************************************
!> \brief The k of every rank, for the collective sums over cells distributed over the ranks.
!> \param env MPI ranks
!> \param k_frac k of this rank in fractional coordinates
!> \param n_k_of_rank number of k of each rank
!> \param k_of_rank k of each rank
! **************************************************************************************************
   SUBROUTINE kpoints_of_all_ranks(env, k_frac, n_k_of_rank, k_of_rank)
      TYPE(mp_para_env_type), POINTER                    :: env
      REAL(KIND=dp), INTENT(IN)                          :: k_frac(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: n_k_of_rank(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: k_of_rank(:, :, :)

      ALLOCATE (n_k_of_rank(0:env%num_pe - 1), SOURCE=0)
      n_k_of_rank(env%mepos) = SIZE(k_frac, 2)
      CALL env%sum(n_k_of_rank)
      ALLOCATE (k_of_rank(3, MAXVAL(n_k_of_rank), 0:env%num_pe - 1), SOURCE=0.0_dp)
      k_of_rank(:, 1:SIZE(k_frac, 2), env%mepos) = k_frac
      CALL env%sum(k_of_rank)

   END SUBROUTINE kpoints_of_all_ranks

! **************************************************************************************************
!> \brief Transpose the real one-centre coefficients from distributed cells to distributed
!>        rows once per atom. Both Bloch transforms then sum complete rows locally.
!> \param env MPI ranks
!> \param index_to_cell translations of the three-centre cells
!> \param used_cells local indices into index_to_cell
!> \param f_cells (row, function, local cell) on input, (local row, function, cell) on output
!> \param cells translations in the order received
! **************************************************************************************************
   SUBROUTINE distribute_one_centre_rows(env, index_to_cell, used_cells, f_cells, cells)
      TYPE(mp_para_env_type), POINTER                    :: env
      INTEGER, INTENT(IN)                                :: index_to_cell(:, :), used_cells(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(INOUT)          :: f_cells(:, :, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: cells(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'distribute_one_centre_rows'

      INTEGER                                            :: batch, first, handle, i, j, n_c, &
                                                            n_cells_batch, n_f, n_own_cells, &
                                                            n_rows, n_rows_of_rank, offset, pos, &
                                                            rank
      INTEGER, ALLOCATABLE                               :: counts(:), displs(:), first_row(:), &
                                                            indices(:), n_cells(:)
      REAL(KIND=dp), ALLOCATABLE                         :: send(:)
      REAL(KIND=dp), ALLOCATABLE, TARGET                 :: rows(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, POINTER                 :: receive(:)

      CALL timeset(routineN, handle)

      n_c = SIZE(f_cells, 1)
      n_f = SIZE(f_cells, 2)
      IF (env%num_pe == 1) THEN
         ALLOCATE (cells, SOURCE=index_to_cell(:, used_cells))
         CALL timestop(handle)
         RETURN
      END IF
      ALLOCATE (first_row(0:env%num_pe), counts(0:env%num_pe - 1), displs(0:env%num_pe - 1), &
                n_cells(0:env%num_pe - 1))
      first_row(:) = first_grid_point_of_ranks(n_c, env%num_pe)
      n_rows = first_row(env%mepos + 1) - first_row(env%mepos)
      CALL env%allgather(SIZE(used_cells), n_cells)
      ALLOCATE (indices(SUM(n_cells)), rows(n_rows, n_f, SUM(n_cells)))
      ! cells per rank and round
      batch = MAX(1, bloch_batch_elements/((n_c + env%num_pe - 1)/env%num_pe)/env%num_pe/MAX(1, n_f))
      ALLOCATE (send(n_c*n_f*MIN(batch, SIZE(used_cells))))
      offset = 0
      DO first = 1, MAXVAL(n_cells), batch
         counts(:) = MAX(0, MIN(batch, n_cells - first + 1))
         displs(0) = 0
         DO i = 1, env%num_pe - 1
            displs(i) = displs(i - 1) + counts(i - 1)
         END DO
         n_own_cells = counts(env%mepos)
         n_cells_batch = SUM(counts)
         CALL env%allgatherv(used_cells(first:first + n_own_cells - 1), &
                             indices(offset + 1:offset + n_cells_batch), counts, displs)
         ! Each source contributes a contiguous list of cells, in the same order as indices.
         pos = 0
         DO rank = 0, env%num_pe - 1
            n_rows_of_rank = first_row(rank + 1) - first_row(rank)
            DO i = first, first + n_own_cells - 1
               DO j = 1, n_f
                  send(pos + 1:pos + n_rows_of_rank) &
                     = f_cells(first_row(rank):first_row(rank + 1) - 1, j, i)
                  pos = pos + n_rows_of_rank
               END DO
            END DO
         END DO
         receive(1:n_rows*n_f*n_cells_batch) => rows(:, :, offset + 1:offset + n_cells_batch)
         CALL env%alltoall(send, (first_row(1:) - first_row(:env%num_pe - 1))*n_f*n_own_cells, &
                           (first_row(:env%num_pe - 1) - 1)*n_f*n_own_cells, receive, &
                           counts*n_rows*n_f, displs*n_rows*n_f)
         offset = offset + n_cells_batch
      END DO
      CALL MOVE_ALLOC(rows, f_cells)
      ALLOCATE (cells, SOURCE=index_to_cell(:, indices))

      CALL timestop(handle)

   END SUBROUTINE distribute_one_centre_rows

! **************************************************************************************************
!> \brief Sum complete rows over R, then collect each k matrix on its cyclic owner.
!> \param env MPI ranks
!> \param k_frac batch of k points starting at the first rank
!> \param cells translations
!> \param f_cells one-centre coefficients of this rank's rows
!> \param n_c total number of one-centre rows
!> \param f_k complete matrices for the k points of this rank
! **************************************************************************************************
   SUBROUTINE bloch_sums_on_k_owners(env, k_frac, cells, f_cells, n_c, f_k)
      TYPE(mp_para_env_type), POINTER                    :: env
      REAL(KIND=dp), INTENT(IN)                          :: k_frac(:, :)
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: f_cells(:, :, :)
      INTEGER, INTENT(IN)                                :: n_c
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: f_k(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bloch_sums_on_k_owners'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: block_buffer(:), blocks(:, :, :), &
                                                            column_buffer(:)
      INTEGER                                            :: handle, i, n_k, owner(SIZE(k_frac, 2))

      CALL timeset(routineN, handle)

      n_k = SIZE(k_frac, 2)
      CALL bloch_sums_of_cells(k_frac, cells, f_cells, blocks)
      IF (env%num_pe == 1) THEN
         CALL MOVE_ALLOC(blocks, f_k)
         CALL timestop(handle)
         RETURN
      END IF
      owner(:) = [(MODULO(i - 1, env%num_pe), i=1, n_k)]
      ALLOCATE (f_k(n_c, SIZE(blocks, 2), COUNT(owner == env%mepos)))
      CALL exchange_grid_blocks_and_columns(env, owner, f_k, blocks, to_blocks=.FALSE., &
                                            column_buffer=column_buffer, block_buffer=block_buffer)

      CALL timestop(handle)

   END SUBROUTINE bloch_sums_on_k_owners

! **************************************************************************************************
!> \brief Multipoles Q^c_hλ(k) = Σ_x Q^c_hx A_xλ(k) of the steep functions h of an atom with the
!>        expanded functions λ, A = F(k), and with the steep functions λ of the atom, A = 1.
!> \param multipole_operator Q^c_hx of the local functions x, indexed (x, pair (c, h))
!> \param f_k F(k), indexed (x, expanded function, k)
!> \param multipole_k Q^c_hλ(k), indexed (pair (c, h), λ, k), expanded functions λ first
! **************************************************************************************************
   SUBROUTINE multipoles_of_local_functions(multipole_operator, f_k, multipole_k)
      REAL(KIND=dp), INTENT(IN)                          :: multipole_operator(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: f_k(:, :, :)
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: multipole_k(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'multipoles_of_local_functions'

      INTEGER                                            :: handle, i_expanded, i_k, j, n_c, &
                                                            n_expanded, n_x, x
      INTEGER, ALLOCATABLE                               :: n_nonzero(:), nonzero_x(:, :)

      CALL timeset(routineN, handle)

      n_x = SIZE(multipole_operator, 1)
      n_c = SIZE(f_k, 1)
      n_expanded = SIZE(f_k, 2)
      ! angular momentum: only few local functions x have a multipole c with the steep function h
      ALLOCATE (n_nonzero(SIZE(multipole_operator, 2)))
      n_nonzero(:) = COUNT(multipole_operator(:n_c, :) /= 0.0_dp, DIM=1)
      ALLOCATE (nonzero_x(MAXVAL(n_nonzero), SIZE(n_nonzero)))
      DO j = 1, SIZE(n_nonzero)
         nonzero_x(:n_nonzero(j), j) = PACK([(x, x=1, n_c)], multipole_operator(:n_c, j) /= 0.0_dp)
      END DO
      ALLOCATE (multipole_k(SIZE(multipole_operator, 2), n_expanded + n_x - n_c, SIZE(f_k, 3)))
      !$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) PRIVATE(j) &
      !$OMP SHARED(f_k, multipole_k, multipole_operator, n_nonzero, n_expanded, nonzero_x)
      DO i_k = 1, SIZE(f_k, 3)
         DO i_expanded = 1, n_expanded
            DO j = 1, SIZE(n_nonzero)
               multipole_k(j, i_expanded, i_k) = &
                  SUM(multipole_operator(nonzero_x(:n_nonzero(j), j), j)* &
                      f_k(nonzero_x(:n_nonzero(j), j), i_expanded, i_k))
            END DO
         END DO
      END DO
      !$OMP END PARALLEL DO
      DO i_k = 1, SIZE(f_k, 3)
         multipole_k(:, n_expanded + 1:, i_k) = TRANSPOSE(multipole_operator(n_c + 1:, :))
      END DO

      CALL timestop(handle)

   END SUBROUTINE multipoles_of_local_functions

! **************************************************************************************************
!> \brief G_R = Re Σ_k e^{ik·R} G(k) for the cells R of this rank, with the k distributed over the
!>        ranks: the G(k) of each rank are broadcast in turn. Collective.
!> \param env MPI ranks
!> \param k_frac k of this rank in fractional coordinates
!> \param g_k G(k) of the k of this rank
!> \param cells cells R of this rank
!> \param g_cells G_R of the cells of this rank
! **************************************************************************************************
   SUBROUTINE cell_sums_of_distributed_kpoints(env, k_frac, g_k, cells, g_cells)
      TYPE(mp_para_env_type), POINTER                    :: env
      REAL(KIND=dp), INTENT(IN)                          :: k_frac(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: g_k(:, :, :)
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: g_cells(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cell_sums_of_distributed_kpoints'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: g_rank(:, :, :)
      INTEGER                                            :: handle, n_elements, n_k, rank
      INTEGER, ALLOCATABLE                               :: n_k_of_rank(:)
      REAL(KIND=dp), ALLOCATABLE                         :: g_im(:, :), g_re(:, :), &
                                                            k_of_rank(:, :, :), phase(:, :)

      CALL timeset(routineN, handle)

      CALL kpoints_of_all_ranks(env, k_frac, n_k_of_rank, k_of_rank)
      n_elements = SIZE(g_k, 1)*SIZE(g_k, 2)
      ALLOCATE (g_cells(SIZE(g_k, 1), SIZE(g_k, 2), SIZE(cells, 2)), SOURCE=0.0_dp)
      DO rank = 0, env%num_pe - 1
         n_k = n_k_of_rank(rank)
         IF (n_k == 0) CYCLE
         ALLOCATE (g_rank(SIZE(g_k, 1), SIZE(g_k, 2), n_k), g_re(n_elements, n_k), g_im(n_elements, n_k), &
                   phase(n_k, SIZE(cells, 2)))
         IF (rank == env%mepos) g_rank(:, :, :) = g_k
         CALL env%bcast(g_rank, rank)
         g_re(:, :) = RESHAPE(REAL(g_rank, KIND=dp), [n_elements, n_k])
         g_im(:, :) = RESHAPE(AIMAG(g_rank), [n_elements, n_k])
         phase(:, :) = twopi*MATMUL(TRANSPOSE(k_of_rank(:, 1:n_k, rank)), REAL(cells, dp))
         ! Re [e^{iθ} G] = cos θ Re G - sin θ Im G
         CALL dgemm('N', 'N', n_elements, SIZE(cells, 2), n_k, 1.0_dp, g_re, n_elements, COS(phase), n_k, &
                    1.0_dp, g_cells, n_elements)
         CALL dgemm('N', 'N', n_elements, SIZE(cells, 2), n_k, -1.0_dp, g_im, n_elements, SIN(phase), n_k, &
                    1.0_dp, g_cells, n_elements)
         DEALLOCATE (g_im, g_rank, g_re, phase)
      END DO

      CALL timestop(handle)

   END SUBROUTINE cell_sums_of_distributed_kpoints

! **************************************************************************************************
!> \brief One-centre expansion of all AO functions around an atom a with steep functions,
!>
!>           y_μ(r - R) = Σ_lm f_μR,lm(|r - R_a|) Y_lm,   l <= l_function,
!>
!>        on the grid of atom_grid_and_coulomb_kernel, with y_μ = v_μ for the atom itself and
!>        y_μ = v_μ + ½ h_μ for the others (values_of_functions_around_atom). The radial functions
!>        f_lm of a given l are stored in an orthonormal radial basis u_lp(r_i): the eigenvectors of
!>        Σ_μR,m f f^T with eigenvalues above radial_overlap_threshold times the largest one. The threshold is just above the
!>        round-off of the eigenvalues: when the number of radial functions changes with the
!>        geometry, the energy changed by less than 1E-8 Ha in the tests with LiH. A local
!>        function is (lm, p), lm = l² + l + m + 1 first. The steep functions of the atom itself are
!>        a second set of local functions, each with its own radial function.
!>
!>        For forces, the sum over f also has the radial functions of the derivative of y_μ(r - R)
!>        along the line from R_a to the atom of y_μ: when an atom moves, the change of f_μR,lm is
!>        not in the span of the f_μR,lm themselves, and the exchange matrix in the basis u_lp would
!>        miss a part of the derivative. A displacement perpendicular to the line is a rotation
!>        around R_a, which only mixes the m of the f_μR,lm.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param i_centre atom a
!> \param atom_position R_a
!> \param first_function first function of atom a
!> \param l_function angular momentum l of each local function
!> \param n_radial number of radial points
!> \param with_gradients the radial basis also represents the derivatives of the ϕ_μ (forces)
!> \param radius r_i
!> \param coulomb_kernel K_L(r_i, r_j), L <= 2 l_function
!> \param gaunt ∫ Y_a Y_b Y_LM dΩ
!> \param n_rad number of radial functions of l: the basis u_lp (1), the steep functions (2)
!> \param radial_basis u_lp(r_i) (1) and the radial parts of the steep functions (2), indexed
!>        (radial point, p, l, 1 or 2)
!> \param steep_functions steep functions of atom a in the order (lm, p)
!> \param used_cells cells R of this rank with AO functions on the grid of atom a, index of
!>        index_to_cell_3c; the cells are distributed over the ranks
!> \param expanded_cells coefficients of the expanded functions of the cells R of this rank (local
!>        function, AO function, cell)
!> \param grid_points points r_i r̂_a + R_A of the atom grid, index (i-1) n_angular + a
!> \param y_lm_weighted 4π w_a Y_lm(r̂_a)
!> \param first_shell first radial shell needed per cell of ao_image_cells, zero for unused cells
! **************************************************************************************************
   SUBROUTINE one_centre_expansion_of_ao_functions(steep_env, i_centre, atom_position, first_function, &
                                                   l_function, n_radial, with_gradients, radius, &
                                                   coulomb_kernel, gaunt, n_rad, radial_basis, &
                                                   steep_functions, used_cells, expanded_cells, &
                                                   grid_points, y_lm_weighted, first_shell)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      INTEGER, INTENT(IN)                                :: i_centre
      REAL(KIND=dp), INTENT(IN)                          :: atom_position(3)
      INTEGER, INTENT(IN)                                :: first_function, l_function, n_radial
      LOGICAL, INTENT(IN)                                :: with_gradients
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: radius(:), coulomb_kernel(:, :, :), &
                                                            gaunt(:, :, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: n_rad(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: radial_basis(:, :, :, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: steep_functions(:), used_cells(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: expanded_cells(:, :, :), &
                                                            grid_points(:, :), y_lm_weighted(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: first_shell(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'one_centre_expansion_of_ao_functions'

      INTEGER :: a, first_steep, handle, i_angular, i_atom, i_cell, i_R, i_radial, i_set, i_shell, &
         l, m, n_a, n_angular, n_c, n_function, n_valence, first_of((l_function + 1)**2 + 1)
      REAL(KIND=dp)                                      :: ao_radius, distance, min_radius, &
                                                            translation(3)
      REAL(KIND=dp), ALLOCATABLE :: d_ll(:, :, :), eigenvalues(:, :), f(:, :, :), &
         f_gradient(:, :, :), f_steep(:, :, :), phi_steep(:, :), unit_vectors(:, :)
      REAL(KIND=dp), POINTER                             :: gaunt_coefficients(:, :, :)
      TYPE(gto_basis_set_type), POINTER                  :: steep_basis
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => steep_env%para_env
      n_function = steep_env%n_ao
      n_a = (l_function + 1)**2
      CALL atom_grid_and_coulomb_kernel(steep_env, n_radial, 2*l_function, radius, unit_vectors, &
                                        y_lm_weighted, coulomb_kernel)
      CALL init_orbital_pointers(2*l_function)
      CALL real_gaunt_coefficients(gaunt_coefficients, l_function, l_function, 2*l_function)
      ALLOCATE (gaunt, SOURCE=gaunt_coefficients)
      DEALLOCATE (gaunt_coefficients)
      n_angular = SIZE(unit_vectors, 2)
      ALLOCATE (grid_points(3, n_radial*n_angular))
      DO i_radial = 1, n_radial
         DO i_angular = 1, n_angular
            grid_points(:, (i_radial - 1)*n_angular + i_angular) = &
               atom_position + radius(i_radial)*unit_vectors(:, i_angular)
         END DO
      END DO

      ! radial basis of every l
      ALLOCATE (d_ll(n_radial, n_radial, 0:l_function), eigenvalues(n_radial, 0:l_function), &
                f(n_radial, n_function, n_a))
      IF (with_gradients) ALLOCATE (f_gradient(n_radial, n_function, n_a))
      ALLOCATE (first_shell(steep_env%n_ao_images), n_rad(0:l_function, 2))
      d_ll = 0.0_dp
      first_shell = 0
      DO i_R = env%mepos + 1, steep_env%n_ao_images, env%num_pe
         ! By the triangle inequality, a shell of radius r cannot reach an AO
         ! centred at distance d if r < d - r_AO. Keep one extra shell for round-off.
         translation = MATMUL(steep_env%ri_rs%cell%hmat, &
                              REAL(steep_env%ri_rs_kp%ao_image_cells(:, i_R), dp))
         min_radius = HUGE(0.0_dp)
         DO i_atom = 1, steep_env%ri_rs%n_atom
            ao_radius = steep_env%ri_rs%radius_ao_per_atom(i_atom)
            IF (steep_env%ri_rs%cutoff_radius_ri_ao > 0.0_dp) THEN
               ao_radius = steep_env%ri_rs%cutoff_radius_ri_ao
            END IF
            distance = NORM2(atom_position - translation - &
                             pbc(steep_env%ri_rs%particle_set(i_atom)%r, steep_env%ri_rs%cell))
            min_radius = MIN(min_radius, distance - ao_radius)
         END DO
         IF (min_radius > radius(n_radial)) CYCLE
         i_radial = MAX(1, COUNT(radius < min_radius))
         CALL radial_functions_of_cell(steep_env, i_centre, atom_position, grid_points, i_R, &
                                       y_lm_weighted, i_radial, f, f_gradient)
         IF (ALL(f == 0.0_dp)) CYCLE
         first_shell(i_R) = i_radial
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
         !$OMP SHARED(d_ll, f, f_gradient, i_radial, l_function, n_function, n_radial) &
         !$OMP SHARED(with_gradients) &
         !$OMP PRIVATE(A)
         DO l = l_function, 0, -1
            DO a = l**2 + 1, (l + 1)**2
               CALL dsyrk('U', 'N', n_radial - i_radial + 1, n_function, 1.0_dp, &
                          f(i_radial, 1, a), n_radial, 1.0_dp, &
                          d_ll(i_radial, i_radial, l), n_radial)
               IF (with_gradients) THEN
                  CALL dsyrk('U', 'N', n_radial - i_radial + 1, n_function, 1.0_dp, &
                             f_gradient(i_radial, 1, a), n_radial, 1.0_dp, &
                             d_ll(i_radial, i_radial, l), n_radial)
               END IF
            END DO
         END DO
         !$OMP END PARALLEL DO
      END DO
      CALL env%sum(d_ll)
      DO l = 0, l_function
         CALL diamat_all(d_ll(:, :, l), eigenvalues(:, l))
      END DO
      ! the same radial functions on all ranks, also for degenerate eigenvalues
      CALL env%bcast(d_ll)
      CALL env%bcast(eigenvalues)
      n_rad(:, 1) = COUNT(eigenvalues > radial_overlap_threshold*MAXVAL(eigenvalues), DIM=1)

      ! the steep functions of the atom, each with its own radial function, ordered by lm and shell
      steep_basis => steep_env%basis_set_AO_steep( &
                     steep_env%ri_rs%particle_set(i_centre)%atomic_kind%kind_number)%gto_basis_set
      n_valence = steep_env%ri_rs%basis_set_AO( &
                  steep_env%ri_rs%particle_set(i_centre)%atomic_kind%kind_number)%gto_basis_set%nsgf
      n_rad(:, 2) = 0
      DO i_set = 1, steep_basis%nset
         DO i_shell = 1, steep_basis%nshell(i_set)
            l = steep_basis%l(i_shell, i_set)
            CPASSERT(l <= l_function)
            n_rad(l, 2) = n_rad(l, 2) + 1
         END DO
      END DO
      ALLOCATE (radial_basis(n_radial, MAXVAL(n_rad), 0:l_function, 2), SOURCE=0.0_dp)
      DO l = 0, l_function
         radial_basis(:, 1:n_rad(l, 1), l, 1) = d_ll(:, n_radial - n_rad(l, 1) + 1:n_radial, l)
      END DO
      ALLOCATE (phi_steep(SIZE(grid_points, 2), steep_basis%nsgf), SOURCE=0.0_dp)
      ALLOCATE (f_steep(n_radial, steep_basis%nsgf, n_a), steep_functions(steep_basis%nsgf))
      CALL evaluate_ao_basis_on_grid(phi_steep, grid_points, steep_basis, atom_position, &
                                     steep_env%ri_rs%cell, minimum_image=.FALSE.)
      CALL project_onto_spherical_harmonics(phi_steep, y_lm_weighted, 1, f_steep)
      first_of(:) = first_local_function_of_lm(n_rad(:, 2))
      n_rad(:, 2) = 0
      DO i_set = 1, steep_basis%nset
         DO i_shell = 1, steep_basis%nshell(i_set)
            l = steep_basis%l(i_shell, i_set)
            first_steep = steep_basis%first_sgf(i_shell, i_set)
            n_rad(l, 2) = n_rad(l, 2) + 1
            radial_basis(:, n_rad(l, 2), l, 2) = f_steep(:, first_steep, l**2 + 1)
            DO m = 0, 2*l
               steep_functions(first_of(l**2 + 1 + m) + n_rad(l, 2) - 1) = &
                  first_function + n_valence + first_steep + m - 1
            END DO
         END DO
      END DO

      ! Coefficients of the expanded functions, in the order of the AO functions; every rank keeps its
      ! cells of the loop above.
      first_of(:) = first_local_function_of_lm(n_rad(:, 1))
      n_c = first_of(n_a + 1) - 1
      ALLOCATE (used_cells(COUNT(first_shell > 0)))
      used_cells(:) = PACK([(i_R, i_R=1, SIZE(first_shell))], first_shell > 0)
      ALLOCATE (expanded_cells(n_c, n_function, SIZE(used_cells)))
      DO i_cell = 1, SIZE(used_cells)
         CALL radial_functions_of_cell(steep_env, i_centre, atom_position, grid_points, &
                                       used_cells(i_cell), y_lm_weighted, &
                                       first_shell(used_cells(i_cell)), f)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
         !$OMP SHARED(f, first_of, i_cell, n_a, n_c, n_function, n_rad, n_radial, radial_basis) &
         !$OMP SHARED(expanded_cells) PRIVATE(l)
         DO a = 1, n_a
            l = INT(SQRT(REAL(a - 1, dp)))
            IF (n_rad(l, 1) == 0) CYCLE
            CALL dgemm('T', 'N', n_rad(l, 1), n_function, n_radial, 1.0_dp, radial_basis(1, 1, l, 1), &
                       n_radial, f(1, 1, a), n_radial, 0.0_dp, expanded_cells(first_of(a), 1, i_cell), n_c)
         END DO
         !$OMP END PARALLEL DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE one_centre_expansion_of_ao_functions

! **************************************************************************************************
!> \brief Index of the first local function u_lp(r) Y_lm (p = 1) of every lm = l² + l + m + 1; the
!>        last entry is the number of local functions plus one
!> \param n_rad number of radial basis functions of l
!> \return first local function of each lm
! **************************************************************************************************
   PURE FUNCTION first_local_function_of_lm(n_rad) RESULT(first_of)
      INTEGER, INTENT(IN)                                :: n_rad(0:)
      INTEGER                                            :: first_of(SIZE(n_rad)**2 + 1)

      INTEGER                                            :: lm

      first_of(1) = 1
      DO lm = 1, SIZE(n_rad)**2
         first_of(lm + 1) = first_of(lm) + n_rad(INT(SQRT(REAL(lm - 1, dp))))
      END DO

   END FUNCTION first_local_function_of_lm

! **************************************************************************************************
!> \brief Index of the first local function of every lm = l² + l + m + 1, for the radial basis of the
!>        expanded functions (1) and, after all of these, for the steep functions of the atom (2); the
!>        last entry of each is the index of its last local function plus one
!> \param n_rad number of radial functions, indexed (l, 1 or 2)
!> \param first_of indexed (lm, 1 or 2)
! **************************************************************************************************
   PURE SUBROUTINE first_local_functions(n_rad, first_of)
      INTEGER, INTENT(IN)                                :: n_rad(0:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: first_of(:, :)

      ALLOCATE (first_of(SIZE(n_rad, 1)**2 + 1, 2))
      first_of(:, 1) = first_local_function_of_lm(n_rad(:, 1))
      first_of(:, 2) = first_of(SIZE(first_of, 1), 1) - 1 + first_local_function_of_lm(n_rad(:, 2))

   END SUBROUTINE first_local_functions

! **************************************************************************************************
!> \brief Radial functions f_μ,lm(r_i) = 4π Σ_a w_a Y_lm(r̂_a) y_μ(r_i r̂_a - R) of the functions
!>        y_μ of cell R (values_of_functions_around_atom) on the grid of an atom.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param i_centre atom
!> \param atom_position position of the atom
!> \param grid_points points of the atom grid
!> \param i_cell cell R, index of index_to_cell_3c
!> \param y_lm_weighted 4π w_a Y_lm(r̂_a)
!> \param first_shell first radial shell that can have nonzero values
!> \param f f_μ,lm(r_i): (radial point, function, lm)
!> \param f_gradient the same for the derivatives of the y_μ along the line from the atom to their
!>        own atom
! **************************************************************************************************
   SUBROUTINE radial_functions_of_cell(steep_env, i_centre, atom_position, grid_points, i_cell, &
                                       y_lm_weighted, first_shell, f, f_gradient)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      INTEGER, INTENT(IN)                                :: i_centre
      REAL(KIND=dp), INTENT(IN)                          :: atom_position(3), grid_points(:, :)
      INTEGER, INTENT(IN)                                :: i_cell
      REAL(KIND=dp), INTENT(IN)                          :: y_lm_weighted(:, :)
      INTEGER, INTENT(IN)                                :: first_shell
      REAL(KIND=dp), INTENT(OUT)                         :: f(:, :, :)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: f_gradient(:, :, :)

      INTEGER                                            :: first_point, i_atom, i_function, n_points
      REAL(KIND=dp)                                      :: separation(3)
      REAL(KIND=dp), ALLOCATABLE                         :: dphi(:, :, :), phi(:, :)

      first_point = (first_shell - 1)*SIZE(y_lm_weighted, 2) + 1
      n_points = SIZE(grid_points, 2) - first_point + 1
      f(:, :, :) = 0.0_dp
      IF (PRESENT(f_gradient)) f_gradient(:, :, :) = 0.0_dp
      DO i_atom = 1, steep_env%ri_rs%n_atom
         ASSOCIATE (first => steep_env%i_ao_start_from_atom(i_atom), last => steep_env%i_ao_end_from_atom(i_atom))
            ALLOCATE (phi(n_points, last - first + 1))
            IF (PRESENT(f_gradient)) ALLOCATE (dphi(3, n_points, last - first + 1))
            CALL values_of_functions_around_atom(steep_env, i_centre, i_atom, grid_points(:, first_point:), &
                                                 i_cell, phi, dphi)
            IF (ANY(phi /= 0.0_dp)) THEN
               CALL project_onto_spherical_harmonics(phi, y_lm_weighted, first_shell, f(:, first:last, :))
               separation(:) = pbc(steep_env%ri_rs%particle_set(i_atom)%r, steep_env%ri_rs%cell) + &
                               MATMUL(steep_env%ri_rs%cell%hmat, &
                                      REAL(steep_env%ri_rs_kp%ao_image_cells(:, i_cell), dp)) - &
                               atom_position
               ! the functions of the atom itself move with its grid
               IF (PRESENT(f_gradient) .AND. NORM2(separation) >= same_atom_distance) THEN
                  DO i_function = 1, SIZE(phi, 2)
                     phi(:, i_function) = MATMUL(separation/NORM2(separation), dphi(:, :, i_function))
                  END DO
                  CALL project_onto_spherical_harmonics(phi, y_lm_weighted, first_shell, f_gradient(:, first:last, :))
               END IF
            END IF
            DEALLOCATE (phi)
            IF (PRESENT(f_gradient)) DEALLOCATE (dphi)
         END ASSOCIATE
      END DO

   END SUBROUTINE radial_functions_of_cell

! **************************************************************************************************
!> \brief Radial functions f_μ,lm(r_i) = 4π Σ_a w_a Y_lm(r̂_a) ϕ_μ(r_i r̂_a) of functions given on
!>        the grid of an atom.
!> \param phi ϕ_μ at the points (i - first_shell) n_angular + a, indexed (point, function)
!> \param y_lm_weighted 4π w_a Y_lm(r̂_a)
!> \param first_shell first radial point with values, f is zero before
!> \param f f_μ,lm(r_i): (radial point, function, lm)
! **************************************************************************************************
   SUBROUTINE project_onto_spherical_harmonics(phi, y_lm_weighted, first_shell, f)
      REAL(KIND=dp), INTENT(IN)                          :: phi(:, :), y_lm_weighted(:, :)
      INTEGER, INTENT(IN)                                :: first_shell
      REAL(KIND=dp), INTENT(OUT)                         :: f(:, :, :)

      INTEGER                                            :: i_radial, n_a, n_angular, n_function
      REAL(KIND=dp) :: f_point(SIZE(f, 3), SIZE(f, 2))

      n_function = SIZE(f, 2)
      n_a = SIZE(f, 3)
      n_angular = SIZE(y_lm_weighted, 2)
      f(1:first_shell - 1, :, :) = 0.0_dp
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(f, first_shell, n_a, n_angular, n_function, phi, y_lm_weighted) &
      !$OMP PRIVATE(f_point)
      DO i_radial = first_shell, SIZE(f, 1)
         CALL dgemm('N', 'N', n_a, n_function, n_angular, 1.0_dp, y_lm_weighted, &
                    SIZE(y_lm_weighted, 1), &
                    phi((i_radial - first_shell)*n_angular + 1, 1), SIZE(phi, 1), 0.0_dp, f_point, n_a)
         f(i_radial, :, :) = TRANSPOSE(f_point)
      END DO
      !$OMP END PARALLEL DO

   END SUBROUTINE project_onto_spherical_harmonics

! **************************************************************************************************
!> \brief Values y_μ(r_l - R) of the functions of one atom in cell R that are expanded around atom a,
!>
!>           y_μ = v_μ              functions of atom a itself (its h_μ are treated separately),
!>           y_μ = v_μ + ½ h_μ      functions of all other atoms and of the images of atom a.
!>
!>        The products h_ν y_μ with the steep functions h_ν of atom a then contain ½ h_ν h_μ, and
!>        the expansion around the atom of h_μ contains the other half.
!>
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param i_centre atom a
!> \param i_atom atom of the functions μ
!> \param grid_points r_l, indexed (α, l)
!> \param i_cell cell R, index of ao_image_cells
!> \param values y_μ(r_l - R), indexed (l, μ of the atom), zero for μ of atom a without diffuse part
!> \param gradients gradients, indexed (α, l, μ of the atom), zero for the functions of atom a itself,
!>        which move with the grid
! **************************************************************************************************
   SUBROUTINE values_of_functions_around_atom(steep_env, i_centre, i_atom, grid_points, i_cell, values, &
                                              gradients)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      INTEGER, INTENT(IN)                                :: i_centre, i_atom
      REAL(KIND=dp), INTENT(IN)                          :: grid_points(:, :)
      INTEGER, INTENT(IN)                                :: i_cell
      REAL(KIND=dp), INTENT(OUT)                         :: values(:, :)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: gradients(:, :, :)

      INTEGER                                            :: ikind
      REAL(KIND=dp)                                      :: atom_position(3), cutoff_squared, &
                                                            source_position(3)
      REAL(KIND=dp), ALLOCATABLE                         :: v(:, :)

      values(:, :) = 0.0_dp
      IF (PRESENT(gradients)) gradients(:, :, :) = 0.0_dp
      atom_position(:) = pbc(steep_env%ri_rs%particle_set(i_centre)%r, steep_env%ri_rs%cell)
      ikind = steep_env%ri_rs%particle_set(i_atom)%atomic_kind%kind_number
      source_position(:) = pbc(steep_env%ri_rs%particle_set(i_atom)%r, steep_env%ri_rs%cell) + &
                           MATMUL(steep_env%ri_rs%cell%hmat, &
                                  REAL(steep_env%ri_rs_kp%ao_image_cells(:, i_cell), dp))
      cutoff_squared = steep_env%ri_rs%radius_ao_per_atom(i_atom)**2
      IF (steep_env%ri_rs%cutoff_radius_ri_ao > 0.0_dp) cutoff_squared = steep_env%ri_rs%cutoff_radius_ri_ao**2
      IF (NORM2(source_position - atom_position) < same_atom_distance) THEN
         ASSOCIATE (first => steep_env%i_ao_start_from_atom(i_atom), &
                    last => steep_env%i_ao_end_from_atom(i_atom), aos => steep_env%valence_aos)
            ALLOCATE (v(SIZE(values, 1), COUNT(aos >= first .AND. aos <= last)), SOURCE=0.0_dp)
            CALL evaluate_ao_basis_on_grid(v, grid_points, &
                                           steep_env%ri_rs%basis_set_AO(ikind)%gto_basis_set, &
                                           source_position, steep_env%ri_rs%cell, &
                                           cutoff_squared=cutoff_squared, minimum_image=.FALSE.)
            values(:, PACK(aos, aos >= first .AND. aos <= last) - first + 1) = v
         END ASSOCIATE
      ELSE
         CALL evaluate_ao_basis_on_grid(values, grid_points, steep_env%basis_set_AO_mean(ikind)%gto_basis_set, &
                                        source_position, steep_env%ri_rs%cell, dphi=gradients, &
                                        cutoff_squared=cutoff_squared, minimum_image=.FALSE.)
      END IF

   END SUBROUTINE values_of_functions_around_atom

! **************************************************************************************************
!> \brief Multipoles of the pair densities of a steep function h of the atom with any function λ in
!>        the one-centre expansion, for the pairs j = (c, h), c = lm <= n_lm_compensation,
!>
!>           Q^c_hλ = ∫ r^l Y_lm h y_λ = Σ_x multipole_operator(x, j) F_xλ.
!>
!> \param n_rad number of radial functions (one_centre_expansion_of_ao_functions)
!> \param radial_basis orthonormal radial functions
!> \param radius radial points
!> \param gaunt ∫ Y_lm Y_l'm' Y_LM dΩ
!> \param steep_functions steep functions of the atom
!> \param pair_function steep function h of every pair j
!> \param pair_lm c = lm of every pair j
!> \param multipole_operator indexed (local function x, pair j)
! **************************************************************************************************
   SUBROUTINE multipole_operator_in_one_centre_functions(n_rad, radial_basis, radius, gaunt, &
                                                         steep_functions, pair_function, pair_lm, &
                                                         multipole_operator)
      INTEGER, INTENT(IN)                                :: n_rad(0:, :)
      REAL(KIND=dp), INTENT(IN)                          :: radial_basis(:, :, 0:, :), radius(:), &
                                                            gaunt(:, :, :)
      INTEGER, INTENT(IN)                                :: steep_functions(:), pair_function(:), &
                                                            pair_lm(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: multipole_operator(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'multipole_operator_in_one_centre_functions'

      INTEGER                                            :: a, b, c, handle, i_steep, j, l_a, l_b, &
                                                            l_c, s
      INTEGER, ALLOCATABLE                               :: first_of(:, :)
      REAL(KIND=dp)                                      :: weighted_steep(SIZE(radius))

      CALL timeset(routineN, handle)

      CALL first_local_functions(n_rad, first_of)
      ALLOCATE (multipole_operator(first_of(SIZE(first_of, 1), 2) - 1, SIZE(pair_lm)), SOURCE=0.0_dp)
      DO j = 1, SIZE(pair_lm)
         c = pair_lm(j)
         l_c = INT(SQRT(REAL(c - 1, dp)))
         i_steep = first_of(1, 2) - 1 + FINDLOC(steep_functions, pair_function(j), DIM=1)
         a = COUNT(first_of(:, 2) <= i_steep)
         l_a = INT(SQRT(REAL(a - 1, dp)))
         weighted_steep(:) = LOG(radius(2)/radius(1))*radius**(3 + l_c)* &
                             radial_basis(:, i_steep - first_of(a, 2) + 1, l_a, 2)
         DO s = 1, 2
            DO b = 1, SIZE(first_of, 1) - 1
               l_b = INT(SQRT(REAL(b - 1, dp)))
               IF (gaunt(a, b, c) == 0.0_dp .OR. n_rad(l_b, s) == 0) CYCLE
               multipole_operator(first_of(b, s):first_of(b + 1, s) - 1, j) = &
                  gaunt(a, b, c)*MATMUL(weighted_steep, radial_basis(:, 1:n_rad(l_b, s), l_b, s))
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE multipole_operator_in_one_centre_functions

! **************************************************************************************************
!> \brief One-centre exchange Σ_a [(ρ|ρ)_a - (ρ̃|ρ̃)_a] of add_sigma_x_of_steep_functions in the
!>        local
!>        functions x = (lm, p) of an atom, for products ρ_1 = μ λ, ρ_2 = ν σ of expanded and steep functions,
!>
!>           X_xy^(ss') = - Σ_tt' Σ_LM Σ_x'y' G(a,a',LM) G(b,b',LM) [κ_L(r_i, r_j) D^(tt')_x'y'(r_i,
!>           r_j)],
!>
!>        s, s', t, t' = 1 (expanded) or 2 (steep) are the kinds of μ, ν, λ, σ; the product in
!>        brackets is
!>        taken on the radial grid. κ_L = K_L for L > 3. For L <= 3 the multipole of a pair density
!>        with a steep function is taken out, ρ → (1 - Π_L) ρ with Π_L ρ = γ_L(r) Σ_j m_j ρ(r_j)
!>        (γ_L the radial part of the compensation Gaussian, m_j = h r_j^(3+L)):
!>        κ_L = K_L (1 - Π_L) if ρ_1 has two expanded functions, (1 - Π_L)ᵀ K_L if ρ_2 has,
!>        and K_L - Π_Lᵀ K_L Π_L if both have a steep function of the atom. Pairs of two pair densities
!>        without a steep function of the atom are not part of it.
!> \param steep_env interaction and ranks
!> \param l_function angular momentum l of each local function
!> \param n_rad number of radial functions for each l, of the expanded (1) and of the steep functions (2)
!> \param radial_basis orthonormal radial functions
!> \param radius radial points
!> \param coulomb_kernel K_L(r_i, r_j)
!> \param gaunt ∫ Y_lm Y_l'm' Y_LM dΩ
!> \param density_matrix D, symmetric, in the local functions of the expanded functions, then the
!>        steep functions of the atom
!> \param exchange X in the same functions
! **************************************************************************************************
   SUBROUTINE exchange_in_one_centre_functions(steep_env, l_function, n_rad, radial_basis, radius, &
                                               coulomb_kernel, gaunt, density_matrix, exchange)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      INTEGER, INTENT(IN)                                :: l_function, n_rad(0:, :)
      REAL(KIND=dp), INTENT(IN)                          :: radial_basis(:, :, 0:, :), radius(:), &
                                                            coulomb_kernel(:, :, 0:), &
                                                            gaunt(:, :, :), density_matrix(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: exchange(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_in_one_centre_functions'

      INTEGER                                            :: a, handle, i, l, n_a, t
      INTEGER, ALLOCATABLE                               :: first_of(:, :), first_shell(:), &
                                                            l_shell(:), n_shell(:)
      REAL(KIND=dp), ALLOCATABLE                         :: gaunt_lm(:, :, :), half(:, :), &
                                                            potential(:, :, :, :, :), &
                                                            radial(:, :, :)

      CALL timeset(routineN, handle)

      ! shells x = (Y_a, t) of local functions with t = 1 (expanded) and t = 2 (steep): angular
      ! momentum, number of radial functions, first function
      n_a = (l_function + 1)**2
      CALL first_local_functions(n_rad, first_of)
      ALLOCATE (l_shell(2*n_a), n_shell(2*n_a), first_shell(2*n_a))
      DO t = 1, 2
         DO a = 1, n_a
            i = a + (t - 1)*n_a
            l_shell(i) = INT(SQRT(REAL(a - 1, dp)))
            n_shell(i) = n_rad(l_shell(i), t)
            first_shell(i) = first_of(a, t)
         END DO
      END DO
      ! for every l the radial functions of the expanded functions, then those of the steep functions
      ALLOCATE (radial(SIZE(radius), MAXVAL(n_rad), 0:2*l_function + 1))
      DO l = 0, l_function
         radial(:, :, l) = radial_basis(:, :, l, 1)
         radial(:, :, l_function + 1 + l) = radial_basis(:, :, l, 2)
      END DO
      ALLOCATE (gaunt_lm(SIZE(gaunt, 3), n_a, n_a))
      DO i = 1, SIZE(gaunt, 3)
         gaunt_lm(i, :, :) = gaunt(:, :, i)
      END DO

      ! W^L_qj(r₁) = ∫ dr₂ K_L(r₁, r₂) u_q(r₂) h_j(r₂), h_j steep
      CALL potentials_of_pairs_with_steep_function(steep_env, l_function, n_rad, radial_basis, &
                                                   radius, coulomb_kernel, potential)

      ! X = T + Tᵀ, T_xy = -Σ_x'y' D_x'y' f_xx' (x x'|y y'), y or y' steep, with f_xx' = 1 if x
      ! and x' are expanded functions (the transpose has this pair on the other side), otherwise 1/2
      ALLOCATE (half(SIZE(density_matrix, 1), SIZE(density_matrix, 2)), SOURCE=0.0_dp)
      CALL add_exchange_y_prime_steep(steep_env%para_env, l_function, n_rad, l_shell, n_shell, &
                                      first_shell, radial, gaunt_lm, potential, density_matrix, half)
      CALL add_exchange_y_steep_y_prime_expanded(steep_env%para_env, l_function, n_rad, l_shell, &
                                                 n_shell, first_shell, radial, gaunt_lm, potential, &
                                                 density_matrix, half)
      CALL steep_env%para_env%sum(half)
      ALLOCATE (exchange(SIZE(half, 1), SIZE(half, 2)))
      exchange(:, :) = half + TRANSPOSE(half)

      CALL timestop(handle)

   END SUBROUTINE exchange_in_one_centre_functions

! **************************************************************************************************
!> \brief Potentials of the products of a local function u_q and a steep function h_j around one atom,
!>
!>          W^L_qj(r_1) = ∫ dr_2 K_L(r_1, r_2) u_q(r_2) h_j(r_2).
!>
!>        The compensation Gaussian g with the multipole of the product is subtracted for
!>        L <= l_max_compensation. If the density at r_1 is a product of two expanded functions (kind
!>        1), the potential of the product minus that of g is needed, otherwise (kind 2, a density
!>        ρ_1 with its own g_1) the energy (ρ_1|ρ_2) - (g_1|g_2) is.
!> \param steep_env interaction
!> \param l_function maximum l of the local functions
!> \param n_rad number of radial functions of every l, expanded and steep
!> \param radial_basis radial functions
!> \param radius radial grid
!> \param coulomb_kernel K_L with the weights of both radial integrals
!> \param potential W^L_qj, indexed (r_1, q, j, m, kind)
!>        with q = radial function of l_q, expanded first, j = steep radial function,
!>        L = |l_q - l_j| + 2 (m - 1)
! **************************************************************************************************
   SUBROUTINE potentials_of_pairs_with_steep_function(steep_env, l_function, n_rad, radial_basis, &
                                                      radius, coulomb_kernel, potential)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      INTEGER, INTENT(IN)                                :: l_function, n_rad(0:, :)
      REAL(KIND=dp), INTENT(IN)                          :: radial_basis(:, :, 0:, :), radius(:), &
                                                            coulomb_kernel(:, :, 0:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: potential(:, :, :, :, :)

      INTEGER                                            :: i, i_L, j, kind, l, l_j, l_max_steep, &
                                                            l_q, n_r, t
      REAL(KIND=dp)                                      :: log_step, omega2, self_interaction
      REAL(KIND=dp), ALLOCATABLE                         :: kernel(:, :, :, :), moment(:), &
                                                            products(:, :), v_gauss(:)

      n_r = SIZE(radius)
      log_step = LOG(radius(2)/radius(1))
      ALLOCATE (kernel(n_r, n_r, 0:2*l_function, 2), moment(n_r), v_gauss(n_r))
      DO l = 0, 2*l_function
         kernel(:, :, l, 1) = coulomb_kernel(:, :, l)
         kernel(:, :, l, 2) = kernel(:, :, l, 1)
         IF (l > l_max_compensation) CYCLE
         ! potential and self-interaction of the compensation Gaussian are analytic, as the (ĝ|ĝ) of
         ! compensation_compensation_exchange, so that both cancel exactly
         moment(:) = log_step*radius**(3 + l)
         v_gauss(:) = log_step*radius**3*steep_env%scale_coulomb* &
                      potential_of_compensation_gaussian(l, compensation_exponent, radius)
         self_interaction = steep_env%scale_coulomb* &
                            self_interaction_of_compensation_gaussian(l, 0.5_dp*compensation_exponent)
         ! erf(ω r)/r between two Gaussians is 1/r between broader ones, 1/α' = 1/α + 1/ω²
         IF (steep_env%scale_long_range /= 0.0_dp) THEN
            omega2 = steep_env%omega_long_range**2
            v_gauss(:) = v_gauss + log_step*radius**3*steep_env%scale_long_range* &
                         potential_of_compensation_gaussian( &
                         l, compensation_exponent*omega2/(compensation_exponent + omega2), radius)
            self_interaction = self_interaction + steep_env%scale_long_range* &
                               self_interaction_of_compensation_gaussian( &
                               l, compensation_exponent*omega2/ &
                               (compensation_exponent + 2.0_dp*omega2))
         END IF
         DO j = 1, n_r
            kernel(:, j, l, 1) = kernel(:, j, l, 1) - v_gauss*moment(j)
            kernel(:, j, l, 2) = kernel(:, j, l, 2) - self_interaction*moment*moment(j)
         END DO
      END DO

      l_max_steep = MAXVAL(PACK([(l, l=0, l_function)], n_rad(:, 2) > 0))
      ALLOCATE (potential(n_r, SUM(n_rad), SUM(n_rad(:, 2)), l_max_steep + 1, 2))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) COLLAPSE(2) &
      !$OMP SHARED(kernel, l_function, l_max_steep, n_r, n_rad, potential, radial_basis) &
      !$OMP PRIVATE(i, i_L, j, kind, l, products, t)
      DO l_j = 0, l_max_steep
         DO l_q = 0, l_function
            DO t = 1, 2
               IF (n_rad(l_q, t) == 0) CYCLE
               ALLOCATE (products(n_r, n_rad(l_q, t)))
               DO j = 1, n_rad(l_j, 2)
                  DO i = 1, n_rad(l_q, t)
                     products(:, i) = radial_basis(:, i, l_q, t)*radial_basis(:, j, l_j, 2)
                  END DO
                  DO kind = 1, 2
                     DO i_L = 1, MIN(l_q, l_j) + 1
                        l = ABS(l_q - l_j) + 2*(i_L - 1)
                        CALL dgemm('N', 'N', n_r, n_rad(l_q, t), n_r, 1.0_dp, kernel(1, 1, l, kind), &
                                   n_r, products, n_r, 0.0_dp, &
                                   potential(1, index_of_radial_function(n_rad, l_q, t) + 1, &
                                             SUM(n_rad(0:l_j - 1, 2)) + j, i_L, kind), n_r)
                     END DO
                  END DO
               END DO
               DEALLOCATE (products)
            END DO
         END DO
      END DO
      !$OMP END PARALLEL DO

   END SUBROUTINE potentials_of_pairs_with_steep_function

! **************************************************************************************************
!> \brief Number of radial functions before those of l and t: the expanded functions of all l, then the
!>        steep functions
!> \param n_rad number of radial functions of every l, expanded and steep
!> \param l angular momentum
!> \param t 1 expanded, 2 steep functions
!> \return number of radial functions
! **************************************************************************************************
   PURE FUNCTION index_of_radial_function(n_rad, l, t) RESULT(n_before)
      INTEGER, INTENT(IN)                                :: n_rad(0:, :), l, t
      INTEGER                                            :: n_before

      n_before = SUM(n_rad(0:l - 1, t)) + (t - 1)*SUM(n_rad(:, 1))

   END FUNCTION index_of_radial_function

! **************************************************************************************************
!> \brief Exchange with a steep function y' of the density matrix,
!>
!>          T_xy = T_xy - Σ_LM Σ_a'b' G^LM_aa' G^LM_bb' f_xx' ∫ dr u_x(r) Σ_y' [Σ_x' u_x'(r) D_x'y'] W^L_yy'(r).
!>
!> \param env MPI ranks
!> \param l_function maximum l of the local functions
!> \param n_rad number of radial functions of every l, expanded and steep
!> \param l_shell angular momentum of a shell x = (Y_a, expanded or steep)
!> \param n_shell number of radial functions of the shell
!> \param first_shell first function of the shell
!> \param radial radial functions of (l, expanded), then of (l, steep)
!> \param gaunt G^LM_aa' = ∫ Y_a Y_a' Y_LM, indexed (LM, a, a')
!> \param potential W^L_yy'(r) of potentials_of_pairs_with_steep_function
!> \param density_matrix D
!> \param half T of this rank
! **************************************************************************************************
   SUBROUTINE add_exchange_y_prime_steep(env, l_function, n_rad, l_shell, n_shell, first_shell, radial, &
                                         gaunt, potential, density_matrix, half)
      TYPE(mp_para_env_type), POINTER                    :: env
      INTEGER, INTENT(IN)                                :: l_function, n_rad(0:, :), l_shell(:), &
                                                            n_shell(:), first_shell(:)
      REAL(KIND=dp), INTENT(IN)                          :: radial(:, :, 0:), gaunt(:, :, :), &
                                                            potential(:, :, :, :, :), &
                                                            density_matrix(:, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: half(:, :)

      INTEGER                                            :: a, a_p, b, b_p, first_y, i_L, i_pair, j, &
                                                            j_steep, kind, l, l_b_p, lm_1, lm_2, &
                                                            n_a, n_c, n_points, n_steep, n_x, q, &
                                                            q_stack, x, x_p, y
      LOGICAL                                            :: used(2)
      REAL(KIND=dp)                                      :: factor
      REAL(KIND=dp), ALLOCATABLE                         :: d_grid(:, :, :), d_l(:, :, :), f(:, :)

      n_a = (l_function + 1)**2
      n_x = 2*n_a
      n_points = SIZE(radial, 1)
      n_c = first_shell(n_a + 1) - 1
      n_steep = SIZE(density_matrix, 2) - n_c
      ALLOCATE (d_grid(n_points, n_steep, n_x))
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(d_grid, density_matrix, env, first_shell, gaunt, half, l_function, l_shell, n_a, n_c) &
      !$OMP SHARED(n_points, n_rad, n_shell, n_steep, n_x, potential, radial) &
      !$OMP PRIVATE(A, a_p, b, b_p, d_l, f, factor, first_y, i_L, j, j_steep, kind, l, l_b_p, lm_1, lm_2) &
      !$OMP PRIVATE(q, q_stack, used, x, x_p, y)
      ! Σ_x' u_x'(r) D_x'y' of every shell x'
      !$OMP DO SCHEDULE(DYNAMIC)
      DO x_p = 1, n_x
         IF (n_shell(x_p) == 0) CYCLE
         CALL dgemm('N', 'N', n_points, n_steep, n_shell(x_p), 1.0_dp, &
                    radial(1, 1, l_shell(x_p) + (x_p - 1)/n_a*(l_function + 1)), n_points, &
                    density_matrix(first_shell(x_p), n_c + 1), SIZE(density_matrix, 1), 0.0_dp, &
                    d_grid(1, 1, x_p), n_points)
      END DO
      !$OMP END DO
      ALLOCATE (d_l(n_points, MAXVAL(n_rad(:, 2)), 2), f(n_points, MAXVAL(n_rad)))
      !$OMP DO SCHEDULE(DYNAMIC)
      DO i_pair = env%mepos + 1, n_x**2, env%num_pe
         x = (i_pair - 1)/n_x + 1
         y = i_pair - (x - 1)*n_x
         IF (n_shell(x) == 0 .OR. n_shell(y) == 0) CYCLE
         a = MODULO(x - 1, n_a) + 1
         b = MODULO(y - 1, n_a) + 1
         q_stack = index_of_radial_function(n_rad, l_shell(y), (y - 1)/n_a + 1)
         f(:, :) = 0.0_dp
         DO l_b_p = 0, l_function
            IF (n_rad(l_b_p, 2) == 0) CYCLE
            j_steep = SUM(n_rad(0:l_b_p - 1, 2))
            DO i_L = 1, MIN(l_shell(y), l_b_p) + 1
               l = ABS(l_shell(y) - l_b_p) + 2*(i_L - 1)
               lm_1 = l**2 + 1
               lm_2 = (l + 1)**2
               used(:) = .FALSE.
               DO x_p = 1, n_x
                  IF (n_shell(x_p) == 0 .OR. l < ABS(l_shell(x) - l_shell(x_p)) .OR. &
                      l > l_shell(x) + l_shell(x_p) .OR. &
                      MODULO(l + l_shell(x) + l_shell(x_p), 2) == 1) CYCLE
                  a_p = MODULO(x_p - 1, n_a) + 1
                  kind = MERGE(1, 2, x <= n_a .AND. x_p <= n_a)
                  DO b_p = l_b_p**2 + 1, (l_b_p + 1)**2
                     factor = DOT_PRODUCT(gaunt(lm_1:lm_2, a, a_p), gaunt(lm_1:lm_2, b, b_p))
                     IF (factor == 0.0_dp) CYCLE
                     IF (kind == 2) factor = 0.5_dp*factor
                     IF (.NOT. used(kind)) d_l(:, :, kind) = 0.0_dp
                     used(kind) = .TRUE.
                     first_y = first_shell(n_a + b_p) - n_c - 1
                     DO j = 1, n_rad(l_b_p, 2)
                        d_l(:, j, kind) = d_l(:, j, kind) + factor*d_grid(:, first_y + j, x_p)
                     END DO
                  END DO
               END DO
               DO kind = 1, 2
                  IF (.NOT. used(kind)) CYCLE
                  DO q = 1, n_shell(y)
                     DO j = 1, n_rad(l_b_p, 2)
                        f(:, q) = f(:, q) + d_l(:, j, kind)* &
                                  potential(:, q_stack + q, j_steep + j, i_L, kind)
                     END DO
                  END DO
               END DO
            END DO
         END DO
         CALL dgemm('T', 'N', n_shell(x), n_shell(y), n_points, -1.0_dp, &
                    radial(1, 1, l_shell(x) + (x - 1)/n_a*(l_function + 1)), n_points, f, n_points, &
                    1.0_dp, half(first_shell(x), first_shell(y)), SIZE(half, 1))
      END DO
      !$OMP END DO
      !$OMP END PARALLEL

   END SUBROUTINE add_exchange_y_prime_steep

! **************************************************************************************************
!> \brief Exchange with a steep function y and an expanded function y' of the density matrix, the
!>        formula of add_exchange_y_prime_steep. There are few functions y and many functions y': the sum over y'
!>        comes first.
!> \param env MPI ranks
!> \param l_function maximum l of the local functions
!> \param n_rad number of radial functions of every l, expanded and steep
!> \param l_shell angular momentum of a shell x = (Y_a, expanded or steep)
!> \param n_shell number of radial functions of the shell
!> \param first_shell first function of the shell
!> \param radial radial functions of (l, expanded), then of (l, steep)
!> \param gaunt G^LM_aa' = ∫ Y_a Y_a' Y_LM, indexed (LM, a, a')
!> \param potential W^L_y'y(r) of potentials_of_pairs_with_steep_function
!> \param density_matrix D
!> \param half T of this rank
! **************************************************************************************************
   SUBROUTINE add_exchange_y_steep_y_prime_expanded(env, l_function, n_rad, l_shell, n_shell, &
                                                    first_shell, radial, gaunt, potential, density_matrix, half)
      TYPE(mp_para_env_type), POINTER                    :: env
      INTEGER, INTENT(IN)                                :: l_function, n_rad(0:, :), l_shell(:), &
                                                            n_shell(:), first_shell(:)
      REAL(KIND=dp), INTENT(IN)                          :: radial(:, :, 0:), gaunt(:, :, :), &
                                                            potential(:, :, :, :, :), &
                                                            density_matrix(:, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: half(:, :)

      INTEGER :: a, a_p, b, b_p, first_j, first_y, i_L, i_task, j, j_stack, kind, kind_1, l, l_b, &
         lm_1, lm_2, n_a, n_blocks, n_c, n_j, n_points, n_steep, n_x, q, q_steep, x, x_p
      REAL(KIND=dp)                                      :: factor
      REAL(KIND=dp), ALLOCATABLE                         :: d_grid(:, :), f(:, :, :), &
                                                            half_steep(:, :), v(:, :, :)

      n_a = (l_function + 1)**2
      n_x = 2*n_a
      n_points = SIZE(radial, 1)
      n_c = first_shell(n_a + 1) - 1
      n_steep = SIZE(density_matrix, 2) - n_c
      n_blocks = (MAXVAL(n_rad(:, 1)) - 1)/n_y_prime_per_block + 1
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(density_matrix, env, first_shell, gaunt, half, l_function, l_shell, n_a, n_blocks, n_c) &
      !$OMP SHARED(n_points, n_rad, n_shell, n_steep, n_x, potential, radial) &
      !$OMP PRIVATE(A, a_p, b, b_p, d_grid, f, factor, first_j, first_y, half_steep, i_L, j, j_stack) &
      !$OMP PRIVATE(kind, kind_1, l, l_b, lm_1, lm_2, n_j, q, q_steep, v, x, x_p)
      ALLOCATE (d_grid(n_points, n_y_prime_per_block), v(n_points, MAXVAL(n_rad(:, 2)), 2), &
                f(n_points, n_steep, n_x), half_steep(SIZE(half, 1), n_steep))
      f(:, :, :) = 0.0_dp
      half_steep(:, :) = 0.0_dp
      !$OMP DO SCHEDULE(DYNAMIC)
      DO i_task = env%mepos + 1, n_a*n_blocks, env%num_pe
         b_p = (i_task - 1)/n_blocks + 1
         first_j = (i_task - 1 - (b_p - 1)*n_blocks)*n_y_prime_per_block + 1
         n_j = MIN(n_y_prime_per_block, n_shell(b_p) - first_j + 1)
         IF (n_j <= 0) CYCLE
         j_stack = index_of_radial_function(n_rad, l_shell(b_p), 1) + first_j - 1
         DO x_p = 1, n_x
            IF (n_shell(x_p) == 0) CYCLE
            a_p = MODULO(x_p - 1, n_a) + 1
            ! Σ_x' u_x'(r) D_x'y'
            CALL dgemm('N', 'N', n_points, n_j, n_shell(x_p), 1.0_dp, &
                       radial(1, 1, l_shell(x_p) + (x_p - 1)/n_a*(l_function + 1)), n_points, &
                       density_matrix(first_shell(x_p), first_shell(b_p) + first_j - 1), &
                       SIZE(density_matrix, 1), 0.0_dp, d_grid, n_points)
            kind_1 = MERGE(1, 2, x_p <= n_a)
            DO l_b = 0, l_function
               IF (n_rad(l_b, 2) == 0) CYCLE
               q_steep = SUM(n_rad(0:l_b - 1, 2))
               DO i_L = 1, MIN(l_b, l_shell(b_p)) + 1
                  l = ABS(l_b - l_shell(b_p)) + 2*(i_L - 1)
                  lm_1 = l**2 + 1
                  lm_2 = (l + 1)**2
                  v(:, :, :) = 0.0_dp
                  DO kind = kind_1, 2
                     DO q = 1, n_rad(l_b, 2)
                        DO j = 1, n_j
                           v(:, q, kind) = v(:, q, kind) + d_grid(:, j)* &
                                           potential(:, j_stack + j, q_steep + q, i_L, kind)
                        END DO
                     END DO
                  END DO
                  DO x = 1, n_x
                     IF (n_shell(x) == 0 .OR. l < ABS(l_shell(x) - l_shell(x_p)) .OR. &
                         l > l_shell(x) + l_shell(x_p) .OR. &
                         MODULO(l + l_shell(x) + l_shell(x_p), 2) == 1) CYCLE
                     a = MODULO(x - 1, n_a) + 1
                     kind = MERGE(1, 2, x <= n_a .AND. x_p <= n_a)
                     DO b = l_b**2 + 1, (l_b + 1)**2
                        factor = DOT_PRODUCT(gaunt(lm_1:lm_2, a, a_p), gaunt(lm_1:lm_2, b, b_p))
                        IF (factor == 0.0_dp) CYCLE
                        IF (kind == 2) factor = 0.5_dp*factor
                        first_y = first_shell(n_a + b) - n_c - 1
                        DO q = 1, n_rad(l_b, 2)
                           f(:, first_y + q, x) = f(:, first_y + q, x) + factor*v(:, q, kind)
                        END DO
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
      !$OMP END DO
      DO x = 1, n_x
         IF (n_shell(x) == 0) CYCLE
         CALL dgemm('T', 'N', n_shell(x), n_steep, n_points, -1.0_dp, &
                    radial(1, 1, l_shell(x) + (x - 1)/n_a*(l_function + 1)), n_points, f(1, 1, x), &
                    n_points, 0.0_dp, half_steep(first_shell(x), 1), SIZE(half_steep, 1))
      END DO
      !$OMP CRITICAL(add_half_steep)
      half(:, n_c + 1:) = half(:, n_c + 1:) + half_steep
      !$OMP END CRITICAL(add_half_steep)
      !$OMP END PARALLEL

   END SUBROUTINE add_exchange_y_steep_y_prime_expanded

! **************************************************************************************************
!> \brief Radial Coulomb potential of the compensation Gaussian g_l(r) = 2 α^(l+3/2)/Γ(l+3/2) r^l
!>        exp(-α r²) (unit multipole ∫ r^(l+2) g_l dr = 1),
!>
!>           V_l(r) = 4π/(2l+1) [r^-(l+1) ∫_0^r g_l r'^(l+2) dr' + r^l ∫_r^∞ g_l r'^(1-l) dr']
!>                  = 4π α^(l+1/2) r^l F_l(α r²)/Γ(l+3/2),
!>
!>        F_l the Boys function F_l(t) = ∫_0^1 u^(2l) exp(-t u²) du.
!> \param l angular momentum
!> \param exponent α
!> \param radius r_i
!> \return V_l(r_i)
! **************************************************************************************************
   FUNCTION potential_of_compensation_gaussian(l, exponent, radius) RESULT(potential)
      INTEGER, INTENT(IN)                                :: l
      REAL(KIND=dp), INTENT(IN)                          :: exponent, radius(:)
      REAL(KIND=dp)                                      :: potential(SIZE(radius))

      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: boys(0:l)

      DO i = 1, SIZE(radius)
         CALL fgamma_0(l, exponent*radius(i)**2, boys)
         potential(i) = fourpi*exponent**(l + 0.5_dp)*radius(i)**l*boys(l)/ &
                        GAMMA(0.5_dp*REAL(2*l + 3, dp))
      END DO

   END FUNCTION potential_of_compensation_gaussian

! **************************************************************************************************
!> \brief Coulomb interaction of two Gaussians g_l Y_lm of unit multipole at the same centre,
!>
!>           4π/(2l+1) γ^(l+1/2)/Γ(l+3/2),   1/γ = 1/α_1 + 1/α_2.
!>
!> \param l angular momentum
!> \param reduced_exponent γ
!> \return interaction energy
! **************************************************************************************************
   PURE FUNCTION self_interaction_of_compensation_gaussian(l, reduced_exponent) RESULT(energy)
      INTEGER, INTENT(IN)                                :: l
      REAL(KIND=dp), INTENT(IN)                          :: reduced_exponent
      REAL(KIND=dp)                                      :: energy

      energy = fourpi/REAL(2*l + 1, dp)*reduced_exponent**(l + 0.5_dp)/ &
               GAMMA(0.5_dp*REAL(2*l + 3, dp))

   END FUNCTION self_interaction_of_compensation_gaussian

! **************************************************************************************************
!> \brief Logarithmic radial grid r_i = r_min exp((i-1) h), from r_min to r_max, times a
!>        Lebedev grid exact up to l = 2 l_max + l_extra_lebedev, and the radial Coulomb kernel of
!>        the multipole expansion,
!>
!>           ∫dr F(r) = Σ_i Σ_a h r_i³ 4π w_a F(r_i r̂_a),   f_lm(r_i) = 4π Σ_a w_a Y_lm(r̂_a) f(r_i
!>           r̂_a),
!>           K_l(r_i, r_j) = 4π/(2l+1) [h² r_i³ r_j³ r_<^l/r_>^(l+1) - h (r_i r_j)^(5/2) C_ij].
!>
!>        C_ij corrects the trapezoidal sum over x = ln(r) at the kink of the kernel at r = r'. With
!>        λ = l + 1/2, r_<^l/r_>^(l+1) = (r r')^(-1/2) exp(-λ|x - x'|), and the smooth factor of the
!>        integrand is G(x) = r^(5/2) f_lm(r). The Euler-Maclaurin formula on both sides of the kink gives
!>
!>           h Σ_j exp(-λ|x_i - x_j|) G(x_j) - ∫dx' exp(-λ|x_i - x'|) G(x')
!>              = (λ h²/6 - λ³ h⁴/360) G(x_i) - λ h⁴/120 G''(x_i) + O(h⁶).
!>
!>        With G''(x_i) = [G(x_(i+1)) - 2 G(x_i) + G(x_(i-1))]/h² + O(h²) and G = 0 outside the grid,
!>        the right-hand side is Σ_j C_ij G(x_j),
!>
!>           C_ii = λ h²/6 + λ h²/60 - λ³ h⁴/360,   C_(i,i±1) = -λ h²/120.
!>
!>        The interaction b erf(ω r)/r adds, with the Legendre polynomials P_l,
!>
!>           b h² r_i³ r_j³ 2π ∫_(-1)^1 dx P_l(x) erf(ω d)/d,   d² = r_i² + r_j² - 2 r_i r_j x.
!>
!> \param steep_env interaction a/r + b erf(ω r)/r
!> \param n_radial number of radial points
!> \param l_max largest angular momentum
!> \param radius r_i
!> \param unit_vectors r̂_a
!> \param y_lm_weighted 4π w_a Y_lm(r̂_a), lm = l² + l + m + 1
!> \param coulomb_kernel K_l(r_i, r_j)
! **************************************************************************************************
   SUBROUTINE atom_grid_and_coulomb_kernel(steep_env, n_radial, l_max, radius, unit_vectors, &
                                           y_lm_weighted, coulomb_kernel)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      INTEGER, INTENT(IN)                                :: n_radial, l_max
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: radius(:), unit_vectors(:, :), &
                                                            y_lm_weighted(:, :), &
                                                            coulomb_kernel(:, :, :)

      INTEGER                                            :: i_lm, i_radial, i_x, j_radial, l, &
                                                            lebedev_number, m, n_angular, n_x
      REAL(KIND=dp)                                      :: distance, lambda, log_step, neighbour, &
                                                            omega, prefactor
      REAL(KIND=dp), ALLOCATABLE                         :: legendre_weighted(:, :), long_range(:), &
                                                            weight_x(:), x(:)

      lebedev_number = get_number_of_lebedev_grid(l=2*l_max + l_extra_lebedev)
      n_angular = lebedev_grid(lebedev_number)%n
      ALLOCATE (unit_vectors(3, n_angular))
      unit_vectors(:, :) = lebedev_grid(lebedev_number)%r(:, 1:n_angular)

      log_step = LOG(r_max/r_min)/REAL(n_radial - 1, dp)
      ALLOCATE (radius(n_radial))
      DO i_radial = 1, n_radial
         radius(i_radial) = r_min*EXP(REAL(i_radial - 1, dp)*log_step)
      END DO
      ALLOCATE (coulomb_kernel(n_radial, n_radial, 0:l_max))
      DO l = 0, l_max
         DO j_radial = 1, n_radial
            DO i_radial = 1, n_radial
               coulomb_kernel(i_radial, j_radial, l) = &
                  steep_env%scale_coulomb*fourpi/REAL(2*l + 1, dp)*log_step**2* &
                  radius(i_radial)**3*radius(j_radial)**3* &
                  (MIN(radius(i_radial), radius(j_radial))/MAX(radius(i_radial), &
                                                               radius(j_radial)))**l/ &
                  MAX(radius(i_radial), radius(j_radial))
            END DO
         END DO
         ! - 4π/(2l+1) h (r_i r_j)^(5/2) C_ij
         lambda = REAL(l, dp) + 0.5_dp
         prefactor = steep_env%scale_coulomb*fourpi/REAL(2*l + 1, dp)*log_step
         DO i_radial = 1, n_radial
            coulomb_kernel(i_radial, i_radial, l) = &
               coulomb_kernel(i_radial, i_radial, l) - prefactor*radius(i_radial)**5* &
               (lambda*log_step**2*(kink_h2 + 2.0_dp*kink_h4_curvature) - &
                lambda**3*log_step**4*kink_h4)
         END DO
         DO i_radial = 1, n_radial - 1
            neighbour = prefactor*SQRT(radius(i_radial)*radius(i_radial + 1))**5* &
                        lambda*log_step**2*kink_h4_curvature
            coulomb_kernel(i_radial, i_radial + 1, l) = &
               coulomb_kernel(i_radial, i_radial + 1, l) + neighbour
            coulomb_kernel(i_radial + 1, i_radial, l) = &
               coulomb_kernel(i_radial + 1, i_radial, l) + neighbour
         END DO
      END DO
      IF (steep_env%scale_long_range /= 0.0_dp) THEN
         omega = steep_env%omega_long_range
         n_x = n_x_min + n_x_per_width*CEILING(omega*r_max)
         ALLOCATE (x(n_x), weight_x(n_x), legendre_weighted(n_x, 0:l_max), long_range(n_x))
         CALL gauss_legendre(n_x, x, weight_x)
         ! 2π w_x P_l(x) from l P_l = (2l - 1) x P_(l-1) - (l - 1) P_(l-2)
         legendre_weighted(:, 0) = twopi*weight_x
         IF (l_max > 0) legendre_weighted(:, 1) = x*legendre_weighted(:, 0)
         DO l = 2, l_max
            legendre_weighted(:, l) = (REAL(2*l - 1, dp)*x*legendre_weighted(:, l - 1) - &
                                       REAL(l - 1, dp)*legendre_weighted(:, l - 2))/REAL(l, dp)
         END DO
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
         !$OMP SHARED(coulomb_kernel, l_max, legendre_weighted, log_step, n_radial, n_x, omega) &
         !$OMP SHARED(radius, steep_env, x) PRIVATE(distance, i_radial, i_x, l, long_range)
         DO j_radial = 1, n_radial
            DO i_radial = 1, n_radial
               DO i_x = 1, n_x
                  distance = SQRT((radius(i_radial) - radius(j_radial))**2 + &
                                  2.0_dp*radius(i_radial)*radius(j_radial)*(1.0_dp - x(i_x)))
                  long_range(i_x) = ERF(omega*distance)/distance
               END DO
               DO l = 0, l_max
                  coulomb_kernel(i_radial, j_radial, l) = &
                     coulomb_kernel(i_radial, j_radial, l) + &
                     steep_env%scale_long_range*log_step**2* &
                     radius(i_radial)**3*radius(j_radial)**3* &
                     DOT_PRODUCT(legendre_weighted(:, l), long_range)
               END DO
            END DO
         END DO
         !$OMP END PARALLEL DO
      END IF
      ALLOCATE (y_lm_weighted((l_max + 1)**2, n_angular))
      i_lm = 0
      DO l = 0, l_max
         DO m = -l, l
            i_lm = i_lm + 1
            CALL y_lm(unit_vectors, y_lm_weighted(i_lm, :), l, m)
            y_lm_weighted(i_lm, :) &
               = fourpi*lebedev_grid(lebedev_number)%w(1:n_angular)*y_lm_weighted(i_lm, :)
         END DO
      END DO

   END SUBROUTINE atom_grid_and_coulomb_kernel

! **************************************************************************************************
!> \brief Coulomb matrix of the compensation Gaussians for every cell R of the k mesh,
!>
!>           W_cd(R) = 1/N_k Σ_q e^{-iq·R} W_cd(q),
!>
!>        from W_cd(q) at the q of the Γ-centred mesh, distributed over the ranks (real because of
!>        W(-q) = W(q)*), and the Madelung constants of the Born-von Kármán supercell
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param atom_positions R_a, in the cell
!> \param q_mesh_shift 1 for each direction with a q mesh of the RI-RS terms shifted by half a step
!> \param coulomb Coulomb matrices and Madelung constants
! **************************************************************************************************
   SUBROUTINE coulomb_matrices_of_compensation_gaussians(steep_env, atom_positions, q_mesh_shift, coulomb)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      INTEGER, INTENT(IN)                                :: q_mesh_shift(3)
      TYPE(compensation_coulomb_type), INTENT(INOUT)     :: coulomb

      CHARACTER(LEN=*), PARAMETER :: routineN = 'coulomb_matrices_of_compensation_gaussians'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: matrix_of_q(:, :, :)
      INTEGER                                            :: handle, i_cell, i_own, mesh(3), n_comp, &
                                                            n_own, n_q
      REAL(KIND=dp), ALLOCATABLE                         :: phase(:, :), q_frac(:, :)

      CALL timeset(routineN, handle)

      CALL madelung_constant_of_bvk_supercell(steep_env, [0, 0, 0], coulomb%madelung, &
                                              coulomb%madelung_strain)
      CALL madelung_constant_of_bvk_supercell(steep_env, q_mesh_shift, coulomb%madelung_shifted, &
                                              coulomb%madelung_shifted_strain)
      mesh = steep_env%mesh
      n_q = PRODUCT(mesh)
      n_comp = n_lm_compensation*steep_env%ri_rs%n_atom
      CALL own_mesh_points_and_phases(steep_env, q_frac, phase)
      n_own = SIZE(q_frac, 2)
      ALLOCATE (matrix_of_q(n_comp, n_comp, n_own), coulomb%matrix_of_cells(n_comp, n_comp, n_q))
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(atom_positions, coulomb, matrix_of_q, n_comp, n_own, n_q, phase, q_frac, steep_env)
      !$OMP DO SCHEDULE(DYNAMIC)
      DO i_own = 1, n_own
         CALL compensation_coulomb_matrix(steep_env, atom_positions, q_frac(:, i_own), &
                                          compensation_exponent, matrix_of_q(:, :, i_own))
      END DO
      !$OMP END DO
      !$OMP DO SCHEDULE(STATIC)
      DO i_cell = 1, n_q
         coulomb%matrix_of_cells(:, :, i_cell) = 0.0_dp
         DO i_own = 1, n_own
            coulomb%matrix_of_cells(:, :, i_cell) = coulomb%matrix_of_cells(:, :, i_cell) + &
                                                    (COS(phase(i_cell, i_own))*REAL(matrix_of_q(:, :, i_own), dp) + &
                                                     SIN(phase(i_cell, i_own))*AIMAG(matrix_of_q(:, :, i_own)))/REAL(n_q, dp)
         END DO
      END DO
      !$OMP END DO
      !$OMP END PARALLEL
      CALL steep_env%para_env%sum(coulomb%matrix_of_cells)

      CALL timestop(handle)

   END SUBROUTINE coulomb_matrices_of_compensation_gaussians

! **************************************************************************************************
!> \brief The q = R'/N of the Γ-centred mesh of this rank and their phases q·R with all cells R of
!>        the mesh.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param q_frac q in units of the reciprocal lattice vectors, indexed (direction, q of this rank)
!> \param phase q·R, indexed (R, q of this rank)
! **************************************************************************************************
   SUBROUTINE own_mesh_points_and_phases(steep_env, q_frac, phase)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: q_frac(:, :), phase(:, :)

      INTEGER                                            :: i_cell, i_own, n_own, n_q

      ASSOCIATE (env => steep_env%para_env, mesh => steep_env%mesh)
         n_q = PRODUCT(mesh)
         n_own = (n_q - env%mepos + env%num_pe - 1)/env%num_pe
         ALLOCATE (q_frac(3, n_own), phase(n_q, n_own))
         DO i_own = 1, n_own
            q_frac(:, i_own) = REAL(cell_of_class(env%mepos + 1 + (i_own - 1)*env%num_pe, mesh), dp)/REAL(mesh, dp)
            DO i_cell = 1, n_q
               phase(i_cell, i_own) = twopi*DOT_PRODUCT(q_frac(:, i_own), REAL(cell_of_class(i_cell, mesh), dp))
            END DO
         END DO
      END ASSOCIATE

   END SUBROUTINE own_mesh_points_and_phases

! **************************************************************************************************
!> \brief Coulomb matrix of the periodic compensation Gaussians at q, the G = 0 term dropped at q =
!>        0,
!>
!>           (ĝ_a|ĝ_b) = 1/Ω Σ_(K = q+G) v(K) g̃_a(K)* g̃_b(K) e^{iK·(R_A - R_B)},
!>
!>        v(K) = 4π/K² for the Coulomb interaction (interaction_in_reciprocal_space).
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param atom_positions positions of the atoms, in the cell
!> \param q_frac q in units of the reciprocal lattice vectors
!> \param exponent α of the compensation Gaussians
!> \param coulomb (ĝ_a|ĝ_b)
! **************************************************************************************************
   SUBROUTINE compensation_coulomb_matrix(steep_env, atom_positions, q_frac, exponent, coulomb)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :), q_frac(3), exponent
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT)          :: coulomb(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: g_tilde(:)
      INTEGER                                            :: i_G, n_comp
      REAL(KIND=dp)                                      :: K
      REAL(KIND=dp), ALLOCATABLE                         :: K_vectors(:, :)

      n_comp = n_lm_compensation*steep_env%ri_rs%n_atom
      CALL reciprocal_vectors_q_plus_G(steep_env, q_frac, &
                                       SQRT(K2_max_per_exponent_two_gaussians*exponent), K_vectors)
      ALLOCATE (g_tilde(n_comp))
      coulomb(:, :) = z_zero
      DO i_G = 1, SIZE(K_vectors, 2)
         K = NORM2(K_vectors(:, i_G))
         IF (K < K_zero_threshold) CYCLE
         CALL compensation_gaussians_fourier(K_vectors(:, i_G), atom_positions, exponent, g=g_tilde)
         CALL zgerc(n_comp, n_comp, CMPLX(interaction_in_reciprocal_space(steep_env, K)/ &
                                          steep_env%ri_rs%cell%deth, 0.0_dp, KIND=dp), &
                    g_tilde, 1, g_tilde, 1, coulomb, n_comp)
      END DO
      ! zgerc gives g̃_a g̃_b*; (ĝ_a|ĝ_b) needs g̃_a* g̃_b
      coulomb(:, :) = CONJG(coulomb)

   END SUBROUTINE compensation_coulomb_matrix

! **************************************************************************************************
!> \brief Forces and stress of E through the Coulomb matrices of the compensation Gaussians,
!>        dE = Σ_R Σ_ab Y_ab(R) dW_ab(R) = Re Σ_q Σ_ab Y_ab(q) dW_ab(q) with
!>        Y_ab(q) = 1/N_k Σ_R e^{-iq·R} Y_ab(R) and the W_ab(q) of compensation_coulomb_matrix. Each K = q + G term
!>        E_K = Re Σ_ab Y_ab κ g̃_a(K)* g̃_b(K), κ = v(K)/Ω, gives dE/dR_A from the phases
!>        e^{-iK·R_A} of g̃ and adds δ_ij E_K + K_i ∂E_K/∂K_j at fixed phases to -dE/dε_ij.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param atom_positions positions of the atoms, in the cell
!> \param coulomb_adjoint Y_ab(R) (all ranks the same)
!> \param dE_dR dE/dR_A of this rank is added
!> \param virial -dE/dε of this rank is added
! **************************************************************************************************
   SUBROUTINE forces_of_compensation_coulomb_matrices(steep_env, atom_positions, coulomb_adjoint, &
                                                      dE_dR, virial)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :), &
                                                            coulomb_adjoint(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_of_compensation_coulomb_matrices'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: g_conjugate_y(:), g_gradient(:, :), &
                                                            g_tilde(:), y(:, :), y_g(:)
      INTEGER                                            :: first, handle, i_atom, i_cell, i_G, &
                                                            i_own, j, n_cells
      REAL(KIND=dp)                                      :: gradient_K(3), K, kappa, structure_factor
      REAL(KIND=dp), ALLOCATABLE                         :: K_vectors(:, :), phase(:, :), &
                                                            q_frac(:, :)

      CALL timeset(routineN, handle)

      n_cells = SIZE(coulomb_adjoint, 3)
      CALL own_mesh_points_and_phases(steep_env, q_frac, phase)
      ALLOCATE (y(SIZE(coulomb_adjoint, 1), SIZE(coulomb_adjoint, 2)))
      ALLOCATE (g_tilde(SIZE(coulomb_adjoint, 1)), y_g(SIZE(coulomb_adjoint, 1)), &
                g_conjugate_y(SIZE(coulomb_adjoint, 1)), g_gradient(SIZE(coulomb_adjoint, 1), 3))
      DO i_own = 1, SIZE(q_frac, 2)
         y(:, :) = z_zero
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(coulomb_adjoint, i_own, n_cells, phase, y) PRIVATE(i_cell)
         DO j = 1, SIZE(y, 2)
            DO i_cell = 1, n_cells
               y(:, j) = y(:, j) + CMPLX(COS(phase(i_cell, i_own)), -SIN(phase(i_cell, i_own)), KIND=dp)/ &
                         REAL(n_cells, dp)*coulomb_adjoint(:, j, i_cell)
            END DO
         END DO
         !$OMP END PARALLEL DO
         CALL reciprocal_vectors_q_plus_G(steep_env, q_frac(:, i_own), &
                                          SQRT(K2_max_per_exponent_two_gaussians* &
                                               compensation_exponent), K_vectors)
         DO i_G = 1, SIZE(K_vectors, 2)
            K = NORM2(K_vectors(:, i_G))
            IF (K < K_zero_threshold) CYCLE
            kappa = interaction_in_reciprocal_space(steep_env, K)/steep_env%ri_rs%cell%deth
            CALL compensation_gaussians_fourier(K_vectors(:, i_G), atom_positions, compensation_exponent, &
                                                g_tilde, g_gradient)
            y_g(:) = MATMUL(y, g_tilde)
            g_conjugate_y(:) = MATMUL(CONJG(g_tilde), y)
            structure_factor = REAL(SUM(CONJG(g_tilde)*y_g), KIND=dp)
            ! g̃_a* carries e^{+iK·R_A}, g̃_b carries e^{-iK·R_B}
            DO i_atom = 1, steep_env%ri_rs%n_atom
               first = n_lm_compensation*(i_atom - 1)
               dE_dR(:, i_atom) = dE_dR(:, i_atom) - kappa*K_vectors(:, i_G)* &
                                  AIMAG(SUM(CONJG(g_tilde(first + 1:first + n_lm_compensation))* &
                                            y_g(first + 1:first + n_lm_compensation))) + &
                                  kappa*K_vectors(:, i_G)* &
                                  AIMAG(SUM(g_conjugate_y(first + 1:first + n_lm_compensation)* &
                                            g_tilde(first + 1:first + n_lm_compensation)))
            END DO
            DO j = 1, 3
               gradient_K(j) = kappa*REAL(SUM(CONJG(g_gradient(:, j))*y_g) + &
                                          SUM(g_conjugate_y*g_gradient(:, j)), KIND=dp)
            END DO
            CALL add_reciprocal_term_to_virial(steep_env, K_vectors(:, i_G), structure_factor, &
                                               gradient_K, virial)
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE forces_of_compensation_coulomb_matrices

! **************************************************************************************************
!> \brief Coulomb integrals of the RI functions P with the periodic compensation Gaussians c at the
!>        q of this rank, in the convention of V_PQ(q) of compute_ri_interaction_q (the
!>        K = 0 term left out as in V(q = 0)),
!>
!>           (φ_P|v|g_c)(q) = 1/Ω Σ_(K = q+G ≠ 0) v(K) φ̃_P(K)* g̃_c(K),
!>
!>        v(K) = 4π/K² for the Coulomb interaction (interaction_in_reciprocal_space).
!>
!>        Their fit coefficients M(q)⁻¹ (φ|v|g_c)(q) give the potential of g_c at the RI-RS grid
!>        points for 2 Re (ρᵛ|ĝ) without fitting the steep g_c on the grid.
!>        Forces: with dE = Re Σ_q Σ_Pc Y_Pc(q) d(φ_P|v|g_c)(q), the phases exp(iK·R_A) of φ̃_P* and
!>        exp(-iK·R_a) of g̃_c give dE/dR_A, and each K term E_K adds δ_ij E_K + K_i ∂E_K/∂K_j at
!>        fixed phases to -dE/dε_ij (1/Ω and the K of a strained cell).
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param qs_env atoms, cell and RI basis
!> \param coulomb (φ_P|v|g_c)(q), indexed (P, c, local q of ri_rs_kp)
!> \param adjoint Y(q), same layout (forces)
!> \param dE_dR dE/dR_A of this rank is added, indexed (Cartesian direction, atom) (forces)
!> \param virial -dE/dε of this rank is added (forces)
! **************************************************************************************************
   SUBROUTINE coulomb_of_ri_functions_and_compensation_gaussians(steep_env, qs_env, coulomb, &
                                                                 adjoint, dE_dR, virial)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: coulomb(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: adjoint(:, :, :)
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: &
         routineN = 'coulomb_of_ri_functions_and_compensation_gaussians'
      INTEGER, PARAMETER                                 :: K_per_block = 256

      COMPLEX(KIND=dp), ALLOCATABLE :: adjoint_functions(:, :), coulomb_q(:, :), g_tilde(:, :), &
         kernel_gradient(:, :, :), kernel_times_g_tilde(:, :), ri_fourier(:, :), &
         ri_gradient(:, :, :), y_f(:, :), y_g(:, :)
      INTEGER                                            :: c, first_K, handle, i_atom, i_K, i_q, &
                                                            i_z, j, n_block, n_comp, n_functions, &
                                                            n_RI
      REAL(KIND=dp)                                      :: gradient_K(3), K, K2_max, K_vector(3), &
                                                            kappa, minus_dE_dstrain(3, 3), &
                                                            steepest_exponent, structure_factor
      REAL(KIND=dp), ALLOCATABLE                         :: dE_dR_atoms(:, :), K_vectors(:, :)
      TYPE(cp_2d_r_p_type), ALLOCATABLE                  :: contraction(:)
      REAL(KIND=dp) :: atom_positions(3, steep_env%ri_rs%n_atom)
      INTEGER, DIMENSION(steep_env%ri_rs%n_atom+1)       :: first_function, first_RI

      CALL timeset(routineN, handle)

      n_comp = n_lm_compensation*steep_env%ri_rs%n_atom
      DO i_atom = 1, steep_env%ri_rs%n_atom
         atom_positions(:, i_atom) = pbc(steep_env%ri_rs%particle_set(i_atom)%r, &
                                         steep_env%ri_rs%cell)
      END DO
      CALL atom_contractions(steep_env%ri_rs_kp%auto_ri, contraction)
      n_RI = steep_env%ri_rs_kp%n_RI
      ! sums over K for the functions χ_μ of the reference basis; the RI functions φ_P = Σ_μ U_μP χ_μ of
      ! every atom enter once per q, in (φ_P|v|g_c) and in Σ_P U_μP Y_Pc, instead of once per K
      first_RI(1) = 1
      first_function(1) = 1
      DO i_atom = 1, steep_env%ri_rs%n_atom
         first_RI(i_atom + 1) = steep_env%ri_rs_kp%i_RI_end_from_atom(i_atom) + 1
         IF (ALLOCATED(contraction)) THEN
            first_function(i_atom + 1) = first_function(i_atom) + SIZE(contraction(i_atom)%array, 1)
         ELSE
            first_function(i_atom + 1) = first_RI(i_atom + 1)
         END IF
      END DO
      CPASSERT(first_RI(steep_env%ri_rs%n_atom + 1) == n_RI + 1)
      n_functions = first_function(steep_env%ri_rs%n_atom + 1) - 1

      ALLOCATE (coulomb(n_RI, n_comp, SIZE(steep_env%ri_rs_kp%Z_lP_q, 3)), SOURCE=z_zero)
      ALLOCATE (g_tilde(n_comp, K_per_block), kernel_gradient(n_comp, 3, K_per_block), &
                kernel_times_g_tilde(n_comp, K_per_block), y_f(n_comp, K_per_block), &
                y_g(n_functions, K_per_block), adjoint_functions(n_functions, n_comp))
      ALLOCATE (dE_dR_atoms(3, steep_env%ri_rs%n_atom), SOURCE=0.0_dp)
      minus_dE_dstrain(:, :) = 0.0_dp
      ! exp(-K²/4β) of g_c times exp(-K²/4α) of the steepest Gaussian of the χ_μ
      steepest_exponent = largest_exponent_of_basis(qs_env, "RI_AUX")
      K2_max = K2_max_per_exponent_one_gaussian*compensation_exponent*steepest_exponent/ &
               (compensation_exponent + steepest_exponent)
      DO i_q = 1, steep_env%ri_rs_kp%nkp
         i_z = steep_env%ri_rs_kp%local_index_of_q(i_q)
         IF (i_z == 0 .OR. MODULO(i_q, steep_env%para_env%num_pe) /= steep_env%para_env%mepos) CYCLE
         CALL reciprocal_vectors_q_plus_G(steep_env, steep_env%ri_rs_kp%qpoints%xkp(:, i_q), &
                                          SQRT(K2_max), K_vectors)
         ! blocks of K on the OpenMP threads
         ALLOCATE (coulomb_q(n_functions, n_comp), SOURCE=z_zero)
         IF (PRESENT(adjoint)) THEN
            DO i_atom = 1, steep_env%ri_rs%n_atom
               ASSOCIATE (mu => first_function(i_atom), mu_end => first_function(i_atom + 1) - 1, &
                          P => first_RI(i_atom), P_end => first_RI(i_atom + 1) - 1)
                  IF (ALLOCATED(contraction)) THEN
                     adjoint_functions(mu:mu_end, :) = MATMUL(contraction(i_atom)%array, adjoint(P:P_end, :, i_z))
                  ELSE
                     adjoint_functions(mu:mu_end, :) = adjoint(P:P_end, :, i_z)
                  END IF
               END ASSOCIATE
            END DO
         END IF
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
         !$OMP SHARED(adjoint, adjoint_functions, atom_positions, first_function, K_vectors, n_comp) &
         !$OMP SHARED(n_functions, qs_env, steep_env) &
         !$OMP PRIVATE(c, g_tilde, gradient_K, i_atom, i_K, j, K, K_vector, kappa, kernel_gradient) &
         !$OMP PRIVATE(kernel_times_g_tilde, n_block, ri_fourier, ri_gradient, structure_factor, y_f, y_g) &
         !$OMP REDUCTION(+:coulomb_q, dE_dR_atoms, minus_dE_dstrain)
         DO first_K = 1, SIZE(K_vectors, 2), K_per_block
            n_block = MIN(K_per_block, SIZE(K_vectors, 2) - first_K + 1)
            ! ri_fourier = χ̃_μ(K)* of the real χ_μ
            IF (PRESENT(adjoint)) THEN
               CALL basis_fourier_transforms(qs_env, "RI_AUX", K_vectors(:, first_K:first_K + n_block - 1), &
                                             ri_fourier, gradient_K=ri_gradient, &
                                             exponent_of_factor=compensation_exponent)
            ELSE
               CALL basis_fourier_transforms(qs_env, "RI_AUX", K_vectors(:, first_K:first_K + n_block - 1), &
                                             ri_fourier, exponent_of_factor=compensation_exponent)
            END IF
            ! g̃_c(K) and κ(K) g̃_c(K), κ = v(K)/Ω; with forces also κ ∂g̃_c/∂K_j at fixed phase
            DO i_K = 1, n_block
               K_vector(:) = K_vectors(:, first_K + i_K - 1)
               K = NORM2(K_vector)
               IF (K < K_zero_threshold) THEN
                  g_tilde(:, i_K) = z_zero
                  kernel_times_g_tilde(:, i_K) = z_zero
                  kernel_gradient(:, :, i_K) = z_zero
                  CYCLE
               END IF
               kappa = interaction_in_reciprocal_space(steep_env, K)/steep_env%ri_rs%cell%deth
               IF (PRESENT(adjoint)) THEN
                  CALL compensation_gaussians_fourier(K_vector, atom_positions, compensation_exponent, &
                                                      g_tilde(:, i_K), kernel_gradient(:, :, i_K))
                  kernel_gradient(:, :, i_K) = kappa*kernel_gradient(:, :, i_K)
               ELSE
                  CALL compensation_gaussians_fourier(K_vector, atom_positions, compensation_exponent, &
                                                      g=g_tilde(:, i_K))
               END IF
               kernel_times_g_tilde(:, i_K) = kappa*g_tilde(:, i_K)
            END DO
            CALL zgemm('N', 'T', n_functions, n_comp, n_block, z_one, ri_fourier, n_functions, &
                       kernel_times_g_tilde, n_comp, z_one, coulomb_q, n_functions)
            IF (.NOT. PRESENT(adjoint)) CYCLE

            ! y_f = Σ_μ Y_μc χ̃_μ(K)*, y_g = κ Σ_c Y_μc g̃_c(K)
            CALL zgemm('T', 'N', n_comp, n_block, n_functions, z_one, adjoint_functions, n_functions, &
                       ri_fourier, n_functions, z_zero, y_f, n_comp)
            CALL zgemm('N', 'N', n_functions, n_block, n_comp, z_one, adjoint_functions, n_functions, &
                       kernel_times_g_tilde, n_comp, z_zero, y_g, n_functions)
            DO i_K = 1, n_block
               K_vector(:) = K_vectors(:, first_K + i_K - 1)
               IF (NORM2(K_vector) < K_zero_threshold) CYCLE
               DO i_atom = 1, steep_env%ri_rs%n_atom
                  c = n_lm_compensation*(i_atom - 1)
                  ASSOCIATE (mu => first_function(i_atom), mu_end => first_function(i_atom + 1) - 1)
                     dE_dR_atoms(:, i_atom) = dE_dR_atoms(:, i_atom) + K_vector* &
                                              (AIMAG(SUM(kernel_times_g_tilde(c + 1:c + n_lm_compensation, i_K)* &
                                                         y_f(c + 1:c + n_lm_compensation, i_K))) - &
                                               AIMAG(SUM(ri_fourier(mu:mu_end, i_K)*y_g(mu:mu_end, i_K))))
                  END ASSOCIATE
               END DO
               structure_factor = REAL(SUM(g_tilde(:, i_K)*y_f(:, i_K)), KIND=dp)
               DO j = 1, 3
                  gradient_K(j) = REAL(SUM(ri_gradient(:, j, i_K)*y_g(:, i_K)) + &
                                       SUM(kernel_gradient(:, j, i_K)*y_f(:, i_K)), KIND=dp)
               END DO
               CALL add_reciprocal_term_to_virial(steep_env, K_vector, structure_factor, &
                                                  gradient_K, minus_dE_dstrain)
            END DO
         END DO
         !$OMP END PARALLEL DO
         DO i_atom = 1, steep_env%ri_rs%n_atom
            ASSOCIATE (mu => first_function(i_atom), mu_end => first_function(i_atom + 1) - 1, &
                       P => first_RI(i_atom), P_end => first_RI(i_atom + 1) - 1)
               IF (ALLOCATED(contraction)) THEN
                  coulomb(P:P_end, :, i_z) = MATMUL(TRANSPOSE(contraction(i_atom)%array), coulomb_q(mu:mu_end, :))
               ELSE
                  coulomb(P:P_end, :, i_z) = coulomb_q(mu:mu_end, :)
               END IF
            END ASSOCIATE
         END DO
         DEALLOCATE (coulomb_q)
      END DO

      IF (PRESENT(dE_dR)) dE_dR(:, :) = dE_dR + dE_dR_atoms
      IF (PRESENT(virial)) virial(:, :) = virial + minus_dE_dstrain

      CALL timestop(handle)

   END SUBROUTINE coulomb_of_ri_functions_and_compensation_gaussians

! **************************************************************************************************
!> \brief Largest exponent of the Gaussians of a basis set, all kinds.
!> \param qs_env kinds
!> \param basis_type type of the basis set
!> \return exponent (bohr⁻²)
! **************************************************************************************************
   FUNCTION largest_exponent_of_basis(qs_env, basis_type) RESULT(exponent)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp)                                      :: exponent

      INTEGER                                            :: i_kind
      TYPE(gto_basis_set_type), POINTER                  :: basis_set
      TYPE(qs_kind_type), POINTER                        :: qs_kind_set(:)

      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set)
      exponent = 0.0_dp
      DO i_kind = 1, SIZE(qs_kind_set)
         CALL get_qs_kind(qs_kind_set(i_kind), basis_set=basis_set, basis_type=basis_type)
         IF (ASSOCIATED(basis_set)) exponent = MAX(exponent, MAXVAL(basis_set%zet))
      END DO

   END FUNCTION largest_exponent_of_basis

! **************************************************************************************************
!> \brief Adds the strain derivative of one reciprocal-space term E_K = v(K)/Ω s_K to -dE/dε:
!>        δ_ij E_K + K_i ∂E_K/∂K_j, with
!>        ∂E_K/∂K_j = (∂E_K/∂K_j at fixed v(K)) + K v'(K) K_j/K² s_K/Ω.
!> \param steep_env interaction v
!> \param K_vector wave vector K
!> \param structure_factor s_K
!> \param gradient_K ∂E_K/∂K_j at fixed phases and fixed v(K)
!> \param virial -dE/dε is added
! **************************************************************************************************
   PURE SUBROUTINE add_reciprocal_term_to_virial(steep_env, K_vector, structure_factor, &
                                                 gradient_K, virial)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp), INTENT(IN)                          :: K_vector(3), structure_factor, &
                                                            gradient_K(3)
      REAL(KIND=dp), INTENT(INOUT)                       :: virial(3, 3)

      INTEGER                                            :: j
      REAL(KIND=dp)                                      :: energy_K, K, radial_term

      K = NORM2(K_vector)
      energy_K = interaction_in_reciprocal_space(steep_env, K)*structure_factor/ &
                 steep_env%ri_rs%cell%deth
      radial_term = K_times_derivative_of_interaction(steep_env, K)*structure_factor/ &
                    (steep_env%ri_rs%cell%deth*K**2)
      DO j = 1, 3
         virial(j, j) = virial(j, j) + energy_K
         virial(:, j) = virial(:, j) + K_vector*(gradient_K(j) + radial_term*K_vector(j))
      END DO

   END SUBROUTINE add_reciprocal_term_to_virial

! **************************************************************************************************
!> \brief Fourier transform of the interaction a/r + b erf(ω r)/r,
!>
!>           v(K) = 4π/K² [a + b exp(-K²/4ω²)].
!>
!> \param steep_env a, b and ω
!> \param K |K| > 0
!> \return v(K)
! **************************************************************************************************
   PURE FUNCTION interaction_in_reciprocal_space(steep_env, K) RESULT(v)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp), INTENT(IN)                          :: K
      REAL(KIND=dp)                                      :: v

      v = steep_env%scale_coulomb*fourpi/K**2
      IF (steep_env%scale_long_range /= 0.0_dp) THEN
         v = v + steep_env%scale_long_range*fourpi/K**2* &
             EXP(-(0.5_dp*K/steep_env%omega_long_range)**2)
      END IF

   END FUNCTION interaction_in_reciprocal_space

! **************************************************************************************************
!> \brief K v'(K) of the Fourier transform v(K) = 4π/K² [a + b exp(-K²/4ω²)] of the interaction
!>        a/r + b erf(ω r)/r,
!>
!>           K v'(K) = -2 v(K) - 2π b/ω² exp(-K²/4ω²),
!>
!>        which is not zero where v(K) = 0 (a and b of opposite sign).
!> \param steep_env a, b and ω
!> \param K |K| > 0
!> \return K v'(K)
! **************************************************************************************************
   PURE FUNCTION K_times_derivative_of_interaction(steep_env, K) RESULT(derivative)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp), INTENT(IN)                          :: K
      REAL(KIND=dp)                                      :: derivative

      derivative = -2.0_dp*interaction_in_reciprocal_space(steep_env, K)
      IF (steep_env%scale_long_range /= 0.0_dp) THEN
         derivative = derivative - steep_env%scale_long_range*twopi/steep_env%omega_long_range**2* &
                      EXP(-(0.5_dp*K/steep_env%omega_long_range)**2)
      END IF

   END FUNCTION K_times_derivative_of_interaction

! **************************************************************************************************
!> \brief Factor f = 2π (a + b)/(3 Ω N_k) of the K = 0 component of a/r + b erf(ω r)/r between a
!>        pair density with zero charge and second moment M and one with charge 1, -f M.
!> \param steep_env a, b, cell and number of k points
!> \return f
! **************************************************************************************************
   PURE FUNCTION zero_K_factor_of_second_moment(steep_env) RESULT(factor)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp)                                      :: factor

      factor = twopi*(steep_env%scale_coulomb + steep_env%scale_long_range)/ &
               (3.0_dp*steep_env%ri_rs%cell%deth*REAL(steep_env%ri_rs_kp%nkp, dp))

   END FUNCTION zero_K_factor_of_second_moment

! **************************************************************************************************
!> \brief All K = q + G with |K| < K_max, Cartesian.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param q_frac q in units of the reciprocal lattice vectors
!> \param K_max largest length of K = q + G
!> \param K_vectors all K = q + G with |K| <= K_max
! **************************************************************************************************
   SUBROUTINE reciprocal_vectors_q_plus_G(steep_env, q_frac, K_max, K_vectors)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      REAL(KIND=dp), INTENT(IN)                          :: q_frac(3), K_max
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: K_vectors(:, :)

      INTEGER                                            :: g1, g2, g3, n, n_max(3)
      REAL(KIND=dp)                                      :: K(3), recip(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: K_all(:, :)

      recip(:, :) = twopi*TRANSPOSE(inv_3x3(steep_env%ri_rs%cell%hmat))
      ! |G_i| <= |K| |row i of recip⁻¹| = |K| |column i of hmat|/2π
      n_max(:) = CEILING((K_max + NORM2(MATMUL(recip, q_frac)))*NORM2(steep_env%ri_rs%cell%hmat, &
                                                                      DIM=1)/twopi) + 1
      ALLOCATE (K_all(3, PRODUCT(2*n_max + 1)))
      n = 0
      DO g1 = -n_max(1), n_max(1)
         DO g2 = -n_max(2), n_max(2)
            DO g3 = -n_max(3), n_max(3)
               K(:) = MATMUL(recip, q_frac + REAL([g1, g2, g3], dp))
               IF (NORM2(K) > K_max) CYCLE
               n = n + 1
               K_all(:, n) = K
            END DO
         END DO
      END DO
      ALLOCATE (K_vectors(3, n))
      K_vectors(:, :) = K_all(:, 1:n)

   END SUBROUTINE reciprocal_vectors_q_plus_G

! **************************************************************************************************
!> \brief Madelung constant v_M of the Born-von Kármán supercell (N_1 a_1, N_2 a_2, N_3 a_3) of the
!>        k mesh: minus the Ewald potential at its own position of a point charge whose images
!>        at L carry the phase e^{ik₀·L} = (-1)^(t·p), k₀ = half a reciprocal BvK vector in the
!>        directions with p_i = 1 (shifted q mesh), with a neutralising background for p = 0. The
!>        q → 0 limit of the exchange of a pair density with charge c on that q mesh is -v_M |c|².
!>        The strain derivative dv_M/dε_ij (L → (1 + ε) L, V → (1 + Tr ε) V) is derived here from
!>        the Ewald sums.
!> \param steep_env diffuse and steep parts of the AO functions, orbitals, k mesh and RI-RS data
!> \param shift_parity p
!> \param madelung v_M
!> \param madelung_strain dv_M/dε_ij
! **************************************************************************************************
   SUBROUTINE madelung_constant_of_bvk_supercell(steep_env, shift_parity, madelung, madelung_strain)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      INTEGER, INTENT(IN)                                :: shift_parity(3)
      REAL(KIND=dp), INTENT(OUT)                         :: madelung, madelung_strain(3, 3)

      INTEGER                                            :: i, n_max(3), t1, t2, t3
      REAL(KIND=dp)                                      :: decay, G(3), G2, L(3), L_norm, &
                                                            lattice(3, 3), phase, recip(3, 3), &
                                                            volume

      DO i = 1, 3
         lattice(:, i) = steep_env%ri_rs%cell%hmat(:, i)*REAL(steep_env%mesh(i), &
                                                              dp)
      END DO
      volume = ABS(steep_env%ri_rs%cell%deth)*REAL(PRODUCT(steep_env%mesh), dp)
      recip(:, :) = twopi*TRANSPOSE(inv_3x3(lattice))
      madelung = 2.0_dp*SQRT(ewald_exponent/pi)
      madelung_strain(:, :) = 0.0_dp
      IF (ALL(shift_parity == 0)) THEN
         madelung = madelung + pi/(ewald_exponent*volume)
         DO i = 1, 3
            madelung_strain(i, i) = -pi/(ewald_exponent*volume)
         END DO
      END IF
      n_max(:) = CEILING(sqrt_eta_L_max/SQRT(ewald_exponent)*NORM2(inv_3x3(lattice), DIM=2)) + 1
      DO t1 = -n_max(1), n_max(1)
         DO t2 = -n_max(2), n_max(2)
            DO t3 = -n_max(3), n_max(3)
               IF (ALL([t1, t2, t3] == 0)) CYCLE
               L(:) = MATMUL(lattice, REAL([t1, t2, t3], dp))
               L_norm = NORM2(L)
               phase = REAL(1 - 2*MODULO(SUM([t1, t2, t3]*shift_parity), 2), dp)
               madelung = madelung - phase*ERFC(SQRT(ewald_exponent)*L_norm)/L_norm
               ! -d/dL [erfc(√η L)/L] L_i L_j/L = [2 √(η/π) e^{-ηL²} + erfc(√η L)/L] L_i L_j/L²
               madelung_strain(:, :) = madelung_strain &
                                       + phase*(2.0_dp*SQRT(ewald_exponent/pi) &
                                                *EXP(-ewald_exponent*L_norm**2) &
                                                + ERFC(SQRT(ewald_exponent)*L_norm)/L_norm) &
                                       *SPREAD(L, 2, 3)*SPREAD(L, 1, 3)/L_norm**2
            END DO
         END DO
      END DO
      n_max(:) = CEILING(2.0_dp*SQRT(G2_per_4eta_max*ewald_exponent)*NORM2(lattice, DIM=1)/twopi) + 1
      DO t1 = -n_max(1), n_max(1)
         DO t2 = -n_max(2), n_max(2)
            DO t3 = -n_max(3), n_max(3)
               IF (ALL([t1, t2, t3] == 0) .AND. ALL(shift_parity == 0)) CYCLE
               G(:) = MATMUL(recip, REAL([t1, t2, t3], dp) + 0.5_dp*REAL(shift_parity, dp))
               G2 = SUM(G**2)
               decay = fourpi/volume*EXP(-G2/(4.0_dp*ewald_exponent))/G2
               madelung = madelung - decay
               madelung_strain(:, :) = madelung_strain &
                                       - decay*(1.0_dp/(2.0_dp*ewald_exponent) + 2.0_dp/G2) &
                                       *SPREAD(G, 2, 3)*SPREAD(G, 1, 3)
               DO i = 1, 3
                  madelung_strain(i, i) = madelung_strain(i, i) + decay
               END DO
            END DO
         END DO
      END DO

   END SUBROUTINE madelung_constant_of_bvk_supercell

! **************************************************************************************************
!> \brief Fourier transforms g̃_c(K) = ∫ e^{-iK·r} g_c(r - R_a) dr of the compensation Gaussians of
!>        all atoms a, c = n_lm_compensation (a - 1) + lm,
!>
!>           g̃_c(K) = (-i)^l 4π Y_lm(K̂) K^l exp(-K²/4α)/(2l+1)!! e^{-iK·R_a},
!>
!>        and their gradient ∂g̃_c/∂K_j at fixed phases e^{-iK·R_a}. The solid harmonics are
!>        polynomials p of degree l <= 3 in K, so the central difference with the steps d and 2d,
!>        ∂p/∂K_j = [8 (p(K_j + d) - p(K_j - d)) - (p(K_j + 2d) - p(K_j - 2d))]/12d, is exact for any d.
!> \param K_vector wave vector K
!> \param atom_positions R_a
!> \param exponent α
!> \param g g̃_c(K)
!> \param gradient ∂g̃_c/∂K_j, indexed (c, j)
! **************************************************************************************************
   SUBROUTINE compensation_gaussians_fourier(K_vector, atom_positions, exponent, g, gradient)
      REAL(KIND=dp), INTENT(IN)                          :: K_vector(3), atom_positions(:, :), &
                                                            exponent
      COMPLEX(KIND=dp), INTENT(OUT), OPTIONAL            :: g(:), gradient(:, :)

      COMPLEX(KIND=dp)                                   :: phase(n_lm_compensation)
      INTEGER                                            :: a, c, j
      REAL(KIND=dp) :: gaussian, solid_harmonics(n_lm_compensation), &
         solid_harmonics_gradient(n_lm_compensation, 3), step(3)

      gaussian = EXP(-SUM(K_vector**2)/(4.0_dp*exponent))
      solid_harmonics(:) = solid_harmonics_of_compensation(K_vector)
      IF (PRESENT(gradient)) THEN
         DO j = 1, 3
            step(:) = 0.0_dp
            step(j) = solid_harmonics_step
            solid_harmonics_gradient(:, j) = &
               (8.0_dp*(solid_harmonics_of_compensation(K_vector + step) - &
                        solid_harmonics_of_compensation(K_vector - step)) - &
                (solid_harmonics_of_compensation(K_vector + 2.0_dp*step) - &
                 solid_harmonics_of_compensation(K_vector - 2.0_dp*step)))/(12.0_dp*solid_harmonics_step)
            solid_harmonics_gradient(:, j) = gaussian*(solid_harmonics_gradient(:, j) - &
                                                       K_vector(j)/(2.0_dp*exponent)*solid_harmonics)
         END DO
      END IF
      solid_harmonics(:) = gaussian*solid_harmonics
      DO a = 1, SIZE(atom_positions, 2)
         c = n_lm_compensation*(a - 1)
         phase(:) = (-gaussi)**l_of_lm_compensation*EXP(-gaussi*DOT_PRODUCT(K_vector, atom_positions(:, a)))
         IF (PRESENT(g)) g(c + 1:c + n_lm_compensation) = phase*solid_harmonics
         IF (PRESENT(gradient)) THEN
            DO j = 1, 3
               gradient(c + 1:c + n_lm_compensation, j) = phase*solid_harmonics_gradient(:, j)
            END DO
         END IF
      END DO

   END SUBROUTINE compensation_gaussians_fourier

! **************************************************************************************************
!> \brief Solid harmonics 4π Y_lm(K̂) K^l/(2l+1)!!, l <= 3, of the compensation Gaussians.
!> \param K_vector wave vector K
!> \return 4π Y_lm(K̂) K^l/(2l+1)!!
! **************************************************************************************************
   FUNCTION solid_harmonics_of_compensation(K_vector) RESULT(s)
      REAL(KIND=dp), INTENT(IN)                          :: K_vector(3)
      REAL(KIND=dp)                                      :: s(n_lm_compensation)

      INTEGER                                            :: l, lm, m
      REAL(KIND=dp)                                      :: K

      K = NORM2(K_vector)
      DO l = 0, l_max_compensation
         DO m = -l, l
            lm = l**2 + l + m + 1
            CALL y_lm(K_vector/MAX(K, K_zero_threshold), s(lm), l, m)
            s(lm) = fourpi*s(lm)*K**l/dfac(2*l + 1)
         END DO
      END DO

   END FUNCTION solid_harmonics_of_compensation

! **************************************************************************************************
!> \brief Cell of class cls of the k mesh: (i1, i2, i3) with 0 <= i < mesh, cls = 1 + i1 + mesh1 (i2
!>        + mesh2 i3).
!> \param cls index of the class R + N L
!> \param mesh N_1, N_2, N_3 of the k mesh
!> \return cell R with 0 <= R_i < N_i
! **************************************************************************************************
   PURE FUNCTION cell_of_class(cls, mesh) RESULT(cell_index)
      INTEGER, INTENT(IN)                                :: cls, mesh(3)
      INTEGER                                            :: cell_index(3)

      cell_index(1) = MODULO(cls - 1, mesh(1))
      cell_index(2) = MODULO((cls - 1)/mesh(1), mesh(2))
      cell_index(3) = (cls - 1)/(mesh(1)*mesh(2))
   END FUNCTION cell_of_class

! **************************************************************************************************
!> \brief p_i = 1 in the directions in which a mesh is shifted by half a spacing (even
!>        Monkhorst-Pack), p_i = 0 where it contains Γ.
!> \param mesh N₁ x N₂ x N₃
!> \param mesh_point a point of the mesh in units of the reciprocal lattice vectors
!> \return p
! **************************************************************************************************
   FUNCTION shift_parity_of_mesh(mesh, mesh_point) RESULT(p)
      INTEGER, INTENT(IN)                                :: mesh(3)
      REAL(KIND=dp), INTENT(IN)                          :: mesh_point(3)
      INTEGER                                            :: p(3)

      REAL(KIND=dp)                                      :: twice_shift(3)

      twice_shift(:) = 2.0_dp*REAL(mesh, dp)*mesh_point
      IF (ANY(ABS(twice_shift - ANINT(twice_shift)) > mesh_shift_tolerance)) THEN
         CALL cp_abort(__LOCATION__, &
                       "Core functions (SEPARATE_CORE_VALENCE_BASIS) need a Monkhorst-Pack k mesh")
      END IF
      p(:) = MODULO(NINT(twice_shift), 2)

   END FUNCTION shift_parity_of_mesh

! **************************************************************************************************
!> \brief Class of cell R modulo the k mesh.
!> \param R cell
!> \param mesh N_1, N_2, N_3 of the k mesh
!> \return index of the class R + N L
! **************************************************************************************************
   PURE FUNCTION class_of_cell(R, mesh) RESULT(cls)
      INTEGER, INTENT(IN)                                :: R(3), mesh(3)
      INTEGER                                            :: cls

      cls = 1 + MODULO(R(1), mesh(1)) + mesh(1)*(MODULO(R(2), mesh(2)) + mesh(2)*MODULO(R(3), &
                                                                                        mesh(3)))
   END FUNCTION class_of_cell

! **************************************************************************************************
!> \brief Sign (-1)^(p·L) of the cell R + N L with the shortest distance |r_x - R_y - R - N L|, for every
!>        cell R of the k mesh. Equally near cells share the weight: two with opposite signs give zero.
!> \param steep_env cell and k mesh
!> \param search prepared search for the nearest cells
!> \param row_positions r_x
!> \param column_positions R_y
!> \param shift_parity p: 1 in the directions in which the function changes sign from R to R + N_i a_i
!> \param image_sign sign, indexed (x, y, class of R as in cell_of_class)
! **************************************************************************************************
   SUBROUTINE sign_of_nearest_cells(steep_env, search, row_positions, column_positions, shift_parity, image_sign)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      TYPE(nearest_cell_search_type), INTENT(IN)         :: search
      REAL(KIND=dp), INTENT(IN)                          :: row_positions(:, :), &
                                                            column_positions(:, :)
      INTEGER, INTENT(IN)                                :: shift_parity(3)
      REAL(KIND=dp), INTENT(OUT)                         :: image_sign(:, :, :)

      INTEGER                                            :: cell(3), cls, column, image_shift(3), j, &
                                                            n_nearest, n_wraps(3), row
      INTEGER, ALLOCATABLE                               :: i_c(:), i_mesh_cell(:)
      REAL(KIND=dp)                                      :: displacement(3)
      REAL(KIND=dp), ALLOCATABLE                         :: weight(:)

      image_sign(:, :, :) = 0.0_dp
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(column_positions, image_sign, row_positions, search, shift_parity, steep_env) &
      !$OMP PRIVATE(cell, cls, column, displacement, i_c, i_mesh_cell, image_shift, j, n_nearest, n_wraps, row, weight)
      ALLOCATE (i_c(SIZE(search%cells, 2)), i_mesh_cell(SIZE(search%cells, 2)), weight(SIZE(search%cells, 2)))
      !$OMP DO COLLAPSE(2) SCHEDULE(STATIC)
      DO column = 1, SIZE(column_positions, 2)
         DO row = 1, SIZE(row_positions, 2)
            displacement(:) = row_positions(:, row) - column_positions(:, column)
            image_shift(:) = steep_env%ri_rs%cell%perd*NINT(MATMUL(steep_env%ri_rs%cell%h_inv, displacement))
            CALL nearest_cells(search, displacement, image_shift, n_nearest, i_c, i_mesh_cell, weight)
            DO j = 1, n_nearest
               cell(:) = image_shift + search%cells(:, i_c(j))
               n_wraps(:) = (cell - MODULO(cell, steep_env%mesh))/steep_env%mesh
               cls = class_of_cell(cell, steep_env%mesh)
               image_sign(row, column, cls) = image_sign(row, column, cls) + &
                                              weight(j)*REAL(1 - 2*MODULO(DOT_PRODUCT(shift_parity, n_wraps), 2), dp)
            END DO
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (i_c, i_mesh_cell, weight)
      !$OMP END PARALLEL

   END SUBROUTINE sign_of_nearest_cells

! **************************************************************************************************
!> \brief Bloch sums of a function of two centres r_x and R_y (grid point and atom, or two atoms)
!>        that is known on the N₁ x N₂ x N₃ cells R of the k mesh,
!>
!>           f_xy(k) = Σ_R e^{ik·R} f_xy(R),   f_xy(R + N L) = (-1)^(p·L) f_xy(R),
!>
!>        with N L = (N₁L₁, N₂L₂, N₃L₃) for integers L_i. All cells R + N L give the same term at the
!>        points of the k mesh, but not between them. The sum takes the cell with the shortest distance
!>        |r_x - R_y - R|; equally near cells share the weight. Same algorithm as
!>        ll_images_at_k_points, for complex functions of rows x and columns y.
!> \param steep_env cell and k mesh
!> \param search prepared search for the nearest cells
!> \param row_positions r_x
!> \param column_positions R_y
!> \param f_cells f_xy(R), indexed (x, y, class of R as in cell_of_class)
!> \param xkp k in units of the reciprocal lattice vectors
!> \param shift_parity p: 1 in the directions in which f changes sign from R to R + N_i a_i
!> \param f_k f_xy(k), indexed (x, y, k); rows after the last r_x are zero
! **************************************************************************************************
   SUBROUTINE bloch_sums_of_nearest_cells(steep_env, search, row_positions, column_positions, &
                                          f_cells, xkp, shift_parity, f_k)
      TYPE(steep_exchange_type), INTENT(IN)              :: steep_env
      TYPE(nearest_cell_search_type), INTENT(IN)         :: search
      REAL(KIND=dp), INTENT(IN)                          :: row_positions(:, :), &
                                                            column_positions(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: f_cells(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      INTEGER, INTENT(IN)                                :: shift_parity(3)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: f_k(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bloch_sums_of_nearest_cells'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: images(:, :), phase(:, :), sums(:, :)
      INTEGER                                            :: cell(3), column, first_row, handle, i, &
                                                            i_kp, j, mesh(3), n_c, n_kp, &
                                                            n_nearest, n_row, n_wraps(3), row
      INTEGER, ALLOCATABLE                               :: i_c(:), i_mesh_cell(:), image_shift(:, :)
      REAL(KIND=dp)                                      :: displacement(3), sign_of_cell
      REAL(KIND=dp), ALLOCATABLE                         :: weight(:)

      CALL timeset(routineN, handle)

      mesh(:) = steep_env%mesh
      n_c = SIZE(search%cells, 2)
      n_kp = SIZE(xkp, 2)
      f_k(:, :, :) = z_zero
      ! R = s + c: lattice vector s nearest to r_x - R_y per direction (image_shift), c in search%cells.
      ! e^{ik·R} = e^{ik·s} e^{ik·c}: all x and y share the phases e^{ik·c}
      ALLOCATE (phase(n_c, n_kp))
      phase(:, :) = EXP(gaussi*twopi*MATMUL(TRANSPOSE(REAL(search%cells, dp)), xkp))
      !$OMP PARALLEL DEFAULT(NONE) &
      !$OMP SHARED(column_positions, f_cells, f_k, mesh, n_c, n_kp, phase, row_positions, search) &
      !$OMP SHARED(shift_parity, steep_env, xkp) &
      !$OMP PRIVATE(cell, column, displacement, first_row, i, i_c, i_kp, i_mesh_cell, image_shift) &
      !$OMP PRIVATE(images, j, n_nearest, n_row, n_wraps, row, sign_of_cell, sums, weight)
      ALLOCATE (images(n_c, ll_images_batch), sums(ll_images_batch, n_kp), i_c(n_c), &
                i_mesh_cell(n_c), image_shift(3, ll_images_batch), weight(n_c))
      !$OMP DO COLLAPSE(2) SCHEDULE(DYNAMIC)
      DO column = 1, SIZE(column_positions, 2)
         DO first_row = 1, SIZE(row_positions, 2), ll_images_batch
            n_row = MIN(ll_images_batch, SIZE(row_positions, 2) - first_row + 1)
            images(:, 1:n_row) = z_zero
            DO i = 1, n_row
               row = first_row + i - 1
               displacement(:) = row_positions(:, row) - column_positions(:, column)
               image_shift(:, i) = steep_env%ri_rs%cell%perd* &
                                   NINT(MATMUL(steep_env%ri_rs%cell%h_inv, displacement))
               CALL nearest_cells(search, displacement, image_shift(:, i), n_nearest, i_c, &
                                  i_mesh_cell, weight)
               DO j = 1, n_nearest
                  cell(:) = image_shift(:, i) + search%cells(:, i_c(j))
                  n_wraps(:) = (cell - MODULO(cell, mesh))/mesh
                  sign_of_cell = REAL(1 - 2*MODULO(DOT_PRODUCT(shift_parity, n_wraps), 2), dp)
                  images(i_c(j), i) = sign_of_cell*weight(j)*f_cells(row, column, class_of_cell(cell, mesh))
               END DO
            END DO
            CALL zgemm('T', 'N', n_row, n_kp, n_c, z_one, images, n_c, phase, n_c, z_zero, &
                       sums, ll_images_batch)
            DO i_kp = 1, n_kp
               DO i = 1, n_row
                  f_k(first_row + i - 1, column, i_kp) = &
                     sums(i, i_kp)*EXP(gaussi*twopi*DOT_PRODUCT(xkp(:, i_kp), &
                                                                REAL(image_shift(:, i), dp)))
               END DO
            END DO
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (i_c, i_mesh_cell, image_shift, images, sums, weight)
      !$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE bloch_sums_of_nearest_cells

! **************************************************************************************************
!> \brief Second moment of the remainder ρˢ_a - ĝ_a of a pair density of atom a as a matrix of the
!>        one-centre functions of its two factors,
!>
!>           M = ∫ d³r r² [ρˢ_a(r) - ĝ_a(r)] = Σ_xy G_x* W_xy G_y,
!>           W_lmp,lmp' = ∫ dr r² u_lp(r) [r² - 3/(2α)] u_lp'(r),
!>
!>        where 3/(2α) is the second moment of the compensation Gaussian of unit charge (exponent
!>        α). G has the expanded functions first, then the steep functions of the atom; W is zero
!>        between two expanded functions, whose products are not part of ρˢ_a.
!> \param n_rad number of radial functions (one_centre_expansion_of_ao_functions)
!> \param radial_basis u_lp(r_i)
!> \param radius r_i
!> \param moment_operator W
! **************************************************************************************************
   SUBROUTINE second_moment_operator(n_rad, radial_basis, radius, moment_operator)
      INTEGER, INTENT(IN)                                :: n_rad(0:, :)
      REAL(KIND=dp), INTENT(IN)                          :: radial_basis(:, :, 0:, :), radius(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: moment_operator(:, :)

      INTEGER                                            :: a, first, i, l, last, n_a, s
      INTEGER, ALLOCATABLE                               :: first_of(:, :)
      REAL(KIND=dp)                                      :: weighted_steep(SIZE(radius))

      CALL first_local_functions(n_rad, first_of)
      n_a = SIZE(first_of, 1) - 1
      ALLOCATE (moment_operator(first_of(n_a + 1, 2) - 1, first_of(n_a + 1, 2) - 1), SOURCE=0.0_dp)
      DO a = 1, n_a
         l = INT(SQRT(REAL(a - 1, dp)))
         DO i = first_of(a, 2), first_of(a + 1, 2) - 1
            weighted_steep(:) = LOG(radius(2)/radius(1))*radius**3* &
                                (radius**2 - compensation_second_moment)* &
                                radial_basis(:, i - first_of(a, 2) + 1, l, 2)
            DO s = 1, 2
               first = first_of(a, s)
               last = first_of(a + 1, s) - 1
               moment_operator(first:last, i) = MATMUL(weighted_steep, &
                                                       radial_basis(:, 1:n_rad(l, s), l, s))
               moment_operator(i, first:last) = moment_operator(first:last, i)
            END DO
         END DO
      END DO

   END SUBROUTINE second_moment_operator

END MODULE ri_rs_kp_steep_exchange
