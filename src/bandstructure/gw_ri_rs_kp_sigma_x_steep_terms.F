!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief All-electron periodic RI-RS GW (GW%FROZEN_CORE_BELOW_VBM): the terms of the exchange
!>        self-energy Σˣ_n(k) with a steep (core) AO function.
!>
!>        Every AO function is split exactly, ϕ_μ = v_μ + h_μ, into a diffuse part v_μ, a
!>        weighted least-squares fit of ϕ_μ by all diffuse primitives (exponents up to
!>        GW%SEPARATE_CORE_VALENCE_BASIS) of its set and l, and a steep part h_μ = ϕ_μ - v_μ
!>        (split_ao_functions_into_diffuse_and_steep_parts), so a band is
!>        ψ_n(k) = Σ_μ C_μn(k) (v_μ + h_μ). The
!>        functions of this module are these parts: the diffuse parts ("valence functions") and the
!>        steep parts ("steep functions"), each with the coefficient C_μn(k) of its AO function μ.
!>        The exchange between the valence parts of the bands is computed with RI-RS in
!>        compute_Sigma_x_from_V; every pair density with a steep function of atom a is split into
!>        compensation Gaussians with its multipoles l <= 2, which interact with the valence pair
!>        densities through the RI-RS Coulomb potential and with each other in reciprocal space, and
!>        a remainder treated on a radial grid around atom a (add_sigma_x_of_steep_functions).
!>        Approximation: products of steep parts of two different atoms are left out. They are small
!>        because the weight of the fit suppresses the tails of the h_μ.
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE gw_ri_rs_kp_sigma_x_steep_terms
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: pbc
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type,&
                                              cp_3d_c_p_type
   USE cp_cfm_types,                    ONLY: cp_cfm_get_submatrix
   USE gamma,                           ONLY: fgamma_0
   USE gaunt_coefficients,              ONLY: real_gaunt_coefficients
   USE gw_ri_rs_kp_q0_corr,             ONLY: supercell_images_of_cell
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE kpoint_coulomb_2c,               ONLY: basis_fourier_transforms
   USE kpoint_lattice_fft,              ONLY: k_grid_to_cell_fft
   USE lebedev,                         ONLY: get_number_of_lebedev_grid,&
                                              lebedev_grid
   USE mathconstants,                   ONLY: fourpi,&
                                              gaussi,&
                                              pi,&
                                              twopi,&
                                              z_mone,&
                                              z_one,&
                                              z_zero
   USE mathlib,                         ONLY: diamat_all,&
                                              inv_3x3
   USE message_passing,                 ONLY: mp_para_env_type
   USE orbital_pointers,                ONLY: init_orbital_pointers
   USE physcon,                         ONLY: evolt
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE qs_environment_types,            ONLY: qs_environment_type
   USE ri_rs_api,                       ONLY: atom_contractions,&
                                              evaluate_ao_basis_on_grid,&
                                              mo_coefficients_of_rank,&
                                              regularized_inverse_eigenvalues,&
                                              regularized_metric_inverse_adjoint,&
                                              similarity_transform
   USE spherical_harmonics,             ONLY: y_lm

!$ USE omp_lib, ONLY: omp_get_max_threads
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_kp_sigma_x_steep_terms'

   PUBLIC :: add_sigma_x_of_steep_functions, bloch_sums_of_cells, &
             compensation_potential_adjoint, coulomb_of_ri_functions_and_compensation_gaussians, &
             coulomb_potential_at_grid_points, exchange_grid_blocks_and_columns

   ! compensation charges of the pair densities with a steep function: multipoles l <= 2, (l, m) per atom
   INTEGER, PARAMETER, PRIVATE                          :: l_max_compensation = 2, &
                                                           n_lm_compensation = (l_max_compensation + 1)**2
   INTEGER, PARAMETER, PRIVATE :: l_of_lm_compensation(n_lm_compensation) = [0, 1, 1, 1, 2, 2, 2, 2, 2]
   ! largest l and number of radial points of the one-centre expansion around an atom
   INTEGER, PARAMETER, PRIVATE                          :: l_one_centre = 6, n_radial_one_centre = 260
   ! Limit the number of elements per rank and batch of the one-centre transforms.
   INTEGER, PARAMETER, PRIVATE                         :: bloch_batch_elements = 10000000
   ! exponent of the compensation Gaussians (bohr⁻²)
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: compensation_exponent = 4.0_dp
   ! K = q + G with |K| below this (bohr⁻¹) is the q = 0, G = 0 term, left out of the K sums
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: K_zero_threshold = 1.0E-10_dp
   ! K sums over two compensation Gaussians end at K² = 76 α: exp(-K²/2α) < 1E-16
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: K2_max_per_exponent_two_gaussians = 76.0_dp
   ! K sums over one compensation Gaussian end at K² = 148 α: exp(-K²/4α) < 1E-16
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: K2_max_per_exponent_one_gaussian = 148.0_dp
   ! grid point on the face between two images: offset ±1/2 (fractional BvK coordinates) up to round-off
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: image_face_tolerance = 64.0_dp*EPSILON(1.0_dp)
   ! step (bohr⁻¹) of the central difference of the solid harmonics, exact for any step (degree <= 2)
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: solid_harmonics_step = 1.0_dp
   ! 2 N_i s_i (mesh size N_i, shift s_i) of a Monkhorst-Pack mesh is an integer up to this
   REAL(KIND=dp), PARAMETER, PRIVATE                    :: mesh_shift_tolerance = 1.0E-6_dp

CONTAINS

! **************************************************************************************************
!> \brief Adds to the RI-RS exchange of the valence functions all terms of Σˣ_n(k) with a steep
!>        (core)
!>        AO function, from the density matrix of all occupied bands, P(k') = Σ_m C_m(k') C_m(k')†.
!>
!>        A pair density ρ = ψ*_mk' ψ_nk is ρᵛ + Σ_a ρˢ_a: ρᵛ has two valence functions, ρˢ_a at
!>        least
!>        one steep function of atom a. ρˢ_a is split into compensation Gaussians ĝ_a = Σ_c Q^c g_c
!>        (c = (a, l <= 2, m), unit multipole, exponent compensation_exponent) with the multipoles
!>        Q^c = ∫ r^l Y_lm ρˢ_a, and the remainder ρˢ_a - ĝ_a without multipoles up to l = 2. With
!>        ρ̃ = ρᵛ + Σ_a ĝ_a,
!>
!>           (ρ|ρ) = (ρᵛ|ρᵛ) + 2 Re (ρᵛ|ĝ) + (ĝ|ĝ) + Σ_a [(ρ|ρ)_a - (ρ̃|ρ̃)_a].
!>
!>        (ρᵛ|ρᵛ): RI-RS, compute_Sigma_x_from_V. Σ_a [(ρ|ρ)_a - (ρ̃|ρ̃)_a]:
!>        one_centre_exchange_and_multipoles.
!>        (ĝ|ĝ): compensation_compensation_exchange. 2 Re (ρᵛ|ĝ): valence_compensation_exchange.
!> \param bs_env ...
!> \param potential_of_compensation W_lc(q): grid point l of this rank, compensation Gaussian c, q
!>        of the mesh
!> \param first_own_point first grid point l of this rank
!> \param sigma_x_bands Σˣ_n(k) of the RI-RS exchange of the valence functions; the terms with steep
!>        functions are added
!> \param sigma_x_matrices forces: Σˣ_pq(k) of the terms with steep functions without the q → 0
!>        head, which does not depend on the orbitals, is added; indexed (p, q, k of this rank, spin)
!> \param virial forces: -dE/dε of this rank is added (the q → 0 head E_head = -(s/2) v_M N_occ on
!>        rank 0)
!> \param dE_dR forces: dE/dR_A of this rank through the steep terms at fixed orbitals is added
!> \param xi_own forces: dE/dϕ_μ(k, r_l) of 2 Re (ρᵛ|ĝ) of the grid points of this rank, valence
!>        functions μ, all k, spin (valence_compensation_exchange)
!> \param potential_adjoint forces: dE/dW_lc(q) of the grid points of this rank, all q
! **************************************************************************************************
   SUBROUTINE add_sigma_x_of_steep_functions(bs_env, potential_of_compensation, first_own_point, &
                                             sigma_x_bands, sigma_x_matrices, virial, dE_dR, xi_own, &
                                             potential_adjoint)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN) :: potential_of_compensation(:, :, :)
      INTEGER, INTENT(IN)                                :: first_own_point
      REAL(KIND=dp), INTENT(INOUT)                       :: sigma_x_bands(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: sigma_x_matrices(:, :, :, :)
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: virial(3, 3), dE_dR(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: xi_own(:, :, :, :), &
                                                            potential_adjoint(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_sigma_x_of_steep_functions'

      COMPLEX(KIND=dp), ALLOCATABLE :: coeff(:, :), coeff_occ(:, :, :), coulomb_adjoint(:, :, :), &
         coulomb_mesh(:, :, :), matrices(:, :, :), multipole_adjoint(:, :, :), &
         multipole_all_occ(:, :, :), multipole_occ(:, :, :), multipole_own(:, :, :), &
         own_coeff(:, :, :, :)
      INTEGER :: c, handle, i, i_atom, i_ch, i_gamma, i_h, ispin, j_kp, mesh(3), n_atom, n_ch, &
         n_comp, n_function, n_h, n_kp, n_kp_scf, n_mo, n_occ, n_own
      INTEGER, ALLOCATABLE :: ao_of_function(:), ch_comp(:), ch_function(:), ch_hard(:), &
         first_function_of_atom(:), hard_functions(:), valence_functions(:)
      LOGICAL, ALLOCATABLE                               :: is_steep(:)
      REAL(KIND=dp)                                      :: charge_adjoint, madelung, &
                                                            madelung_shifted, &
                                                            madelung_shifted_strain(3, 3), &
                                                            madelung_strain(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: sigma_terms(:, :, :)
      TYPE(cp_3d_c_p_type), ALLOCATABLE                  :: one_centre_adjoint(:)
      TYPE(mp_para_env_type), POINTER                    :: env
      REAL(KIND=dp) :: atom_positions(3, bs_env%n_atom)
      COMPLEX(KIND=dp) :: charges(n_lm_compensation*bs_env%n_atom)

      CALL timeset(routineN, handle)

      ! the steep terms take every band below the Fermi level as fully occupied
      IF (bs_env%temperature > 0.0_dp) THEN
         CALL cp_abort(__LOCATION__, &
                       "Core functions (SEPARATE_CORE_VALENCE_BASIS) need an SCF without Fermi-Dirac smearing")
      END IF

      env => bs_env%para_env
      n_atom = bs_env%n_atom
      n_mo = bs_env%n_ao
      n_comp = n_lm_compensation*n_atom
      n_kp = bs_env%kpoints_DOS%nkp
      n_kp_scf = bs_env%nkp_scf_desymm
      DO i_atom = 1, n_atom
         atom_positions(:, i_atom) = pbc(bs_env%ri_rs%particle_set(i_atom)%r, bs_env%ri_rs%cell)
      END DO
      ! v_M of the Γ-centred q = k - k' and of the q mesh of the RI-RS terms (shifted for even N)
      CALL madelung_constant_of_bvk_supercell(bs_env, [0, 0, 0], madelung, madelung_strain)
      CALL madelung_constant_of_bvk_supercell(bs_env, shift_parity_of_q_mesh(bs_env), madelung_shifted, &
                                              madelung_shifted_strain)

      ! valence and steep functions of the atoms, the AO function μ of each, and the pairs
      ! (compensation Gaussian c of atom a, steep function h of atom a), ordered by c
      CALL valence_and_steep_functions(bs_env, ao_of_function, is_steep, first_function_of_atom)
      n_function = SIZE(ao_of_function)
      ALLOCATE (hard_functions(COUNT(is_steep)), valence_functions(COUNT(.NOT. is_steep)))
      hard_functions(:) = PACK([(i, i=1, n_function)], is_steep)
      valence_functions(:) = PACK([(i, i=1, n_function)],.NOT. is_steep)
      n_h = SIZE(hard_functions)
      n_ch = n_lm_compensation*n_h
      ALLOCATE (ch_function(n_ch), ch_comp(n_ch), ch_hard(n_ch))
      i_ch = 0
      DO i_atom = 1, n_atom
         DO c = 1, n_lm_compensation
            DO i_h = 1, n_h
               IF (hard_functions(i_h) < first_function_of_atom(i_atom) .OR. &
                   hard_functions(i_h) >= first_function_of_atom(i_atom + 1)) THEN
                  CYCLE
               END IF
               i_ch = i_ch + 1
               ch_function(i_ch) = hard_functions(i_h)
               ch_hard(i_ch) = i_h
               ch_comp(i_ch) = n_lm_compensation*(i_atom - 1) + c
            END DO
         END DO
      END DO

      ! C_μn(k) of the AO function μ of each valence and steep function
      CALL mo_coefficients_of_rank(bs_env%para_env, bs_env%cfm_mo_coeff_kp, own_coeff, &
                                   ao_of_function)
      n_own = SIZE(own_coeff, 3)
      ALLOCATE (coeff(n_mo, n_mo), sigma_terms(n_mo, n_kp, 4), multipole_own(n_ch, n_mo, n_own))
      ! band-structure k-points off the SCF mesh are interpolated from a Γ-centred mesh only
      IF (n_kp /= n_kp_scf .AND. ANY(shift_parity_of_q_mesh(bs_env) /= 0)) THEN
         CALL cp_abort(__LOCATION__, &
                       "Band structure with steep functions (SEPARATE_CORE_VALENCE_BASIS) needs "// &
                       "a Γ-centred k mesh: set KPOINTS%GAMMA_CENTERED T")
      END IF
      ! Σˣ_pq(k) only in force runs; a zero-size array otherwise
      IF (PRESENT(sigma_x_matrices)) THEN
         IF (n_kp /= n_kp_scf) THEN
            CALL cp_abort(__LOCATION__, &
                          "RI_RS_RPA forces with core functions: remove the band-structure "// &
                          "k-points (KPOINT_SET) of PROPERTIES%BANDSTRUCTURE")
         END IF
         ALLOCATE (matrices(n_mo, n_mo, n_own))
      ELSE
         ALLOCATE (matrices(0, 0, 0))
      END IF

      ! Coulomb matrix of the compensation Gaussians at q = k - k' of the k mesh: q = R/N on the
      ! Γ-centred
      ! mesh also for even N (the k mesh itself is shifted then), stored at the class of R
      mesh = bs_env%kpoints_scf_desymm%nkp_grid
      CPASSERT(PRODUCT(mesh) == n_kp_scf)
      ALLOCATE (coulomb_mesh(n_comp, n_comp, n_kp_scf))
      coulomb_mesh = z_zero
      DO c = 1, n_kp_scf
         IF (MODULO(c, env%num_pe) /= env%mepos) CYCLE
         CALL compensation_coulomb_matrix(bs_env, atom_positions, REAL(cell_of_class(c, mesh), dp)/REAL(mesh, dp), &
                                          compensation_exponent, coulomb_mesh(:, :, c))
      END DO
      CALL env%sum(coulomb_mesh)
      ! the q → 0 head takes v_M of the shifted mesh; the charges of ĝ at q = 0 (class 1) need N_k (v_M - v_M^shifted)
      CALL compensation_gaussians_fourier([0.0_dp, 0.0_dp, 0.0_dp], atom_positions, compensation_exponent, g=charges)
      CALL zgerc(n_comp, n_comp, CMPLX(REAL(n_kp_scf, dp)*(madelung - madelung_shifted), 0.0_dp, KIND=dp), &
                 charges, 1, charges, 1, coulomb_mesh(:, :, 1), n_comp)
      IF (PRESENT(dE_dR)) ALLOCATE (coulomb_adjoint(n_comp, n_comp, n_kp_scf), SOURCE=z_zero)

      i_gamma = gamma_index_of_kpoints_DOS(bs_env)
      IF (bs_env%unit_nr > 0 .AND. i_gamma > 0) THEN
         n_occ = bs_env%n_occ(1)
         WRITE (bs_env%unit_nr, &
                '(T2,A,T61,2F10.3)') 'Σˣ valence basis (RI-RS), VBM and CBM at Γ (eV):', &
            sigma_x_bands(n_occ:n_occ + 1, i_gamma, 1)*evolt
      END IF
      DO ispin = 1, bs_env%n_spin
         n_occ = bs_env%n_occ(ispin)
         sigma_terms = 0.0_dp
         multipole_own = z_zero
         IF (PRESENT(sigma_x_matrices)) matrices(:, :, :) = z_zero
         ALLOCATE (coeff_occ(n_function, n_occ, n_kp_scf), multipole_occ(n_ch, n_occ, n_kp_scf))
         multipole_occ = z_zero
         IF (PRESENT(dE_dR)) THEN
            ALLOCATE (multipole_all_occ(n_ch, n_occ, n_kp_scf), &
                      multipole_adjoint(n_ch, n_function, n_own), SOURCE=z_zero)
            ALLOCATE (one_centre_adjoint(n_atom))
         END IF
         DO j_kp = 1, n_kp_scf
            CALL cp_cfm_get_submatrix(bs_env%cfm_mo_coeff_kp(j_kp, ispin), coeff)
            coeff_occ(:, :, j_kp) = coeff(ao_of_function, 1:n_occ)
         END DO

         CALL one_centre_exchange_and_multipoles(bs_env, atom_positions, is_steep, &
                                                 first_function_of_atom, valence_functions, &
                                                 own_coeff(:, :, :, ispin), coeff_occ, &
                                                 ch_function, ch_comp, sigma_terms(:, :, 1), &
                                                 matrices, multipole_occ, multipole_own, &
                                                 multipole_all_occ, one_centre_adjoint)
         CALL env%sum(multipole_occ)
         IF (PRESENT(dE_dR)) CALL env%sum(multipole_all_occ)
         ! the adjoints are allocated only for forces (absent otherwise)
         CALL compensation_compensation_exchange(bs_env, madelung_shifted, own_coeff(:, :, :, ispin), &
                                                 coeff_occ, multipole_occ, multipole_own, &
                                                 hard_functions, valence_functions, ch_function, &
                                                 ch_comp, ch_hard, coulomb_mesh, &
                                                 sigma_terms(:, :, 2), sigma_terms(:, :, 4), &
                                                 matrices, multipole_adjoint, coulomb_adjoint)
         CALL valence_compensation_exchange(bs_env, atom_positions, potential_of_compensation, &
                                            first_own_point, first_function_of_atom, &
                                            own_coeff(:, :, :, ispin), coeff_occ, &
                                            multipole_occ, multipole_own, hard_functions, &
                                            valence_functions, ch_comp, ch_hard, ispin, &
                                            sigma_terms(:, :, 3), matrices, multipole_all_occ, &
                                            xi_own, potential_adjoint, multipole_adjoint)
         IF (PRESENT(dE_dR)) THEN
            CALL forces_of_one_centre_expansions(bs_env, atom_positions, is_steep, &
                                                 first_function_of_atom, ch_function, ch_comp, &
                                                 multipole_adjoint, one_centre_adjoint, dE_dR, virial)
            DO i_atom = 1, n_atom
               IF (ASSOCIATED(one_centre_adjoint(i_atom)%array)) DEALLOCATE (one_centre_adjoint(i_atom)%array)
            END DO
            DEALLOCATE (multipole_all_occ, multipole_adjoint, one_centre_adjoint)
         END IF
         DEALLOCATE (coeff_occ, multipole_occ)

         CALL env%sum(sigma_terms)
         IF (PRESENT(sigma_x_matrices)) THEN
            sigma_x_matrices(:, :, :, ispin) = sigma_x_matrices(:, :, :, ispin) + matrices
         END IF
         ! E_head = -(s/2) v_M n_occ of this spin, once over the ranks
         IF (PRESENT(virial) .AND. env%mepos == 0) THEN
            virial(:, :) = virial + 0.5_dp*bs_env%spin_degeneracy*REAL(n_occ, dp)*madelung_shifted_strain
         END IF
         sigma_x_bands(:, :, ispin) = sigma_x_bands(:, :, ispin) + SUM(sigma_terms, DIM=3)

         IF (bs_env%unit_nr > 0 .AND. i_gamma > 0 .AND. ispin == 1) THEN
            WRITE (bs_env%unit_nr, &
                   '(T2,A,T61,2F10.3)') 'Σˣ steep functions, one-centre, VBM, CBM at Γ (eV):', &
               sigma_terms(n_occ:n_occ + 1, i_gamma, 1)*evolt
            WRITE (bs_env%unit_nr, &
                   '(T2,A,T61,2F10.3)') 'Σˣ steep functions, (ĝ|ĝ), VBM, CBM at Γ (eV):', &
               sigma_terms(n_occ:n_occ + 1, i_gamma, 2)*evolt
            WRITE (bs_env%unit_nr, &
                   '(T2,A,T61,2F10.3)') 'Σˣ steep functions, 2Re(ρᵛ|ĝ), VBM, CBM at Γ (eV):', &
               sigma_terms(n_occ:n_occ + 1, i_gamma, 3)*evolt
            WRITE (bs_env%unit_nr, &
                   '(T2,A,T61,2F10.3)') 'Σˣ steep functions, q → 0 head, VBM, CBM at Γ (eV):', &
               sigma_terms(n_occ:n_occ + 1, i_gamma, 4)*evolt
         END IF
      END DO
      IF (PRESENT(dE_dR)) THEN
         CALL env%sum(coulomb_adjoint)
         CALL forces_of_compensation_coulomb_matrices(bs_env, atom_positions, coulomb_adjoint, dE_dR, &
                                                      virial)
         ! strain derivative of the q = 0 charge term N_k (v_M - v_M^shifted) Q_a* Q_b
         IF (env%mepos == 0) THEN
            charge_adjoint = REAL(DOT_PRODUCT(charges, MATMUL(coulomb_adjoint(:, :, 1), charges)), dp)
            virial(:, :) = virial - REAL(n_kp_scf, dp)*charge_adjoint*(madelung_strain - madelung_shifted_strain)
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE add_sigma_x_of_steep_functions

! **************************************************************************************************
!> \brief Functions of this module, ordered by atom: the valence functions v_μ of the atom, then
!>        its steep functions h_μ (split_ao_functions_into_diffuse_and_steep_parts), with the AO
!>        function μ of each.
!> \param bs_env ...
!> \param ao_of_function AO function μ of each function
!> \param is_steep steep functions
!> \param first_function_of_atom first function of each atom; entry n_atom + 1 is the number of
!>        functions + 1
! **************************************************************************************************
   SUBROUTINE valence_and_steep_functions(bs_env, ao_of_function, is_steep, first_function_of_atom)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: ao_of_function(:)
      LOGICAL, ALLOCATABLE, INTENT(OUT)                  :: is_steep(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: first_function_of_atom(:)

      INTEGER                                            :: i_atom, n_function
      LOGICAL, ALLOCATABLE                               :: steep_of_atom(:), valence_of_atom(:)

      n_function = SIZE(bs_env%valence_aos) + SIZE(bs_env%steep_aos)
      ALLOCATE (ao_of_function(n_function), is_steep(n_function), &
                first_function_of_atom(bs_env%n_atom + 1), &
                valence_of_atom(SIZE(bs_env%valence_aos)), steep_of_atom(SIZE(bs_env%steep_aos)))
      n_function = 0
      DO i_atom = 1, bs_env%n_atom
         first_function_of_atom(i_atom) = n_function + 1
         ASSOCIATE (first => bs_env%i_ao_start_from_atom(i_atom), &
                    last => bs_env%i_ao_end_from_atom(i_atom))
            valence_of_atom(:) = bs_env%valence_aos >= first .AND. bs_env%valence_aos <= last
            ao_of_function(n_function + 1:n_function + COUNT(valence_of_atom)) = &
               PACK(bs_env%valence_aos, valence_of_atom)
            is_steep(n_function + 1:n_function + COUNT(valence_of_atom)) = .FALSE.
            n_function = n_function + COUNT(valence_of_atom)
            steep_of_atom(:) = bs_env%steep_aos >= first .AND. bs_env%steep_aos <= last
            ao_of_function(n_function + 1:n_function + COUNT(steep_of_atom)) = &
               PACK(bs_env%steep_aos, steep_of_atom)
            is_steep(n_function + 1:n_function + COUNT(steep_of_atom)) = .TRUE.
            n_function = n_function + COUNT(steep_of_atom)
         END ASSOCIATE
      END DO
      first_function_of_atom(bs_env%n_atom + 1) = n_function + 1

   END SUBROUTINE valence_and_steep_functions

! **************************************************************************************************
!> \brief One-centre terms Σ_a [(ρ|ρ)_a - (ρ̃|ρ̃)_a] of add_sigma_x_of_steep_functions and the
!>        multipoles of the pair densities with a steep function.
!>
!>        Expand each AO around atom a, ϕ_μ(r) = Σ_lm f_μ,lm(r) Y_lm(r̂), in an orthonormal
!>        radial basis on a logarithmic grid. The two blocks of G(k) are F(k) C_valence(k)
!>        and H C(k), with F(k) = Σ_R e^{ik·R} F_R for the diffuse functions and H for the
!>        steep functions of atom a. Build X once from D = 1/N_k Σ_k' Re G_occ(k') G_occ(k')†,
!>        then evaluate Σ_n(k) = Re [G(k)† X G(k)]_nn on the owner of k.
!> \param bs_env ...
!> \param atom_positions ...
!> \param is_steep steep functions
!> \param first_function_of_atom first function of each atom
!> \param valence_functions indices of diffuse components in the split basis
!> \param own_coeff C(k) of the k of this rank
!> \param coeff_occ C_occ(k') of the k' of the mesh
!> \param ch_function steep function h of the pair (c, h)
!> \param ch_comp compensation Gaussian c of the pair (c, h)
!> \param sigma_one_centre Σ_n(k), k of this rank
!> \param matrices Σ_pq(k) = [G(k)† X G(k)]_pq is added, k of this rank (forces; zero size else)
!> \param multipole_occ Σ_(λ valence) Q^c_hλ C_λm(k'), k' of this rank
!> \param multipole_own Σ_λ Q^c_hλ C_λn(k), all λ, k of this rank
!> \param multipole_all_occ Σ_λ Q^c_hλ C_λm(k'), all λ, k' of this rank (forces)
!> \param one_centre_adjoint forces: dE/dF_cλ(k) of E = s/2 Tr[D X(D)] for every atom, k of this
!>        rank, is added: 2s/N_k Σ_(n occupied) [X G(k)]*_cn C_λn(k)
! **************************************************************************************************
   SUBROUTINE one_centre_exchange_and_multipoles(bs_env, atom_positions, is_steep, &
                                                 first_function_of_atom, valence_functions, &
                                                 own_coeff, coeff_occ, &
                                                 ch_function, ch_comp, &
                                                 sigma_one_centre, matrices, multipole_occ, &
                                                 multipole_own, multipole_all_occ, one_centre_adjoint)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      LOGICAL, INTENT(IN)                                :: is_steep(:)
      INTEGER, INTENT(IN)                                :: first_function_of_atom(:), &
                                                            valence_functions(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: own_coeff(:, :, :), coeff_occ(:, :, :)
      INTEGER, INTENT(IN)                                :: ch_function(:), ch_comp(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: sigma_one_centre(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: matrices(:, :, :), &
                                                            multipole_occ(:, :, :), &
                                                            multipole_own(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: multipole_all_occ(:, :, :)
      TYPE(cp_3d_c_p_type), INTENT(INOUT), OPTIONAL      :: one_centre_adjoint(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'one_centre_exchange_and_multipoles'

      COMPLEX(KIND=dp), ALLOCATABLE :: c_valence(:, :), exchange_g(:, :), f_k(:, :, :), g(:, :), &
         hard_complex(:, :), multipole_atom(:, :), multipole_columns(:, :)
      COMPLEX(KIND=dp), DIMENSION(:, :, :), POINTER      :: atom_adjoint
      INTEGER :: cols_per_thread, first_col, first_k, handle, i, i_atom, i_k, i_kp, i_local, j, &
         last_k, n_c, n_ch_atom, n_cols, n_function, n_k, n_k_batch, n_kp_scf, n_mo, n_occ, n_own, &
         n_threads, n_valence, rows_per_rank, t, tp
      INTEGER, ALLOCATABLE                               :: atom_ch(:), cells(:, :), n_rad(:), &
                                                            used_cells(:)
      LOGICAL                                            :: forces
      LOGICAL, ALLOCATABLE                               :: is_hard(:)
      REAL(KIND=dp)                                      :: adjoint_scale
      REAL(KIND=dp), ALLOCATABLE :: coulomb_kernel(:, :, :), density_matrix(:, :, :, :), &
         density_matrix_stacked(:, :), exchange(:, :, :, :), exchange_stacked(:, :), &
         g_split(:, :), gaunt(:, :, :), hard(:, :), multipole_operator(:, :, :), &
         radial_basis(:, :, :), radius(:), valence_cells(:, :, :), y(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_function = SIZE(is_steep)
      n_valence = SIZE(valence_functions)
      n_mo = bs_env%n_ao
      n_occ = SIZE(coeff_occ, 2)
      n_kp_scf = SIZE(coeff_occ, 3)
      n_own = SIZE(own_coeff, 3)
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      forces = PRESENT(one_centre_adjoint)
      adjoint_scale = 2.0_dp*bs_env%spin_degeneracy/REAL(n_kp_scf, dp)
      NULLIFY (atom_adjoint)
      ALLOCATE (is_hard(n_function), c_valence(n_valence, n_mo))
      DO i_atom = 1, bs_env%n_atom
         is_hard(:) = .FALSE.
         ASSOCIATE (first => first_function_of_atom(i_atom), &
                    last => first_function_of_atom(i_atom + 1) - 1)
            is_hard(first:last) = is_steep(first:last)
         END ASSOCIATE
         IF (.NOT. ANY(is_hard)) CYCLE
         CALL one_centre_expansion_of_ao_functions(bs_env, atom_positions(:, i_atom), is_steep, &
                                                   is_hard, first_function_of_atom, &
                                                   l_one_centre, n_radial_one_centre, &
                                                   radius, coulomb_kernel, gaunt, n_rad, &
                                                   radial_basis, used_cells, hard, &
                                                   valence_cells, valence_functions)
         CALL distribute_one_centre_rows(env, bs_env%index_to_cell_3c, used_cells, valence_cells, cells)
         n_c = SIZE(hard, 1)
         CALL multipole_operator_in_one_centre_functions(l_one_centre, n_rad, radial_basis, radius, &
                                                         gaunt, hard, &
                                                         PACK([(i, i=1, n_function)], is_hard), &
                                                         multipole_operator)
         ! Q^c_hx of the pairs (c, h) of this atom as columns
         ALLOCATE (atom_ch(COUNT(is_hard(ch_function))))
         atom_ch(:) = PACK([(i, i=1, SIZE(ch_function))], is_hard(ch_function))
         n_ch_atom = SIZE(atom_ch)
         ALLOCATE (multipole_columns(n_c, n_ch_atom), multipole_atom(n_ch_atom, n_mo), &
                   hard_complex(n_c, n_function))
         DO j = 1, n_ch_atom
            multipole_columns(:, j) = CMPLX(multipole_operator(:, ch_function(atom_ch(j)), &
                                                               MODULO(ch_comp(atom_ch(j)) - 1, &
                                                                      n_lm_compensation) + 1), &
                                            KIND=dp)
         END DO
         hard_complex(:, :) = CMPLX(hard, KIND=dp)
         ! A round starts at rank zero. Bound the local row block and the phase table as well
         ! as the full matrices received by the cyclic k owners.
         rows_per_rank = (n_c + env%num_pe - 1)/env%num_pe
         n_k_batch = env%num_pe*MAX(1, bloch_batch_elements/env%num_pe/ &
                                    MAX(SIZE(cells, 2), rows_per_rank*MAX(n_valence, n_occ)))

         ! D = 1/N_k Σ_k' Re G_occ(k') G_occ(k')†; the k' of a batch on the OpenMP threads, then the
         ! product of the batch with blocks of columns of D on the threads
         ALLOCATE (density_matrix_stacked(2*n_c, 2*n_c), g(2*n_c, n_mo))
         density_matrix_stacked = 0.0_dp
         cols_per_thread = (2*n_c + n_threads - 1)/n_threads
         DO first_k = 1, n_kp_scf, n_k_batch
            IF (n_occ == 0) EXIT
            last_k = MIN(n_kp_scf, first_k + n_k_batch - 1)
            CALL bloch_sums_on_k_owners(env, bs_env%kpoints_DOS%xkp(:, first_k:last_k), cells, &
                                        valence_cells, n_c, f_k, &
                                        coeff_occ(:, :, first_k:last_k), valence_functions)
            n_k = SIZE(f_k, 3)
            ALLOCATE (g_split(2*n_c, 2*n_occ*n_k))
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
            !$OMP SHARED(atom_ch, coeff_occ, f_k, first_k, g_split, hard_complex) &
            !$OMP SHARED(env, multipole_columns) &
            !$OMP SHARED(multipole_all_occ, multipole_occ, n_c, n_ch_atom, n_function, n_k, n_occ) &
            !$OMP PRIVATE(g, i_kp, multipole_atom)
            DO i_k = 1, n_k
               i_kp = first_k + env%mepos + (i_k - 1)*env%num_pe
               g(1:n_c, 1:n_occ) = f_k(:, :, i_k)
               CALL zgemm('N', 'N', n_c, n_occ, n_function, z_one, hard_complex, n_c, &
                          coeff_occ(:, :, i_kp), n_function, z_zero, g(n_c + 1, 1), 2*n_c)
               g_split(:, 2*n_occ*(i_k - 1) + 1:2*n_occ*(i_k - 1) + n_occ) = REAL(g(:, 1:n_occ), &
                                                                                  KIND=dp)
               g_split(:, 2*n_occ*(i_k - 1) + n_occ + 1:2*n_occ*i_k) = AIMAG(g(:, 1:n_occ))
               ! Σ_(λ valence) Q^c_hλ(k') C_λm(k')
               CALL zgemm('T', 'N', n_ch_atom, n_occ, n_c, z_one, multipole_columns, n_c, g, &
                          2*n_c, z_zero, &
                          multipole_atom, n_ch_atom)
               multipole_occ(atom_ch, :, i_kp) = multipole_atom(:, 1:n_occ)
               IF (PRESENT(multipole_all_occ)) THEN
                  g(1:n_c, 1:n_occ) = g(1:n_c, 1:n_occ) + g(n_c + 1:, 1:n_occ)
                  CALL zgemm('T', 'N', n_ch_atom, n_occ, n_c, z_one, multipole_columns, n_c, g, &
                             2*n_c, z_zero, multipole_atom, n_ch_atom)
                  multipole_all_occ(atom_ch, :, i_kp) = multipole_atom(:, 1:n_occ)
               END IF
            END DO
            !$OMP END PARALLEL DO
            IF (n_k > 0) THEN
               !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
               !$OMP SHARED(cols_per_thread, density_matrix_stacked, g_split, n_c, n_k, n_kp_scf) &
               !$OMP SHARED(n_occ) &
               !$OMP PRIVATE(n_cols)
               DO first_col = 1, 2*n_c, cols_per_thread
                  n_cols = MIN(cols_per_thread, 2*n_c - first_col + 1)
                  CALL dgemm('N', 'T', 2*n_c, n_cols, 2*n_occ*n_k, 1.0_dp/REAL(n_kp_scf, dp), &
                             g_split, 2*n_c, g_split(first_col:, 1), 2*n_c, 1.0_dp, &
                             density_matrix_stacked(:, first_col), 2*n_c)
               END DO
               !$OMP END PARALLEL DO
            END IF
            DEALLOCATE (f_k, g_split)
         END DO
         CALL env%sum(density_matrix_stacked)
         ALLOCATE (density_matrix(n_c, n_c, 2, 2))
         DO tp = 1, 2
            DO t = 1, 2
               density_matrix(:, :, t, tp) = density_matrix_stacked((t - 1)*n_c + 1:t*n_c, &
                                                                    (tp - 1)*n_c + 1:tp*n_c)
            END DO
         END DO
         CALL exchange_in_one_centre_functions(env, l_one_centre, n_rad, radial_basis, radius, &
                                               coulomb_kernel, gaunt, &
                                               ANY(hard /= 0.0_dp, DIM=2), density_matrix, exchange)
         ALLOCATE (exchange_stacked(2*n_c, 2*n_c))
         DO tp = 1, 2
            DO t = 1, 2
               exchange_stacked((t - 1)*n_c + 1:t*n_c, (tp - 1)*n_c + 1:tp*n_c) = exchange(:, :, &
                                                                                           t, tp)
            END DO
         END DO

         ! Σ_n(k) = Re [G(k)† X G(k)]_nn, with real and imaginary part of G as columns of one real
         ! matrix;
         ! the k of a batch on the OpenMP threads
         ALLOCATE (g_split(2*n_c, 2*n_mo), y(2*n_c, 2*n_mo), exchange_g(2*n_c, n_mo))
         IF (forces) THEN
            IF (.NOT. ASSOCIATED(one_centre_adjoint(i_atom)%array)) THEN
               ALLOCATE (one_centre_adjoint(i_atom)%array(n_c, n_function, n_own))
               one_centre_adjoint(i_atom)%array(:, :, :) = z_zero
            END IF
            atom_adjoint => one_centre_adjoint(i_atom)%array
         END IF
         DO first_k = 1, bs_env%kpoints_DOS%nkp, n_k_batch
            last_k = MIN(bs_env%kpoints_DOS%nkp, first_k + n_k_batch - 1)
            CALL bloch_sums_on_k_owners(env, bs_env%kpoints_DOS%xkp(:, first_k:last_k), cells, &
                                        valence_cells, n_c, f_k)
            n_k = SIZE(f_k, 3)
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
            !$OMP SHARED(adjoint_scale, atom_adjoint, atom_ch, exchange_stacked, f_k, first_k) &
            !$OMP SHARED(env, forces, hard_complex, matrices, multipole_columns, n_occ) &
            !$OMP SHARED(multipole_own, n_c, n_ch_atom, n_function, n_k, n_mo, own_coeff) &
            !$OMP SHARED(sigma_one_centre, valence_functions, n_valence) &
            !$OMP PRIVATE(c_valence, exchange_g, g, g_split, i_kp, i_local, multipole_atom, y)
            DO i_k = 1, n_k
               i_local = (first_k - 1)/env%num_pe + i_k
               i_kp = first_k + env%mepos + (i_k - 1)*env%num_pe
               c_valence(:, :) = own_coeff(valence_functions, :, i_local)
               CALL zgemm('N', 'N', n_c, n_mo, n_valence, z_one, f_k(:, :, i_k), n_c, &
                          c_valence, n_valence, z_zero, g, 2*n_c)
               CALL zgemm('N', 'N', n_c, n_mo, n_function, z_one, hard_complex, n_c, &
                          own_coeff(:, :, i_local), n_function, z_zero, g(n_c + 1, 1), 2*n_c)
               g_split(:, 1:n_mo) = REAL(g, KIND=dp)
               g_split(:, n_mo + 1:) = AIMAG(g)
               CALL dgemm('N', 'N', 2*n_c, 2*n_mo, 2*n_c, 1.0_dp, exchange_stacked, 2*n_c, &
                          g_split, 2*n_c, 0.0_dp, &
                          y, 2*n_c)
               sigma_one_centre(:, i_kp) = sigma_one_centre(:, i_kp) &
                                           + SUM(g_split(:, 1:n_mo)*y(:, 1:n_mo) &
                                                 + g_split(:, n_mo + 1:)*y(:, n_mo + 1:), DIM=1)
               exchange_g(:, :) = CMPLX(y(:, 1:n_mo), y(:, n_mo + 1:), KIND=dp)
               IF (SIZE(matrices) > 0) THEN
                  CALL zgemm('C', 'N', n_mo, n_mo, 2*n_c, z_one, g, 2*n_c, exchange_g, 2*n_c, &
                             z_one, matrices(:, :, i_local), n_mo)
               END IF
               IF (forces) THEN
                  CALL zgemm('N', 'T', n_c, n_function, n_occ, CMPLX(adjoint_scale, KIND=dp), &
                             CONJG(exchange_g(1:n_c, 1:n_occ)), n_c, own_coeff(:, :, i_local), &
                             n_function, &
                             z_one, atom_adjoint(:, :, i_local), n_c)
               END IF
               ! Σ_λ Q^c_hλ C_λn(k) of the valence and the steep functions λ
               g(1:n_c, :) = g(1:n_c, :) + g(n_c + 1:, :)
               CALL zgemm('T', 'N', n_ch_atom, n_mo, n_c, z_one, multipole_columns, n_c, g, 2*n_c, &
                          z_zero, &
                          multipole_atom, n_ch_atom)
               multipole_own(atom_ch, :, i_local) = multipole_atom
            END DO
            !$OMP END PARALLEL DO
            DEALLOCATE (f_k)
         END DO
         DEALLOCATE (atom_ch, cells, density_matrix, density_matrix_stacked, exchange, exchange_g, &
                     exchange_stacked, g, g_split, hard_complex, multipole_atom, multipole_columns, &
                     multipole_operator, valence_cells, y)
      END DO

      CALL timestop(handle)

   END SUBROUTINE one_centre_exchange_and_multipoles

! **************************************************************************************************
!> \brief Forces and stress through the radial functions f_λR,b(r_i) of the valence functions λ
!>        around an atom a with steep functions (radial_functions_of_cell). They enter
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
!>        The steep functions of atom a move with the atom; the other steep functions are left out
!>        of the one-centre expansion.
!> \param bs_env ...
!> \param atom_positions ...
!> \param is_steep steep functions
!> \param first_function_of_atom first function of each atom
!> \param ch_function steep function h of the pair (c, h)
!> \param ch_comp compensation Gaussian c of the pair (c, h)
!> \param multipole_adjoint G^Q_jλ(k), k of this rank
!> \param one_centre_adjoint G^F_cλ(k) of every atom with steep functions, k of this rank
!> \param dE_dR dE/dR_A of this rank is added, indexed (Cartesian direction, atom)
!> \param virial -dE/dε of this rank is added
! **************************************************************************************************
   SUBROUTINE forces_of_one_centre_expansions(bs_env, atom_positions, is_steep, &
                                              first_function_of_atom, ch_function, ch_comp, &
                                              multipole_adjoint, one_centre_adjoint, dE_dR, virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      LOGICAL, INTENT(IN)                                :: is_steep(:)
      INTEGER, INTENT(IN)                                :: first_function_of_atom(:), &
                                                            ch_function(:), ch_comp(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: multipole_adjoint(:, :, :)
      TYPE(cp_3d_c_p_type), INTENT(IN)                   :: one_centre_adjoint(:)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_of_one_centre_expansions'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: adjoint_k(:, :, :)
      INTEGER :: a, b, c, first_point, first_row, handle, i, i_atom, i_function, i_local, &
         i_radial, i_used, j, l_a, l_c, mu_atom, n_a, n_angular, n_c, n_ch_atom, n_function, &
         n_grid_radial, n_own, n_points
      INTEGER, ALLOCATABLE                               :: atom_ch(:), cell_3c(:), cells(:, :), &
                                                            first_of(:), first_shell(:), n_rad(:)
      LOGICAL, ALLOCATABLE                               :: is_hard(:)
      REAL(KIND=dp)                                      :: g(3), log_step, separation(3)
      REAL(KIND=dp), ALLOCATABLE :: adjoint_R(:, :, :), coulomb_kernel(:, :, :), dphi(:, :, :), &
         f_h(:, :), gaunt(:, :, :), grid_points(:, :), grid_weight(:, :), hard(:, :), &
         own_k_frac(:, :), phi(:, :), psi_radial(:, :), radial_basis(:, :, :), radial_map(:, :), &
         radius(:), y_lm_weighted(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_function = SIZE(is_steep)
      n_own = SIZE(multipole_adjoint, 3)
      ALLOCATE (own_k_frac(3, n_own))
      own_k_frac(:, :) = bs_env%kpoints_DOS%xkp(:, [(env%mepos + 1 + (i_local - 1)*env%num_pe, i_local=1, n_own)])
      n_a = (l_one_centre + 1)**2
      n_grid_radial = n_a*n_radial_one_centre
      ALLOCATE (is_hard(n_function))
      DO i_atom = 1, bs_env%n_atom
         is_hard(:) = .FALSE.
         ASSOCIATE (first => first_function_of_atom(i_atom), &
                    last => first_function_of_atom(i_atom + 1) - 1)
            is_hard(first:last) = is_steep(first:last)
         END ASSOCIATE
         IF (.NOT. ANY(is_hard)) CYCLE
         CALL one_centre_expansion_of_ao_functions(bs_env, atom_positions(:, i_atom), is_steep, &
                                                   is_hard, first_function_of_atom, l_one_centre, &
                                                   n_radial_one_centre, radius, coulomb_kernel, &
                                                   gaunt, n_rad, radial_basis, cell_3c, hard, &
                                                   grid_points=grid_points, &
                                                   y_lm_weighted=y_lm_weighted, first_shell=first_shell)
         n_angular = SIZE(y_lm_weighted, 2)
         n_points = n_radial_one_centre*n_angular
         n_c = SIZE(hard, 1)
         log_step = LOG(radius(2)/radius(1))
         ALLOCATE (first_of(n_a))
         first_of(1) = 1
         DO a = 2, n_a
            first_of(a) = first_of(a - 1) + n_rad(INT(SQRT(REAL(a - 2, dp))))
         END DO
         ALLOCATE (atom_ch(COUNT(is_hard(ch_function))))
         atom_ch(:) = PACK([(i, i=1, SIZE(ch_function))], is_hard(ch_function))
         n_ch_atom = SIZE(atom_ch)

         ! radial_map = [M_j(b, i) of the pairs j = (c, h) of this atom, u_n(r_i) of c = (b, n)],
         ! rows b + n_a (i - 1)
         ALLOCATE (radial_map(n_grid_radial, n_ch_atom + n_c), f_h(n_radial_one_centre, n_a))
         radial_map = 0.0_dp
         DO j = 1, n_ch_atom
            DO a = 1, n_a
               l_a = INT(SQRT(REAL(a - 1, dp)))
               f_h(:, a) = MATMUL(radial_basis(:, 1:n_rad(l_a), l_a), &
                                  hard(first_of(a):first_of(a) + n_rad(l_a) - 1, ch_function(atom_ch(j))))
            END DO
            c = MODULO(ch_comp(atom_ch(j)) - 1, n_lm_compensation) + 1
            l_c = INT(SQRT(REAL(c - 1, dp)))
            DO i_radial = 1, n_radial_one_centre
               radial_map(n_a*(i_radial - 1) + 1:n_a*i_radial, j) = &
                  log_step*radius(i_radial)**(3 + l_c)*MATMUL(f_h(i_radial, :), gaunt(1:n_a, 1:n_a, c))
            END DO
         END DO
         DO a = 1, n_a
            l_a = INT(SQRT(REAL(a - 1, dp)))
            DO i = 1, n_rad(l_a)
               radial_map(a:n_grid_radial:n_a, n_ch_atom + first_of(a) + i - 1) = radial_basis(:, i, l_a)
            END DO
         END DO

         ! Re Σ_k e^{ik·R} [G^Q(k); G^F(k)] of the cells R of this rank with AO functions on the
         ! atom grid
         ALLOCATE (cells(3, SIZE(cell_3c)), adjoint_k(n_ch_atom + n_c, n_function, n_own))
         cells(:, :) = bs_env%index_to_cell_3c(:, cell_3c)
         adjoint_k(1:n_ch_atom, :, :) = multipole_adjoint(atom_ch, :, :)
         adjoint_k(n_ch_atom + 1:, :, :) = z_zero
         IF (ASSOCIATED(one_centre_adjoint(i_atom)%array)) THEN
            adjoint_k(n_ch_atom + 1:, :, :) = one_centre_adjoint(i_atom)%array
         END IF
         CALL cell_sums_of_distributed_kpoints(env, own_k_frac, adjoint_k, cells, adjoint_R)

         ALLOCATE (phi(n_points, n_function), dphi(3, n_points, n_function), &
                   psi_radial(n_grid_radial, n_function), grid_weight(n_points, n_function))
         DO i_used = 1, SIZE(cells, 2)
            first_point = (first_shell(cell_3c(i_used)) - 1)*n_angular + 1
            first_row = (first_shell(cell_3c(i_used)) - 1)*n_a + 1
            CALL values_of_valence_and_steep_functions(bs_env, first_function_of_atom, &
                                                       grid_points(:, first_point:), cell_3c(i_used), &
                                                       phi(first_point:, :), dphi(:, first_point:, :))
            CALL dgemm('N', 'N', n_grid_radial - first_row + 1, n_function, n_ch_atom + n_c, 1.0_dp, &
                       radial_map(first_row, 1), n_grid_radial, adjoint_R(:, :, i_used), n_ch_atom + n_c, &
                       0.0_dp, psi_radial(first_row, 1), n_grid_radial)
            ! Φ(p, λ) = Σ_b 4π w_p Y_b(r̂_p) Ψ(b, i_p, λ)
            DO i_radial = first_shell(cell_3c(i_used)), n_radial_one_centre
               CALL dgemm('T', 'N', n_angular, n_function, n_a, 1.0_dp, y_lm_weighted, SIZE(y_lm_weighted, 1), &
                          psi_radial(n_a*(i_radial - 1) + 1, 1), n_grid_radial, 0.0_dp, &
                          grid_weight((i_radial - 1)*n_angular + 1, 1), n_points)
            END DO
            DO mu_atom = 1, bs_env%n_atom
               g(:) = 0.0_dp
               DO i_function = first_function_of_atom(mu_atom), first_function_of_atom(mu_atom + 1) - 1
                  IF (is_steep(i_function)) CYCLE
                  g(:) = g + MATMUL(dphi(:, first_point:, i_function), grid_weight(first_point:, i_function))
               END DO
               dE_dR(:, i_atom) = dE_dR(:, i_atom) + g
               dE_dR(:, mu_atom) = dE_dR(:, mu_atom) - g
               separation(:) = atom_positions(:, i_atom) - atom_positions(:, mu_atom) - &
                               MATMUL(bs_env%ri_rs%cell%hmat, REAL(cells(:, i_used), dp))
               DO b = 1, 3
                  virial(:, b) = virial(:, b) - g*separation(b)
               END DO
            END DO
         END DO
         DEALLOCATE (adjoint_k, adjoint_R, atom_ch, cell_3c, cells, dphi, f_h, first_of, grid_points, grid_weight, &
                     phi, psi_radial, radial_map)
      END DO

      CALL timestop(handle)

   END SUBROUTINE forces_of_one_centre_expansions

! **************************************************************************************************
!> \brief (ĝ|ĝ) of add_sigma_x_of_steep_functions and the q → 0 head of the whole pair densities.
!>
!>        The charge of compensation Gaussian c in the pair density ψ*_mk' ψ_nk is
!>        Z_c(m, n) = Σ_(α of c) A_αm(k')* B_αn(k), with two kinds of α = (c, h):
!>
!>           A = C_hm(k'),               B = [Q^c C(k)]_hn     (all functions at k),
!>           A = [Q^c C_occ(k')]_hm,     B = C_hn(k)           (valence functions at k').
!>
!>        Then -1/N_k Σ_k'm Σ_cc' Z_c* W_cc'(k - k') Z_c' = -1/N_k Σ_αα' B_αn* T_αα'(k) B_α'n with
!>        T_αα'(k) = Σ_k' W_c(α)c(α')(k - k') P_αα'(k') and P(k') = A(k') A(k')†. P is stored for
!>        the n_h + n_ch different rows of A (the first kind does not depend on c) and for one
!>        block of k' at a time. For k off the k mesh (band path), W(k - k') is the Fourier
!>        interpolation of W from the mesh, as for the valence functions.
!> \param bs_env ...
!> \param madelung v_M of the Born-von Kármán supercell for the q mesh of the RI-RS terms
!> \param own_coeff C(k) of the k of this rank
!> \param coeff_occ C_occ(k') of the k' of the mesh
!> \param multipole_occ Σ_(λ valence) Q^c_hλ C_λm(k') of all k'
!> \param multipole_own Σ_λ Q^c_hλ C_λn(k) of the k of this rank
!> \param hard_functions steep functions
!> \param valence_functions valence functions
!> \param ch_function steep function h of the pair (c, h)
!> \param ch_comp compensation Gaussian c of the pair (c, h)
!> \param ch_hard index of h in hard_functions
!> \param coulomb_mesh (ĝ_a|ĝ_b) at q = R/N of the mesh, indexed by the class of R
!> \param sigma_compensation (ĝ|ĝ) part of Σ_n(k), k of this rank
!> \param sigma_head q → 0 head of Σ_n(k), occupied bands, k of this rank
!> \param matrices Σ_pq(k) = -1/N_k [B(k)† T(k) B(k)]_pq is added, k of this rank (forces; zero size
!>        else)
!> \param multipole_adjoint forces: dE/dQ^c_hλ(k) of E = s/(2N_k) Σ_k Σ_(n occupied) Σ_nn(k),
!>        k of this rank, is added. With O(k) = B_occ(k) B_occ(k)†, dE = Re Σ G^B dB + Re Σ G^A dA,
!>        G^B = -s/N_k² [T B_occ]*, G^A(k') = -s/N_k² Σ_k Σ_α' W_c(α)c(α') O_α'α(k) A_r(α')(k')*
!>        for the rows α of A with multipoles, and dQ = dB C_occᵀ, dA C_occᵀ.
!> \param coulomb_adjoint forces: Y_ab(q) with dE = Re Σ_q Σ_ab Y_ab(q) dW_ab(q), q of the mesh
!>        (rank-partial sums), is added
! **************************************************************************************************
   SUBROUTINE compensation_compensation_exchange(bs_env, madelung, own_coeff, coeff_occ, &
                                                 multipole_occ, multipole_own, hard_functions, &
                                                 valence_functions, ch_function, ch_comp, ch_hard, &
                                                 coulomb_mesh, sigma_compensation, sigma_head, &
                                                 matrices, multipole_adjoint, coulomb_adjoint)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: madelung
      COMPLEX(KIND=dp), INTENT(IN)                       :: own_coeff(:, :, :), coeff_occ(:, :, :), &
                                                            multipole_occ(:, :, :), &
                                                            multipole_own(:, :, :)
      INTEGER, INTENT(IN)                                :: hard_functions(:), valence_functions(:), &
                                                            ch_function(:), ch_comp(:), ch_hard(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: coulomb_mesh(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: sigma_compensation(:, :), &
                                                            sigma_head(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: matrices(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: multipole_adjoint(:, :, :), &
                                                            coulomb_adjoint(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compensation_compensation_exchange'
      REAL(KIND=dp), PARAMETER :: eps_on_mesh = 1.0E-6_dp, p_elements_per_block = 2.5E7_dp

      COMPLEX(KIND=dp), ALLOCATABLE :: a_adjoint(:, :, :), a_rows(:, :), b(:, :), &
         b_adjoint(:, :, :), cell_phase(:), coulomb(:, :, :), coulomb_cells(:, :, :), o(:, :, :), &
         own_phase(:, :), p(:, :, :), t(:, :, :), tb(:, :), wo(:, :), y_mesh(:, :, :)
      INTEGER :: alpha, alpha_p, first_kp, first_own, handle, i, i_block, i_cell, i_cls, i_kp, &
         i_local, i_own, j_kp, mesh(3), n_alpha, n_block, n_ch, n_comp, n_function, n_h, &
         n_in_block, n_kp_scf, n_mo, n_occ, n_own, n_own_block, n_own_in_block, n_rows
      INTEGER, ALLOCATABLE                               :: bvk_cells(:, :), class_of_block(:), &
                                                            comp_of_alpha(:), row_of_alpha(:)
      LOGICAL                                            :: forces
      REAL(KIND=dp)                                      :: energy_scale, q_mesh(3)
      REAL(KIND=dp), ALLOCATABLE                         :: q_of_class(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_function = SIZE(own_coeff, 1)
      n_mo = bs_env%n_ao
      n_occ = SIZE(coeff_occ, 2)
      n_kp_scf = SIZE(coeff_occ, 3)
      n_own = SIZE(own_coeff, 3)
      n_h = SIZE(hard_functions)
      n_ch = SIZE(ch_function)
      n_rows = n_h + n_ch
      n_alpha = 2*n_ch
      ALLOCATE (row_of_alpha(n_alpha), comp_of_alpha(n_alpha))
      row_of_alpha(:) = [ch_hard, n_h + [(i, i=1, n_ch)]]
      comp_of_alpha(:) = [ch_comp, ch_comp]
      forces = PRESENT(multipole_adjoint)
      energy_scale = bs_env%spin_degeneracy/REAL(n_kp_scf, dp)**2
      ALLOCATE (a_adjoint(n_ch, n_occ, MERGE(n_kp_scf, 0, forces)), &
                b_adjoint(n_ch, n_function, MERGE(n_own, 0, forces)), &
                y_mesh(SIZE(coulomb_mesh, 1), SIZE(coulomb_mesh, 2), MERGE(n_kp_scf, 0, forces)), &
                SOURCE=z_zero)

      ! W(R) = 1/N_k Σ_q e^{-iq·R} W(q) on the cells R of the Born-von Kármán supercell. The
      ! reciprocal-space sum at k - k' off the mesh would hold 4π/(Ω|k - k'|²), which diverges next
      ! to a mesh point, although -v_M below already holds the q → 0 term at every k.
      mesh = bs_env%kpoints_scf_desymm%nkp_grid
      n_comp = SIZE(coulomb_mesh, 1)
      ALLOCATE (bvk_cells(3, n_kp_scf), q_of_class(3, n_kp_scf), &
                coulomb_cells(n_comp, n_comp, n_kp_scf), own_phase(n_kp_scf, n_own))
      DO i_cell = 1, n_kp_scf
         bvk_cells(:, i_cell) = cell_of_class(i_cell, mesh)
      END DO
      q_of_class(:, :) = REAL(bvk_cells, dp)/SPREAD(REAL(mesh, dp), 2, n_kp_scf)
      CALL k_grid_to_cell_fft(coulomb_mesh, q_of_class, mesh, bvk_cells, coulomb_cells)
      ! e^{ik·R} of the k of this rank; for k - k' off the mesh, W(k - k') = Σ_R W(R) e^{ik·R}
      ! e^{-ik'·R} (k' on the Γ-centred mesh, so e^{-ik'·R} is the same for all images of R).
      ! The images are the shortest R + N L, not the shortest R + N L + τ_a - τ_b of the atom pair:
      ! exact on the mesh, smooth between mesh points, where Σˣ depends on the choice of the origin
      ! of the crystal by an error that vanishes with the k mesh (LiH: 4 meV for 2x2x2, less than
      ! 1 meV for 4x4x4)
      CALL bloch_phases_of_shortest_images(bs_env, bvk_cells, &
                                           bs_env%kpoints_DOS%xkp(:, env%mepos + 1:bs_env%kpoints_DOS%nkp:env%num_pe), &
                                           own_phase)

      ! T_αα'(k) for blocks of the k of this rank, summed over blocks of k': P(k') of all k' and
      ! T(k) of all k at once would need n_rows² N_k and n_alpha² N_k/N_ranks complex numbers;
      ! p_elements_per_block complex numbers of P(k') and of T(k) are held at once
      n_block = MAX(1, MIN(n_kp_scf, INT(p_elements_per_block/REAL(n_rows, dp)**2)))
      n_own_block = MAX(1, MIN(n_own, INT(p_elements_per_block/REAL(n_alpha, dp)**2)))
      ALLOCATE (t(n_alpha, n_alpha, n_own_block), p(n_rows, n_rows, n_block), &
                coulomb(n_comp, n_comp, n_block), class_of_block(n_block), b(n_alpha, n_mo), &
                tb(n_alpha, n_mo), o(n_alpha, n_alpha, MERGE(n_own_block, 0, forces)))
      DO first_own = 1, n_own, n_own_block
         n_own_in_block = MIN(n_own_block, n_own - first_own + 1)
         t = z_zero
         ! O(k) = B_occ(k) B_occ(k)† of the k of this block
         DO i_own = 1, MERGE(n_own_in_block, 0, forces)
            i_local = first_own + i_own - 1
            b(1:n_ch, :) = multipole_own(:, :, i_local)
            b(n_ch + 1:, :) = own_coeff(ch_function, :, i_local)
            CALL zgemm('N', 'C', n_alpha, n_alpha, n_occ, z_one, b, n_alpha, b, n_alpha, z_zero, &
                       o(:, :, i_own), n_alpha)
         END DO
         DO first_kp = 1, n_kp_scf, n_block
            n_in_block = MIN(n_block, n_kp_scf - first_kp + 1)
            ! P(k') = A(k') A(k')†
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
            !$OMP SHARED(coeff_occ, first_kp, hard_functions, multipole_occ, n_h, n_in_block, n_occ) &
            !$OMP SHARED(n_rows, p) &
            !$OMP PRIVATE(a_rows, j_kp)
            DO i_block = 1, n_in_block
               j_kp = first_kp + i_block - 1
               ALLOCATE (a_rows(n_rows, n_occ))
               a_rows(1:n_h, :) = coeff_occ(hard_functions, :, j_kp)
               a_rows(n_h + 1:, :) = multipole_occ(:, :, j_kp)
               CALL zgemm('N', 'C', n_rows, n_rows, n_occ, z_one, a_rows, n_rows, a_rows, n_rows, &
                          z_zero, p(:, :, i_block), n_rows)
               DEALLOCATE (a_rows)
            END DO
            !$OMP END PARALLEL DO
            DO i_own = 1, n_own_in_block
               i_kp = env%mepos + 1 + (first_own + i_own - 2)*env%num_pe
               ! W(k - k'): k - k' of the mesh from the table, other k (band path) interpolated
               !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
               !$OMP SHARED(bs_env, bvk_cells, class_of_block, coulomb, coulomb_cells, coulomb_mesh) &
               !$OMP SHARED(first_kp, first_own, forces, i_kp, i_own, mesh, n_comp, n_in_block) &
               !$OMP SHARED(n_kp_scf, own_phase) &
               !$OMP PRIVATE(cell_phase, i_cell, j_kp, q_mesh)
               DO i_block = 1, n_in_block
                  j_kp = first_kp + i_block - 1
                  q_mesh(:) = (bs_env%kpoints_DOS%xkp(:, i_kp) - bs_env%kpoints_DOS%xkp(:, j_kp))* &
                              REAL(mesh, dp)
                  ! k - k' is a vector of the k mesh: (k - k') N has integer components within
                  ! eps_on_mesh
                  IF (ALL(ABS(q_mesh - ANINT(q_mesh)) < eps_on_mesh)) THEN
                     class_of_block(i_block) = class_of_cell(NINT(q_mesh), mesh)
                     coulomb(:, :, i_block) = coulomb_mesh(:, :, class_of_block(i_block))
                  ELSE
                     CPASSERT(.NOT. forces)
                     ALLOCATE (cell_phase(n_kp_scf))
                     DO i_cell = 1, n_kp_scf
                        cell_phase(i_cell) = own_phase(i_cell, first_own + i_own - 1)* &
                                             EXP(-gaussi*twopi*SUM(bs_env%kpoints_DOS%xkp(:, j_kp)* &
                                                                   REAL(bvk_cells(:, i_cell), dp)))
                     END DO
                     CALL zgemv('N', n_comp**2, n_kp_scf, z_one, coulomb_cells, n_comp**2, cell_phase, &
                                1, z_zero, coulomb(:, :, i_block), 1)
                     DEALLOCATE (cell_phase)
                  END IF
               END DO
               !$OMP END PARALLEL DO
               !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
               !$OMP SHARED(comp_of_alpha, coulomb, i_own, n_alpha, n_in_block, p, row_of_alpha, t) &
               !$OMP PRIVATE(alpha, i_block)
               DO alpha_p = 1, n_alpha
                  DO i_block = 1, n_in_block
                     DO alpha = 1, n_alpha
                        t(alpha, alpha_p, i_own) = t(alpha, alpha_p, i_own) + &
                                                   coulomb(comp_of_alpha(alpha), &
                                                           comp_of_alpha(alpha_p), i_block)* &
                                                   p(row_of_alpha(alpha), row_of_alpha(alpha_p), &
                                                     i_block)
                     END DO
                  END DO
               END DO
               !$OMP END PARALLEL DO
               IF (forces) THEN
                  !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
                  !$OMP SHARED(a_adjoint, ch_comp, class_of_block, coeff_occ, comp_of_alpha, coulomb) &
                  !$OMP SHARED(energy_scale, first_kp, hard_functions, i_own, multipole_occ, n_alpha) &
                  !$OMP SHARED(n_ch, n_h, n_in_block, n_occ, n_rows, o, p, row_of_alpha, y_mesh) &
                  !$OMP PRIVATE(a_rows, alpha, alpha_p, i_cls, j_kp, wo)
                  DO i_block = 1, n_in_block
                     ! the k' of a block, and so the classes of k - k', differ: no write conflicts
                     j_kp = first_kp + i_block - 1
                     i_cls = class_of_block(i_block)
                     ALLOCATE (wo(n_ch, n_alpha), a_rows(n_rows, n_occ))
                     ! G^A(k') of the multipole rows α = n_ch + j of A
                     DO alpha_p = 1, n_alpha
                        wo(:, alpha_p) = coulomb(ch_comp, comp_of_alpha(alpha_p), i_block)* &
                                         o(alpha_p, n_ch + 1:, i_own)
                     END DO
                     a_rows(1:n_h, :) = coeff_occ(hard_functions, :, j_kp)
                     a_rows(n_h + 1:, :) = multipole_occ(:, :, j_kp)
                     ! Y_ab(q) += -s/(2N_k²) Σ_(c(α)=a, c(α')=b) P_r(α)r(α')(k') O_α'α(k)
                     DO alpha_p = 1, n_alpha
                        DO alpha = 1, n_alpha
                           y_mesh(comp_of_alpha(alpha), comp_of_alpha(alpha_p), i_cls) = &
                              y_mesh(comp_of_alpha(alpha), comp_of_alpha(alpha_p), i_cls) - &
                              0.5_dp*energy_scale*p(row_of_alpha(alpha), row_of_alpha(alpha_p), &
                                                    i_block)*o(alpha_p, alpha, i_own)
                        END DO
                     END DO
                     CALL zgemm('N', 'N', n_ch, n_occ, n_alpha, CMPLX(-energy_scale, KIND=dp), wo, &
                                n_ch, CONJG(a_rows(row_of_alpha, :)), n_alpha, z_one, &
                                a_adjoint(:, :, j_kp), n_ch)
                     DEALLOCATE (wo, a_rows)
                  END DO
                  !$OMP END PARALLEL DO
               END IF
            END DO
         END DO

         DO i_own = 1, n_own_in_block
            i_local = first_own + i_own - 1
            i_kp = env%mepos + 1 + (i_local - 1)*env%num_pe
            ! q → 0 head of the Coulomb interaction of the whole pair densities (charge δ_mn at q = 0):
            ! the constant v_M/N of V(R) in every cell gives -v_M to every occupied band at every k,
            ! also at k of the band path that are not in the mesh
            sigma_head(1:n_occ, i_kp) = sigma_head(1:n_occ, i_kp) - madelung
            b(1:n_ch, :) = multipole_own(:, :, i_local)
            b(n_ch + 1:, :) = own_coeff(ch_function, :, i_local)
            CALL zgemm('N', 'N', n_alpha, n_mo, n_alpha, z_one, t(:, :, i_own), n_alpha, b, &
                       n_alpha, z_zero, tb, n_alpha)
            IF (forces) THEN
               ! G^B Q-part: -s/N_k² Σ_(n occupied) [T B]*_jn C_λn(k)
               b_adjoint(:, :, i_local) = -energy_scale*TRANSPOSE(MATMUL(own_coeff(:, 1:n_occ, i_local), &
                                                                         CONJG(TRANSPOSE(tb(1:n_ch, 1:n_occ)))))
            END IF
            sigma_compensation(:, i_kp) = sigma_compensation(:, i_kp) - &
                                          REAL(SUM(CONJG(b)*tb, DIM=1), KIND=dp)/REAL(n_kp_scf, dp)
            IF (SIZE(matrices) > 0) THEN
               CALL zgemm('C', 'N', n_mo, n_mo, n_alpha, CMPLX(-1.0_dp/REAL(n_kp_scf, dp), KIND=dp), &
                          b, n_alpha, tb, n_alpha, z_one, matrices(:, :, i_local), n_mo)
            END IF
         END DO
      END DO
      DEALLOCATE (t, p, coulomb, class_of_block, bvk_cells, q_of_class, coulomb_cells, own_phase, b, &
                  tb, o)

      ! G^A of all k' to the k' of this rank: dQ = dA C_occᵀ with the valence λ of A
      IF (forces) THEN
         CALL env%sum(a_adjoint)
         DO i_local = 1, n_own
            i_kp = env%mepos + 1 + (i_local - 1)*env%num_pe
            b_adjoint(:, valence_functions, i_local) = b_adjoint(:, valence_functions, i_local) + &
                                                       MATMUL(a_adjoint(:, :, i_kp), &
                                                              TRANSPOSE(coeff_occ(valence_functions, :, i_kp)))
         END DO
         multipole_adjoint(:, :, :) = multipole_adjoint + b_adjoint
         coulomb_adjoint(:, :, :) = coulomb_adjoint + y_mesh
      END IF

      CALL timestop(handle)

   END SUBROUTINE compensation_compensation_exchange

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
!>        of g_c at the RI-RS grid point l. Each MPI rank has a block of grid points; with
!>        ψᵛ_n(k, r_l) = Σ_μ ϕ_μ(k, r_l) C_μn(k) the sum over l becomes z_μ(k) = Σ_l ϕ_μ(k, r_l)*
!>        s_l(k)
!>        for all k, which is summed over the ranks onto the rank that owns k (reduce-scatter) and
!>        contracted
!>        with C(k) there.
!>        BLAS runs on one thread: the products are split into blocks of columns on the OpenMP
!>        threads.
!> \param bs_env ...
!> \param atom_positions R_a, in the cell
!> \param potential_of_compensation W_lc(q) of the grid points of this rank
!> \param first_own_point first grid point of this rank
!> \param first_function_of_atom first function of each atom
!> \param own_coeff C(k) of the k of this rank
!> \param coeff_occ C_occ(k') of the k' of the mesh
!> \param multipole_occ Σ_(λ valence) Q^c_hλ C_λm(k') of all k'
!> \param multipole_own Σ_λ Q^c_hλ C_λn(k) of the k of this rank
!> \param hard_functions steep functions
!> \param valence_functions valence functions
!> \param ch_comp compensation Gaussian c of the pair (c, h)
!> \param ch_hard index of h in hard_functions
!> \param ispin spin of the orbitals and of xi_own
!> \param sigma_valence_compensation 2 Re (ρᵛ|ĝ) part of Σ_n(k), k of this rank
!> \param matrices Σ_pq(k) = -[C(k)† Y(k) + Y(k)† C(k)]_pq, Y = z(k) B(k), is added, k of this rank
!>        (forces; zero size else)
!> \param multipole_all_occ Σ_λ Q^c_hλ C_λm(k), all λ, occupied bands, all k (forces)
!> \param xi_own forces: Ξ_lμ(k) = dE/dϕ_μ(k, r_l) of E = s/(2N_k) Σ_kn Σ_n(k) through both pair
!>        densities, -s/N_k [S(k)* C_v,occ(k)ᵀ]_lμ, S(k) = s(k) B_occ(k), is added for the grid points
!>        of this rank, the valence functions μ and all k, indexed (l, μ, k, spin)
!> \param potential_adjoint forces: dE/dW_lc(q) of the grid points of this rank is added
!> \param multipole_adjoint forces: dE/dQ^c_hλ(k) through both pair densities, -2s/N_k [P(k) z1(k)]ᵀ
!>        with P = C_occ C_occ†, is added, k of this rank
! **************************************************************************************************
   SUBROUTINE valence_compensation_exchange(bs_env, atom_positions, potential_of_compensation, &
                                            first_own_point, first_function_of_atom, own_coeff, &
                                            coeff_occ, multipole_occ, multipole_own, &
                                            hard_functions, valence_functions, ch_comp, ch_hard, &
                                            ispin, sigma_valence_compensation, matrices, &
                                            multipole_all_occ, xi_own, potential_adjoint, &
                                            multipole_adjoint)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN) :: potential_of_compensation(:, :, :)
      INTEGER, INTENT(IN)                                :: first_own_point, &
                                                            first_function_of_atom(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: own_coeff(:, :, :), coeff_occ(:, :, :), &
                                                            multipole_occ(:, :, :), &
                                                            multipole_own(:, :, :)
      INTEGER, INTENT(IN)                                :: hard_functions(:), valence_functions(:), &
                                                            ch_comp(:), ch_hard(:), ispin
      REAL(KIND=dp), INTENT(INOUT) :: sigma_valence_compensation(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: matrices(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: multipole_all_occ(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: xi_own(:, :, :, :), &
                                                            potential_adjoint(:, :, :), &
                                                            multipole_adjoint(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'valence_compensation_exchange'
      REAL(KIND=dp), PARAMETER                           :: elements_per_batch = 1.0E7_dp

      COMPLEX(KIND=dp), ALLOCATABLE :: b(:, :), b_occ(:, :), beta(:, :, :), bloch_phase(:, :), &
         coeff_hard_occ(:, :, :), coeff_valence_occ(:, :, :), g_R(:, :, :), gamma_R(:, :, :), &
         occ_z(:, :), phase_back(:, :), phase_forward(:, :), phi_k(:, :, :), potential_R(:, :, :), &
         psi(:, :), s(:, :, :), s_occ(:, :), t(:, :, :), t_R(:, :, :), u(:, :, :), y(:, :), z(:, :)
      INTEGER :: c, cells_per_thread, first_block, first_l, handle, i_atom, i_cell, i_ch, i_kp, &
         i_local, i_R, image_shift(3), j_kp, k_per_thread, last_l, mesh(3), n, n_batch, n_block, &
         n_cells_3c, n_cells_bvk, n_ch, n_comp, n_function, n_h, n_kp, n_kp_scf, n_mo, n_occ, &
         n_own, n_own_points, n_steep, n_threads, row, shift_parity(3)
      INTEGER, ALLOCATABLE                               :: bvk_cells(:, :)
      LOGICAL                                            :: forces
      REAL(KIND=dp)                                      :: energy_scale, grid_frac(3), &
                                                            image_offset(3)
      REAL(KIND=dp), ALLOCATABLE                         :: atom_frac(:, :), image_sign(:, :, :), &
                                                            phi_cells(:, :, :), phi_R(:, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_function = SIZE(coeff_occ, 1)
      n_mo = bs_env%n_ao
      n_occ = SIZE(coeff_occ, 2)
      n_kp_scf = SIZE(coeff_occ, 3)
      n_kp = bs_env%kpoints_DOS%nkp
      n_own = SIZE(own_coeff, 3)
      n_own_points = SIZE(potential_of_compensation, 1)
      n_comp = SIZE(potential_of_compensation, 2)
      n_h = SIZE(hard_functions)
      n_ch = SIZE(ch_comp)
      n_steep = n_h + n_ch
      n_cells_3c = bs_env%nimages_3c

      ! cells of the Born-von Kármán supercell, centred at the origin; Fourier phases between them
      ! and k (for k off the mesh, e^{ik·R} averaged over the shortest images of R)
      mesh = bs_env%kpoints_scf_desymm%nkp_grid
      n_cells_bvk = PRODUCT(mesh)
      ALLOCATE (bvk_cells(3, n_cells_bvk))
      DO i_cell = 1, n_cells_bvk
         bvk_cells(:, i_cell) = cell_of_class(i_cell, mesh)
      END DO
      ! A mesh shifted by half a spacing (even Monkhorst-Pack) makes W_lc(R) e^{ik·R} t(R) change
      ! sign under R → R + N_i a_i: each grid point takes the image nearest to it, R_a + R + N m.
      shift_parity(:) = shift_parity_of_q_mesh(bs_env)
      ALLOCATE (atom_frac(3, SIZE(atom_positions, 2)))
      atom_frac(:, :) = MATMUL(bs_env%ri_rs%cell%h_inv, atom_positions)
      ALLOCATE (bloch_phase(n_kp_scf, n_cells_bvk), phase_forward(n_kp_scf, n_cells_bvk), &
                phase_back(n_cells_bvk, n_kp))
      DO i_cell = 1, n_cells_bvk
         DO j_kp = 1, n_kp_scf
            bloch_phase(j_kp, i_cell) = EXP(-gaussi*twopi*SUM(bs_env%kpoints_chi_eps_W%xkp(:, &
                                                                                           j_kp)* &
                                                              REAL(bvk_cells(:, i_cell), &
                                                                   dp)))/REAL(n_kp_scf, dp)
            phase_forward(j_kp, i_cell) = EXP(-gaussi*twopi*SUM(bs_env%kpoints_DOS%xkp(:, j_kp)* &
                                                                REAL(bvk_cells(:, i_cell), &
                                                                     dp)))/REAL(n_kp_scf, dp)
         END DO
      END DO
      CALL bloch_phases_of_shortest_images(bs_env, bvk_cells, bs_env%kpoints_DOS%xkp(:, 1:n_kp), &
                                           phase_back)
      ALLOCATE (coeff_hard_occ(n_h, n_occ, n_kp_scf))
      coeff_hard_occ(:, :, :) = coeff_occ(hard_functions, :, :)
      ! E = s/(2N_k) Σ_kn Σ_n(k) = -s/N_k Re Σ_kn Σ_l ψᵛ_n(k, r_l)* S_ln(k)
      forces = PRESENT(xi_own)
      energy_scale = bs_env%spin_degeneracy/REAL(n_kp_scf, dp)
      IF (forces) THEN
         ALLOCATE (coeff_valence_occ(SIZE(valence_functions), n_occ, n_kp_scf))
         coeff_valence_occ(:, :, :) = coeff_occ(valence_functions, :, :)
      END IF
      n_threads = 1
!$    n_threads = omp_get_max_threads()
      cells_per_thread = (n_cells_bvk + n_threads - 1)/n_threads
      k_per_thread = (n_kp + n_threads - 1)/n_threads

      n_batch &
         = MAX(1, &
               MIN(n_own_points, &
                   INT(elements_per_batch/(REAL(MAX(n_steep, n_function), &
                                                dp)*REAL(MAX(n_kp, n_cells_bvk), dp)))))
      ALLOCATE (image_sign(n_batch, SIZE(atom_positions, 2), n_cells_bvk))
      ALLOCATE (phi_R(n_batch, n_function), phi_cells(n_batch, n_function, n_cells_3c), psi(n_batch, n_occ), &
                potential_R(n_batch, n_comp, n_cells_bvk), t(n_batch, n_steep, n_kp_scf), &
                t_R(n_batch, n_steep, n_cells_bvk), u(n_batch, n_steep, n_cells_bvk), &
                s(n_batch, n_steep, n_kp))
      IF (forces) THEN
         ALLOCATE (beta(n_batch, n_steep, n_kp_scf), gamma_R(n_batch, n_steep, n_cells_bvk), &
                   g_R(n_batch, n_comp, n_cells_bvk))
      END IF
      ALLOCATE (z(n_function*n_steep, n_kp))
      phi_cells = 0.0_dp
      potential_R = z_zero
      z = z_zero
      DO first_l = first_own_point, first_own_point + n_own_points - 1, n_batch
         last_l = MIN(first_own_point + n_own_points - 1, first_l + n_batch - 1)
         n = last_l - first_l + 1
         ! ϕ_μ(k, r_l) of the valence functions; rows after n stay zero
         DO i_R = 1, n_cells_3c
            CALL values_of_valence_and_steep_functions(bs_env, first_function_of_atom, &
                                                       bs_env%ri_rs%grid_points(:, first_l:last_l), &
                                                       i_R, phi_R(1:n, :))
            phi_R(1:n, hard_functions) = 0.0_dp
            phi_cells(1:n, :, i_R) = phi_R(1:n, :)
            phi_cells(n + 1:, :, i_R) = 0.0_dp
         END DO
         CALL bloch_sums_of_cells(bs_env%kpoints_DOS%xkp(:, 1:n_kp), bs_env%index_to_cell_3c, &
                                  phi_cells, phi_k)
         ! W_lc(R) of the grid points of this batch
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
         !$OMP SHARED(bloch_phase, first_l, first_own_point, n, n_batch, n_cells_bvk, n_comp) &
         !$OMP SHARED(n_kp_scf) &
         !$OMP SHARED(n_own_points, potential_of_compensation, potential_R)
         DO c = 1, n_comp
            CALL zgemm('N', 'N', n, n_cells_bvk, n_kp_scf, z_one, &
                       potential_of_compensation(first_l - first_own_point + 1:, c, 1), &
                       n_own_points*n_comp, &
                       bloch_phase, n_kp_scf, z_zero, potential_R(:, c, 1), n_batch*n_comp)
         END DO
         !$OMP END PARALLEL DO
         ! W_lc(R + N m) = (-1)^(m·shift_parity) W_lc(R), m = nint((r_l - R_a - R)/N) in lattice units;
         ! two equidistant images of opposite sign cancel
         image_sign(:, :, :) = 1.0_dp
         DO row = 1, n
            grid_frac(:) = MATMUL(bs_env%ri_rs%cell%h_inv, bs_env%ri_rs%grid_points(:, first_l + row - 1))
            DO i_cell = 1, n_cells_bvk
               DO i_atom = 1, SIZE(atom_positions, 2)
                  image_offset(:) = (grid_frac - atom_frac(:, i_atom) - REAL(bvk_cells(:, i_cell), dp))/ &
                                    REAL(mesh, dp)
                  image_shift(:) = NINT(image_offset)
                  IF (MODULO(SUM(image_shift*shift_parity), 2) == 1) image_sign(row, i_atom, i_cell) = -1.0_dp
                  IF (ANY(shift_parity == 1 .AND. &
                          ABS(ABS(image_offset - image_shift) - 0.5_dp) < image_face_tolerance)) THEN
                     image_sign(row, i_atom, i_cell) = 0.0_dp
                  END IF
               END DO
            END DO
         END DO
         DO i_cell = 1, n_cells_bvk
            DO c = 1, n_comp
               potential_R(:, c, i_cell) = image_sign(:, (c - 1)/n_lm_compensation + 1, i_cell)*potential_R(:, c, i_cell)
            END DO
         END DO
         ! t(k') = [t1, t2] and t(R)
         ! forces: β(k) = ψ(k)* B_occ(k)ᵀ, B_occ = [Q C_occ; C_h,occ] of all λ
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(beta, coeff_hard_occ, coeff_occ, forces, multipole_all_occ, multipole_occ) &
         !$OMP SHARED(n_batch, n_ch, n_function, n_h) &
         !$OMP SHARED(n_kp_scf, n_occ, n_steep, phi_k, t) &
         !$OMP PRIVATE(b_occ, psi)
         DO j_kp = 1, n_kp_scf
            CALL zgemm('N', 'N', n_batch, n_occ, n_function, z_one, phi_k(:, :, j_kp), n_batch, &
                       coeff_occ(:, :, j_kp), n_function, &
                       z_zero, psi, n_batch)
            CALL zgemm('N', 'C', n_batch, n_h, n_occ, z_one, psi, n_batch, &
                       coeff_hard_occ(:, :, j_kp), n_h, z_zero, t(:, :, j_kp), n_batch)
            CALL zgemm('N', 'C', n_batch, n_ch, n_occ, z_one, psi, n_batch, &
                       multipole_occ(:, :, j_kp), n_ch, z_zero, t(:, n_h + 1:, j_kp), n_batch)
            IF (forces) THEN
               ALLOCATE (b_occ(n_steep, n_occ))
               b_occ(1:n_ch, :) = multipole_all_occ(:, :, j_kp)
               b_occ(n_ch + 1:, :) = coeff_hard_occ(:, :, j_kp)
               psi(:, :) = CONJG(psi)
               CALL zgemm('N', 'T', n_batch, n_steep, n_occ, z_one, psi, n_batch, b_occ, n_steep, &
                          z_zero, beta(:, :, j_kp), n_batch)
               DEALLOCATE (b_occ)
            END IF
         END DO
         !$OMP END PARALLEL DO
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(cells_per_thread, n_batch, n_cells_bvk, n_kp_scf, n_steep, phase_forward, t) &
         !$OMP SHARED(t_R) PRIVATE(n_block)
         DO first_block = 1, n_cells_bvk, cells_per_thread
            n_block = MIN(cells_per_thread, n_cells_bvk - first_block + 1)
            CALL zgemm('N', 'N', n_batch*n_steep, n_block, n_kp_scf, z_one, t, n_batch*n_steep, &
                       phase_forward(:, first_block), n_kp_scf, z_zero, t_R(:, 1, first_block), &
                       n_batch*n_steep)
         END DO
         !$OMP END PARALLEL DO
         ! u1_l,ch(R) = W_lc(R) t1_lh(R), u2_lh(R) = Σ_c W_lc(R) t2_l,ch(R)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(ch_comp, ch_hard, n_cells_bvk, n_ch, n_h, potential_R, t_R, u) PRIVATE(i_ch)
         DO i_cell = 1, n_cells_bvk
            u(:, n_ch + 1:, i_cell) = z_zero
            DO i_ch = 1, n_ch
               u(:, i_ch, i_cell) = potential_R(:, ch_comp(i_ch), i_cell)*t_R(:, ch_hard(i_ch), &
                                                                              i_cell)
               u(:, n_ch + ch_hard(i_ch), i_cell) = u(:, n_ch + ch_hard(i_ch), i_cell) &
                                                    + potential_R(:, ch_comp(i_ch), i_cell) &
                                                    *t_R(:, n_h + i_ch, i_cell)
            END DO
         END DO
         !$OMP END PARALLEL DO
         ! s(k) = Σ_R e^{ik·R} u(R) and z(k) = Σ_l ϕ(k, r_l)* s_l(k) for all k
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(k_per_thread, n_batch, n_cells_bvk, n_kp, n_steep, phase_back, s, u) &
         !$OMP PRIVATE(n_block)
         DO first_block = 1, n_kp, k_per_thread
            n_block = MIN(k_per_thread, n_kp - first_block + 1)
            CALL zgemm('N', 'N', n_batch*n_steep, n_block, n_cells_bvk, z_one, u, n_batch*n_steep, &
                       phase_back(:, first_block), n_cells_bvk, z_zero, s(:, 1, first_block), &
                       n_batch*n_steep)
         END DO
         !$OMP END PARALLEL DO
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(n_batch, n_function, n_kp, n_steep, phi_k, s, z)
         DO i_kp = 1, n_kp
            CALL zgemm('C', 'N', n_function, n_steep, n_batch, z_one, phi_k(:, :, i_kp), n_batch, &
                       s(:, :, i_kp), n_batch, z_one, z(:, i_kp), n_function)
         END DO
         !$OMP END PARALLEL DO
         IF (.NOT. forces) CYCLE
         row = first_l - first_own_point + 1
         ! Ξ(k) += -s/N_k [s(k) B_occ(k)]* C_v,occ(k)ᵀ
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(coeff_hard_occ, coeff_valence_occ, energy_scale, multipole_all_occ, n, n_batch) &
         !$OMP SHARED(ispin, n_ch, n_kp, n_occ, n_steep, row, s, xi_own) &
         !$OMP PRIVATE(b_occ, s_occ)
         DO i_kp = 1, n_kp
            ALLOCATE (b_occ(n_steep, n_occ), s_occ(n_batch, n_occ))
            b_occ(1:n_ch, :) = multipole_all_occ(:, :, i_kp)
            b_occ(n_ch + 1:, :) = coeff_hard_occ(:, :, i_kp)
            CALL zgemm('N', 'N', n_batch, n_occ, n_steep, z_one, s(:, :, i_kp), n_batch, b_occ, &
                       n_steep, z_zero, s_occ, n_batch)
            s_occ(:, :) = CONJG(s_occ)
            CALL zgemm('N', 'T', n, SIZE(xi_own, 2), n_occ, CMPLX(-energy_scale, 0.0_dp, KIND=dp), &
                       s_occ, n_batch, coeff_valence_occ(:, :, i_kp), SIZE(xi_own, 2), z_one, &
                       xi_own(row:row + n - 1, :, i_kp, ispin), n)
            DEALLOCATE (b_occ, s_occ)
         END DO
         !$OMP END PARALLEL DO
         ! dE/dW_lc(R) = -s/N_k Σ_(h of c) [t1_lh(R) γ1_l,ch(R) + t2_l,ch(R) γ2_lh(R)],
         ! γ(R) = Σ_k e^{ik·R} β(k)
         CALL zgemm('N', 'T', n_batch*n_steep, n_cells_bvk, n_kp_scf, z_one, beta, n_batch*n_steep, &
                    phase_back, n_cells_bvk, z_zero, gamma_R, n_batch*n_steep)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
         !$OMP SHARED(ch_comp, ch_hard, energy_scale, g_R, gamma_R, n_cells_bvk, n_ch, n_h, t_R) &
         !$OMP PRIVATE(i_ch)
         DO i_cell = 1, n_cells_bvk
            g_R(:, :, i_cell) = z_zero
            DO i_ch = 1, n_ch
               g_R(:, ch_comp(i_ch), i_cell) = g_R(:, ch_comp(i_ch), i_cell) - energy_scale* &
                                               (t_R(:, ch_hard(i_ch), i_cell)*gamma_R(:, i_ch, i_cell) + &
                                                t_R(:, n_h + i_ch, i_cell)*gamma_R(:, n_ch + ch_hard(i_ch), i_cell))
            END DO
         END DO
         !$OMP END PARALLEL DO
         DO i_cell = 1, n_cells_bvk
            DO c = 1, n_comp
               g_R(:, c, i_cell) = image_sign(:, (c - 1)/n_lm_compensation + 1, i_cell)*g_R(:, c, i_cell)
            END DO
         END DO
         ! dE/dW_lc(q) = Σ_R e^{-iq·R}/N_q dE/dW_lc(R)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
         !$OMP SHARED(bloch_phase, g_R, n, n_batch, n_cells_bvk, n_comp, n_kp_scf, n_own_points) &
         !$OMP SHARED(potential_adjoint, row)
         DO c = 1, n_comp
            CALL zgemm('N', 'T', n, n_kp_scf, n_cells_bvk, z_one, g_R(:, c, 1), n_batch*n_comp, &
                       bloch_phase, n_kp_scf, z_one, potential_adjoint(row:row + n - 1, c, :), n)
         END DO
         !$OMP END PARALLEL DO
      END DO
      ! z(k) summed over the ranks onto the rank that owns k, one k-point per call: one sum over all
      ! k-points can exceed 2^31 elements, and Open MPI then stops with MPI error 16
      DO i_kp = 1, n_kp
         CALL env%sum(z(:, i_kp), MODULO(i_kp - 1, env%num_pe))
      END DO

      ! -2 Re Σ_μ C_μn(k)* [z1(k) Q^c C(k) + z2(k) C_h(k)]_μn
      ALLOCATE (b(n_steep, n_mo), y(n_function, n_mo))
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(env, hard_functions, multipole_own, n_ch, n_function, n_mo, n_own, n_steep) &
      !$OMP SHARED(own_coeff) &
      !$OMP SHARED(matrices, sigma_valence_compensation) &
      !$OMP SHARED(z) PRIVATE(b, i_kp, y)
      DO i_local = 1, n_own
         i_kp = env%mepos + 1 + (i_local - 1)*env%num_pe
         b(1:n_ch, :) = multipole_own(:, :, i_local)
         b(n_ch + 1:, :) = own_coeff(hard_functions, :, i_local)
         CALL zgemm('N', 'N', n_function, n_mo, n_steep, z_one, z(:, i_kp), n_function, b, n_steep, &
                    z_zero, y, n_function)
         sigma_valence_compensation(:, i_kp) = sigma_valence_compensation(:, i_kp) - &
                                               2.0_dp*REAL(SUM(CONJG(own_coeff(:, :, i_local))*y, &
                                                               DIM=1), KIND=dp)
         IF (SIZE(matrices) > 0) THEN
            CALL zgemm('C', 'N', n_mo, n_mo, n_function, z_mone, own_coeff(:, :, i_local), &
                       n_function, y, n_function, z_one, matrices(:, :, i_local), n_mo)
            CALL zgemm('C', 'N', n_mo, n_mo, n_function, z_mone, y, n_function, &
                       own_coeff(:, :, i_local), n_function, z_one, matrices(:, :, i_local), n_mo)
         END IF
      END DO
      !$OMP END PARALLEL DO
      IF (forces) THEN
         ! dE/dQ(k) = -2s/N_k [C_occ C_occ† z1(k)]ᵀ
         ALLOCATE (occ_z(n_occ, n_ch))
         DO i_local = 1, n_own
            i_kp = env%mepos + 1 + (i_local - 1)*env%num_pe
            CALL zgemm('C', 'N', n_occ, n_ch, n_function, z_one, own_coeff(:, :, i_local), &
                       n_function, z(:, i_kp), n_function, z_zero, occ_z, n_occ)
            multipole_adjoint(:, :, i_local) = multipole_adjoint(:, :, i_local) - 2.0_dp*energy_scale* &
                                               TRANSPOSE(MATMUL(own_coeff(:, 1:n_occ, i_local), occ_z))
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE valence_compensation_exchange

! **************************************************************************************************
!> \brief Ranks that compute the quantities of the solved q points and their partners -q: the
!>        owner of q, MOD(q, P).
!> \param bs_env ...
!> \param owner_of_q rank of every q of the mesh
! **************************************************************************************************
   SUBROUTINE owners_of_q_and_minus_q(bs_env, owner_of_q)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: owner_of_q(:)

      INTEGER                                            :: i_q, n_q
      INTEGER, ALLOCATABLE                               :: claims_of_q(:)

      n_q = bs_env%nkp_scf_desymm
      ALLOCATE (owner_of_q(n_q), claims_of_q(n_q), SOURCE=0)
      DO i_q = 1, n_q
         IF (.NOT. is_q_of_this_rank(bs_env, i_q)) CYCLE
         owner_of_q(i_q) = bs_env%para_env%mepos
         claims_of_q(i_q) = 1
         IF (bs_env%ri_rs_kp%index_of_minus_q(i_q) /= i_q) THEN
            owner_of_q(bs_env%ri_rs_kp%index_of_minus_q(i_q)) = bs_env%para_env%mepos
            claims_of_q(bs_env%ri_rs_kp%index_of_minus_q(i_q)) = 1
         END IF
      END DO
      CALL bs_env%para_env%sum(owner_of_q)
      CALL bs_env%para_env%sum(claims_of_q)
      CPASSERT(ALL(claims_of_q == 1))

   END SUBROUTINE owners_of_q_and_minus_q

! **************************************************************************************************
!> \brief True for a solved q point (stored, -q gives the complex conjugate) of this rank.
!> \param bs_env ...
!> \param i_q ...
!> \return ...
! **************************************************************************************************
   LOGICAL FUNCTION is_q_of_this_rank(bs_env, i_q)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_q

      is_q_of_this_rank = bs_env%ri_rs_kp%local_index_of_q(i_q) /= 0 .AND. &
                          MODULO(i_q, bs_env%para_env%num_pe) == bs_env%para_env%mepos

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
!> \param bs_env ...
!> \param potential_fit a_Pf(q) of the stored q points, indexed (P, function, local q)
!> \param first_own_point first grid point of this rank
!> \param potential_own W_lf(q) of the grid points first_own_point, ... of this rank
! **************************************************************************************************
   SUBROUTINE coulomb_potential_at_grid_points(bs_env, potential_fit, first_own_point, potential_own)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: potential_fit(:, :, :)
      INTEGER, INTENT(OUT)                               :: first_own_point
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: potential_own(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'coulomb_potential_at_grid_points'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: potential(:, :, :)
      INTEGER                                            :: handle, i_own, i_q, n_grid, n_q
      INTEGER, ALLOCATABLE                               :: first_point(:), own_q(:), owner_of_q(:)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_grid = bs_env%ri_rs%n_grid_points
      n_q = bs_env%nkp_scf_desymm
      CALL owners_of_q_and_minus_q(bs_env, owner_of_q)
      ALLOCATE (own_q(COUNT(owner_of_q == env%mepos)))
      own_q(:) = PACK([(i_q, i_q=1, n_q)], owner_of_q == env%mepos)

      ! W(q) of the own q for all grid points
      ALLOCATE (potential(n_grid, SIZE(potential_fit, 2), SIZE(own_q)))
      DO i_own = 1, SIZE(own_q)
         i_q = own_q(i_own)
         IF (.NOT. is_q_of_this_rank(bs_env, i_q)) CYCLE
         potential(:, :, i_own) = MATMUL(bs_env%ri_rs_kp%Z_lP_q(:, :, bs_env%ri_rs_kp%local_index_of_q(i_q)), &
                                         potential_fit(:, :, bs_env%ri_rs_kp%local_index_of_q(i_q)))
         IF (bs_env%ri_rs_kp%index_of_minus_q(i_q) /= i_q) THEN
            potential(:, :, FINDLOC(own_q, bs_env%ri_rs_kp%index_of_minus_q(i_q), 1)) = &
               CONJG(potential(:, :, i_own))
         END IF
      END DO

      ALLOCATE (first_point(env%num_pe + 1))
      first_point(:) = first_grid_point_of_ranks(n_grid, env%num_pe)
      first_own_point = first_point(env%mepos + 1)
      ALLOCATE (potential_own(first_point(env%mepos + 2) - first_own_point, SIZE(potential_fit, 2), n_q))
      CALL exchange_grid_blocks_and_columns(env, owner_of_q, potential, potential_own, to_blocks=.TRUE.)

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
!> \param bs_env ...
!> \param qs_env ...
!> \param potential_fit a(q) of the solved q of this rank, indexed (P, c, local q)
!> \param potential_adjoint A_lc(q) of the grid points of this rank, all q
!> \param chi_z_adjoint R(q), (l, P, local q)
!> \param gamma_metric Γ(q), (P, Q, local q)
!> \param dE_dR dE/dR_A of this rank is added
!> \param virial -dE/dε of this rank is added
! **************************************************************************************************
   SUBROUTINE compensation_potential_adjoint(bs_env, qs_env, potential_fit, potential_adjoint, &
                                             chi_z_adjoint, gamma_metric, dE_dR, virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), INTENT(IN)                       :: potential_fit(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: potential_adjoint(:, :, :), &
                                                            chi_z_adjoint(:, :, :), &
                                                            gamma_metric(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compensation_potential_adjoint'

      COMPLEX(KIND=dp), ALLOCATABLE :: adjoint_eigenbasis(:, :), adjoint_fit(:, :, :), &
         adjoint_of_q(:, :, :), coulomb(:, :, :), lambda_fit(:, :, :), metric_adjoint(:, :), &
         product_matrix(:, :)
      INTEGER                                            :: handle, i_own, i_q, i_z, j, n_q, n_RI
      INTEGER, ALLOCATABLE                               :: own_q(:), owner_of_q(:)
      REAL(KIND=dp)                                      :: n_k
      REAL(KIND=dp), ALLOCATABLE                         :: f_lambda(:), weight(:)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_q = bs_env%nkp_scf_desymm
      n_k = REAL(n_q, dp)
      n_RI = bs_env%n_RI
      CALL owners_of_q_and_minus_q(bs_env, owner_of_q)
      ALLOCATE (own_q(COUNT(owner_of_q == env%mepos)))
      own_q(:) = PACK([(i_q, i_q=1, n_q)], owner_of_q == env%mepos)
      ALLOCATE (adjoint_of_q(bs_env%ri_rs%n_grid_points, SIZE(potential_adjoint, 2), SIZE(own_q)))
      CALL exchange_grid_blocks_and_columns(env, owner_of_q, adjoint_of_q, potential_adjoint, &
                                            to_blocks=.FALSE.)

      ALLOCATE (lambda_fit, adjoint_fit, MOLD=potential_fit)
      ALLOCATE (weight(SIZE(potential_fit, 3)), f_lambda(n_RI), product_matrix(n_RI, SIZE(potential_fit, 2)))
      adjoint_fit(:, :, :) = z_zero
      DO i_own = 1, SIZE(own_q)
         i_q = own_q(i_own)
         IF (.NOT. is_q_of_this_rank(bs_env, i_q)) CYCLE
         i_z = bs_env%ri_rs_kp%local_index_of_q(i_q)
         weight(i_z) = 1.0_dp
         IF (bs_env%ri_rs_kp%index_of_minus_q(i_q) /= i_q) THEN
            weight(i_z) = 2.0_dp
            adjoint_of_q(:, :, i_own) = adjoint_of_q(:, :, i_own) + &
                                        CONJG(adjoint_of_q(:, :, FINDLOC(own_q, bs_env%ri_rs_kp%index_of_minus_q(i_q), 1)))
         END IF
         chi_z_adjoint(:, :, i_z) = chi_z_adjoint(:, :, i_z) + n_k/(2.0_dp*weight(i_z))* &
                                    CONJG(MATMUL(adjoint_of_q(:, :, i_own), TRANSPOSE(potential_fit(:, :, i_z))))
         lambda_fit(:, :, i_z) = MATMUL(TRANSPOSE(bs_env%ri_rs_kp%Z_lP_q(:, :, i_z)), adjoint_of_q(:, :, i_own))
         ! Y = (M⁺)* Λ = V* f(λ) Vᵀ Λ
         ASSOCIATE (V => bs_env%ri_rs_kp%metric_vectors(:, :, i_z))
            f_lambda(:) = regularized_inverse_eigenvalues(bs_env%ri_rs_kp%metric_eigenvalues(:, i_z), &
                                                          bs_env%ri_rs_kp%regularization_RI)
            product_matrix(:, :) = MATMUL(TRANSPOSE(V), lambda_fit(:, :, i_z))
            DO j = 1, SIZE(product_matrix, 2)
               product_matrix(:, j) = f_lambda*product_matrix(:, j)
            END DO
            adjoint_fit(:, :, i_z) = MATMUL(CONJG(V), product_matrix)
         END ASSOCIATE
      END DO
      DEALLOCATE (adjoint_of_q)

      CALL coulomb_of_ri_functions_and_compensation_gaussians(bs_env, qs_env, coulomb, adjoint_fit, &
                                                              dE_dR, virial)
      ALLOCATE (metric_adjoint(n_RI, n_RI), adjoint_eigenbasis(n_RI, n_RI))
      DO i_q = 1, n_q
         IF (.NOT. is_q_of_this_rank(bs_env, i_q)) CYCLE
         i_z = bs_env%ri_rs_kp%local_index_of_q(i_q)
         ! G = (Λ Uᵀ)ᵀ in the eigenbasis of M
         metric_adjoint(:, :) = TRANSPOSE(MATMUL(lambda_fit(:, :, i_z), TRANSPOSE(coulomb(:, :, i_z))))
         ASSOCIATE (V => bs_env%ri_rs_kp%metric_vectors(:, :, i_z))
            CALL similarity_transform(V, .TRUE., metric_adjoint, adjoint_eigenbasis)
            CALL regularized_metric_inverse_adjoint(bs_env%ri_rs_kp%metric_eigenvalues(:, i_z), &
                                                    bs_env%ri_rs_kp%regularization_RI, adjoint_eigenbasis, &
                                                    metric_adjoint)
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
!> \param env ...
!> \param owner_of_column rank that owns column j
!> \param columns (l, f, own column), all grid points; filled if to_blocks is false
!> \param blocks (own l, f, j); filled if to_blocks is true
!> \param to_blocks direction
! **************************************************************************************************
   SUBROUTINE exchange_grid_blocks_and_columns(env, owner_of_column, columns, blocks, to_blocks)
      TYPE(mp_para_env_type), POINTER                    :: env
      INTEGER, INTENT(IN)                                :: owner_of_column(:)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: columns(:, :, :), blocks(:, :, :)
      LOGICAL, INTENT(IN)                                :: to_blocks

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_grid_blocks_and_columns'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: block_buffer(:), column_buffer(:)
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
      ALLOCATE (column_buffer(SUM(column_counts)), block_buffer(SUM(block_counts)))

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
!> \param env ...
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
!> \param env ...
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
!> \param env ...
!> \param k_frac batch of k points starting at the first rank
!> \param cells translations
!> \param f_cells one-centre coefficients of this rank's rows
!> \param n_c total number of one-centre rows
!> \param f_k complete matrices for the k points of this rank
!> \param coeff_occ occupied MO coefficients of this batch, for the density matrix
!> \param valence_functions rows of coeff_occ corresponding to the columns of f_cells
! **************************************************************************************************
   SUBROUTINE bloch_sums_on_k_owners(env, k_frac, cells, f_cells, n_c, f_k, coeff_occ, &
                                     valence_functions)
      TYPE(mp_para_env_type), POINTER                    :: env
      REAL(KIND=dp), INTENT(IN)                          :: k_frac(:, :)
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: f_cells(:, :, :)
      INTEGER, INTENT(IN)                                :: n_c
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: f_k(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: coeff_occ(:, :, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: valence_functions(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'bloch_sums_on_k_owners'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: blocks(:, :, :), c_valence(:, :), &
                                                            occupied(:, :, :)
      INTEGER                                            :: handle, i, n_k, n_occ, n_rows, &
                                                            n_valence, owner(SIZE(k_frac, 2))

      CALL timeset(routineN, handle)

      n_k = SIZE(k_frac, 2)
      CALL bloch_sums_of_cells(k_frac, cells, f_cells, blocks)
      ! The occupied coefficients are replicated. Project each row locally to send only
      ! occupied columns. The full set of bands is available only on the k owner.
      IF (PRESENT(coeff_occ)) THEN
         CPASSERT(PRESENT(valence_functions))
         n_rows = SIZE(blocks, 1)
         n_valence = SIZE(blocks, 2)
         n_occ = SIZE(coeff_occ, 2)
         ALLOCATE (occupied(n_rows, n_occ, n_k), c_valence(n_valence, n_occ))
         IF (n_rows > 0) THEN
            !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
            !$OMP SHARED(blocks, coeff_occ, n_k, n_occ, n_rows, n_valence, occupied) &
            !$OMP SHARED(valence_functions) &
            !$OMP PRIVATE(c_valence)
            DO i = 1, n_k
               c_valence(:, :) = coeff_occ(valence_functions, :, i)
               CALL zgemm('N', 'N', n_rows, n_occ, n_valence, z_one, blocks(:, :, i), n_rows, &
                          c_valence, n_valence, z_zero, occupied(:, :, i), n_rows)
            END DO
            !$OMP END PARALLEL DO
         END IF
         CALL MOVE_ALLOC(occupied, blocks)
      END IF
      IF (env%num_pe == 1) THEN
         CALL MOVE_ALLOC(blocks, f_k)
         CALL timestop(handle)
         RETURN
      END IF
      owner(:) = [(MODULO(i - 1, env%num_pe), i=1, n_k)]
      ALLOCATE (f_k(n_c, SIZE(blocks, 2), COUNT(owner == env%mepos)))
      CALL exchange_grid_blocks_and_columns(env, owner, f_k, blocks, to_blocks=.FALSE.)

      CALL timestop(handle)

   END SUBROUTINE bloch_sums_on_k_owners

! **************************************************************************************************
!> \brief G_R = Re Σ_k e^{ik·R} G(k) for the cells R of this rank, with the k distributed over the
!>        ranks: the G(k) of each rank are broadcast in turn. Collective.
!> \param env ...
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
!>           ϕ_μ(r - R) = Σ_lm f_μR,lm(|r - R_a|) Y_lm,   l <= l_function,
!>
!>        on the grid of atom_grid_and_coulomb_kernel. The radial functions f_lm of a given l are
!>        stored in an orthonormal radial basis u_lp(r_i): the eigenvectors of Σ_μR,m f f^T with
!>        eigenvalues above eps_radial_basis times the largest one. A local function is (lm, p),
!>        lm = l² + l + m + 1 first.
!> \param bs_env ...
!> \param atom_position R_a
!> \param is_steep steep functions of all atoms
!> \param is_hard steep functions of atom a
!> \param first_function_of_atom first function of each atom
!> \param l_function ...
!> \param n_radial ...
!> \param radius r_i
!> \param coulomb_kernel K_L(r_i, r_j), L <= 2 l_function
!> \param gaunt ∫ Y_a Y_b Y_LM dΩ
!> \param n_rad number of radial basis functions of l
!> \param radial_basis u_lp(r_i)
!> \param used_cells cells R of this rank with AO functions on the grid of atom a, index of
!>        index_to_cell_3c; the cells are distributed over the ranks
!> \param hard coefficients of the steep functions of atom a in cell 0 (local function, function)
!> \param valence_cells coefficients of the valence functions of the cells R of this rank (local
!>        function, diffuse function, cell); without it only cell 0 is expanded
!> \param valence_functions indices of the functions in the columns of valence_cells
!> \param grid_points points r_i r̂_a + R_A of the atom grid, index (i-1) n_angular + a
!> \param y_lm_weighted 4π w_a Y_lm(r̂_a)
!> \param first_shell first radial shell needed per cell of index_to_cell_3c, zero for unused cells
! **************************************************************************************************
   SUBROUTINE one_centre_expansion_of_ao_functions(bs_env, atom_position, is_steep, is_hard, &
                                                   first_function_of_atom, l_function, &
                                                   n_radial, radius, &
                                                   coulomb_kernel, gaunt, n_rad, radial_basis, &
                                                   used_cells, hard, valence_cells, valence_functions, &
                                                   grid_points, &
                                                   y_lm_weighted, first_shell)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_position(3)
      LOGICAL, INTENT(IN)                                :: is_steep(:), is_hard(:)
      INTEGER, INTENT(IN)                                :: first_function_of_atom(:), l_function, &
                                                            n_radial
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: radius(:), coulomb_kernel(:, :, :), &
                                                            gaunt(:, :, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: n_rad(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: radial_basis(:, :, :)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: used_cells(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: hard(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), OPTIONAL  :: valence_cells(:, :, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: valence_functions(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), OPTIONAL  :: grid_points(:, :), y_lm_weighted(:, :)
      INTEGER, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: first_shell(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'one_centre_expansion_of_ao_functions'
      REAL(KIND=dp), PARAMETER :: eps_hard_round_off = 1.0E-10_dp, eps_radial_basis = 1.0E-14_dp

      INTEGER                                            :: a, b, first_row, handle, i_angular, &
                                                            i_atom, i_cell, i_R, i_radial, l, lm, &
                                                            n_a, n_angular, n_c, n_function
      INTEGER, ALLOCATABLE                               :: cell_start(:)
      REAL(KIND=dp)                                      :: ao_radius, distance, min_radius, &
                                                            translation(3)
      REAL(KIND=dp), ALLOCATABLE :: coefficients(:, :), d_ll(:, :, :), eigenvalues(:, :), &
         f(:, :, :), grid_points_atom(:, :), unit_vectors(:, :), y_lm_atom(:, :)
      REAL(KIND=dp), POINTER                             :: gaunt_coefficients(:, :, :)
      TYPE(mp_para_env_type), POINTER                    :: env

      CALL timeset(routineN, handle)

      env => bs_env%para_env
      n_function = SIZE(is_steep)
      n_a = (l_function + 1)**2
      CALL atom_grid_and_coulomb_kernel(n_radial, 2*l_function, radius, unit_vectors, y_lm_atom, &
                                        coulomb_kernel)
      CALL init_orbital_pointers(2*l_function)
      CALL real_gaunt_coefficients(gaunt_coefficients, l_function, l_function, 2*l_function)
      ALLOCATE (gaunt, SOURCE=gaunt_coefficients)
      DEALLOCATE (gaunt_coefficients)
      n_angular = SIZE(unit_vectors, 2)
      ALLOCATE (grid_points_atom(3, n_radial*n_angular))
      DO i_radial = 1, n_radial
         DO i_angular = 1, n_angular
            grid_points_atom(:, (i_radial - 1)*n_angular + i_angular) = atom_position + &
                                                                        radius(i_radial)*unit_vectors(:, i_angular)
         END DO
      END DO

      ! radial basis of every l
      ALLOCATE (d_ll(n_radial, n_radial, 0:l_function), eigenvalues(n_radial, 0:l_function), &
                f(n_radial, n_function, n_a))
      ALLOCATE (cell_start(bs_env%nimages_3c), n_rad(0:l_function))
      d_ll = 0.0_dp
      cell_start = 0
      DO i_R = env%mepos + 1, bs_env%nimages_3c, env%num_pe
         ! By the triangle inequality, a shell of radius r cannot reach an AO
         ! centred at distance d if r < d - r_AO. Keep one extra shell for round-off.
         translation = MATMUL(bs_env%ri_rs%cell%hmat, REAL(bs_env%index_to_cell_3c(:, i_R), dp))
         min_radius = HUGE(0.0_dp)
         DO i_atom = 1, bs_env%n_atom
            ao_radius = bs_env%ri_rs%radius_ao_per_atom(i_atom)
            IF (bs_env%ri_rs%cutoff_radius_ri_ao > 0.0_dp) ao_radius = bs_env%ri_rs%cutoff_radius_ri_ao
            distance = NORM2(atom_position - pbc(bs_env%ri_rs%particle_set(i_atom)%r, bs_env%ri_rs%cell) - translation)
            min_radius = MIN(min_radius, distance - ao_radius)
         END DO
         IF (min_radius > radius(n_radial)) CYCLE
         i_radial = MAX(1, COUNT(radius < min_radius))
         CALL radial_functions_of_cell(bs_env, grid_points_atom, i_R, is_steep, is_hard, &
                                       first_function_of_atom, y_lm_atom, i_radial, f)
         IF (ALL(f == 0.0_dp)) CYCLE
         cell_start(i_R) = i_radial
         DO a = 1, n_a
            l = INT(SQRT(REAL(a - 1, dp)))
            CALL dsyrk('U', 'N', n_radial - i_radial + 1, n_function, 1.0_dp, f(i_radial, 1, a), &
                       n_radial, 1.0_dp, d_ll(i_radial, i_radial, l), n_radial)
         END DO
      END DO
      CALL env%sum(d_ll)
      DO l = 0, l_function
         CALL diamat_all(d_ll(:, :, l), eigenvalues(:, l))
      END DO
      n_rad(:) = COUNT(eigenvalues > eps_radial_basis*MAXVAL(eigenvalues), DIM=1)
      ALLOCATE (radial_basis(n_radial, MAXVAL(n_rad), 0:l_function))
      n_c = 0
      DO l = 0, l_function
         radial_basis(:, 1:n_rad(l), l) = d_ll(:, n_radial - n_rad(l) + 1:n_radial, l)
         n_c = n_c + (2*l + 1)*n_rad(l)
      END DO

      ! The steep components enter only through hard at R = 0. Keep diffuse columns in
      ! the same order as the corresponding rows of the MO coefficients.
      ALLOCATE (used_cells(COUNT(cell_start > 0)))
      used_cells(:) = PACK([(i_R, i_R=1, SIZE(cell_start))], cell_start > 0)
      ALLOCATE (coefficients(n_c, n_function), hard(n_c, n_function))
      IF (PRESENT(valence_cells)) THEN
         CPASSERT(PRESENT(valence_functions))
         ALLOCATE (valence_cells(n_c, SIZE(valence_functions), SIZE(used_cells)))
      END IF
      hard = 0.0_dp
      DO i_cell = 1, SIZE(used_cells)
         i_R = used_cells(i_cell)
         IF (.NOT. PRESENT(valence_cells) .AND. ANY(bs_env%index_to_cell_3c(:, i_R) /= 0)) CYCLE
         CALL radial_functions_of_cell(bs_env, grid_points_atom, i_R, is_steep, &
                                       is_hard, first_function_of_atom, y_lm_atom, &
                                       cell_start(i_R), f)
         !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
         !$OMP SHARED(coefficients, f, n_a, n_rad, radial_basis) &
         !$OMP PRIVATE(first_row, l)
         DO a = 1, n_a
            l = INT(SQRT(REAL(a - 1, dp)))
            first_row = SUM([((2*lm + 1)*n_rad(lm), lm=0, l - 1)]) + (a - l**2 - 1)*n_rad(l) + 1
            coefficients(first_row:first_row + n_rad(l) - 1, :) = &
               MATMUL(TRANSPOSE(radial_basis(:, 1:n_rad(l), l)), f(:, :, a))
         END DO
         !$OMP END PARALLEL DO
         IF (ALL(bs_env%index_to_cell_3c(:, i_R) == 0)) hard(:, :) = coefficients
         IF (PRESENT(valence_cells)) valence_cells(:, :, i_cell) = coefficients(:, valence_functions)
      END DO
      CALL env%sum(hard)
      hard(:, PACK([(b, b=1, n_function)],.NOT. is_hard)) = 0.0_dp
      ! a steep function has only the l of its own atom; the other l are round-off of the angular
      ! grid and are set to zero, so that exchange_in_one_centre_functions skips them
      DO b = 1, n_function
         WHERE (ABS(hard(:, b)) < eps_hard_round_off*MAXVAL(ABS(hard(:, b)))) hard(:, b) = 0.0_dp
      END DO

      IF (PRESENT(grid_points)) CALL MOVE_ALLOC(grid_points_atom, grid_points)
      IF (PRESENT(y_lm_weighted)) CALL MOVE_ALLOC(y_lm_atom, y_lm_weighted)
      IF (PRESENT(first_shell)) CALL MOVE_ALLOC(cell_start, first_shell)

      CALL timestop(handle)

   END SUBROUTINE one_centre_expansion_of_ao_functions

! **************************************************************************************************
!> \brief Radial functions f_μ,lm(r_i) = 4π Σ_a w_a Y_lm(r̂_a) ϕ_μ(r_i r̂_a - R) of the functions
!>        of cell R on the grid of an atom: the valence functions, and in cell 0 the steep
!>        functions of this atom.
!> \param bs_env ...
!> \param grid_points points of the atom grid
!> \param i_cell cell R, index of index_to_cell_3c
!> \param is_steep steep functions of all atoms
!> \param is_hard steep functions of the atom
!> \param first_function_of_atom first function of each atom
!> \param y_lm_weighted 4π w_a Y_lm(r̂_a)
!> \param first_shell first radial shell that can have nonzero values
!> \param f f_μ,lm(r_i): (radial point, function, lm)
! **************************************************************************************************
   SUBROUTINE radial_functions_of_cell(bs_env, grid_points, i_cell, is_steep, is_hard, &
                                       first_function_of_atom, y_lm_weighted, first_shell, f)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: grid_points(:, :)
      INTEGER, INTENT(IN)                                :: i_cell
      LOGICAL, INTENT(IN)                                :: is_steep(:), is_hard(:)
      INTEGER, INTENT(IN)                                :: first_function_of_atom(:)
      REAL(KIND=dp), INTENT(IN)                          :: y_lm_weighted(:, :)
      INTEGER, INTENT(IN)                                :: first_shell
      REAL(KIND=dp), INTENT(OUT)                         :: f(:, :, :)

      INTEGER                                            :: first_point, i_function, i_radial, n_a, &
                                                            n_angular, n_function
      REAL(KIND=dp), ALLOCATABLE                         :: phi(:, :)
      REAL(KIND=dp) :: f_point(SIZE(f, 3), SIZE(is_steep))

      n_function = SIZE(is_steep)
      n_a = SIZE(f, 3)
      n_angular = SIZE(y_lm_weighted, 2)
      first_point = (first_shell - 1)*n_angular + 1
      ALLOCATE (phi(SIZE(grid_points, 2) - first_point + 1, n_function))
      CALL values_of_valence_and_steep_functions(bs_env, first_function_of_atom, &
                                                 grid_points(:, first_point:), i_cell, phi)
      DO i_function = 1, n_function
         IF (.NOT. is_steep(i_function)) CYCLE
         IF (is_hard(i_function) .AND. ALL(bs_env%index_to_cell_3c(:, i_cell) == 0)) CYCLE
         phi(:, i_function) = 0.0_dp
      END DO
      f(:, :, :) = 0.0_dp
      IF (ALL(phi == 0.0_dp)) RETURN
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

   END SUBROUTINE radial_functions_of_cell

! **************************************************************************************************
!> \brief Values of the valence functions v_μ(r_l - R) and the steep functions h_μ(r_l - R) at the
!>        points r_l for the cell R = index_to_cell_3c(:, i_cell); the RI-RS grid itself only knows
!>        the valence functions.
!> \param bs_env ...
!> \param first_function_of_atom first function of each atom
!> \param grid_points r_l, indexed (α, l)
!> \param i_cell ...
!> \param values values, indexed (l, function)
!> \param gradients gradients, indexed (α, l, function)
! **************************************************************************************************
   SUBROUTINE values_of_valence_and_steep_functions(bs_env, first_function_of_atom, grid_points, &
                                                    i_cell, values, gradients)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: first_function_of_atom(:)
      REAL(KIND=dp), INTENT(IN)                          :: grid_points(:, :)
      INTEGER, INTENT(IN)                                :: i_cell
      REAL(KIND=dp), INTENT(OUT)                         :: values(:, :)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: gradients(:, :, :)

      INTEGER                                            :: first, first_steep, i_atom, i_kind, last
      REAL(KIND=dp)                                      :: cutoff_squared, source_position(3)
      TYPE(gto_basis_set_type), POINTER                  :: steep, valence

      values(:, :) = 0.0_dp
      IF (PRESENT(gradients)) gradients(:, :, :) = 0.0_dp
      DO i_atom = 1, bs_env%n_atom
         i_kind = bs_env%ri_rs%particle_set(i_atom)%atomic_kind%kind_number
         valence => bs_env%basis_set_AO_valence(i_kind)%gto_basis_set
         steep => bs_env%basis_set_AO_steep(i_kind)%gto_basis_set
         first = first_function_of_atom(i_atom)
         first_steep = first + valence%nsgf
         last = first_function_of_atom(i_atom + 1) - 1
         source_position = pbc(bs_env%ri_rs%particle_set(i_atom)%r, bs_env%ri_rs%cell) + &
                           MATMUL(bs_env%ri_rs%cell%hmat, REAL(bs_env%index_to_cell_3c(:, i_cell), &
                                                               dp))
         ! no steep function has an exponent below the smallest one of the AO functions of the atom
         cutoff_squared = bs_env%ri_rs%radius_ao_per_atom(i_atom)**2
         IF (bs_env%ri_rs%cutoff_radius_ri_ao > 0.0_dp) THEN
            cutoff_squared = bs_env%ri_rs%cutoff_radius_ri_ao**2
         END IF
         IF (PRESENT(gradients)) THEN
            CALL evaluate_ao_basis_on_grid(values(:, first:first_steep - 1), grid_points, valence, &
                                           source_position, bs_env%ri_rs%cell, &
                                           dphi=gradients(:, :, first:first_steep - 1), &
                                           cutoff_squared=cutoff_squared, minimum_image=.FALSE.)
         ELSE
            CALL evaluate_ao_basis_on_grid(values(:, first:first_steep - 1), grid_points, valence, &
                                           source_position, bs_env%ri_rs%cell, &
                                           cutoff_squared=cutoff_squared, minimum_image=.FALSE.)
         END IF
         IF (.NOT. ASSOCIATED(steep)) CYCLE
         IF (PRESENT(gradients)) THEN
            CALL evaluate_ao_basis_on_grid(values(:, first_steep:last), grid_points, steep, &
                                           source_position, bs_env%ri_rs%cell, &
                                           dphi=gradients(:, :, first_steep:last), &
                                           cutoff_squared=cutoff_squared, minimum_image=.FALSE.)
         ELSE
            CALL evaluate_ao_basis_on_grid(values(:, first_steep:last), grid_points, steep, &
                                           source_position, bs_env%ri_rs%cell, &
                                           cutoff_squared=cutoff_squared, minimum_image=.FALSE.)
         END IF
      END DO

   END SUBROUTINE values_of_valence_and_steep_functions

! **************************************************************************************************
!> \brief Multipoles of the pair densities of a steep function h of the atom with any function λ in
!>        the one-centre expansion, Q^c_hλ = ∫ r^l Y_lm ϕ_h ϕ_λ = Σ_x multipole_operator(x, h, c)
!>        F_xλ
!>        (x local function), c = lm <= 9.
!> \param l_function ...
!> \param n_rad ...
!> \param radial_basis ...
!> \param radius ...
!> \param gaunt ...
!> \param hard coefficients of the steep functions
!> \param hard_functions steep functions of the atom
!> \param multipole_operator ...
! **************************************************************************************************
   SUBROUTINE multipole_operator_in_one_centre_functions(l_function, n_rad, radial_basis, radius, &
                                                         gaunt, hard, &
                                                         hard_functions, multipole_operator)
      INTEGER, INTENT(IN)                                :: l_function, n_rad(0:)
      REAL(KIND=dp), INTENT(IN)                          :: radial_basis(:, :, 0:), radius(:), &
                                                            gaunt(:, :, :), hard(:, :)
      INTEGER, INTENT(IN)                                :: hard_functions(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: multipole_operator(:, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'multipole_operator_in_one_centre_functions'

      INTEGER                                            :: a, b, c, handle, i_h, l_a, l_b, l_c, &
                                                            first_of((l_function + 1)**2)
      REAL(KIND=dp)                                      :: log_step, f_h(SIZE(radius))

      CALL timeset(routineN, handle)

      log_step = LOG(radius(2)/radius(1))
      first_of(1) = 1
      DO a = 2, SIZE(first_of)
         first_of(a) = first_of(a - 1) + n_rad(INT(SQRT(REAL(a - 2, dp))))
      END DO
      ALLOCATE (multipole_operator(SIZE(hard, 1), SIZE(hard, 2), n_lm_compensation))
      multipole_operator = 0.0_dp
      DO i_h = 1, SIZE(hard_functions)
         DO a = 1, SIZE(first_of)
            l_a = INT(SQRT(REAL(a - 1, dp)))
            IF (ALL(hard(first_of(a):first_of(a) + n_rad(l_a) - 1, hard_functions(i_h)) == 0.0_dp)) CYCLE
            f_h(:) = MATMUL(radial_basis(:, 1:n_rad(l_a), l_a), &
                            hard(first_of(a):first_of(a) + n_rad(l_a) - 1, hard_functions(i_h)))
            DO c = 1, n_lm_compensation
               l_c = INT(SQRT(REAL(c - 1, dp)))
               DO b = 1, SIZE(first_of)
                  IF (gaunt(a, b, c) == 0.0_dp) CYCLE
                  l_b = INT(SQRT(REAL(b - 1, dp)))
                  multipole_operator(first_of(b):first_of(b) + n_rad(l_b) - 1, hard_functions(i_h), c) &
                     = multipole_operator(first_of(b):first_of(b) + n_rad(l_b) - 1, hard_functions(i_h), &
                                          c) &
                       + gaunt(a, b, c)*MATMUL(log_step*radius**(3 + l_c)*f_h, &
                                               radial_basis(:, 1:n_rad(l_b), l_b))
               END DO
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE multipole_operator_in_one_centre_functions

! **************************************************************************************************
!> \brief One-centre exchange Σ_a [(ρ|ρ)_a - (ρ̃|ρ̃)_a] of add_sigma_x_of_steep_functions in the
!>        local
!>        functions x = (lm, p) of an atom, for pair densities ρ_1 = ϕ_μ ϕ_λ, ρ_2 = ϕ_ν ϕ_σ,
!>
!>           X_xy^(ss') = - Σ_tt' Σ_LM Σ_x'y' G(a,a',LM) G(b,b',LM) [κ_L(r_i, r_j) D^(tt')_x'y'(r_i,
!>           r_j)],
!>
!>        s, s', t, t' = 1 (valence) or 2 (steep) are the kinds of μ, ν, λ, σ; the product in
!>        brackets is
!>        taken on the radial grid. κ_L = K_L for L > 2. For L <= 2 the multipole of a pair density
!>        with a steep function is taken out, ρ → (1 - Π_L) ρ with Π_L ρ = γ_L(r) Σ_j m_j ρ(r_j)
!>        (γ_L the radial part of the compensation Gaussian, m_j = h r_j^(3+L)):
!>        κ_L = K_L (1 - Π_L) if ρ_1 has two valence functions, (1 - Π_L)ᵀ K_L if ρ_2 has, and
!>        K_L - Π_Lᵀ K_L Π_L if both have a steep function. Pairs of two valence pair densities are
!>        RI-RS.
!> \param env ...
!> \param l_function ...
!> \param n_rad ...
!> \param radial_basis ...
!> \param radius ...
!> \param coulomb_kernel K_L(r_i, r_j)
!> \param gaunt ...
!> \param has_steep_function local functions that are used by a steep function
!> \param density_matrix D^(tt')
!> \param exchange X^(ss')
! **************************************************************************************************
   SUBROUTINE exchange_in_one_centre_functions(env, l_function, n_rad, radial_basis, radius, &
                                               coulomb_kernel, gaunt, &
                                               has_steep_function, density_matrix, exchange)
      TYPE(mp_para_env_type), POINTER                    :: env
      INTEGER, INTENT(IN)                                :: l_function, n_rad(0:)
      REAL(KIND=dp), INTENT(IN)                          :: radial_basis(:, :, 0:), radius(:), &
                                                            coulomb_kernel(:, :, 0:), &
                                                            gaunt(:, :, :)
      LOGICAL, INTENT(IN)                                :: has_steep_function(:)
      REAL(KIND=dp), INTENT(IN)                          :: density_matrix(:, :, :, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: exchange(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_in_one_centre_functions'

      INTEGER :: a, ap, b, bp, first_col(3), first_row(3), handle, i_block, i_out, i_used, j, &
         kernel, l, l_a, l_ap, l_b, l_bp, last_col(3), last_row(3), n_a, n_cols, n_kernels, n_out, &
         n_r, n_rows, n_stack, n_used_blocks(2, 2), s, sp, t, tp
      INTEGER, ALLOCATABLE                               :: out_blocks(:, :), used_blocks(:, :, :, :)
      INTEGER :: stack_offset(0:l_function), last_of((l_function + 1)**2), &
         l_of((l_function + 1)**2), first_of((l_function + 1)**2)
      LOGICAL                                            :: pair1_valence, pair2_valence, used(3)
      REAL(KIND=dp)                                      :: factor, log_step, self_interaction
      REAL(KIND=dp), ALLOCATABLE :: kernel_ss(:, :, :), kernel_vs(:, :, :), m_stacked(:, :, :), &
         moment(:), on_grid(:, :), radial_stack(:, :), u_m(:), v_gauss(:), x(:, :)

      CALL timeset(routineN, handle)

      n_a = (l_function + 1)**2
      n_r = SIZE(radius)
      log_step = LOG(radius(2)/radius(1))
      DO a = 1, n_a
         l_of(a) = INT(SQRT(REAL(a - 1, dp)))
      END DO
      first_of(1) = 1
      last_of(1) = n_rad(0)
      DO a = 2, n_a
         first_of(a) = last_of(a - 1) + 1
         last_of(a) = first_of(a) + n_rad(l_of(a)) - 1
      END DO

      ALLOCATE (kernel_vs(n_r, n_r, 0:l_max_compensation), kernel_ss(n_r, n_r, 0:l_max_compensation), &
                moment(n_r), v_gauss(n_r))
      ! potential and self-interaction of the compensation Gaussian are analytic, as the (ĝ|ĝ) of
      ! compensation_compensation_exchange, so that both cancel exactly
      DO l = 0, l_max_compensation
         moment(:) = log_step*radius**(3 + l)
         v_gauss(:) = log_step*radius**3*potential_of_compensation_gaussian(l, radius)
         self_interaction = fourpi/REAL(2*l + 1, dp)*(0.5_dp*compensation_exponent)**(l + 0.5_dp)/ &
                            GAMMA(0.5_dp*REAL(2*l + 3, dp))
         DO j = 1, n_r
            kernel_vs(:, j, l) = coulomb_kernel(:, j, l) - v_gauss*moment(j)
            kernel_ss(:, j, l) = coulomb_kernel(:, j, l) - self_interaction*moment*moment(j)
         END DO
      END DO

      ! density-matrix blocks (a', b') that are not zero
      ALLOCATE (used_blocks(2, n_a**2, 2, 2))
      n_used_blocks = 0
      DO tp = 1, 2
         DO t = 1, 2
            DO bp = 1, n_a
               DO ap = 1, n_a
                  IF (ANY(density_matrix(first_of(ap):last_of(ap), first_of(bp):last_of(bp), t, &
                                         tp) /= 0.0_dp)) THEN
                     n_used_blocks(t, tp) = n_used_blocks(t, tp) + 1
                     used_blocks(:, n_used_blocks(t, tp), t, tp) = [ap, bp]
                  END IF
               END DO
            END DO
         END DO
      END DO
      ! radial basis functions of all l side by side
      n_stack = SUM(n_rad)
      ALLOCATE (radial_stack(n_r, n_stack))
      DO l = 0, l_function
         stack_offset(l) = SUM(n_rad(0:l - 1))
         radial_stack(:, stack_offset(l) + 1:stack_offset(l) + n_rad(l)) &
            = radial_basis(:, 1:n_rad(l), l)
      END DO

      ! exchange blocks of this rank
      ALLOCATE (out_blocks(4, 4*n_a**2))
      n_out = 0
      i_block = 0
      DO sp = 1, 2
         DO s = 1, 2
            DO b = 1, n_a
               DO a = 1, n_a
                  IF (s == 2 .AND. .NOT. ANY(has_steep_function(first_of(a):last_of(a)))) CYCLE
                  IF (sp == 2 .AND. .NOT. ANY(has_steep_function(first_of(b):last_of(b)))) CYCLE
                  i_block = i_block + 1
                  IF (MODULO(i_block, env%num_pe) /= env%mepos) CYCLE
                  n_out = n_out + 1
                  out_blocks(:, n_out) = [a, b, s, sp]
               END DO
            END DO
         END DO
      END DO
      ! For each L and kernel, the density-matrix blocks are first combined in the radial basis,
      ! M_pq = Σ_a'b' G(a,a',LM) G(b,b',LM) D_a'p,b'q (p, q radial functions of l_a', l_b'),
      ! and brought to the radial grid once: u M uᵀ.
      ALLOCATE (exchange(SIZE(density_matrix, 1), SIZE(density_matrix, 2), 2, 2))
      exchange = 0.0_dp
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
      !$OMP SHARED(coulomb_kernel, density_matrix, exchange, first_of, gaunt) &
      !$OMP SHARED(kernel_ss, kernel_vs, l_function, l_of, last_of, n_a, n_out, n_r, n_rad) &
      !$OMP SHARED(n_stack, n_used_blocks, out_blocks, radial_basis, radial_stack, stack_offset) &
      !$OMP SHARED(used_blocks) &
      !$OMP PRIVATE(A, ap, b, bp, factor, first_col, first_row, i_used, kernel, l, l_a, l_ap, l_b) &
      !$OMP PRIVATE(l_bp) &
      !$OMP PRIVATE(last_col, last_row) &
      !$OMP PRIVATE(m_stacked, n_cols, n_kernels, n_rows, on_grid, pair1_valence, pair2_valence) &
      !$OMP PRIVATE(s, sp, t, tp, u_m, used, x)
      DO i_out = 1, n_out
         a = out_blocks(1, i_out)
         b = out_blocks(2, i_out)
         s = out_blocks(3, i_out)
         sp = out_blocks(4, i_out)
         l_a = l_of(a)
         l_b = l_of(b)
         ALLOCATE (x(n_r, n_r), m_stacked(n_stack, n_stack, 3), u_m(n_stack*n_r), on_grid(n_r, n_r))
         x = 0.0_dp
         DO l = 0, 2*l_function
            ! kernel 1 for L > l_max_compensation; else 1 valence pair density ρ_1, 2 valence ρ_2, 3 both with
            ! a steep function
            n_kernels = 1
            IF (l <= l_max_compensation) n_kernels = 3
            m_stacked = 0.0_dp
            used = .FALSE.
            first_row = n_stack
            last_row = 1
            first_col = n_stack
            last_col = 1
            DO tp = 1, 2
               DO t = 1, 2
                  pair1_valence = s == 1 .AND. t == 1
                  pair2_valence = sp == 1 .AND. tp == 1
                  IF (pair1_valence .AND. pair2_valence) CYCLE
                  kernel = 1
                  IF (l <= l_max_compensation .AND. pair2_valence) kernel = 2
                  IF (l <= l_max_compensation .AND. .NOT. (pair1_valence .OR. pair2_valence)) kernel = 3
                  DO i_used = 1, n_used_blocks(t, tp)
                     ap = used_blocks(1, i_used, t, tp)
                     bp = used_blocks(2, i_used, t, tp)
                     l_ap = l_of(ap)
                     l_bp = l_of(bp)
                     IF (l < ABS(l_a - l_ap) .OR. l > l_a + l_ap .OR. l < ABS(l_b - l_bp) .OR. &
                         l > l_b + l_bp) CYCLE
                     factor = SUM(gaunt(a, ap, l**2 + 1:(l + 1)**2)*gaunt(b, bp, &
                                                                          l**2 + 1:(l + 1)**2))
                     IF (factor == 0.0_dp) CYCLE
                     m_stacked(stack_offset(l_ap) + 1:stack_offset(l_ap) + n_rad(l_ap), &
                               stack_offset(l_bp) + 1:stack_offset(l_bp) + n_rad(l_bp), kernel) &
                        = m_stacked(stack_offset(l_ap) + 1:stack_offset(l_ap) + n_rad(l_ap), &
                                    stack_offset(l_bp) + 1:stack_offset(l_bp) + n_rad(l_bp), &
                                    kernel) &
                          + factor*density_matrix(first_of(ap):last_of(ap), &
                                                  first_of(bp):last_of(bp), t, tp)
                     used(kernel) = .TRUE.
                     ! rows and columns of M that are not zero
                     first_row(kernel) = MIN(first_row(kernel), stack_offset(l_ap) + 1)
                     last_row(kernel) = MAX(last_row(kernel), stack_offset(l_ap) + n_rad(l_ap))
                     first_col(kernel) = MIN(first_col(kernel), stack_offset(l_bp) + 1)
                     last_col(kernel) = MAX(last_col(kernel), stack_offset(l_bp) + n_rad(l_bp))
                  END DO
               END DO
            END DO
            DO kernel = 1, n_kernels
               IF (.NOT. used(kernel)) CYCLE
               ! u M uᵀ with the rows and columns of M that are not zero, the narrower side in the
               ! last product
               n_rows = last_row(kernel) - first_row(kernel) + 1
               n_cols = last_col(kernel) - first_col(kernel) + 1
               IF (n_rows <= n_cols) THEN
                  CALL dgemm('N', 'T', n_rows, n_r, n_cols, 1.0_dp, &
                             m_stacked(first_row(kernel):, first_col(kernel), kernel), n_stack, &
                             radial_stack(:, first_col(kernel)), n_r, 0.0_dp, u_m, n_stack)
                  CALL dgemm('N', 'N', n_r, n_r, n_rows, 1.0_dp, radial_stack(:, first_row(kernel)), &
                             n_r, &
                             u_m, n_stack, 0.0_dp, on_grid, n_r)
               ELSE
                  CALL dgemm('N', 'N', n_r, n_cols, n_rows, 1.0_dp, &
                             radial_stack(:, first_row(kernel)), n_r, &
                             m_stacked(first_row(kernel):, first_col(kernel), kernel), n_stack, &
                             0.0_dp, u_m, n_r)
                  CALL dgemm('N', 'T', n_r, n_r, n_cols, 1.0_dp, u_m, n_r, &
                             radial_stack(:, first_col(kernel)), n_r, 0.0_dp, on_grid, n_r)
               END IF
               IF (l > l_max_compensation) THEN
                  x(:, :) = x + coulomb_kernel(:, :, l)*on_grid
               ELSE IF (kernel == 1) THEN
                  x(:, :) = x + kernel_vs(:, :, l)*on_grid
               ELSE IF (kernel == 2) THEN
                  x(:, :) = x + TRANSPOSE(kernel_vs(:, :, l))*on_grid
               ELSE
                  x(:, :) = x + kernel_ss(:, :, l)*on_grid
               END IF
            END DO
         END DO
         exchange(first_of(a):last_of(a), first_of(b):last_of(b), s, sp) &
            = -MATMUL(MATMUL(TRANSPOSE(radial_basis(:, 1:n_rad(l_a), l_a)), x), &
                      radial_basis(:, 1:n_rad(l_b), l_b))
         DEALLOCATE (x, m_stacked, u_m, on_grid)
      END DO
      !$OMP END PARALLEL DO
      CALL env%sum(exchange)

      CALL timestop(handle)

   END SUBROUTINE exchange_in_one_centre_functions

! **************************************************************************************************
!> \brief Radial Coulomb potential of the compensation Gaussian g_l(r) = 2 α^(l+3/2)/Γ(l+3/2) r^l
!>        exp(-α r²) (unit multipole ∫ r^(l+2) g_l dr = 1),
!>
!>           V_l(r) = 4π/(2l+1) [r^-(l+1) ∫_0^r g_l r'^(l+2) dr' + r^l ∫_r^∞ g_l r'^(1-l) dr']
!>                  = 4π α^(l+1/2) r^l F_l(α r²)/Γ(l+3/2),
!>
!>        F_l the Boys function F_l(t) = ∫_0^1 u^(2l) exp(-t u²) du.
!> \param l ...
!> \param radius r_i
!> \return V_l(r_i)
! **************************************************************************************************
   FUNCTION potential_of_compensation_gaussian(l, radius) RESULT(potential)
      INTEGER, INTENT(IN)                                :: l
      REAL(KIND=dp), INTENT(IN)                          :: radius(:)
      REAL(KIND=dp)                                      :: potential(SIZE(radius))

      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: boys(0:l)

      DO i = 1, SIZE(radius)
         CALL fgamma_0(l, compensation_exponent*radius(i)**2, boys)
         potential(i) = fourpi*compensation_exponent**(l + 0.5_dp)*radius(i)**l*boys(l)/ &
                        GAMMA(0.5_dp*REAL(2*l + 3, dp))
      END DO

   END FUNCTION potential_of_compensation_gaussian

! **************************************************************************************************
!> \brief Logarithmic radial grid r_i = r_min exp((i-1) h), r_min = 1E-6, r_max = 12 bohr, times a
!>        Lebedev grid exact up to l = 2 l_max + 9, and the radial Coulomb kernel of the multipole
!>        expansion,
!>
!>           ∫dr F(r) = Σ_i Σ_a h r_i³ 4π w_a F(r_i r̂_a),   f_lm(r_i) = 4π Σ_a w_a Y_lm(r̂_a) f(r_i
!>           r̂_a),
!>           K_l(r_i, r_j) = 4π/(2l+1) h² r_i³ r_j³ r_<^l/r_>^(l+1) (1 - δ_ij h(2l+1)/12).
!>
!>        r_<^l/r_>^(l+1) has a kink at r_i = r_j: its derivative with respect to x = ln(r_i) jumps by
!>        -(2l+1)/r_j. The trapezoidal sum over x is therefore too large by h²/12 (2l+1)/r_j (h² term
!>        of the Euler-Maclaurin formula, euler_maclaurin_h2 = 1/12); the δ_ij term corrects this.
!> \param n_radial ...
!> \param l_max ...
!> \param radius r_i
!> \param unit_vectors r̂_a
!> \param y_lm_weighted 4π w_a Y_lm(r̂_a), lm = l² + l + m + 1
!> \param coulomb_kernel K_l(r_i, r_j)
! **************************************************************************************************
   SUBROUTINE atom_grid_and_coulomb_kernel(n_radial, l_max, radius, unit_vectors, y_lm_weighted, &
                                           coulomb_kernel)
      INTEGER, INTENT(IN)                                :: n_radial, l_max
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: radius(:), unit_vectors(:, :), &
                                                            y_lm_weighted(:, :), &
                                                            coulomb_kernel(:, :, :)

      REAL(KIND=dp), PARAMETER :: euler_maclaurin_h2 = 1.0_dp/12.0_dp, r_max = 12.0_dp, &
         r_min = 1.0E-6_dp

      INTEGER                                            :: i_lm, i_radial, j_radial, l, &
                                                            lebedev_number, m, n_angular
      REAL(KIND=dp)                                      :: log_step

      lebedev_number = get_number_of_lebedev_grid(l=2*l_max + 9)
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
                  fourpi/REAL(2*l + 1, dp)*log_step**2*radius(i_radial)**3*radius(j_radial)**3* &
                  (MIN(radius(i_radial), radius(j_radial))/MAX(radius(i_radial), &
                                                               radius(j_radial)))**l/ &
                  MAX(radius(i_radial), radius(j_radial))
            END DO
            ! kink of the kernel at r_i = r_j
            coulomb_kernel(j_radial, j_radial, l) = coulomb_kernel(j_radial, j_radial, l)* &
                                                    (1.0_dp - euler_maclaurin_h2*log_step*(2*l + 1))
         END DO
      END DO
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
!> \brief Coulomb matrix of the periodic compensation Gaussians at q, the G = 0 term dropped at q =
!>        0,
!>
!>           (ĝ_a|ĝ_b) = 1/Ω Σ_(K = q+G) 4π/K² g̃_a(K)* g̃_b(K) e^{iK·(R_A - R_B)}.
!> \param bs_env ...
!> \param atom_positions ...
!> \param q_frac q in units of the reciprocal lattice vectors
!> \param exponent α of the compensation Gaussians
!> \param coulomb (ĝ_a|ĝ_b)
! **************************************************************************************************
   SUBROUTINE compensation_coulomb_matrix(bs_env, atom_positions, q_frac, exponent, coulomb)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :), q_frac(3), exponent
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT)          :: coulomb(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: g_tilde(:)
      INTEGER                                            :: i_G, n_comp
      REAL(KIND=dp)                                      :: K
      REAL(KIND=dp), ALLOCATABLE                         :: K_vectors(:, :)

      n_comp = n_lm_compensation*bs_env%n_atom
      CALL reciprocal_vectors_q_plus_G(bs_env, q_frac, SQRT(K2_max_per_exponent_two_gaussians*exponent), K_vectors)
      ALLOCATE (g_tilde(n_comp))
      coulomb(:, :) = z_zero
      DO i_G = 1, SIZE(K_vectors, 2)
         K = NORM2(K_vectors(:, i_G))
         IF (K < K_zero_threshold) CYCLE
         CALL compensation_gaussians_fourier(K_vectors(:, i_G), atom_positions, exponent, g=g_tilde)
         CALL zgerc(n_comp, n_comp, CMPLX(fourpi/(bs_env%ri_rs%cell%deth*K**2), 0.0_dp, KIND=dp), &
                    g_tilde, 1, g_tilde, 1, coulomb, n_comp)
      END DO
      ! zgerc gives g̃_a g̃_b*; (ĝ_a|ĝ_b) needs g̃_a* g̃_b
      coulomb(:, :) = CONJG(coulomb)

   END SUBROUTINE compensation_coulomb_matrix

! **************************************************************************************************
!> \brief Forces and stress of E through the Coulomb matrices W_ab(q) of compensation_coulomb_matrix
!>        at the q = R/N of the mesh, dE = Re Σ_q Σ_ab Y_ab(q) dW_ab(q). Each K = q + G term
!>        E_K = Re Σ_ab Y_ab κ g̃_a(K)* g̃_b(K), κ = 4π/(Ω K²), gives dE/dR_A from the phases
!>        e^{-iK·R_A} of g̃ and adds δ_ij E_K + K_i ∂E_K/∂K_j at fixed phases to -dE/dε_ij.
!> \param bs_env ...
!> \param atom_positions ...
!> \param coulomb_adjoint Y_ab(q), indexed by the class of R (all ranks the same)
!> \param dE_dR dE/dR_A of this rank is added
!> \param virial -dE/dε of this rank is added
! **************************************************************************************************
   SUBROUTINE forces_of_compensation_coulomb_matrices(bs_env, atom_positions, coulomb_adjoint, &
                                                      dE_dR, virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: atom_positions(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: coulomb_adjoint(:, :, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_of_compensation_coulomb_matrices'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: g_conjugate_y(:), g_gradient(:, :), &
                                                            g_tilde(:), y_g(:)
      INTEGER                                            :: cls, first, handle, i_atom, i_G, j, &
                                                            mesh(3)
      REAL(KIND=dp)                                      :: energy_K, gradient_K(3), K, kappa
      REAL(KIND=dp), ALLOCATABLE                         :: K_vectors(:, :)

      CALL timeset(routineN, handle)

      mesh = bs_env%kpoints_scf_desymm%nkp_grid
      ALLOCATE (g_tilde(SIZE(coulomb_adjoint, 1)), y_g(SIZE(coulomb_adjoint, 1)), &
                g_conjugate_y(SIZE(coulomb_adjoint, 1)), g_gradient(SIZE(coulomb_adjoint, 1), 3))
      DO cls = 1, SIZE(coulomb_adjoint, 3)
         IF (MODULO(cls, bs_env%para_env%num_pe) /= bs_env%para_env%mepos) CYCLE
         CALL reciprocal_vectors_q_plus_G(bs_env, REAL(cell_of_class(cls, mesh), dp)/REAL(mesh, dp), &
                                          SQRT(K2_max_per_exponent_two_gaussians*compensation_exponent), K_vectors)
         DO i_G = 1, SIZE(K_vectors, 2)
            K = NORM2(K_vectors(:, i_G))
            IF (K < K_zero_threshold) CYCLE
            kappa = fourpi/(bs_env%ri_rs%cell%deth*K**2)
            CALL compensation_gaussians_fourier(K_vectors(:, i_G), atom_positions, compensation_exponent, &
                                                g_tilde, g_gradient)
            y_g(:) = MATMUL(coulomb_adjoint(:, :, cls), g_tilde)
            g_conjugate_y(:) = MATMUL(CONJG(g_tilde), coulomb_adjoint(:, :, cls))
            energy_K = kappa*REAL(SUM(CONJG(g_tilde)*y_g), KIND=dp)
            ! g̃_a* carries e^{+iK·R_A}, g̃_b carries e^{-iK·R_B}
            DO i_atom = 1, bs_env%n_atom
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
            CALL add_reciprocal_term_to_virial(K_vectors(:, i_G), energy_K, gradient_K, virial)
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE forces_of_compensation_coulomb_matrices

! **************************************************************************************************
!> \brief Coulomb integrals of the RI functions P with the periodic compensation Gaussians c at the
!>        q of this rank, in the convention of V_PQ(q) of compute_K_q_from_metric_and_coulomb (the
!>        K = 0 term left out as in V(q = 0)),
!>
!>           (φ_P|v|g_c)(q) = 1/Ω Σ_(K = q+G ≠ 0) 4π/K² φ̃_P(K)* g̃_c(K).
!>
!>        Their fit coefficients M(q)⁻¹ (φ|v|g_c)(q) give the potential of g_c at the RI-RS grid
!>        points for 2 Re (ρᵛ|ĝ) without fitting the steep g_c on the grid.
!>        Forces: with dE = Re Σ_q Σ_Pc Y_Pc(q) d(φ_P|v|g_c)(q), the phases exp(iK·R_A) of φ̃_P* and
!>        exp(-iK·R_a) of g̃_c give dE/dR_A, and each K term E_K adds δ_ij E_K + K_i ∂E_K/∂K_j at
!>        fixed phases to -dE/dε_ij (1/Ω and the K of a strained cell).
!> \param bs_env ...
!> \param qs_env atoms, cell and RI basis
!> \param coulomb (φ_P|v|g_c)(q), indexed (P, c, local q of ri_rs_kp)
!> \param adjoint Y(q), same layout (forces)
!> \param dE_dR dE/dR_A of this rank is added, indexed (Cartesian direction, atom) (forces)
!> \param virial -dE/dε of this rank is added (forces)
! **************************************************************************************************
   SUBROUTINE coulomb_of_ri_functions_and_compensation_gaussians(bs_env, qs_env, coulomb, adjoint, &
                                                                 dE_dR, virial)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT)         :: coulomb(:, :, :)
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: adjoint(:, :, :)
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: &
         routineN = 'coulomb_of_ri_functions_and_compensation_gaussians'
      INTEGER, PARAMETER                                 :: K_per_block = 256

      COMPLEX(KIND=dp), ALLOCATABLE                      :: kernel_gradient(:, :), &
                                                            kernel_times_g_tilde(:, :), &
                                                            ri_fourier(:, :), &
                                                            ri_gradient(:, :, :), y_f(:), y_g(:)
      INTEGER                                            :: c, first_K, handle, i_atom, i_K, i_q, &
                                                            i_z, j, n_block, n_comp, n_RI_of_atoms
      REAL(KIND=dp)                                      :: energy_K, gradient_K(3), K, K_vector(3)
      REAL(KIND=dp), ALLOCATABLE                         :: K_vectors(:, :)
      TYPE(cp_2d_r_p_type), ALLOCATABLE                  :: contraction(:)
      REAL(KIND=dp) :: atom_positions(3, bs_env%n_atom)

      CALL timeset(routineN, handle)

      n_comp = n_lm_compensation*bs_env%n_atom
      DO i_atom = 1, bs_env%n_atom
         atom_positions(:, i_atom) = pbc(bs_env%ri_rs%particle_set(i_atom)%r, bs_env%ri_rs%cell)
      END DO
      CALL atom_contractions(bs_env%ri_rs_kp%auto_ri, contraction)
      ALLOCATE (coulomb(bs_env%n_RI, n_comp, SIZE(bs_env%ri_rs_kp%Z_lP_q, 3)), SOURCE=z_zero)
      ALLOCATE (kernel_times_g_tilde(n_comp, K_per_block), kernel_gradient(n_comp, 3), &
                y_f(n_comp), y_g(bs_env%n_RI))
      IF (PRESENT(adjoint)) THEN
         n_RI_of_atoms = bs_env%i_RI_end_from_atom(bs_env%n_atom)
         CPASSERT(n_RI_of_atoms == bs_env%n_RI)
      END IF
      DO i_q = 1, bs_env%ri_rs_kp%nkp
         i_z = bs_env%ri_rs_kp%local_index_of_q(i_q)
         IF (i_z == 0 .OR. MODULO(i_q, bs_env%para_env%num_pe) /= bs_env%para_env%mepos) CYCLE
         CALL reciprocal_vectors_q_plus_G(bs_env, bs_env%ri_rs_kp%qpoints%xkp(:, i_q), &
                                          SQRT(K2_max_per_exponent_one_gaussian*compensation_exponent), K_vectors)
         DO first_K = 1, SIZE(K_vectors, 2), K_per_block
            n_block = MIN(K_per_block, SIZE(K_vectors, 2) - first_K + 1)
            ! ri_fourier = φ̃_P(K)* of the real φ_P
            IF (PRESENT(adjoint)) THEN
               CALL basis_fourier_transforms(qs_env, "RI_AUX", K_vectors(:, first_K:first_K + n_block - 1), &
                                             ri_fourier, contraction, ri_gradient)
            ELSE
               CALL basis_fourier_transforms(qs_env, "RI_AUX", K_vectors(:, first_K:first_K + n_block - 1), &
                                             ri_fourier, contraction)
            END IF
            DO i_K = 1, n_block
               K_vector(:) = K_vectors(:, first_K + i_K - 1)
               K = NORM2(K_vector)
               IF (K < K_zero_threshold) THEN
                  kernel_times_g_tilde(:, i_K) = z_zero
                  CYCLE
               END IF
               IF (PRESENT(adjoint)) THEN
                  CALL compensation_gaussians_fourier(K_vector, atom_positions, compensation_exponent, &
                                                      kernel_times_g_tilde(:, i_K), kernel_gradient)
               ELSE
                  CALL compensation_gaussians_fourier(K_vector, atom_positions, compensation_exponent, &
                                                      g=kernel_times_g_tilde(:, i_K))
               END IF
               kernel_times_g_tilde(:, i_K) = fourpi/(bs_env%ri_rs%cell%deth*K**2)*kernel_times_g_tilde(:, i_K)
               IF (.NOT. PRESENT(adjoint)) CYCLE
               ! Y g̃ κ and Yᵀ φ̃*
               CALL zgemv('N', bs_env%n_RI, n_comp, z_one, adjoint(:, :, i_z), bs_env%n_RI, &
                          kernel_times_g_tilde(:, i_K), 1, z_zero, y_g, 1)
               CALL zgemv('T', bs_env%n_RI, n_comp, z_one, adjoint(:, :, i_z), bs_env%n_RI, &
                          ri_fourier(:, i_K), 1, z_zero, y_f, 1)
               energy_K = REAL(SUM(ri_fourier(:, i_K)*y_g), KIND=dp)
               DO i_atom = 1, bs_env%n_atom
                  ASSOCIATE (first => bs_env%i_RI_start_from_atom(i_atom), &
                             last => bs_env%i_RI_end_from_atom(i_atom))
                     dE_dR(:, i_atom) = dE_dR(:, i_atom) - K_vector* &
                                        AIMAG(SUM(ri_fourier(first:last, i_K)*y_g(first:last)))
                  END ASSOCIATE
                  c = n_lm_compensation*(i_atom - 1)
                  dE_dR(:, i_atom) = dE_dR(:, i_atom) + K_vector* &
                                     AIMAG(SUM(kernel_times_g_tilde(c + 1:c + n_lm_compensation, i_K)* &
                                               y_f(c + 1:c + n_lm_compensation)))
               END DO
               ! ∂(κ g̃_c)/∂K_j at fixed phase, κ = 4π/(Ω K²)
               kernel_gradient(:, :) = fourpi/(bs_env%ri_rs%cell%deth*K**2)*kernel_gradient
               DO j = 1, 3
                  gradient_K(j) = REAL(SUM(ri_gradient(:, j, i_K)*y_g) + SUM(kernel_gradient(:, j)*y_f), KIND=dp)
               END DO
               CALL add_reciprocal_term_to_virial(K_vector, energy_K, gradient_K, virial)
            END DO
            CALL zgemm('N', 'T', bs_env%n_RI, n_comp, n_block, z_one, ri_fourier, bs_env%n_RI, &
                       kernel_times_g_tilde, n_comp, z_one, coulomb(:, :, i_z), bs_env%n_RI)
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE coulomb_of_ri_functions_and_compensation_gaussians

! **************************************************************************************************
!> \brief Adds the strain derivative of one reciprocal-space term E_K ∝ 1/(Ω K²) to -dE/dε:
!>        δ_ij E_K + K_i ∂E_K/∂K_j, with ∂E_K/∂K_j = (∂E_K/∂K_j at fixed 1/K²) - 2 K_j/K² E_K.
!> \param K_vector ...
!> \param energy_K E_K
!> \param gradient_K ∂E_K/∂K_j at fixed phases and fixed 1/K²
!> \param virial ...
! **************************************************************************************************
   PURE SUBROUTINE add_reciprocal_term_to_virial(K_vector, energy_K, gradient_K, virial)
      REAL(KIND=dp), INTENT(IN)                          :: K_vector(3), energy_K, gradient_K(3)
      REAL(KIND=dp), INTENT(INOUT)                       :: virial(3, 3)

      INTEGER                                            :: j

      DO j = 1, 3
         virial(j, j) = virial(j, j) + energy_K
         virial(:, j) = virial(:, j) + K_vector*(gradient_K(j) - 2.0_dp*K_vector(j)/DOT_PRODUCT(K_vector, K_vector)*energy_K)
      END DO

   END SUBROUTINE add_reciprocal_term_to_virial

! **************************************************************************************************
!> \brief All K = q + G with |K| < K_max, Cartesian.
!> \param bs_env ...
!> \param q_frac q in units of the reciprocal lattice vectors
!> \param K_max ...
!> \param K_vectors ...
! **************************************************************************************************
   SUBROUTINE reciprocal_vectors_q_plus_G(bs_env, q_frac, K_max, K_vectors)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: q_frac(3), K_max
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: K_vectors(:, :)

      INTEGER                                            :: g1, g2, g3, n, n_max(3)
      REAL(KIND=dp)                                      :: K(3), recip(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: K_all(:, :)

      recip(:, :) = twopi*TRANSPOSE(inv_3x3(bs_env%ri_rs%cell%hmat))
      ! |G_i| <= |K| |row i of recip⁻¹| = |K| |column i of hmat|/2π
      n_max(:) = CEILING((K_max + NORM2(MATMUL(recip, q_frac)))*NORM2(bs_env%ri_rs%cell%hmat, &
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
!> \param bs_env ...
!> \param shift_parity p
!> \param madelung v_M
!> \param madelung_strain dv_M/dε_ij
! **************************************************************************************************
   SUBROUTINE madelung_constant_of_bvk_supercell(bs_env, shift_parity, madelung, madelung_strain)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: shift_parity(3)
      REAL(KIND=dp), INTENT(OUT)                         :: madelung, madelung_strain(3, 3)

      REAL(KIND=dp), PARAMETER                           :: eta = 0.05_dp

      INTEGER                                            :: i, n_max(3), t1, t2, t3
      REAL(KIND=dp)                                      :: decay, G(3), G2, L(3), L_norm, &
                                                            lattice(3, 3), phase, recip(3, 3), &
                                                            volume

      DO i = 1, 3
         lattice(:, i) = bs_env%ri_rs%cell%hmat(:, i)*REAL(bs_env%kpoints_scf_desymm%nkp_grid(i), &
                                                           dp)
      END DO
      volume = ABS(bs_env%ri_rs%cell%deth)*REAL(PRODUCT(bs_env%kpoints_scf_desymm%nkp_grid), dp)
      recip(:, :) = twopi*TRANSPOSE(inv_3x3(lattice))
      madelung = 2.0_dp*SQRT(eta/pi)
      madelung_strain(:, :) = 0.0_dp
      IF (ALL(shift_parity == 0)) THEN
         madelung = madelung + pi/(eta*volume)
         DO i = 1, 3
            madelung_strain(i, i) = -pi/(eta*volume)
         END DO
      END IF
      ! erfc(√η L)/L < 1E-16 for L > 6.3/√η; exp(-G²/4η) < 1E-16 for G > 2√(37η)
      n_max(:) = CEILING(6.3_dp/SQRT(eta)*NORM2(inv_3x3(lattice), DIM=2)) + 1
      DO t1 = -n_max(1), n_max(1)
         DO t2 = -n_max(2), n_max(2)
            DO t3 = -n_max(3), n_max(3)
               IF (ALL([t1, t2, t3] == 0)) CYCLE
               L(:) = MATMUL(lattice, REAL([t1, t2, t3], dp))
               L_norm = NORM2(L)
               phase = REAL(1 - 2*MODULO(SUM([t1, t2, t3]*shift_parity), 2), dp)
               madelung = madelung - phase*ERFC(SQRT(eta)*L_norm)/L_norm
               ! -d/dL [erfc(√η L)/L] L_i L_j/L = [2 √(η/π) e^{-ηL²} + erfc(√η L)/L] L_i L_j/L²
               madelung_strain(:, :) = madelung_strain + phase*(2.0_dp*SQRT(eta/pi)*EXP(-eta*L_norm**2) &
                                                                + ERFC(SQRT(eta)*L_norm)/L_norm) &
                                       *SPREAD(L, 2, 3)*SPREAD(L, 1, 3)/L_norm**2
            END DO
         END DO
      END DO
      n_max(:) = CEILING(2.0_dp*SQRT(37.0_dp*eta)*NORM2(lattice, DIM=1)/twopi) + 1
      DO t1 = -n_max(1), n_max(1)
         DO t2 = -n_max(2), n_max(2)
            DO t3 = -n_max(3), n_max(3)
               IF (ALL([t1, t2, t3] == 0) .AND. ALL(shift_parity == 0)) CYCLE
               G(:) = MATMUL(recip, REAL([t1, t2, t3], dp) + 0.5_dp*REAL(shift_parity, dp))
               G2 = SUM(G**2)
               decay = fourpi/volume*EXP(-G2/(4.0_dp*eta))/G2
               madelung = madelung - decay
               madelung_strain(:, :) = madelung_strain &
                                       - decay*(1.0_dp/(2.0_dp*eta) + 2.0_dp/G2)*SPREAD(G, 2, 3)*SPREAD(G, 1, 3)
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
!>        polynomials of degree l <= 2 in K, so their central difference is exact for any step.
!> \param K_vector ...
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
            solid_harmonics_gradient(:, j) = gaussian*((solid_harmonics_of_compensation(K_vector + step) - &
                                                        solid_harmonics_of_compensation(K_vector - step))/ &
                                                       (2.0_dp*solid_harmonics_step) - &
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
!> \brief Solid harmonics 4π Y_lm(K̂) K^l/(2l+1)!!, l <= 2, of the compensation Gaussians.
!> \param K_vector ...
!> \return 4π Y_lm(K̂) K^l/(2l+1)!!
! **************************************************************************************************
   FUNCTION solid_harmonics_of_compensation(K_vector) RESULT(s)
      REAL(KIND=dp), INTENT(IN)                          :: K_vector(3)
      REAL(KIND=dp)                                      :: s(n_lm_compensation)

      REAL(KIND=dp), PARAMETER :: &
         double_factorial(0:l_max_compensation) = [1.0_dp, 3.0_dp, 15.0_dp]

      INTEGER                                            :: l, lm, m
      REAL(KIND=dp)                                      :: K

      K = NORM2(K_vector)
      DO l = 0, l_max_compensation
         DO m = -l, l
            lm = l**2 + l + m + 1
            CALL y_lm(K_vector/MAX(K, K_zero_threshold), s(lm), l, m)
            s(lm) = fourpi*s(lm)*K**l/double_factorial(l)
         END DO
      END DO

   END FUNCTION solid_harmonics_of_compensation

! **************************************************************************************************
!> \brief Index of Γ in kpoints_DOS (the last k point at Γ), zero if there is none.
!> \param bs_env ...
!> \return ...
! **************************************************************************************************
   FUNCTION gamma_index_of_kpoints_DOS(bs_env) RESULT(i_gamma)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER                                            :: i_gamma

      INTEGER                                            :: i_kp

      i_gamma = 0
      DO i_kp = 1, bs_env%kpoints_DOS%nkp
         IF (ALL(ABS(bs_env%kpoints_DOS%xkp(:, i_kp)) < 1.0E-12_dp)) i_gamma = i_kp
      END DO

   END FUNCTION gamma_index_of_kpoints_DOS

! **************************************************************************************************
!> \brief Cell of class cls of the k mesh: (i1, i2, i3) with 0 <= i < mesh, cls = 1 + i1 + mesh1 (i2
!>        + mesh2 i3).
!> \param cls ...
!> \param mesh ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION cell_of_class(cls, mesh) RESULT(cell_index)
      INTEGER, INTENT(IN)                                :: cls, mesh(3)
      INTEGER                                            :: cell_index(3)

      cell_index(1) = MODULO(cls - 1, mesh(1))
      cell_index(2) = MODULO((cls - 1)/mesh(1), mesh(2))
      cell_index(3) = (cls - 1)/(mesh(1)*mesh(2))
   END FUNCTION cell_of_class

! **************************************************************************************************
!> \brief p_i = 1 in the directions in which the q mesh of the RI-RS terms is shifted by half a
!>        spacing (even Monkhorst-Pack), p_i = 0 where it contains Γ.
!> \param bs_env ...
!> \return p
! **************************************************************************************************
   FUNCTION shift_parity_of_q_mesh(bs_env) RESULT(p)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER                                            :: p(3)

      REAL(KIND=dp)                                      :: twice_shift(3)

      twice_shift(:) = 2.0_dp*REAL(bs_env%kpoints_scf_desymm%nkp_grid, dp)*bs_env%kpoints_chi_eps_W%xkp(:, 1)
      IF (ANY(ABS(twice_shift - ANINT(twice_shift)) > mesh_shift_tolerance)) THEN
         CALL cp_abort(__LOCATION__, &
                       "Core functions (SEPARATE_CORE_VALENCE_BASIS) need a Monkhorst-Pack k mesh")
      END IF
      p(:) = MODULO(NINT(twice_shift), 2)

   END FUNCTION shift_parity_of_q_mesh

! **************************************************************************************************
!> \brief Class of cell R modulo the k mesh.
!> \param R ...
!> \param mesh ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION class_of_cell(R, mesh) RESULT(cls)
      INTEGER, INTENT(IN)                                :: R(3), mesh(3)
      INTEGER                                            :: cls

      cls = 1 + MODULO(R(1), mesh(1)) + mesh(1)*(MODULO(R(2), mesh(2)) + mesh(2)*MODULO(R(3), &
                                                                                        mesh(3)))
   END FUNCTION class_of_cell

! **************************************************************************************************
!> \brief e^{ik·R} of the cells R of the Born-von Kármán supercell, averaged over the shortest
!>        images R + N L of each cell (supercell_images_of_cell). For k on the Γ-centred k mesh
!>        all images give the same phase; for other k (band path) the average makes the Fourier
!>        interpolation from the mesh smooth and keeps the point symmetry. On a half-shifted k
!>        mesh the images of R differ in sign (image_sign of valence_compensation_exchange) and
!>        every k is on the mesh (no band path): there the phase is e^{ik·R} of R itself.
!> \param bs_env ...
!> \param cells integer lattice vectors R, 0 <= R_i < N_i
!> \param xkp k in units of the reciprocal lattice vectors
!> \param phase averaged e^{ik·R}, (cell, k)
! **************************************************************************************************
   SUBROUTINE bloch_phases_of_shortest_images(bs_env, cells, xkp, phase)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: cells(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: xkp(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: phase(:, :)

      INTEGER                                            :: i_cell, i_kp
      REAL(KIND=dp), ALLOCATABLE                         :: cell_image_weights(:), &
                                                            cell_images(:, :), k_cartesian(:, :)

      IF (ANY(shift_parity_of_q_mesh(bs_env) /= 0)) THEN
         phase(:, :) = EXP(gaussi*twopi*MATMUL(TRANSPOSE(REAL(cells, dp)), xkp))
         RETURN
      END IF
      ALLOCATE (k_cartesian(3, SIZE(xkp, 2)))
      k_cartesian(:, :) = twopi*MATMUL(TRANSPOSE(inv_3x3(bs_env%hmat)), xkp)
      DO i_cell = 1, SIZE(cells, 2)
         CALL supercell_images_of_cell(bs_env, cells(:, i_cell), cell_images, cell_image_weights)
         DO i_kp = 1, SIZE(xkp, 2)
            phase(i_cell, i_kp) = SUM(cell_image_weights* &
                                      EXP(gaussi*MATMUL(k_cartesian(:, i_kp), cell_images)))
         END DO
         DEALLOCATE (cell_images, cell_image_weights)
      END DO
      DEALLOCATE (k_cartesian)
   END SUBROUTINE bloch_phases_of_shortest_images

END MODULE gw_ri_rs_kp_sigma_x_steep_terms
