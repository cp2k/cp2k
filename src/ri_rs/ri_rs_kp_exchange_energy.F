!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Exact exchange of RI-RS with k-points: Coulomb interaction V_ll'(R) of (r_l, r_l'), the
!>        exchange energy -s/2 Σ_R Σ_ll' V_ll'(R) D_ll'(R)² with the density matrix D_ll'(R) on the
!>        RI-RS grid, its correction for the q → 0 singularity of the Coulomb interaction, and the
!>        derivatives of this energy with respect to the orbitals, the orbital energies, the fit
!>        coefficients Z_lP(q), the RI Coulomb matrix and the strain. Designed for general use
!>        (currently used by RI_RS_RPA).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_exchange_energy
   USE kinds,                                ONLY: dp
   USE mathconstants,                        ONLY: pi,&
                                                   twopi,&
                                                   z_one,&
                                                   z_zero
   USE mathlib,                              ONLY: det_3x3,&
                                                   inv_3x3,&
                                                   vector_product
   USE message_passing,                      ONLY: mp_para_env_type
   USE ri_rs_kp_G_ll,                        ONLY: G_ll_minus_k_from_conjugate_G_ll_k,&
                                                   compute_G_ll_k_from_MOs
   USE ri_rs_kp_X_ll_fft,                    ONLY: X_ll_fft_create,&
                                                   X_ll_fft_execute,&
                                                   X_ll_k_to_cells,&
                                                   add_hermitian_columns_to_real,&
                                                   add_ll_matrices_times_vectors,&
                                                   hermitian_columns_from_real,&
                                                   ll_stencil_denominator,&
                                                   project_ri_matrix_to_X_ll
   USE ri_rs_kp_metric_and_coulomb_matrices, ONLY: coulomb_matrix_from_K_q
   USE ri_rs_kp_types,                       ONLY: X_ll_fft_release,&
                                                   X_ll_fft_type,&
                                                   ri_matrix_of_q_type,&
                                                   ri_rs_kp_type
   USE ri_rs_regularized_metric_inverse,     ONLY: similarity_transform
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_exchange_energy'

   ! |q| below which a mesh point is the Γ-point
   REAL(KIND=dp), PARAMETER :: eps_q_gamma = 1.0E-8_dp

   PUBLIC :: accumulate_exchange_phi_z, finish_exchange_derivatives, &
             add_exchange_singular_weight, add_exchange_energy_singular_correction, &
             add_exchange_singular_correction_orbital_energy_derivative, &
             compute_exchange_energy_ri_rs, coulomb_interaction_of_ll, &
             ll_fft_and_coulomb_matrices, exchange_energy_and_derivative_from_Phi_PQ, &
             exchange_operator_times_orbitals, exchange_singular_correction_virial, &
             exchange_singular_mesh_sum

CONTAINS

! **************************************************************************************************
!> \brief Exact exchange energy per unit cell from the (r_l, r_l') of the RI-RS grid,
!>
!>          E^EXX = -s/2 Σ_σ Σ_R Σ_ll' V_ll'(R) D^σ_ll'(R)²,
!>
!>        with the spin degeneracy s, the Coulomb interaction V_ll'(R) of
!>        coulomb_interaction_of_ll and the density matrix on the grid
!>
!>          D^σ_ll'(k) = Σ_n f_nk ψ_n(k,r_l) ψ_n*(k,r_l'),
!>
!>        plus the q → 0 limit of the Coulomb singularity, which is missing in V(q = 0) (no G = 0
!>        term; add_exchange_energy_singular_correction). K(q) is released. For a slab on a
!>        Γ-centred q mesh, V_PQ(0) is M(0)⁻¹ V(0) M(0)⁻¹ with all eigenvalues.
!> \param ri_rs_kp RI-RS grid, k mesh, cell, Z_lP(q), K(q) and para_env that owns the k points
!> \param orbitals ψ_n(k,r_l) at the k points owned by this rank, MOD(k-1,P), indexed
!>        (l, n, (k-1)/P+1, spin)
!> \param occupations f_nk, indexed (n, (k-1)/P+1, spin)
!> \param eigenvalues ε_nk of one spin, indexed (n, k)
!> \param occupations_follow_eigenvalues k points for which D_ll'(-k) = D_ll'(k)* may be used
!>        (G_ll_minus_k_from_conjugate_G_ll_k), indexed (k)
!> \param spin_degeneracy s
!> \param squared_occupation_sum (s/N_k) Σ_σ,nk f_nk², the number of electrons at T = 0
!> \param e_exx E^EXX
!> \param grid_charges slab: charges q_l = Σ_P Z_lP(0) [M(0)⁻¹ c]_P of the RI-fitted densities of
!>        the grid points (c_P charges of the RI functions). V_ll'(q) → 2π q_l q_l'*/(A|q|) for
!>        q → 0, so the 1/|q| term of E^EXX has the weight (s/N_k) Σ_σ,k Σ_nm f_nk f_mk |Q̃_nm(k)|²
!>        with Q̃_nm(k) = Σ_l q_l ψ_n*(k,r_l) ψ_m(k,r_l), instead of N_e
! **************************************************************************************************
   SUBROUTINE compute_exchange_energy_ri_rs(ri_rs_kp, orbitals, occupations, eigenvalues, &
                                            occupations_follow_eigenvalues, spin_degeneracy, &
                                            squared_occupation_sum, e_exx, grid_charges)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      COMPLEX(KIND=dp), INTENT(IN)                       :: orbitals(:, :, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: occupations(:, :, :), eigenvalues(:, :)
      LOGICAL, INTENT(IN) :: occupations_follow_eigenvalues(:)
      REAL(KIND=dp), INTENT(IN)                          :: spin_degeneracy, squared_occupation_sum
      REAL(KIND=dp), INTENT(OUT)                         :: e_exx
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: grid_charges(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_exchange_energy_ri_rs'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: D_k(:, :, :)
      INTEGER                                            :: handle, ispin, n_local, nkp
      REAL(KIND=dp)                                      :: singular_weight
      REAL(KIND=dp), ALLOCATABLE                         :: D_R(:, :, :), V_R(:, :, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(ri_matrix_of_q_type), ALLOCATABLE             :: coulomb_q(:)
      TYPE(X_ll_fft_type)                                :: plan

      CALL timeset(routineN, handle)

      para_env => ri_rs_kp%ri_rs%para_env
      nkp = ri_rs_kp%nkp
      CALL ll_fft_and_coulomb_matrices(ri_rs_kp, 1, 1, plan, coulomb_q, V_R, eigenvalues, &
                                       occupations_follow_eigenvalues)
      DEALLOCATE (coulomb_q)
      ALLOCATE (D_R(plan%n_ll, 1, SIZE(V_R, 3)), D_k(plan%n_ll, 1, nkp))
      e_exx = 0.0_dp
      DO ispin = 1, SIZE(orbitals, 4)
         CALL compute_G_ll_k_from_MOs(plan, para_env, orbitals(:, :, :, ispin), &
                                      occupations(:, :, ispin), D_k)
         CALL X_ll_k_to_cells(D_k, plan, values_R=D_R)
         CALL add_exchange_energy_of_ll(plan, V_R, D_R, spin_degeneracy, e_exx)
      END DO
      CALL para_env%sum(e_exx)
      CALL X_ll_fft_release(plan)
      DEALLOCATE (D_k, D_R, V_R)

      singular_weight = squared_occupation_sum
      IF (PRESENT(grid_charges)) THEN
         singular_weight = 0.0_dp
         ! k points of this rank, MOD(k-1,P)
         n_local = 0
         IF (para_env%mepos < nkp) n_local = (nkp - para_env%mepos - 1)/para_env%num_pe + 1
         DO ispin = 1, SIZE(orbitals, 4)
            CALL add_exchange_singular_weight(orbitals(:, :, 1:n_local, ispin), &
                                              occupations(:, 1:n_local, ispin), &
                                              grid_charges, spin_degeneracy/REAL(nkp, dp), &
                                              singular_weight)
         END DO
         CALL para_env%sum(singular_weight)
         IF (ri_rs_kp%ri_rs%unit_nr > 0) WRITE (ri_rs_kp%ri_rs%unit_nr, '(T2,A,T55,2F13.6)') &
            'RI-RS-RPA| Electrons, weight W of the q -> 0 term:', squared_occupation_sum, singular_weight
      END IF
      CALL add_exchange_energy_singular_correction(ri_rs_kp%ri_rs%cell%hmat, &
                                                   ri_rs_kp%ri_rs%cell%perd, &
                                                   ri_rs_kp%qpoints%xkp(1:3, 1:nkp), &
                                                   singular_weight, &
                                                   ri_rs_kp%ri_rs%unit_nr, e_exx)

      CALL timestop(handle)

   END SUBROUTINE compute_exchange_energy_ri_rs

! **************************************************************************************************
!> \brief Adds the terms of the local k points of one spin, times a factor, to the weight of the
!>        1/|q| (slab) or ln|q| (wire) term of E^EXX,
!>
!>          W = (s/N_k) Σ_σ,k Σ_nm f_nk f_mk |Q̃_nm(k)|²,   Q̃_nm(k) = Σ_l q_l ψ_n*(k,r_l) ψ_m(k,r_l),
!>
!>        with the charges q_l of the RI-fitted densities of the grid points (fitted_grid_charges),
!>        and optionally to its derivatives (dW = 2 Re Σ_l ∂W/∂q_l dq_l)
!>
!>          ∂W/∂q_l = (s/N_k) Σ_k Σ_nm f_nk f_mk Q̃_nm(k)* ψ_n*(k,r_l) ψ_m(k,r_l),
!>          ∂W/∂ψ_n*(k,r_l) = (s/N_k) f_nk X_ln(k),
!>          X_ln(k) = Σ_m f_mk ψ_m(k,r_l) [q_l Q̃_nm(k)* + q_l* Q̃_mn(k)].
!> \param orbitals ψ_n(k,r_l), indexed (l, n, local k)
!> \param occupations f_nk, indexed (n, local k)
!> \param grid_charges q_l
!> \param weight_factor factor of all terms; s/N_k for W itself
!> \param weight W, the terms are added (optional: the derivatives alone)
!> \param charge_derivative ∂W/∂q_l, the terms are added
!> \param orbital_derivative X_ln(k), indexed (l, n, local k), the terms are added
! **************************************************************************************************
   SUBROUTINE add_exchange_singular_weight(orbitals, occupations, grid_charges, weight_factor, &
                                           weight, charge_derivative, orbital_derivative)
      COMPLEX(KIND=dp), INTENT(IN)                       :: orbitals(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: occupations(:, :)
      COMPLEX(KIND=dp), INTENT(IN)                       :: grid_charges(:)
      REAL(KIND=dp), INTENT(IN)                          :: weight_factor
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: weight
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: charge_derivative(:), &
                                                            orbital_derivative(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: occupied_orbitals(:, :), &
                                                            pair_charges(:, :), &
                                                            times_charges(:, :), &
                                                            times_charges_adjoint(:, :)
      INTEGER                                            :: ikp, n, n_grid

      n_grid = SIZE(orbitals, 1)
      n = SIZE(orbitals, 2)
      ALLOCATE (occupied_orbitals(n_grid, n), pair_charges(n, n), times_charges(n_grid, n), &
                times_charges_adjoint(n_grid, n))
      DO ikp = 1, SIZE(orbitals, 3)
         ! Q̃_nm(k)
         pair_charges(:, :) = MATMUL(CONJG(TRANSPOSE(orbitals(:, :, ikp))), &
                                     SPREAD(grid_charges, 2, n)*orbitals(:, :, ikp))
         IF (PRESENT(weight)) weight = weight + weight_factor*SUM(SPREAD(occupations(:, ikp), 2, n)* &
                                                                  SPREAD(occupations(:, ikp), 1, n)* &
                                                                  ABS(pair_charges)**2)
         IF (.NOT. (PRESENT(charge_derivative) .OR. PRESENT(orbital_derivative))) CYCLE
         ! f_mk ψ_m(k,r_l)
         occupied_orbitals(:, :) = orbitals(:, :, ikp)*SPREAD(occupations(:, ikp), 1, n_grid)
         ! Σ_m f_mk ψ_m(k,r_l) Q̃_nm(k)*
         times_charges_adjoint(:, :) = MATMUL(occupied_orbitals, CONJG(TRANSPOSE(pair_charges)))
         IF (PRESENT(charge_derivative)) THEN
            charge_derivative(:) = charge_derivative + &
                                   weight_factor*SUM(CONJG(occupied_orbitals)*times_charges_adjoint, DIM=2)
         END IF
         IF (PRESENT(orbital_derivative)) THEN
            orbital_derivative(:, :, ikp) = orbital_derivative(:, :, ikp) + weight_factor* &
                                            SPREAD(grid_charges, 2, n)*times_charges_adjoint
            ! Σ_m f_mk ψ_m(k,r_l) Q̃_mn(k)
            times_charges(:, :) = MATMUL(occupied_orbitals, pair_charges)
            orbital_derivative(:, :, ikp) = orbital_derivative(:, :, ikp) + weight_factor* &
                                            SPREAD(CONJG(grid_charges), 2, n)*times_charges
         END IF
      END DO
      DEALLOCATE (occupied_orbitals, pair_charges, times_charges, times_charges_adjoint)

   END SUBROUTINE add_exchange_singular_weight

! **************************************************************************************************
!> \brief Coulomb interaction of the (r_l, r_l') of a plan in the cells R,
!>
!>          V_ll'(q) = Σ_PQ Z_lP(q) V_PQ(q) Z_l'Q(q)*,   V_ll'(R) = (1/N_q) Σ_q e^{-iq·R} V_ll'(q),
!>
!>        with the RI Coulomb matrix V_PQ(q) = [K(q) K(q)†]_PQ of coulomb_matrix_from_K_q,
!>        K(q) = M(q)^-1 V(q)^1/2.
!> \param ri_rs_kp Z_lP(q) and para_env that owns the q points
!> \param coulomb_q V_PQ(q) of the q points owned by this rank
!> \param plan (r_l, r_l') and cells R (X_ll_fft_create)
!> \param V_ll_q V_ll'(q), indexed ((l,l') of this rank, 1, q in the order of the plan)
!> \param V_R V_ll'(R), indexed ((l,l') of this rank, 1, cell)
! **************************************************************************************************
   SUBROUTINE coulomb_interaction_of_ll(ri_rs_kp, coulomb_q, plan, V_ll_q, V_R)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      TYPE(ri_matrix_of_q_type), INTENT(IN)              :: coulomb_q(:)
      TYPE(X_ll_fft_type), INTENT(INOUT)                 :: plan
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT)          :: V_ll_q(:, :, :)
      REAL(KIND=dp), CONTIGUOUS, INTENT(INOUT)           :: V_R(:, :, :)

      CALL project_ri_matrix_to_X_ll(ri_rs_kp%ri_rs%n_grid_points, ri_rs_kp%n_RI, &
                                     ri_rs_kp%Z_lP_q, coulomb_q, 1, ri_rs_kp%ri_rs%para_env, &
                                     plan, V_ll_q)
      CALL X_ll_k_to_cells(V_ll_q, plan, values_R=V_R)

   END SUBROUTINE coulomb_interaction_of_ll

! **************************************************************************************************
!> \brief Add the exchange energy of one spin from the (r_l, r_l') of a plan,
!>        E^EXX = -s/2 Σ_R Σ_ll' V_ll'(R) D_ll'(R)², s the spin degeneracy; an unordered (r_l, r_l')
!>        l < l'
!>        stands for (l,l') and (l',l). The cells R are centred at the lattice vector nearest to
!>        r_l - r_l'. On a k mesh without the Γ-point (N k-points along a_i), V_ll'(R) changes sign
!>        from R to R + N a_i while D_ll'(R)² does not: the stencil weight carries this sign and
!>        removes the cells at distance N/2 from the centre, where the terms of R and -R cancel.
!>        Local sum of this rank.
!> \param plan plan of all (r_l, r_l') over the full cell grid
!> \param V_R V_ll'(R) of coulomb_interaction_of_ll, indexed ((l,l') of this rank, 1, cell)
!> \param D_R density matrix D_ll'(R) on the grid, indexed ((l,l') of this rank, 1, cell)
!> \param spin_degeneracy s
!> \param e_exx exchange energy, increased by this spin
! **************************************************************************************************
   SUBROUTINE add_exchange_energy_of_ll(plan, V_R, D_R, spin_degeneracy, e_exx)
      TYPE(X_ll_fft_type), INTENT(IN)                    :: plan
      REAL(KIND=dp), INTENT(IN)                          :: V_R(:, :, :), D_R(:, :, :), &
                                                            spin_degeneracy
      REAL(KIND=dp), INTENT(INOUT)                       :: e_exx

      INTEGER                                            :: first, i_cell, last
      REAL(KIND=dp), ALLOCATABLE                         :: ll_weight(:)

      ALLOCATE (ll_weight(plan%n_ll))
      ll_weight(:) = MERGE(1.0_dp, 2.0_dp, plan%diagonal)
      DO first = 1, plan%n_ll, plan%width
         last = MIN(first + plan%width - 1, plan%n_ll)
         DO i_cell = 1, SIZE(V_R, 3)
            IF (ALLOCATED(plan%weight)) THEN
               e_exx = e_exx - 0.5_dp*spin_degeneracy/REAL(ll_stencil_denominator, dp)* &
                       SUM(ll_weight(first:last)*REAL(plan%weight(first:last, i_cell), dp)* &
                           V_R(first:last, 1, i_cell)*D_R(first:last, 1, i_cell)**2)
            ELSE
               e_exx = e_exx - 0.5_dp*spin_degeneracy* &
                       SUM(ll_weight(first:last)*V_R(first:last, 1, i_cell)*D_R(first:last, 1, i_cell)**2)
            END IF
         END DO
      END DO
      DEALLOCATE (ll_weight)

   END SUBROUTINE add_exchange_energy_of_ll

! **************************************************************************************************
!> \brief Adds the q → 0 correction of the exchange energy for the Coulomb singularity with a
!>        periodic auxiliary function F(q) of Gygi and Baldereschi, Phys. Rev. B 34, 4405 (1986).
!>        The exchange integrand is a v(q) + regular terms with N_e electrons per cell and
!>
!>          3D: v(q) = 4π/(Ω q²),  F(q) = Σ_G exp(-α|q+G|²)/|q+G|²,  a F = a' (Ω/4π) v near q = 0,
!>          2D: v(q) = 2π/(A |q|), F(q) = Σ_G exp(-α|q+G|²)/|q+G|,   G and q in the plane,
!>          1D: v(q) = -(2/L) ln|q|, F(q) = -ln(2|sin(qL/2)|),       q along the wire,
!>
!>        a' = -(N_e/2)(4π/Ω) in 3D, -(N_e/2)(2π/A) in 2D and -N_e/L in 1D (cell volume Ω, layer
!>        area A, wire period L; slab and wire: the weight W of the fitted charges instead of N_e).
!>        The q-mesh sum misses a' [⟨F⟩_BZ - 1/N_q Σ_{q≠0} F(q)] and, in 3D with q = 0 on the mesh,
!>        a' [α - Σ_{G≠0} F_G(0)]/N_q, the finite limit of a' F(q) - a'/q² at q = 0. In 2D no term
!>        is added at q = 0: S leaves out only k = 0, and V(0) of a slab is finite and kept as it
!>        is. In 1D, ⟨F⟩_BZ = 0, and the Ewald sum of V(0) subtracts the same -(2/L) F(q) from its
!>        charge term (sum_ewald_reciprocal).
!>        Not included: the direction-dependent q⁰ term at q = 0 of Γ-centred 3D meshes.
!>        Prints E^EXX without the correction and the correction.
!> \param hmat cell vectors a_i as columns
!> \param periodic periodic directions of the cell
!> \param qpoints q points of the mesh in units of b_i, indexed (i, q)
!> \param squared_occupation_sum (s/N_k) Σ_σ,nk f_nk², N_e at T = 0; slab: the weight of the 1/|q|
!>        term from the charges of the fitted densities (compute_exchange_energy_ri_rs)
!> \param unit_nr output unit
!> \param e_exx E^EXX per unit cell from the sum over the q mesh; the correction is added
! **************************************************************************************************
   SUBROUTINE add_exchange_energy_singular_correction(hmat, periodic, qpoints, &
                                                      squared_occupation_sum, unit_nr, e_exx)
      REAL(KIND=dp), INTENT(IN)                          :: hmat(3, 3)
      INTEGER, INTENT(IN)                                :: periodic(3)
      REAL(KIND=dp), INTENT(IN)                          :: qpoints(:, :), squared_occupation_sum
      INTEGER, INTENT(IN)                                :: unit_nr
      REAL(KIND=dp), INTENT(INOUT)                       :: e_exx

      LOGICAL                                            :: gamma_on_mesh
      REAL(KIND=dp)                                      :: alpha, bz_average, correction, coupling, &
                                                            mesh_sum

      IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T55,F26.10)') &
         'RI-RS-RPA| E^EXX without q -> 0 correction:', e_exx

      CALL exchange_singular_mesh_sum(hmat, periodic, qpoints, coupling, bz_average, alpha, &
                                      mesh_sum, gamma_on_mesh)
      correction = coupling*squared_occupation_sum*(bz_average - mesh_sum/REAL(SIZE(qpoints, 2), dp))

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A,T55,F26.10)') &
            'RI-RS-RPA| E^EXX correction of the q -> 0 singularity:', correction
         IF (gamma_on_mesh .AND. ALL(periodic == 1)) WRITE (unit_nr, '(T2,A)') &
            'RI-RS-RPA| Gamma-centred q mesh: the q^0 term at q = 0 is missing (error ~ 1/N_k)'
      END IF
      e_exx = e_exx + correction

   END SUBROUTINE add_exchange_energy_singular_correction

! **************************************************************************************************
!> \brief Constants and q-mesh sum of the correction C = a' [⟨F⟩_BZ - S/N_q] of the exchange
!>        singularity (add_exchange_energy_singular_correction), a' = N_e c,
!>
!>          3D: c = -2π/Ω,  ⟨F⟩_BZ = 2π^{3/2} Ω/(√α (2π)³),  S = Σ_q Σ_G' exp(-α k²)/k² (- α for q = 0),
!>          2D: c = -π/A,   ⟨F⟩_BZ = A/(4√(πα)),           S = Σ_q Σ_G' exp(-α k²)/k,
!>          1D: c = -1/L,   ⟨F⟩_BZ = 0,                     S = -Σ_{q≠0} ln(2|sin(qL/2)|),
!>
!>        k = q + G, α = 1/max_m |b_m|² in 3D and α = A/(2π)² in 2D, and optionally the strain
!>        derivative of S. In 2D the result depends on α at small meshes, so α depends only on the
!>        area: it does not change with the choice of the lattice vectors and keeps the symmetry of
!>        the lattice. Under the strain ε, k -> (1 - εᵀ) k, dα/dε_ij = 2 α² b_i b_j (b the longest
!>        b_m) in 3D and α P_ij in 2D with the projector P onto the plane; with
!>        F = exp(-αk²)/k^p (p = 2 in 3D, 1 in 2D):
!>
!>          dS/dε_ij = Σ_q Σ_G' [2 k_i k_j (α + p/(2k²)) F - k² F dα/dε_ij]  (- dα/dε_ij for q = 0, 3D).
!>
!>        In 1D, qL is fixed on the mesh, so S does not change under strain; α is not used (0).
!>
!> \param hmat cell vectors a_i as columns
!> \param periodic periodic directions of the cell: 3D, a slab periodic along a_1, a_2 or a wire
!> \param qpoints q points of the mesh in units of b_i, indexed (i, q)
!> \param coupling c
!> \param bz_average ⟨F⟩_BZ
!> \param alpha α
!> \param mesh_sum S
!> \param gamma_on_mesh q = 0 is a mesh point
!> \param d_alpha dα/dε_ij, indexed (i, j)
!> \param d_mesh_sum dS/dε_ij, indexed (i, j)
! **************************************************************************************************
   SUBROUTINE exchange_singular_mesh_sum(hmat, periodic, qpoints, coupling, bz_average, alpha, &
                                         mesh_sum, gamma_on_mesh, d_alpha, d_mesh_sum)
      REAL(KIND=dp), INTENT(IN)                          :: hmat(3, 3)
      INTEGER, INTENT(IN)                                :: periodic(3)
      REAL(KIND=dp), INTENT(IN)                          :: qpoints(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: coupling, bz_average, alpha, mesh_sum
      LOGICAL, INTENT(OUT)                               :: gamma_on_mesh
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: d_alpha(3, 3), d_mesh_sum(3, 3)

      INTEGER                                            :: axis, i, iq, j, k, longest, n_max(3), n_q
      LOGICAL                                            :: slab, strain_derivative, wire
      REAL(KIND=dp)                                      :: area, bmat(3, 3), normal(3), power, &
                                                            q(3), qg(3), qg2, weight

      slab = ALL(periodic == [1, 1, 0])
      wire = COUNT(periodic == 1) == 1
      IF (.NOT. (slab .OR. wire .OR. ALL(periodic == 1))) THEN
         CPABORT("RI-RS exchange energy: 3D, wire or slab periodic along a_1, a_2")
      END IF
      strain_derivative = PRESENT(d_mesh_sum)
      n_q = SIZE(qpoints, 2)
      IF (wire) THEN
         axis = MAXLOC(periodic, DIM=1)
         coupling = -1.0_dp/NORM2(hmat(:, axis))
         bz_average = 0.0_dp
         alpha = 0.0_dp
         mesh_sum = 0.0_dp
         gamma_on_mesh = .FALSE.
         DO iq = 1, n_q
            ! qL/2 = π x with the coordinate x of q along b_axis
            ASSOCIATE (x => ABS(qpoints(axis, iq) - ANINT(qpoints(axis, iq))))
               IF (x < eps_q_gamma) THEN
                  gamma_on_mesh = .TRUE.
               ELSE
                  mesh_sum = mesh_sum - LOG(2.0_dp*SIN(pi*x))
               END IF
            END ASSOCIATE
         END DO
         IF (strain_derivative) THEN
            d_alpha(:, :) = 0.0_dp
            d_mesh_sum(:, :) = 0.0_dp
         END IF
         RETURN
      END IF
      IF (slab) THEN
         normal = vector_product(hmat(:, 1), hmat(:, 2))
         area = NORM2(normal)
         normal = normal/area
         bmat(:, 1) = twopi*vector_product(hmat(:, 2), normal)/area
         bmat(:, 2) = twopi*vector_product(normal, hmat(:, 1))/area
         bmat(:, 3) = 0.0_dp
         alpha = area/twopi**2
         coupling = -pi/area
         bz_average = area/(4.0_dp*SQRT(pi*alpha))
         power = 1.0_dp
      ELSE
         bmat = twopi*TRANSPOSE(inv_3x3(hmat))
         longest = MAXLOC(SUM(bmat**2, DIM=1), DIM=1)
         alpha = 1.0_dp/SUM(bmat(:, longest)**2)
         coupling = -twopi/ABS(det_3x3(hmat))
         bz_average = 2.0_dp*pi**1.5_dp*ABS(det_3x3(hmat))/(SQRT(alpha)*twopi**3)
         power = 2.0_dp
      END IF
      IF (strain_derivative) THEN
         IF (slab) THEN
            d_alpha(:, :) = -alpha*SPREAD(normal, 2, 3)*SPREAD(normal, 1, 3)
            DO i = 1, 3
               d_alpha(i, i) = d_alpha(i, i) + alpha
            END DO
         ELSE
            d_alpha(:, :) = 2.0_dp*alpha**2*SPREAD(bmat(:, longest), 2, 3)*SPREAD(bmat(:, longest), 1, 3)
         END IF
         d_mesh_sum(:, :) = 0.0_dp
      END IF
      ! exp(-α|q+G|²) < e^-40 beyond n_max
      DO i = 1, 3
         n_max(i) = periodic(i)*(CEILING(SQRT(40.0_dp/alpha)*NORM2(hmat(:, i))/twopi) + 1)
      END DO

      mesh_sum = 0.0_dp
      gamma_on_mesh = .FALSE.
      DO iq = 1, n_q
         q = MATMUL(bmat, qpoints(:, iq) - ANINT(qpoints(:, iq)))
         IF (NORM2(q) < eps_q_gamma) THEN
            gamma_on_mesh = .TRUE.
            IF (.NOT. slab) THEN
               mesh_sum = mesh_sum - alpha
               IF (strain_derivative) d_mesh_sum(:, :) = d_mesh_sum - d_alpha
            END IF
         END IF
         DO k = -n_max(3), n_max(3)
            DO j = -n_max(2), n_max(2)
               DO i = -n_max(1), n_max(1)
                  qg = q + i*bmat(:, 1) + j*bmat(:, 2) + k*bmat(:, 3)
                  qg2 = SUM(qg**2)
                  IF (qg2 < eps_q_gamma**2) CYCLE
                  weight = EXP(-alpha*qg2)/qg2**(0.5_dp*power)
                  mesh_sum = mesh_sum + weight
                  IF (strain_derivative) THEN
                     d_mesh_sum(:, :) = d_mesh_sum + 2.0_dp*(alpha + 0.5_dp*power/qg2)*weight* &
                                        SPREAD(qg, 2, 3)*SPREAD(qg, 1, 3) - qg2*weight*d_alpha
                  END IF
               END DO
            END DO
         END DO
      END DO

   END SUBROUTINE exchange_singular_mesh_sum

! **************************************************************************************************
!> \brief Adds -dC/dε (CP2K convention of pv_virial) of the correction C of the q → 0 singularity of
!>        E^EXX from add_exchange_energy_singular_correction,
!>
!>          C = N_e c [⟨F⟩_BZ - S/N_q],   N_e = (s/N_k) Σ_σ,nk f_nk²,
!>
!>        with c, ⟨F⟩_BZ ∝ Ω/√α (A/√α in 2D) and S of exchange_singular_mesh_sum. Under the strain,
!>        c ∝ 1/Ω -> c (1 - tr ε) (in 2D, the trace over the periodic directions).
!>
!> \param hmat cell vectors a_i as columns
!> \param periodic periodic directions of the cell
!> \param qpoints q points of the mesh in units of b_i, indexed (i, q)
!> \param squared_occupation_sum (s/N_k) Σ_σ,nk f_nk², N_e at T = 0; slab and wire: the weight W of
!>        add_exchange_singular_weight
!> \param virial virial in the convention of pv_virial (Hartree), indexed (i, j); -dC/dε_ij is added
! **************************************************************************************************
   SUBROUTINE exchange_singular_correction_virial(hmat, periodic, qpoints, squared_occupation_sum, &
                                                  virial)
      REAL(KIND=dp), INTENT(IN)                          :: hmat(3, 3)
      INTEGER, INTENT(IN)                                :: periodic(3)
      REAL(KIND=dp), INTENT(IN)                          :: qpoints(:, :), squared_occupation_sum
      REAL(KIND=dp), INTENT(INOUT)                       :: virial(3, 3)

      INTEGER                                            :: i, n_q
      LOGICAL                                            :: gamma_on_mesh
      REAL(KIND=dp)                                      :: a_singular, alpha, bz_average, coupling, &
                                                            d_alpha(3, 3), d_mesh_sum(3, 3), &
                                                            mesh_sum

      n_q = SIZE(qpoints, 2)
      CALL exchange_singular_mesh_sum(hmat, periodic, qpoints, coupling, bz_average, alpha, &
                                      mesh_sum, gamma_on_mesh, d_alpha, d_mesh_sum)
      a_singular = coupling*squared_occupation_sum

      ! -dC/dε_ij = δ_ij (C - a ⟨F⟩_BZ) - a [-⟨F⟩_BZ/(2α) dα/dε_ij - dS/dε_ij/N_q]
      !           = -δ_ij a S/N_q - a [-⟨F⟩_BZ/(2α) dα/dε_ij - dS/dε_ij/N_q]
      DO i = 1, 3
         IF (periodic(i) == 1) virial(i, i) = virial(i, i) - a_singular*mesh_sum/REAL(n_q, dp)
      END DO
      ! 1D: S and ⟨F⟩_BZ = 0 do not change under strain, α is not used
      IF (alpha > 0.0_dp) virial(:, :) = virial - a_singular*(-0.5_dp*bz_average/alpha*d_alpha - &
                                                              d_mesh_sum/REAL(n_q, dp))

   END SUBROUTINE exchange_singular_correction_virial

! **************************************************************************************************
!> \brief Electronic temperature k_B T: adds the derivative of the correction C of the 1/q²
!>        singularity of E^EXX (add_exchange_energy_singular_correction) with respect to the
!>        orbital energies ε_nk at fixed chemical potential,
!>
!>          dC/dε_nk = c [⟨F⟩_BZ - S/N_q] (s/N_k) d(f_nk²)/dε_nk
!>
!>        with c, ⟨F⟩_BZ and S of exchange_singular_mesh_sum, to the diagonals of two matrices in
!>        the basis of the orbitals,
!>
!>          Θ_nn(k) += dC/dε_nk,   Θ̃_nn(k) += ε_nk dC/dε_nk.
!>
!>        At T = 0, C does not depend on the orbital energies.
!> \param hmat cell vectors a_i as columns
!> \param periodic periodic directions of the cell
!> \param qpoints q points of the mesh in units of b_i, indexed (i, q)
!> \param para_env ranks that own the k points, MOD(k-1,P)
!> \param spin_degeneracy s
!> \param eigenvalues ε_nk, indexed (n, k, spin)
!> \param squared_occupation_derivatives d(f_nk²)/dε_nk, indexed (n, k, spin)
!> \param dE_d_orbital_energies Θ_pq(k), derivative of the energy with respect to ε_nk on the
!>        diagonal, indexed (p, q, (k-1)/P+1, spin)
!> \param dE_d_orbital_energies_times_energies Θ̃_pq(k), same layout
! **************************************************************************************************
   SUBROUTINE add_exchange_singular_correction_orbital_energy_derivative( &
      hmat, periodic, qpoints, para_env, spin_degeneracy, eigenvalues, &
      squared_occupation_derivatives, dE_d_orbital_energies, dE_d_orbital_energies_times_energies)
      REAL(KIND=dp), INTENT(IN)                          :: hmat(3, 3)
      INTEGER, INTENT(IN)                                :: periodic(3)
      REAL(KIND=dp), INTENT(IN)                          :: qpoints(:, :)
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      REAL(KIND=dp), INTENT(IN) :: spin_degeneracy, eigenvalues(:, :, :), &
         squared_occupation_derivatives(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT) :: dE_d_orbital_energies(:, :, :, :), &
         dE_d_orbital_energies_times_energies(:, :, :, :)

      INTEGER                                            :: ikp, ikp_local, ispin, n, n_q
      LOGICAL                                            :: gamma_on_mesh
      REAL(KIND=dp)                                      :: alpha, bz_average, coupling, derivative, &
                                                            mesh_sum, prefactor

      n_q = SIZE(qpoints, 2)
      CALL exchange_singular_mesh_sum(hmat, periodic, qpoints, coupling, bz_average, alpha, &
                                      mesh_sum, gamma_on_mesh)
      ! c [⟨F⟩_BZ - S/N_q] (s/N_k)
      prefactor = coupling*(bz_average - mesh_sum/REAL(n_q, dp))*spin_degeneracy/REAL(n_q, dp)
      DO ispin = 1, SIZE(eigenvalues, 3)
         DO ikp = para_env%mepos + 1, n_q, para_env%num_pe
            ikp_local = (ikp - 1)/para_env%num_pe + 1
            DO n = 1, SIZE(eigenvalues, 1)
               derivative = prefactor*squared_occupation_derivatives(n, ikp, ispin)
               dE_d_orbital_energies(n, n, ikp_local, ispin) = &
                  dE_d_orbital_energies(n, n, ikp_local, ispin) + derivative
               dE_d_orbital_energies_times_energies(n, n, ikp_local, ispin) = &
                  dE_d_orbital_energies_times_energies(n, n, ikp_local, ispin) + &
                  eigenvalues(n, ikp, ispin)*derivative
            END DO
         END DO
      END DO

   END SUBROUTINE add_exchange_singular_correction_orbital_energy_derivative

! **************************************************************************************************
!> \brief Exchange operator of one spin times the orbitals on the grid, for the (r_l, r_l') of
!>        a plan,
!>
!>          [K ψ_nk]_l += -Σ_l' [Σ_R e^{ik·R} V_ll'(R) D_ll'(R)] ψ_n(k,r_l'),
!>
!>        from dE^EXX/dD_ll'(R) = -s V_ll'(R) D_ll'(R) of E^EXX = -s/2 Σ_R Σ_ll' V_ll'(R) D_ll'(R)².
!> \param plan (r_l, r_l') and cells R, with the k points in the order of k_counts
!> \param V_R V_ll'(R) of coulomb_interaction_of_ll, indexed ((l,l') of this rank, 1, cell)
!> \param D_ll_k density matrix D_ll'(k) on input, -Σ_R e^{ik·R} V_ll'(R) D_ll'(R) on output,
!>        indexed ((l,l') of this rank, 1, k in the order of the plan)
!> \param para_env ranks that own the k points
!> \param k_counts number of k points of each rank, indexed (rank), from 0
!> \param orbitals ψ_n(k,r_l), indexed (l, n, own k)
!> \param exchange_times_orbitals Kψ or its one-sided projection, incremented by the grid columns of the plan
!> \param project accumulate ψ† U† ψ for K = U + U† instead of Kψ
!> \param plan_q prepare the fit derivative in a separate q-mesh input from the same D(R)
!> \param square_scale prefactor -s/2 of D(R)²
! **************************************************************************************************
   SUBROUTINE exchange_operator_times_orbitals(plan, V_R, D_ll_k, para_env, k_counts, orbitals, &
                                               exchange_times_orbitals, project, plan_q, square_scale)
      TYPE(X_ll_fft_type), INTENT(INOUT)                 :: plan
      REAL(KIND=dp), CONTIGUOUS, INTENT(IN)              :: V_R(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: D_ll_k(:, :, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: k_counts(0:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(IN)           :: orbitals(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT) :: exchange_times_orbitals(:, :, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: project
      TYPE(X_ll_fft_type), INTENT(INOUT), OPTIONAL       :: plan_q
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: square_scale

      LOGICAL, ALLOCATABLE                               :: cell_active(:)

      ALLOCATE (cell_active(SIZE(V_R, 3)), SOURCE=.TRUE.)
      CALL X_ll_k_to_cells(D_ll_k, plan, multiply_R=V_R, product_scale=-1.0_dp, &
                           square_scale=square_scale, square_plan=plan_q)
      CALL X_ll_fft_execute(plan, D_ll_k, cell_active, 'E^EXX: product V D of the exchange operator')
      CALL add_ll_matrices_times_vectors(D_ll_k, para_env, plan, k_counts, orbitals, &
                                         exchange_times_orbitals, plan%output_batch, project)
      DEALLOCATE (cell_active)

   END SUBROUTINE exchange_operator_times_orbitals

! **************************************************************************************************
!> \brief Transform Φ(R) = -(s/2) D(R)² and accumulate Φ(q) Z(q) for both exchange
!>        derivatives. Each packed Φ(q) is sent to its owner only once.
!> \param ri_rs_kp Z_lP(q) of the owned q points
!> \param plan Φ(R) packed for the forward FFT
!> \param q_counts number of q points of each rank, indexed from 0
!> \param Phi_ll_q scratch space for Φ(q), indexed (local pair, 1, q in send order)
!> \param Phi_Z sum over spins and grid batches, indexed (l, P, owned q)
!> \param batch_width number of q points per rank and exchange
! **************************************************************************************************
   SUBROUTINE accumulate_exchange_phi_z(ri_rs_kp, plan, q_counts, Phi_ll_q, Phi_Z, batch_width)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      TYPE(X_ll_fft_type), INTENT(INOUT)                 :: plan
      INTEGER, INTENT(IN)                                :: q_counts(0:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(OUT)          :: Phi_ll_q(:, :, :)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: Phi_Z(:, :, :)
      INTEGER, INTENT(IN), OPTIONAL                      :: batch_width

      LOGICAL, ALLOCATABLE                               :: cell_active(:)

      ALLOCATE (cell_active(SIZE(ri_rs_kp%cells_R_of_k_mesh, 2)), SOURCE=.TRUE.)
      CALL X_ll_fft_execute(plan, Phi_ll_q, cell_active, 'E^EXX: product D D of dE^EXX/dZ_lP')
      CALL add_ll_matrices_times_vectors(Phi_ll_q, ri_rs_kp%ri_rs%para_env, plan, q_counts, &
                                         ri_rs_kp%Z_lP_q, Phi_Z, batch_width)
      DEALLOCATE (cell_active)

   END SUBROUTINE accumulate_exchange_phi_z

! **************************************************************************************************
!> \brief Contract T = Φ Z to obtain Φ_PQ = α Zᴴ T and R = α T V at the owned q points.
!>        HFX overwrites T with R. RPA adds R to the correlation derivative after each grid batch.
!> \param ri_rs_kp Z_lP(q) of the owned q points
!> \param coulomb_q RI Coulomb interaction V(q)
!> \param scale exchange fraction α
!> \param Phi_Z T on entry, replaced by R when dE_dZ is absent
!> \param Phi_PQ accumulated derivative with respect to V, allocated on the first call
!> \param dE_dZ optional accumulator for R, indexed (l, P, owned q)
! **************************************************************************************************
   SUBROUTINE finish_exchange_derivatives(ri_rs_kp, coulomb_q, scale, Phi_Z, Phi_PQ, dE_dZ)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      TYPE(ri_matrix_of_q_type), INTENT(IN)              :: coulomb_q(:)
      REAL(KIND=dp), INTENT(IN)                          :: scale
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT)        :: Phi_Z(:, :, :)
      TYPE(ri_matrix_of_q_type), ALLOCATABLE, &
         INTENT(INOUT)                                   :: Phi_PQ(:)
      COMPLEX(KIND=dp), CONTIGUOUS, INTENT(INOUT), &
         OPTIONAL                                        :: dE_dZ(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: Phi_q(:, :), V_q(:, :), work(:, :)
      INTEGER                                            :: iq, n_grid, n_RI

      n_grid = ri_rs_kp%ri_rs%n_grid_points
      n_RI = ri_rs_kp%n_RI
      IF (.NOT. ALLOCATED(Phi_PQ)) ALLOCATE (Phi_PQ(SIZE(coulomb_q)))
      IF (SIZE(coulomb_q) == 0) RETURN
      ALLOCATE (Phi_q(n_RI, n_RI), V_q(n_RI, n_RI))
      ! Only the in-place HFX update needs a temporary for the BLAS output.
      ALLOCATE (work(n_grid, MERGE(0, n_RI, PRESENT(dE_dZ))))
      DO iq = 1, SIZE(coulomb_q)
         IF (.NOT. ALLOCATED(Phi_PQ(iq)%values)) ALLOCATE (Phi_PQ(iq)%values(n_RI, n_RI, 1), SOURCE=0.0_dp)
         CALL zher2k('U', 'C', n_RI, n_grid, 0.5_dp*scale*z_one, ri_rs_kp%Z_lP_q(:, :, iq), &
                     n_grid, Phi_Z(:, :, iq), n_grid, 0.0_dp, Phi_q, n_RI)
         CALL add_hermitian_columns_to_real(Phi_q, 1, n_RI, Phi_PQ(iq)%values(:, :, 1))
         CALL hermitian_columns_from_real(coulomb_q(iq)%values(:, :, 1), 1, n_RI, V_q)
         IF (PRESENT(dE_dZ)) THEN
            CALL zgemm('N', 'N', n_grid, n_RI, n_RI, scale*z_one, Phi_Z(:, :, iq), n_grid, &
                       V_q, n_RI, z_one, dE_dZ(:, :, iq), n_grid)
         ELSE
            CALL zgemm('N', 'N', n_grid, n_RI, n_RI, scale*z_one, Phi_Z(:, :, iq), n_grid, &
                       V_q, n_RI, z_zero, work, n_grid)
            Phi_Z(:, :, iq) = work
         END IF
      END DO
      DEALLOCATE (Phi_q, V_q, work)

   END SUBROUTINE finish_exchange_derivatives

! **************************************************************************************************
!> \brief Exchange energy per unit cell without the correction of the q → 0 singularity, and its
!>        derivative with respect to the RI Coulomb matrix V_PQ(q) = [M(q)⁻¹ V(q) M(q)⁻¹]_PQ,
!>
!>          E^EXX = (1/N_q) Σ_q Σ_PQ V_PQ(q) Φ_QP(q),   N_q dE^EXX/dV_QP(q) = Φ_PQ(q),
!>
!>        with Φ_PQ(q) of finish_exchange_derivatives. Of q and -q only one is kept and
!>        counts twice in E^EXX. The derivative is added in the basis of the eigenvectors U(q) of
!>        the RI metric, Uᴴ(q) Φ(q) U(q).
!> \param ri_rs_kp q mesh, eigenvectors U(q) of the RI metric and para_env that owns the q points
!> \param coulomb_q V_PQ(q) of coulomb_matrix_from_K_q for the q points owned by this rank
!> \param Phi_PQ Φ_PQ(q), same q points
!> \param e_exx E^EXX, if present
!> \param dE_dV_metric_eigenbasis Uᴴ(q) Φ(q) U(q) is added, indexed (P, Q, own q)
! **************************************************************************************************
   SUBROUTINE exchange_energy_and_derivative_from_Phi_PQ(ri_rs_kp, coulomb_q, Phi_PQ, e_exx, &
                                                         dE_dV_metric_eigenbasis)
      TYPE(ri_rs_kp_type), INTENT(IN)                    :: ri_rs_kp
      TYPE(ri_matrix_of_q_type), INTENT(IN)              :: coulomb_q(:), Phi_PQ(:)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: e_exx
      COMPLEX(KIND=dp), INTENT(INOUT) :: dE_dV_metric_eigenbasis(:, :, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: Phi_q(:, :), V_q(:, :)
      INTEGER                                            :: iq, iq_local, n_RI, nkp
      TYPE(mp_para_env_type), POINTER                    :: para_env

      para_env => ri_rs_kp%ri_rs%para_env
      n_RI = ri_rs_kp%n_RI
      nkp = ri_rs_kp%nkp
      ALLOCATE (Phi_q(n_RI, n_RI), V_q(n_RI, n_RI))
      IF (PRESENT(e_exx)) e_exx = 0.0_dp
      DO iq = 1, nkp
         IF (ri_rs_kp%local_index_of_q(iq) == 0) CYCLE
         IF (MODULO(iq, para_env%num_pe) /= para_env%mepos) CYCLE
         iq_local = ri_rs_kp%local_index_of_q(iq)
         CALL hermitian_columns_from_real(coulomb_q(iq_local)%values(:, :, 1), 1, n_RI, V_q)
         CALL hermitian_columns_from_real(Phi_PQ(iq_local)%values(:, :, 1), 1, n_RI, Phi_q)
         IF (PRESENT(e_exx)) THEN
            e_exx = e_exx + MERGE(1.0_dp, 2.0_dp, ri_rs_kp%index_of_minus_q(iq) == iq)/ &
                    REAL(nkp, dp)*REAL(SUM(V_q*TRANSPOSE(Phi_q)), dp)
         END IF
         ! V_q is reused for Uᴴ Φ U
         CALL similarity_transform(ri_rs_kp%metric_vectors(:, :, iq_local), .TRUE., Phi_q, V_q)
         dE_dV_metric_eigenbasis(:, :, iq_local) = dE_dV_metric_eigenbasis(:, :, iq_local) + V_q
      END DO
      IF (PRESENT(e_exx)) CALL para_env%sum(e_exx)
      DEALLOCATE (Phi_q, V_q)

   END SUBROUTINE exchange_energy_and_derivative_from_Phi_PQ

! **************************************************************************************************
!> \brief Plan for one batch of (r_l, r_l') of the k mesh, with D_ll'(-k) = D_ll'(k)* from the conjugate
!>        (G_ll_minus_k_from_conjugate_G_ll_k), the RI Coulomb matrix V_PQ(q) = [K(q) K(q)†]_PQ
!>        (K(q) is released) and the Coulomb interaction V_ll'(R) of the grid points
!>        (coulomb_interaction_of_ll, transformed on the q mesh): the setup of the exchange
!>        energy of RPA and of the Hartree-Fock exchange
!> \param ri_rs_kp Z_lP(q) and K(q) = M(q)^-1 V(q)^1/2 of the owned q points
!> \param i_batch batch of grid columns
!> \param n_batches number of batches
!> \param plan plan of this batch, created here
!> \param coulomb_q V_PQ(q) of the q points owned by this rank, built in the first batch
!> \param V_R V_ll'(R), allocated here, indexed ((l,l') of this rank, 1, cell)
!> \param eigenvalues of G_ll_minus_k_from_conjugate_G_ll_k, with weights_follow_eigenvalues
!> \param weights_follow_eigenvalues of G_ll_minus_k_from_conjugate_G_ll_k
!> \param reuse FFT inputs of the previous batch
! **************************************************************************************************
   SUBROUTINE ll_fft_and_coulomb_matrices(ri_rs_kp, i_batch, n_batches, plan, coulomb_q, V_R, &
                                          eigenvalues, weights_follow_eigenvalues, reuse)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      INTEGER, INTENT(IN)                                :: i_batch, n_batches
      TYPE(X_ll_fft_type), INTENT(INOUT)                 :: plan
      TYPE(ri_matrix_of_q_type), ALLOCATABLE, &
         INTENT(INOUT)                                   :: coulomb_q(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: V_R(:, :, :)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: eigenvalues(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: weights_follow_eigenvalues(:)
      TYPE(X_ll_fft_type), INTENT(IN), OPTIONAL          :: reuse

      COMPLEX(KIND=dp), ALLOCATABLE                      :: V_ll_q(:, :, :)

      CALL X_ll_fft_create(ri_rs_kp, i_batch, n_batches, ri_rs_kp%ri_rs%para_env, plan, .FALSE., &
                           index_of_minus_q=ri_rs_kp%index_of_minus_q, inverse_on_q_mesh=.TRUE., &
                           reuse=reuse, batch_output=.NOT. PRESENT(eigenvalues))
      IF (i_batch == 1) THEN
         CPASSERT(ALLOCATED(ri_rs_kp%K_q))
         CALL coulomb_matrix_from_K_q(ri_rs_kp, coulomb_q)
         DEALLOCATE (ri_rs_kp%K_q)
         IF (ALLOCATED(ri_rs_kp%coulomb_zero_vector)) DEALLOCATE (ri_rs_kp%coulomb_zero_vector)
      END IF
      ALLOCATE (V_R(plan%n_ll, 1, SIZE(ri_rs_kp%cells_R_of_k_mesh, 2)), &
                V_ll_q(plan%n_ll, 1, ri_rs_kp%nkp))
      CALL coulomb_interaction_of_ll(ri_rs_kp, coulomb_q, plan, V_ll_q, V_R)
      DEALLOCATE (V_ll_q)
      ! The plan of D_ll'(k) -> D_ll'(R) on a k mesh shifted against the q mesh
      IF (.NOT. ASSOCIATED(ri_rs_kp%qpoints, ri_rs_kp%kpoints)) THEN
         CALL X_ll_fft_release(plan)
         CALL X_ll_fft_create(ri_rs_kp, i_batch, n_batches, ri_rs_kp%ri_rs%para_env, plan, .FALSE., &
                              reuse=reuse, batch_output=.NOT. PRESENT(eigenvalues))
      END IF
      CALL G_ll_minus_k_from_conjugate_G_ll_k(plan, eigenvalues, weights_follow_eigenvalues)

   END SUBROUTINE ll_fft_and_coulomb_matrices

END MODULE ri_rs_kp_exchange_energy
