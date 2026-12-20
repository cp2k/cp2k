!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Exact exchange of RI-RS with k-points: Coulomb interaction V_ll'(R) of (r_l, r_l'), the
!>        exchange energy -s/2 Σ_R Σ_ll' V_ll'(R) D_ll'(R)² with the density matrix D_ll'(R) on the
!>        RI-RS grid, its correction for the 1/q² singularity of the Coulomb interaction, and the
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
                                                   inv_3x3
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
             add_exchange_energy_singular_correction, &
             add_exchange_singular_correction_orbital_energy_derivative, &
             compute_exchange_energy_ri_rs, coulomb_interaction_of_ll, &
             ll_fft_and_coulomb_matrices, exchange_energy_and_derivative_from_Phi_PQ, &
             exchange_operator_times_orbitals, exchange_singular_correction_virial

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
!>        term; add_exchange_energy_singular_correction). K(q) is released.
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
! **************************************************************************************************
   SUBROUTINE compute_exchange_energy_ri_rs(ri_rs_kp, orbitals, occupations, eigenvalues, &
                                            occupations_follow_eigenvalues, spin_degeneracy, &
                                            squared_occupation_sum, e_exx)
      TYPE(ri_rs_kp_type), POINTER                       :: ri_rs_kp
      COMPLEX(KIND=dp), INTENT(IN)                       :: orbitals(:, :, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: occupations(:, :, :), eigenvalues(:, :)
      LOGICAL, INTENT(IN) :: occupations_follow_eigenvalues(:)
      REAL(KIND=dp), INTENT(IN)                          :: spin_degeneracy, squared_occupation_sum
      REAL(KIND=dp), INTENT(OUT)                         :: e_exx

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_exchange_energy_ri_rs'

      COMPLEX(KIND=dp), ALLOCATABLE                      :: D_k(:, :, :)
      INTEGER                                            :: handle, ispin, nkp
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

      CALL add_exchange_energy_singular_correction(ri_rs_kp%ri_rs%cell%hmat, &
                                                   ri_rs_kp%ri_rs%cell%perd, &
                                                   ri_rs_kp%qpoints%xkp(1:3, 1:nkp), &
                                                   squared_occupation_sum, &
                                                   ri_rs_kp%ri_rs%unit_nr, e_exx)

      CALL timestop(handle)

   END SUBROUTINE compute_exchange_energy_ri_rs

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
!> \brief Adds the q → 0 correction of the exchange energy for the Coulomb singularity with the
!>        periodic auxiliary function F(q) = Σ_G exp(-α|q+G|²)/|q+G|² of Gygi and Baldereschi,
!>        Phys. Rev. B 34, 4405 (1986). The exchange integrand is a/q² + O(q⁰) with the exact
!>        a = -2π N_e/Ω (N_e electrons per cell, cell volume Ω). The q-mesh sum misses
!>        a [⟨F⟩_BZ - 1/N_q Σ_{q≠0} F(q)] and, if q = 0 is on the mesh, a [α - Σ_{G≠0} F_G(0)]/N_q,
!>        the finite limit of a F(q) - a/q² at q = 0. ⟨F⟩_BZ = 2π^{3/2}/(√α V_BZ).
!>        Not included: the direction-dependent q⁰ term at q = 0 of Γ-centred (odd) meshes.
!>        Prints E^EXX without the correction and the correction.
!> \param hmat cell vectors a_i as columns
!> \param periodic periodic directions of the cell
!> \param qpoints q points of the mesh in units of b_i, indexed (i, q)
!> \param squared_occupation_sum (s/N_k) Σ_σ,nk f_nk², N_e at T = 0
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
      REAL(KIND=dp)                                      :: a_singular, alpha, cell_volume, &
                                                            correction, mesh_sum

      IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T55,F26.10)') &
         'RI-RS-RPA| E^EXX without q -> 0 correction:', e_exx
      IF (ANY(periodic /= 1)) THEN
         CPABORT("The RI-RS exchange energy requires 3D periodicity")
      END IF

      cell_volume = ABS(det_3x3(hmat))
      a_singular = -twopi*squared_occupation_sum/cell_volume
      CALL exchange_singular_mesh_sum(hmat, qpoints, alpha, mesh_sum, gamma_on_mesh)

      correction = a_singular*(2.0_dp*pi**1.5_dp/(SQRT(alpha)*twopi**3/cell_volume) - &
                               mesh_sum/REAL(SIZE(qpoints, 2), dp))

      IF (unit_nr > 0) THEN
         WRITE (unit_nr, '(T2,A,T55,F26.10)') &
            'RI-RS-RPA| E^EXX correction of the 1/q^2 singularity:', correction
         IF (gamma_on_mesh) WRITE (unit_nr, '(T2,A)') &
            'RI-RS-RPA| Gamma-centred q mesh: the q^0 term at q = 0 is missing (error ~ 1/N_k)'
      END IF
      e_exx = e_exx + correction

   END SUBROUTINE add_exchange_energy_singular_correction

! **************************************************************************************************
!> \brief Sum of the auxiliary function of add_exchange_energy_singular_correction over the q mesh,
!>
!>          S = Σ_q Σ_G' exp(-α k²)/k² (- α for q = 0),   k = q + G,   α = 1/max_i |b_i|²,
!>
!>        with the reciprocal lattice vectors b_i, and optionally its strain derivative. Under the
!>        strain ε, k -> (1 - εᵀ) k and dα/dε_ij = 2 α² b_m,i b_m,j for the longest b_m:
!>
!>          dS/dε_ij = Σ_q Σ_G' [2 k_i k_j (α + 1/k²) exp(-αk²)/k² - exp(-αk²) dα/dε_ij]
!>                     (- dα/dε_ij for q = 0).
!>
!> \param hmat cell vectors a_i as columns
!> \param qpoints q points of the mesh in units of b_i, indexed (i, q)
!> \param alpha α
!> \param mesh_sum S
!> \param gamma_on_mesh q = 0 is a mesh point
!> \param d_alpha dα/dε_ij, indexed (i, j)
!> \param d_mesh_sum dS/dε_ij, indexed (i, j)
! **************************************************************************************************
   SUBROUTINE exchange_singular_mesh_sum(hmat, qpoints, alpha, mesh_sum, gamma_on_mesh, d_alpha, &
                                         d_mesh_sum)
      REAL(KIND=dp), INTENT(IN)                          :: hmat(3, 3), qpoints(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: alpha, mesh_sum
      LOGICAL, INTENT(OUT)                               :: gamma_on_mesh
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: d_alpha(3, 3), d_mesh_sum(3, 3)

      INTEGER                                            :: i, iq, j, k, longest, n_max(3), n_q
      LOGICAL                                            :: strain_derivative
      REAL(KIND=dp)                                      :: bmat(3, 3), q(3), qg(3), qg2, weight

      strain_derivative = PRESENT(d_mesh_sum)
      n_q = SIZE(qpoints, 2)
      bmat = twopi*TRANSPOSE(inv_3x3(hmat))
      longest = MAXLOC(SUM(bmat**2, DIM=1), DIM=1)
      alpha = 1.0_dp/SUM(bmat(:, longest)**2)
      IF (strain_derivative) THEN
         DO j = 1, 3
            d_alpha(:, j) = 2.0_dp*alpha**2*bmat(:, longest)*bmat(j, longest)
         END DO
         d_mesh_sum(:, :) = 0.0_dp
      END IF
      ! exp(-α|q+G|²) < e^-40 beyond n_max
      DO i = 1, 3
         n_max(i) = CEILING(SQRT(40.0_dp/alpha)*NORM2(hmat(:, i))/twopi) + 1
      END DO

      mesh_sum = 0.0_dp
      gamma_on_mesh = .FALSE.
      DO iq = 1, n_q
         q = MATMUL(bmat, qpoints(:, iq) - ANINT(qpoints(:, iq)))
         IF (NORM2(q) < eps_q_gamma) THEN
            gamma_on_mesh = .TRUE.
            mesh_sum = mesh_sum - alpha
            IF (strain_derivative) d_mesh_sum(:, :) = d_mesh_sum - d_alpha
         END IF
         DO k = -n_max(3), n_max(3)
            DO j = -n_max(2), n_max(2)
               DO i = -n_max(1), n_max(1)
                  qg = q + i*bmat(:, 1) + j*bmat(:, 2) + k*bmat(:, 3)
                  qg2 = SUM(qg**2)
                  IF (qg2 < eps_q_gamma**2) CYCLE
                  weight = EXP(-alpha*qg2)
                  mesh_sum = mesh_sum + weight/qg2
                  IF (strain_derivative) THEN
                     d_mesh_sum(:, :) = d_mesh_sum + 2.0_dp*(alpha + 1.0_dp/qg2)*weight/qg2* &
                                        SPREAD(qg, 2, 3)*SPREAD(qg, 1, 3) - weight*d_alpha
                  END IF
               END DO
            END DO
         END DO
      END DO

   END SUBROUTINE exchange_singular_mesh_sum

! **************************************************************************************************
!> \brief Adds -dC/dε (CP2K convention of pv_virial) of the correction C of the 1/q² singularity of
!>        E^EXX from add_exchange_energy_singular_correction,
!>
!>          C = a [K Ω/√α - S/N_q],   a = -2π (s/N_k) Σ_σ,nk f_nk²/Ω,   K = 2π^1.5/(2π)³,
!>
!>        with the mesh sum S and α of exchange_singular_mesh_sum. Under the strain,
!>        Ω -> (1 + tr ε) Ω.
!>
!> \param hmat cell vectors a_i as columns
!> \param qpoints q points of the mesh in units of b_i, indexed (i, q)
!> \param squared_occupation_sum (s/N_k) Σ_σ,nk f_nk², N_e at T = 0
!> \param virial virial in the convention of pv_virial (Hartree), indexed (i, j); -dC/dε_ij is added
! **************************************************************************************************
   SUBROUTINE exchange_singular_correction_virial(hmat, qpoints, squared_occupation_sum, virial)
      REAL(KIND=dp), INTENT(IN)                          :: hmat(3, 3), qpoints(:, :), &
                                                            squared_occupation_sum
      REAL(KIND=dp), INTENT(INOUT)                       :: virial(3, 3)

      REAL(KIND=dp), PARAMETER :: K_prefactor = 2.0_dp*pi**1.5_dp/twopi**3

      INTEGER                                            :: i, n_q
      LOGICAL                                            :: gamma_on_mesh
      REAL(KIND=dp)                                      :: a_singular, alpha, cell_volume, &
                                                            d_alpha(3, 3), d_mesh_sum(3, 3), &
                                                            mesh_sum

      n_q = SIZE(qpoints, 2)
      cell_volume = ABS(det_3x3(hmat))
      a_singular = -twopi*squared_occupation_sum/cell_volume
      CALL exchange_singular_mesh_sum(hmat, qpoints, alpha, mesh_sum, gamma_on_mesh, d_alpha, d_mesh_sum)

      ! -dC/dε_ij = δ_ij (C - a K Ω/√α) - a [-K Ω/(2 α^1.5) dα/dε_ij - dS/dε_ij/N_q]
      !           = -δ_ij a S/N_q - a [-K Ω/(2 α^1.5) dα/dε_ij - dS/dε_ij/N_q]
      DO i = 1, 3
         virial(i, i) = virial(i, i) - a_singular*mesh_sum/REAL(n_q, dp)
      END DO
      virial(:, :) = virial - a_singular*(-0.5_dp*K_prefactor*cell_volume/alpha**1.5_dp*d_alpha - &
                                          d_mesh_sum/REAL(n_q, dp))

   END SUBROUTINE exchange_singular_correction_virial

! **************************************************************************************************
!> \brief Electronic temperature k_B T: adds the derivative of the correction C of the 1/q²
!>        singularity of E^EXX (add_exchange_energy_singular_correction) with respect to the
!>        orbital energies ε_nk at fixed chemical potential,
!>
!>          dC/dε_nk = (C/a) (-2π/Ω) (s/N_k) d(f_nk²)/dε_nk,   a = -2π (s/N_k) Σ_σ,nk f_nk²/Ω,
!>
!>        to the diagonals of two matrices in the basis of the orbitals,
!>
!>          Θ_nn(k) += dC/dε_nk,   Θ̃_nn(k) += ε_nk dC/dε_nk.
!>
!>        At T = 0, C does not depend on the orbital energies.
!> \param hmat cell vectors a_i as columns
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
      hmat, qpoints, para_env, spin_degeneracy, eigenvalues, squared_occupation_derivatives, &
      dE_d_orbital_energies, dE_d_orbital_energies_times_energies)
      REAL(KIND=dp), INTENT(IN)                          :: hmat(3, 3), qpoints(:, :)
      TYPE(mp_para_env_type), INTENT(IN)                 :: para_env
      REAL(KIND=dp), INTENT(IN) :: spin_degeneracy, eigenvalues(:, :, :), &
         squared_occupation_derivatives(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT) :: dE_d_orbital_energies(:, :, :, :), &
         dE_d_orbital_energies_times_energies(:, :, :, :)

      REAL(KIND=dp), PARAMETER :: K_prefactor = 2.0_dp*pi**1.5_dp/twopi**3

      INTEGER                                            :: ikp, ikp_local, ispin, n, n_q
      LOGICAL                                            :: gamma_on_mesh
      REAL(KIND=dp)                                      :: alpha, cell_volume, derivative, &
                                                            mesh_sum, prefactor

      n_q = SIZE(qpoints, 2)
      cell_volume = ABS(det_3x3(hmat))
      CALL exchange_singular_mesh_sum(hmat, qpoints, alpha, mesh_sum, gamma_on_mesh)
      ! (C/a) (-2π/Ω) (s/N_k)
      prefactor = (K_prefactor*cell_volume/SQRT(alpha) - mesh_sum/REAL(n_q, dp))* &
                  (-twopi/cell_volume)*spin_degeneracy/REAL(n_q, dp)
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
!> \brief Exchange energy per unit cell without the correction of the 1/q² singularity, and its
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
         CALL coulomb_matrix_from_K_q(ri_rs_kp%K_q, coulomb_q)
         DEALLOCATE (ri_rs_kp%K_q)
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
