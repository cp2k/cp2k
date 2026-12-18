!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Γ-point (q → 0) head-and-wing correction of W for the Γ-only large-cell GW codes, RI-RS
!>        and tensor-based (1D wires, 2D slabs and 3D bulk cells), following
!>        J. Wilhelm, *Periodic real-space RI for full-k GW band structures*. The charge channel is
!>        split off the auxiliary basis and the dielectric head and wings are integrated over the
!>        Wigner-Seitz cell of the supercell Brillouin zone:
!>
!>          c_P   = ∫ dr φ_P0(r)                                     auxiliary charge
!>          Π_PQ  = δ_PQ − c_P c_Q / Σ_S |c_S|²                      neutral projector
!>          V_b   = Π V(0) Π                                          neutral body
!>          M⁺    = Σ_i u_i u_iᵀ λ_i/(λ_i² + μ²),   μ = ε Tr(M)/n     smooth inverse of the RI metric
!>          M⁺_c  = the same sum over λ_i ≥ x_c λ_max,   x_c = 1.0E-4     (compute_Minv_Gamma)
!>
!>        V(0) is the Ewald sum without its G = 0 term, (u_i, λ_i) the eigenpairs of the RI metric,
!>        ε = REGULARIZATION_RI; M⁺_c is used by the correction. 2D: charge mode φ_0 = 1/√A,
!>        v(q) = 2π/q; GPW: the head and zone remainder are applied to Σ^c in the AO basis with
!>        the exact charges and out-of-plane form factors of the orbital pair densities at the
!>        interpolation nodes q_n = nκ, κ = sqrt(π/A), of e^{−q|z−z_s|},
!>        ΔΣ^c_λσ = ±Σ_n K^(n)(A(λ), A(σ)) [E^n G E^n]_λσ, E^n = ⟨ϕ_λ| e^{−nκ|z − z_s|} |ϕ_σ⟩,
!>        n = 0, 1, 2 (q0_corr_ao_head_sigma; no wings, W uncorrected); other
!>        methods (GAPW): ΔW (head, remainder, wings) is added to the folded W, M⁺ W M⁺.
!>        3D: φ_0 = 1/√Ω, v(q) = 4π/q², Π = 1; the sphere-tail term is added to W, head and wings to
!>        Σ^c in the orbital basis. 1D (wire of repeat L along one Cartesian axis): Π as in 2D,
!>        v(q) = E_1(q²/4β) = −2 ln(qL) + C_eff + O(q²) with the profile p of the electron-hole
!>        density and C_eff = pᵀ L W_0(Γ) p; ΔW is a sum of five kernels K_i(R, iω) (∫dq minus
!>        the g ≠ 0 sum) times c, π̂ = L W_0 p − C_eff c and the wings T, added to the folded W.
!>        Atomic units; P, Q: RI_AUX functions; i (a): occupied (empty) states; α, β: x, y, z;
!>        ℓ, ℓ': RI-RS grid points r_ℓ. A caller without the RI-RS grid (tensor route) passes the
!>        grid quantities through optional arguments as 3-center RI integrals (P|ia)_m, (P|ρ_eh)_m.
!>        All per-frequency quantities live on the frequency set of q0_corr_init: the minimax
!>        ω_k with outputs at the τ points (G0W0, evGW0), or the single ω = 0 (static COHSEX).
!>        Kernel tables and cell geometry: gw_ri_rs_Gamma_q0_corr_kernels. This module holds the
!>        optical response (head and wings) and the Σ^c shifts; the parts without the RI-RS grid
!>        (set-up, charge maps, dipoles, M⁺_c products, fold into W) are in gw_gamma_q0_corr.
!> \author Ritaj Tyagi
! **************************************************************************************************
MODULE gw_ri_rs_Gamma_q0_corr
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_copy, dbcsr_create, dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, &
        dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_multiply, &
        dbcsr_p_type, dbcsr_release, dbcsr_set, dbcsr_type
   USE cp_dbcsr_contrib,                ONLY: dbcsr_scale_by_vector
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              cp_dbcsr_sm_fm_multiply
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_to_fm_submat,&
                                              cp_fm_type
   USE gw_gamma_q0_corr,                ONLY: q0_corr_eh_weights,&
                                              q0_corr_fm_times_rep,&
                                              q0_corr_minv_c_rep,&
                                              q0_corr_mo_exponentials,&
                                              q0_corr_ov_block,&
                                              q0_corr_transition_dipoles,&
                                              q0_corr_vir_dipole_product
   USE gw_gamma_q0_corr_types,          ONLY: q0_corr_bulk,&
                                              q0_corr_slab,&
                                              q0_corr_type,&
                                              q0_corr_wire
   USE gw_ri_rs_Gamma_q0_corr_kernels,  ONLY: q0_corr_active_dirs
   USE gw_utils_dbcsr,                  ONLY: dbcsr_weighted_sum_to_fm
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: fourpi,&
                                              pi,&
                                              twopi
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE physcon,                         ONLY: evolt
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type,&
                                              stabilize_exp
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_moments,                      ONLY: build_berry_moment_matrix
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_Gamma_q0_corr'

   PUBLIC :: q0_corr_response, &
             q0_corr_sigma_shifts

CONTAINS

! **************************************************************************************************
!> \brief FINITE_Q head (3D bulk): replace the velocity-gauge head S(iω) by one extrapolated from
!>        the exact head without local fields at q = g_d, 2g_d along six directions g_d,
!>
!>          Y(g, iω)    = (2/n_s/Ω) Σ_σ Σ_ia |⟨a|e^(i g·r)|i⟩|²/|g|² · 2Δ_ia/(Δ_ia² + ω²) ,
!>          a(q̂, q, iω) = q̂ᵀ S(iω) q̂ / (1 + γ(iω) q²) ,
!>
!>        with Δ_ia = ε_a − ε_i, a fit 1/Y(q) = A + B q² per direction and the local-field ratio
!>        r_d = ĝ_dᵀ S_vel ĝ_d / ĝ_dᵀ Y_vel ĝ_d of the velocity-gauge heads.
!> \param qs_env QS environment, for the Berry-phase AO matrices
!> \param bs_env band-structure environment; qc%S_head is overwritten, qc%head_gamma is set
!> \param Y_vel velocity-gauge head WITHOUT local fields, Y(iω), 3 x 3 x n_freq
! **************************************************************************************************
   SUBROUTINE q0_corr_finite_q_head(qs_env, bs_env, Y_vel)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: Y_vel

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_finite_q_head'
      INTEGER, PARAMETER                                 :: n_fit_dir = 6

      CHARACTER(LEN=512)                                 :: message
      INTEGER                                            :: handle, i_d, i_w, info, n_bad, n_good, &
                                                            n_w
      INTEGER, DIMENSION(n_fit_dir)                      :: ipiv
      LOGICAL, DIMENSION(n_fit_dir)                      :: good_d
      REAL(KIND=dp)                                      :: coef_A, coef_B, g_norm2, r_lf
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: y_q
      REAL(KIND=dp), DIMENSION(2*n_fit_dir)              :: g_vec_norm2
      REAL(KIND=dp), DIMENSION(3)                        :: g_hat
      REAL(KIND=dp), DIMENSION(3, 2*n_fit_dir)           :: g_vec
      REAL(KIND=dp), DIMENSION(3, n_fit_dir)             :: g_dir
      REAL(KIND=dp), DIMENSION(n_fit_dir)                :: gamma_d, s_d, y0_d
      REAL(KIND=dp), DIMENSION(n_fit_dir, 1)             :: rhs
      REAL(KIND=dp), DIMENSION(n_fit_dir, n_fit_dir)     :: dyad, dyad_work
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)

      qc => bs_env%q0_corr
      CPASSERT(qc%geometry == q0_corr_bulk)
      n_w = qc%n_w

      ! The six fit directions g_d (supercell reciprocal vectors of q0_corr_init, 1/bohr).
      g_dir(:, 1:3) = qc%b_recip(:, 1:3)
      g_dir(:, 4) = qc%b_recip(:, 1) + qc%b_recip(:, 2)
      g_dir(:, 5) = qc%b_recip(:, 2) + qc%b_recip(:, 3)
      g_dir(:, 6) = qc%b_recip(:, 3) + qc%b_recip(:, 1)

      ! 1. y_q(i_d + (m − 1) n_fit_dir, i_w) = Y(m g_d, iω_j), m = 1, 2
      !      = (2/n_s/Ω) Σ_ia [(Cᵀ Cos C)_ai² + (Cᵀ Sin C)_ai²]/|m g_d|² · 2Δ_ia/(Δ_ia² + ω_j²)
      DO i_d = 1, n_fit_dir
         g_vec(:, i_d) = g_dir(:, i_d)
         g_vec(:, n_fit_dir + i_d) = 2.0_dp*g_dir(:, i_d)
      END DO
      DO i_d = 1, 2*n_fit_dir
         g_vec_norm2(i_d) = SUM(g_vec(:, i_d)**2)
      END DO
      ALLOCATE (y_q(2*n_fit_dir, n_w))
      CALL q0_corr_finite_q_pair_weights(qs_env, bs_env, g_vec, g_vec_norm2, qc%measure, y_q)

      ! 2. 6 x 6 system ĝ_dᵀ S ĝ_d = s_d for the unknowns (S_xx, S_yy, S_zz, S_xy, S_yz, S_xz).
      DO i_d = 1, n_fit_dir
         g_hat(:) = g_dir(:, i_d)/NORM2(g_dir(:, i_d))
         dyad(i_d, :) = [g_hat(1)**2, g_hat(2)**2, g_hat(3)**2, 2.0_dp*g_hat(1)*g_hat(2), &
                         2.0_dp*g_hat(2)*g_hat(3), 2.0_dp*g_hat(1)*g_hat(3)]
      END DO

      IF (ALLOCATED(qc%head_gamma)) DEALLOCATE (qc%head_gamma)
      ALLOCATE (qc%head_gamma(n_w))
      n_bad = 0
      DO i_w = 1, n_w
         DO i_d = 1, n_fit_dir
            g_norm2 = SUM(g_dir(:, i_d)**2)
            g_hat(:) = g_dir(:, i_d)/SQRT(g_norm2)
            ! 3. 1/Y(q) = A + B q² through (g, Y_1) and (2g, Y_2):
            !      B = (1/Y_2 − 1/Y_1)/(3|g|²),  A = 1/Y_1 − B|g|²,  Y_0 = 1/A,  γ_d = B/A
            coef_B = (1.0_dp/y_q(n_fit_dir + i_d, i_w) - 1.0_dp/y_q(i_d, i_w))/(3.0_dp*g_norm2)
            coef_A = 1.0_dp/y_q(i_d, i_w) - coef_B*g_norm2
            good_d(i_d) = coef_A > 0.0_dp .AND. coef_B >= 0.0_dp
            IF (good_d(i_d)) THEN
               y0_d(i_d) = 1.0_dp/coef_A
               gamma_d(i_d) = coef_B/coef_A
            ELSE
               ! Not of screening form (A ≤ 0 or B < 0): keep the q = g value, no dispersion.
               n_bad = n_bad + 1
               y0_d(i_d) = y_q(i_d, i_w)
               gamma_d(i_d) = 0.0_dp
            END IF
            ! 4. s_d = r_d Y_0,d with the local-field ratio of the velocity-gauge head along ĝ_d,
            !      r_d = ĝ_dᵀ S_vel ĝ_d / ĝ_dᵀ Y_vel ĝ_d
            r_lf = DOT_PRODUCT(g_hat, MATMUL(qc%S_head(:, :, i_w), g_hat))/ &
                   DOT_PRODUCT(g_hat, MATMUL(Y_vel(:, :, i_w), g_hat))
            s_d(i_d) = r_lf*y0_d(i_d)
         END DO
         ! 5. S(iω) from the six directional values s_d, γ(iω) the average of the γ_d;
         !      a(q̂, q, iω) = q̂ᵀ S q̂/(1 + γ q²)
         rhs(:, 1) = s_d(:)
         ! dgesv overwrites its matrix with the LU factors; dyad is reused at every frequency.
         dyad_work(:, :) = dyad(:, :)
         CALL dgesv(n_fit_dir, 1, dyad_work, n_fit_dir, ipiv, rhs, n_fit_dir, info)
         IF (info /= 0) THEN
            CPABORT('Gamma-point correction: finite-q head tensor fit failed')
         END IF
         qc%S_head(:, :, i_w) = RESHAPE([rhs(1, 1), rhs(4, 1), rhs(6, 1), &
                                         rhs(4, 1), rhs(2, 1), rhs(5, 1), &
                                         rhs(6, 1), rhs(5, 1), rhs(3, 1)], [3, 3])
         ! γ: average over the directions of screening form only.
         n_good = COUNT(good_d)
         IF (n_good > 0) THEN
            qc%head_gamma(i_w) = SUM(gamma_d, MASK=good_d)/REAL(n_good, dp)
         ELSE
            qc%head_gamma(i_w) = 0.0_dp
         END IF
      END DO

      IF (n_bad > 0) THEN
         WRITE (message, '(A,I0,A,I0,A)') 'Gamma-point correction, finite-q head: ', n_bad, ' of ', &
            n_fit_dir*n_w, ' direction/frequency fits are not of screening form; the q = g value '// &
            'is kept there without dispersion.'
         CPWARN(TRIM(message))
      END IF

      DEALLOCATE (y_q)
      CALL timestop(handle)

   END SUBROUTINE q0_corr_finite_q_head

! **************************************************************************************************
!> \brief Optical response of the Γ-only supercell: head tensor Y_αβ and Cartesian wing grid vectors
!>        X_ℓα in imaginary time (Δ_ia = ε_a − ε_i; A = layer area (slab) or cell volume Ω (bulk)),
!>
!>          Y_αβ(iτ) = (2/n_spin/A)  Σ_σ Σ_ia µ^α_ai µ^β_ai e^(−Δ_ia τ)
!>          X_ℓα(iτ) = (2/n_spin/√A) Σ_σ Σ_ia ψ_i(r_ℓ) ψ_a(r_ℓ) µ^α_ai e^(−Δ_ia τ)
!>
!>        transformed to the correction frequencies (f(iω_k) = Σ_t qc%t2w(k, t) f(iτ_t): the
!>        minimax ω_k, or ω = 0 for static COHSEX) and reduced to the head S (qc%S_head) and wing
!>        map T (qc%T_RI),
!>
!>          S_αβ(iω) = Y_αβ − [Eᵀ B⁻¹ E]_αβ ,   T_Pα(iω) = [G_extern B⁻¹ E]_Pα ,
!>          B = 1 + F_densityᵀ χ_PQ(Γ,iω) F_density ,   E = F_densityᵀ (Zᵀ X) ,
!>
!>        followed by the finite-q head: ρ(q, iω) in 1D and 2D, γ(iω) in 3D (where S_head is
!>        replaced). Wire (A = L, only α = i_wire): in addition the profile p = M⁺_c z/(cᵀ M⁺_c z)
!>        of the static electron-hole density on the grid (q0_corr_eh_density_grid),
!>
!>          ρ_eh(r_ℓ) = Σ_σ Σ_n y_nσ ψ_nσ(r_ℓ)² ,   z_P = Σ_ℓ Z_ℓP ρ_eh(r_ℓ) ,
!>
!>        and, per frequency, π̂ and C_eff (q0_corr_response_fm).
!>        Without the RI-RS grid (tensor route), the caller passes Zᵀ X and z directly from the
!>        3-center integrals,
!>
!>          (Zᵀ X)_Pα(iτ) = (2/n_spin/√A) Σ_σ Σ_ia (P|ia)_m µ^α_ia e^(−Δ_ia τ) ,   z_P = (P|ρ_eh)_m .
!> \param bs_env band-structure environment; S_head and T_RI (wire: also profile, pi_hat, C_eff)
!>        are stored in its q0_corr
!> \param qs_env QS environment, for the Berry-phase matrices of the finite-q head
!> \param mat_chi_Gamma_tau χ_PQ(Γ,iτ), the regular polarizability the driver already built
!> \param ZX_time (Zᵀ X)_Pα(iτ_t), n_RI x 3 x n_t, complete on every rank; replaces the grid route.
!>        ZX_time(:, α, :) must be zero for the directions α that q0_corr_active_dirs leaves out
!>        (α = i_normal of a slab, α ≠ i_wire of a wire)
!> \param Zrho z_P = (P|ρ_eh)_m, ρ_eh = Σ_σ Σ_ia (µ_ia)² (2/Δ_ia) [|ψ_i|² + |ψ_a|²], n_RI, complete
!>        on every rank; with ZX_time only, required there for a wire
!> \param fm_dipoles µ^α_ia of q0_corr_transition_dipoles for α = 1 .. n_dir (n_dir the last
!>        direction of q0_corr_active_dirs), if the caller has them already; taken over and
!>        released here. Built here if absent.
! **************************************************************************************************
   SUBROUTINE q0_corr_response(bs_env, qs_env, mat_chi_Gamma_tau, ZX_time, Zrho, fm_dipoles)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_chi_Gamma_tau
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN), &
         OPTIONAL                                        :: ZX_time
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: Zrho
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT), OPTIONAL                         :: fm_dipoles

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'q0_corr_response'

      INTEGER                                            :: handle, i_dir, i_spin, n_dir, n_grid, &
                                                            n_RI, n_t, n_w
      LOGICAL, DIMENSION(3)                              :: dir_active
      REAL(KIND=dp)                                      :: c_dot_p, leak_cc, spin_factor, t_start
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: leak_v0, minv_z, rho_eh, z_eh
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: X_freq, X_time, Y_head_vel, Y_time, &
                                                            ZX_freq
      TYPE(cp_fm_type)                                   :: fm_chi
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_mu
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      qc => bs_env%q0_corr
      n_RI = bs_env%n_RI
      n_t = bs_env%num_time_freq_points
      ! correction frequencies ω_k, k = 1 .. n_w (q0_corr_init)
      n_w = qc%n_w
      n_grid = 0
      IF (PRESENT(ZX_time)) THEN
         CPASSERT(SIZE(ZX_time, 1) == n_RI)
         CPASSERT(SIZE(ZX_time, 2) == 3)
         CPASSERT(SIZE(ZX_time, 3) == n_t)
      ELSE
         n_grid = bs_env%ri_rs%n_grid_points
      END IF
      ! Zrho (z of a wire) only on the tensor route; the grid route builds z on the grid
      CPASSERT(PRESENT(ZX_time) .OR. .NOT. PRESENT(Zrho))
      IF (qc%geometry == q0_corr_wire .AND. PRESENT(ZX_time)) THEN
         ! 1D on the tensor route: wings and electron-hole density from the 3-center integrals
         IF (.NOT. PRESENT(Zrho)) THEN
            CALL cp_abort(__LOCATION__, 'Gamma-point correction: wires on the '// &
                          'tensor route (ZX_time) need Zrho')
         END IF
         CPASSERT(SIZE(Zrho) == n_RI)
      END IF

      ! Spin factor 2/n_spin per channel (2 for a closed shell).
      spin_factor = 2.0_dp/REAL(bs_env%n_spin, dp)

      ! Cartesian directions: a slab needs only its in-plane axes i_par (in-plane q̂), the normal
      ! component stays zero; a wire needs only α = i_wire. The directions 1 .. n_dir are built,
      ! n_dir the last active one.
      dir_active(:) = q0_corr_active_dirs(qc)
      n_dir = FINDLOC(dir_active, .TRUE., DIM=1, BACK=.TRUE.)

      ! µ^α_ia for all spins, distributed n_occ x n_vir per direction and spin.
      IF (PRESENT(fm_dipoles)) THEN
         CPASSERT(SIZE(fm_dipoles, 1) == n_dir)
         CALL MOVE_ALLOC(fm_dipoles, fm_mu)
      ELSE
         CALL q0_corr_transition_dipoles(bs_env, n_dir, fm_mu)
      END IF
      ! µ^α = 0 for the inactive α ≤ n_dir (α ≠ i_wire of a wire, α = i_normal of a slab), so Y, E,
      ! S and T have no such components
      DO i_spin = 1, bs_env%n_spin
         DO i_dir = 1, n_dir
            IF (.NOT. dir_active(i_dir)) CALL cp_fm_set_all(fm_mu(i_dir, i_spin), 0.0_dp)
         END DO
      END DO

      ! Y_time(α, β, i_t): head, replicated; X_time(ℓ, α, i_t): wings, partial per rank.
      ALLOCATE (Y_time(3, 3, n_t))
      Y_time(:, :, :) = 0.0_dp
      IF (.NOT. PRESENT(ZX_time)) THEN
         ALLOCATE (X_time(n_grid, 3, n_t))
         X_time(:, :, :) = 0.0_dp
      END IF

      ! Sum over the spin channels (only the head Y if the wings come in as ZX_time).
      DO i_spin = 1, bs_env%n_spin
         IF (PRESENT(ZX_time)) THEN
            CALL q0_corr_accumulate_response(bs_env, i_spin, n_dir, dir_active, fm_mu, &
                                             spin_factor, Y_time)
         ELSE
            CALL q0_corr_accumulate_response(bs_env, i_spin, n_dir, dir_active, fm_mu, &
                                             spin_factor, Y_time, X_time)
         END IF
      END DO
      IF (qc%geometry == q0_corr_wire .AND. PRESENT(ZX_time)) THEN
         ! tensor route: z_P = (P|ρ_eh)_m from the caller
         ALLOCATE (z_eh(n_RI, 1))
         z_eh(:, 1) = Zrho(:)
      ELSE IF (qc%geometry == q0_corr_wire) THEN
         ! static electron-hole density on the grid, ρ_eh(r_ℓ) = Σ_σ Σ_n y_nσ ψ_nσ(r_ℓ)²,
         ! partial over the grid rows of each rank, then z_P = Σ_ℓ Z_ℓP ρ_eh(r_ℓ) (n_RI, replicated)
         ALLOCATE (rho_eh(n_grid, 1), z_eh(n_RI, 1))
         rho_eh(:, :) = 0.0_dp
         DO i_spin = 1, bs_env%n_spin
            CALL q0_corr_eh_density_grid(bs_env, i_spin, fm_mu(qc%i_wire, i_spin), rho_eh(:, 1))
         END DO
         CALL bs_env%para_env%sum(rho_eh)
         CALL q0_corr_project_grid_to_RI(bs_env, rho_eh, z_eh)
         DEALLOCATE (rho_eh)
      END IF
      DO i_spin = 1, bs_env%n_spin
         DO i_dir = 1, n_dir
            CALL cp_fm_release(fm_mu(i_dir, i_spin))
         END DO
      END DO
      DEALLOCATE (fm_mu)

      ! Complete X over the grid rows held by the other ranks (Y is complete already).
      IF (.NOT. PRESENT(ZX_time)) CALL bs_env%para_env%sum(X_time)

      ! Transform iτ → iω to the correction frequencies: F(iω_j) = Σ_k t2w_jk F(iτ_k), t2w = γ^cos
      ! (dynamic) or w⁰ (static, ω = 0). S_head holds Y(iω) here; −Eᵀ B⁻¹ E is subtracted below.
      ALLOCATE (qc%S_head(3, 3, n_w))
      CALL dgemm('N', 'T', 9, n_w, n_t, 1.0_dp, Y_time, 9, qc%t2w, n_w, 0.0_dp, qc%S_head, 9)
      IF (PRESENT(ZX_time)) THEN
         ! (Zᵀ X)_Pα(iω_j) = Σ_k t2w_jk (Zᵀ X)_Pα(iτ_k)
         ALLOCATE (ZX_freq(n_RI, 3, n_w))
         CALL dgemm('N', 'T', 3*n_RI, n_w, n_t, 1.0_dp, ZX_time, 3*n_RI, &
                    qc%t2w, n_w, 0.0_dp, ZX_freq, 3*n_RI)
         ! (Zᵀ X)_Pα = 0 for the inactive α (α ≠ i_wire of a wire, α = i_normal of a slab)
         DO i_dir = 1, 3
            IF (.NOT. dir_active(i_dir)) ZX_freq(:, i_dir, :) = 0.0_dp
         END DO
      ELSE
         ALLOCATE (X_freq(n_grid, 3, n_w))
         CALL dgemm('N', 'T', 3*n_grid, n_w, n_t, 1.0_dp, X_time, 3*n_grid, &
                    qc%t2w, n_w, 0.0_dp, X_freq, 3*n_grid)
         DEALLOCATE (X_time)
      END IF
      DEALLOCATE (Y_time)

      ! Velocity-gauge Y(iω) without local fields, kept for the finite-q head.
      ALLOCATE (Y_head_vel(3, 3, n_w))
      Y_head_vel(:, :, :) = qc%S_head(:, :, :)

      ALLOCATE (qc%T_RI(n_RI, 3, n_w))
      qc%T_RI(:, :, :) = 0.0_dp
      CALL cp_fm_create(fm_chi, bs_env%fm_struct_RI_RI)

      ! Charge-leak diagnostic: v0 = M⁺_c(Γ) ĉ (χ_cc = v0ᵀ χ_PQ(iω_1) v0 in q0_corr_response_fm,
      ! ω_1 the first correction frequency).
      ALLOCATE (leak_v0(n_RI, 1))
      CALL q0_corr_minv_c_rep(bs_env, RESHAPE(qc%charge, [n_RI, 1]), leak_v0)
      leak_cc = 0.0_dp

      IF (qc%geometry == q0_corr_wire) THEN
         ! profile p = M⁺_c z/(cᵀ M⁺_c z), c = |c| ĉ, so that cᵀ p = 1
         ALLOCATE (minv_z(n_RI, 1))
         CALL q0_corr_minv_c_rep(bs_env, z_eh, minv_z)
         DEALLOCATE (z_eh)
         c_dot_p = qc%charge_norm*DOT_PRODUCT(qc%charge, minv_z(:, 1))
         IF (c_dot_p <= 0.0_dp) THEN
            CALL cp_abort(__LOCATION__, 'Gamma-point correction: the electron-hole '// &
                          'density of the wire has no positive RI charge (c^T M^+ z <= 0)')
         END IF
         IF (ALLOCATED(qc%profile)) DEALLOCATE (qc%profile)
         ALLOCATE (qc%profile(n_RI))
         qc%profile(:) = minv_z(:, 1)/c_dot_p
         DEALLOCATE (minv_z)
      END IF

      ! Per frequency: body B, wings E, Schur complement S and wing vector T (wire: π̂, C_eff).
      IF (PRESENT(ZX_time)) THEN
         CALL q0_corr_response_fm(bs_env, fm_chi, mat_chi_Gamma_tau, leak_v0, leak_cc, &
                                  ZX_freq=ZX_freq)
         DEALLOCATE (ZX_freq)
      ELSE
         CALL q0_corr_response_fm(bs_env, fm_chi, mat_chi_Gamma_tau, leak_v0, leak_cc, &
                                  X_freq=X_freq)
         DEALLOCATE (X_freq)
      END IF
      CALL cp_fm_release(fm_chi)
      ! The two maps are consumed; free them before W and Σ are built.
      CALL cp_fm_release(qc%fm_F_density)
      CALL cp_fm_release(qc%fm_G_extern)
      SELECT CASE (qc%geometry)
      CASE (q0_corr_wire, q0_corr_slab)
         ! 1D, 2D: ρ(q, iω) fitted to the exact pair weights; S_head is kept.
         CALL q0_corr_finite_q_head_2d(qs_env, bs_env, Y_head_vel)
      CASE (q0_corr_bulk)
         ! 3D: S(iω) and γ(iω) from the exact finite-q head (replaces S_head).
         CALL q0_corr_finite_q_head(qs_env, bs_env, Y_head_vel)
      CASE DEFAULT
         CPABORT("Gamma-point correction: geometry not set")
      END SELECT
      DEALLOCATE (Y_head_vel)
      ! The leak estimate has a 2D and a 3D form only.
      IF (qc%geometry /= q0_corr_wire) CALL q0_corr_leak_diagnostic(bs_env, leak_cc)
      DEALLOCATE (leak_v0)

      qc%wall_time = qc%wall_time + m_walltime() - t_start
      CALL timestop(handle)

   END SUBROUTINE q0_corr_response

! **************************************************************************************************
!> \brief Finite-q head of slabs (2D) and wires (1D): per frequency, a 1/q²-weighted least-squares
!>        fit of ρ(q) = c/(1 + γ q²) to ρ_k = y(g_k, iω)/ĝ_kᵀ Y_vel(iω) ĝ_k at the shells g_k = b₁,
!>        the longer of b₁ ± b₂ and 2b₁ (slab), or g_k = b, 2b along the wire (the exact two-point
!>        fit), with the exact no-local-field head (A = layer area, or L for a wire)
!>
!>          y(g, iω) = (2/n_s/A) Σ_σ Σ_ia |⟨a|e^(i g·r)|i⟩|²/|g|² · 2Δ_ia/(Δ_ia² + ω²) .
!>
!>        The head is then a(q, q̂, iω) = q̂ᵀ S(iω) q̂ ρ(q, iω); ρ = 1 where the fit is not of
!>        screening form.
!> \param qs_env QS environment, for the Berry-phase AO matrices
!> \param bs_env band-structure environment; sets qc%q_par
!> \param Y_vel velocity-gauge head without local fields, Y(iω), 3 x 3 x n_freq
! **************************************************************************************************
   SUBROUTINE q0_corr_finite_q_head_2d(qs_env, bs_env, Y_vel)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: Y_vel

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_finite_q_head_2d'
      INTEGER, PARAMETER                                 :: n_shell_max = 3

      CHARACTER(LEN=512)                                 :: message
      INTEGER                                            :: handle, i_k, i_w, n_bad, n_shell, n_w
      LOGICAL                                            :: good
      REAL(KIND=dp)                                      :: det, p1, p2, wk
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: rho_q, y_q
      REAL(KIND=dp), DIMENSION(2)                        :: rhs
      REAL(KIND=dp), DIMENSION(2, 2)                     :: normal
      REAL(KIND=dp), DIMENSION(3)                        :: g_hat
      REAL(KIND=dp), DIMENSION(3, n_shell_max)           :: g_shell
      REAL(KIND=dp), DIMENSION(n_shell_max)              :: f1, f2, q_shell, t_k
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)

      qc => bs_env%q0_corr
      n_w = qc%n_w

      ! repeat L or layer area A and the reciprocal vectors of q0_corr_init
      SELECT CASE (qc%geometry)
      CASE (q0_corr_wire)
         ! b = 2π ê/L along the wire; the two shells g₁ = b, g₂ = 2b
         n_shell = 2
         g_shell(:, 1) = qc%b_recip(:, 1)
         g_shell(:, 2) = 2.0_dp*qc%b_recip(:, 1)
      CASE (q0_corr_slab)
         ! in-plane b₁, b₂ (third column zero); the three shells: g₁ = b₁, the √3 shell (longer of
         ! b₁ ± b₂), 2g₁
         n_shell = 3
         g_shell(:, 1) = qc%b_recip(:, 1)
         IF (SUM((qc%b_recip(:, 1) + qc%b_recip(:, 2))**2) > &
             SUM((qc%b_recip(:, 1) - qc%b_recip(:, 2))**2)) THEN
            g_shell(:, 2) = qc%b_recip(:, 1) + qc%b_recip(:, 2)
         ELSE
            g_shell(:, 2) = qc%b_recip(:, 1) - qc%b_recip(:, 2)
         END IF
         g_shell(:, 3) = 2.0_dp*qc%b_recip(:, 1)
      CASE DEFAULT
         CPABORT("Gamma-point correction: geometry not set")
      END SELECT
      DO i_k = 1, n_shell
         q_shell(i_k) = NORM2(g_shell(:, i_k))
      END DO

      ! 1. y_q(i_k, i_w) = y(g_k, iω_j)
      ALLOCATE (y_q(n_shell, n_w), rho_q(n_shell, n_w))
      CALL q0_corr_finite_q_pair_weights(qs_env, bs_env, g_shell(:, 1:n_shell), &
                                         q_shell(1:n_shell)**2, qc%measure, y_q)

      ! 2. Per frequency: ρ_k = y_k / ĝ_kᵀ Y_vel ĝ_k and weighted least squares t_k = 1/ρ_k ≈
      !    p1 + p2 q_k² with weights w_k = (ρ_k/q_k)² (1/q²-weighted relative residuals of ρ).
      IF (ALLOCATED(qc%q_par)) DEALLOCATE (qc%q_par)
      ALLOCATE (qc%q_par(2, n_w))
      n_bad = 0
      DO i_w = 1, n_w
         DO i_k = 1, n_shell
            g_hat(:) = g_shell(:, i_k)/q_shell(i_k)
            rho_q(i_k, i_w) = y_q(i_k, i_w)/DOT_PRODUCT(g_hat, MATMUL(Y_vel(:, :, i_w), g_hat))
            t_k(i_k) = 1.0_dp/rho_q(i_k, i_w)
            f1(i_k) = 1.0_dp
            f2(i_k) = q_shell(i_k)**2
         END DO
         normal(:, :) = 0.0_dp
         rhs(:) = 0.0_dp
         DO i_k = 1, n_shell
            wk = (rho_q(i_k, i_w)/q_shell(i_k))**2
            normal(1, 1) = normal(1, 1) + wk*f1(i_k)*f1(i_k)
            normal(1, 2) = normal(1, 2) + wk*f1(i_k)*f2(i_k)
            normal(2, 2) = normal(2, 2) + wk*f2(i_k)*f2(i_k)
            rhs(1) = rhs(1) + wk*f1(i_k)*t_k(i_k)
            rhs(2) = rhs(2) + wk*f2(i_k)*t_k(i_k)
         END DO
         normal(2, 1) = normal(1, 2)
         det = normal(1, 1)*normal(2, 2) - normal(1, 2)**2
         p1 = (normal(2, 2)*rhs(1) - normal(1, 2)*rhs(2))/det
         p2 = (normal(1, 1)*rhs(2) - normal(1, 2)*rhs(1))/det
         ! ρ = c/(1 + γq²) with c = 1/p1, γ = p2/p1; screening form needs p1 > 0, p2 ≥ 0
         good = p1 > 0.0_dp .AND. p2 >= 0.0_dp
         IF (good) THEN
            qc%q_par(:, i_w) = [1.0_dp/p1, p2/p1]
         ELSE
            qc%q_par(:, i_w) = [1.0_dp, 0.0_dp]
         END IF
         IF (.NOT. good) n_bad = n_bad + 1
      END DO

      IF (n_bad > 0) THEN
         WRITE (message, '(A,A,I0,A,I0,A)') 'Gamma-point correction, ', &
            MERGE('1D', '2D', qc%geometry == q0_corr_wire)//' finite-q head: the fit at ', &
            n_bad, ' of ', n_w, ' frequencies is not of screening form; rho = 1 is used there.'
         CPWARN(TRIM(message))
      END IF
      DEALLOCATE (y_q, rho_q)
      CALL timestop(handle)

   END SUBROUTINE q0_corr_finite_q_head_2d

! **************************************************************************************************
!> \brief Exact head without local fields at finite wave vectors g_k, the input of the FINITE_Q heads
!>        (q0_corr_finite_q_head, q0_corr_finite_q_head_2d), at the correction frequencies ω_j:
!>
!>          y(g_k, iω_j) = (2/n_s/A) Σ_σ Σ_ia |⟨a|e^(i g_k·r)|i⟩|²/|g_k|² · 2Δ_ia/(Δ_ia² + ω_j²) ,
!>
!>        Δ_ia = ε_a − ε_i, |⟨a|e^(i g·r)|i⟩|² = (Cᵀ Cos C)_ai² + (Cᵀ Sin C)_ai² with the Berry-phase
!>        AO matrices ⟨µ|cos(g·r)|ν⟩, ⟨µ|sin(g·r)|ν⟩ on the overlap pattern.
!> \param qs_env QS environment, for the Berry-phase AO matrices
!> \param bs_env band-structure environment
!> \param g_vec wave vectors g_k (Cartesian, 1/bohr), 3 x n_g
!> \param g_norm2 |g_k|², n_g
!> \param measure A: wire repeat L, layer area or cell volume Ω
!> \param y_q y(g_k, iω_j), n_g x n_w, complete on every rank
! **************************************************************************************************
   SUBROUTINE q0_corr_finite_q_pair_weights(qs_env, bs_env, g_vec, g_norm2, measure, y_q)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: g_vec
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: g_norm2
      REAL(KIND=dp), INTENT(IN)                          :: measure
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: y_q

      INTEGER                                            :: i_a, i_col, i_g, i_i, i_row, i_spin, &
                                                            n_occ, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: delta, pair_w, spin_factor
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: lorentz
      TYPE(cp_fm_type)                                   :: fm_mo_cos, fm_mo_sin
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dbcsr_type), POINTER                          :: cosmat, sinmat
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(q0_corr_type), POINTER                        :: qc

      qc => bs_env%q0_corr
      spin_factor = 2.0_dp/REAL(bs_env%n_spin, dp)

      ! Berry-phase AO matrices ⟨µ|cos(g·r)|ν⟩, ⟨µ|sin(g·r)|ν⟩ on the overlap pattern.
      NULLIFY (matrix_s, sab_orb)
      CALL get_qs_env(qs_env, matrix_s=matrix_s, sab_orb=sab_orb)
      ALLOCATE (cosmat, sinmat)
      CALL dbcsr_create(cosmat, template=matrix_s(1)%matrix, name='FINITE_Q COS')
      CALL dbcsr_create(sinmat, template=matrix_s(1)%matrix, name='FINITE_Q SIN')
      CALL cp_dbcsr_alloc_block_from_nbl(cosmat, sab_orb)
      CALL cp_dbcsr_alloc_block_from_nbl(sinmat, sab_orb)
      ! ⟨a|Cos|i⟩ and ⟨a|Sin|i⟩ share one distributed layout; each rank sums y(g, iω) over its
      ! local (i, a), then y_q is summed over ranks.
      ALLOCATE (lorentz(qc%n_w))
      y_q(:, :) = 0.0_dp
      DO i_g = 1, SIZE(g_norm2)
         CALL dbcsr_set(cosmat, 0.0_dp)
         CALL dbcsr_set(sinmat, 0.0_dp)
         CALL build_berry_moment_matrix(qs_env, cosmat, sinmat, g_vec(:, i_g))
         DO i_spin = 1, bs_env%n_spin
            n_occ = bs_env%n_occ(i_spin)
            ! occupied-empty blocks ⟨a|Cos|i⟩, ⟨a|Sin|i⟩ (q0_corr_ov_block)
            CALL q0_corr_ov_block(bs_env, i_spin, cosmat, fm_mo_cos)
            CALL q0_corr_ov_block(bs_env, i_spin, sinmat, fm_mo_sin)
            CALL cp_fm_get_info(fm_mo_cos, nrow_local=nrow_local, ncol_local=ncol_local, &
                                row_indices=row_indices, col_indices=col_indices)
            ! local elements (row i occupied, column a empty)
            DO i_col = 1, ncol_local
               i_a = n_occ + col_indices(i_col)
               DO i_row = 1, nrow_local
                  i_i = row_indices(i_row)
                  ! Δ_ia = ε_a − ε_i (Hartree)
                  delta = bs_env%eigenval_scf_Gamma(i_a, i_spin) - bs_env%eigenval_scf_Gamma(i_i, i_spin)
                  ! (2/n_s/A) |M_ai(g)|²/|g|², y(g, iω) without its frequency factor
                  pair_w = spin_factor*(fm_mo_cos%local_data(i_row, i_col)**2 + &
                                        fm_mo_sin%local_data(i_row, i_col)**2)/g_norm2(i_g)/measure
                  ! 2Δ/(Δ² + ω²) at all frequencies ω = qc%freq (2/Δ at ω = 0)
                  lorentz(:) = 2.0_dp*delta/(delta**2 + qc%freq(:)**2)
                  y_q(i_g, :) = y_q(i_g, :) + pair_w*lorentz(:)
               END DO
            END DO
            CALL cp_fm_release(fm_mo_cos)
            CALL cp_fm_release(fm_mo_sin)
         END DO
      END DO
      CALL dbcsr_release(cosmat)
      CALL dbcsr_release(sinmat)
      DEALLOCATE (cosmat, sinmat, lorentz)
      ! Complete y(g, iω) over the (a, i) elements held by the other ranks.
      CALL bs_env%fm_mo_coeff_Gamma(1)%matrix_struct%para_env%sum(y_q)

   END SUBROUTINE q0_corr_finite_q_pair_weights

! **************************************************************************************************
!> \brief Diagnostic only (no result changes): the RI-fitted occupied-virtual pair densities carry a
!>        spurious charge that adds 2πλ/q (2D) or 4πλ/q² (3D) to the head of ε, with
!>
!>          λ = |c|² χ_cc / A (2D)  or  |c|² χ_cc / Ω (3D),
!>          χ_cc = v0ᵀ χ_PQ(iω_1) v0,   v0 = M⁺_c(Γ) ĉ,   ĉ = c/|c| .
!>
!>        Warns if the estimated static gap reduction Δ from |q| > q_min (a lower bound) exceeds 5 meV,
!>        and if the head (slab: α, bulk: ε_∞ − 1) is not positive.
!> \param bs_env band-structure environment; uses qc%charge_norm, measure, b_recip, slab, S_head
!> \param chi_cc χ_cc = v0ᵀ χ_PQ(iω_1) v0
! **************************************************************************************************
   SUBROUTINE q0_corr_leak_diagnostic(bs_env, chi_cc)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: chi_cc

      REAL(KIND=dp), PARAMETER                           :: warn_ev = 0.005_dp

      CHARACTER(LEN=512)                                 :: message
      INTEGER                                            :: n1, n2, n3, n3_max
      REAL(KIND=dp)                                      :: alpha, delta, eps_inf, head, lambda, &
                                                            q_min, q_s, x
      REAL(KIND=dp), DIMENSION(3)                        :: g_vec
      TYPE(q0_corr_type), POINTER                        :: qc

      qc => bs_env%q0_corr
      CPASSERT(qc%geometry /= q0_corr_wire)

      ! λ from the leaked charge; χ_cc ≥ 0 up to round-off.
      lambda = qc%charge_norm**2*MAX(chi_cc, 0.0_dp)/qc%measure

      ! q_min: shortest nonzero supercell reciprocal vector, from the combinations n_i ∈ {−1,0,1}
      ! (in-plane only for a slab).
      n3_max = 1
      IF (qc%geometry == q0_corr_slab) n3_max = 0
      q_min = HUGE(1.0_dp)
      DO n1 = -1, 1
         DO n2 = -1, 1
            DO n3 = -n3_max, n3_max
               IF (n1 == 0 .AND. n2 == 0 .AND. n3 == 0) CYCLE
               g_vec = MATMUL(qc%b_recip, REAL([n1, n2, n3], dp))
               q_min = MIN(q_min, NORM2(g_vec))
            END DO
         END DO
      END DO

      delta = 0.0_dp
      SELECT CASE (qc%geometry)
      CASE (q0_corr_slab)
         ! 2D: Δ = 2π λ [ln((1+x)/x) − 1/(1+x)], x = 2π α q_min, α the in-plane average of S
         alpha = 0.5_dp*(qc%S_head(qc%i_par(1), qc%i_par(1), 1) + qc%S_head(qc%i_par(2), qc%i_par(2), 1))
         head = alpha
         IF (alpha > 0.0_dp) THEN
            x = twopi*alpha*q_min
            delta = twopi*lambda*(LOG((1.0_dp + x)/x) - 1.0_dp/(1.0_dp + x))
         END IF
      CASE (q0_corr_bulk)
         ! 3D: Δ = (8 λ/ε_∞²)(1/q_s)[π/2 − arctan(q_min/q_s)], q_s² = 4π λ/ε_∞
         eps_inf = 1.0_dp + fourpi*(qc%S_head(1, 1, 1) + qc%S_head(2, 2, 1) + qc%S_head(3, 3, 1))/3.0_dp
         head = eps_inf - 1.0_dp
         IF (lambda > 0.0_dp .AND. eps_inf > 0.0_dp) THEN
            q_s = SQRT(fourpi*lambda/eps_inf)
            delta = 8.0_dp*lambda/eps_inf**2/q_s*(0.5_dp*pi - ATAN(q_min/q_s))
         END IF
      CASE DEFAULT
         CPABORT("Gamma-point correction: geometry not set")
      END SELECT

      ! A non-positive head (slab: α ≤ 0, bulk: ε_∞ − 1 ≤ 0) is unphysical; Δ is then not estimated.
      IF (head <= 0.0_dp) THEN
         WRITE (message, '(A,ES10.3,A)') 'Gamma-point correction of W: the long-wavelength '// &
            'dielectric response (head) is not positive (value ', head, '). The cell is too small '// &
            'for the RI basis and RI metric; the GW result is not reliable.'
         CALL cp_warn(__LOCATION__, TRIM(message))
      END IF

      IF (delta*evolt > warn_ev) THEN
         WRITE (message, '(A,F7.3,A)') 'RI charge leak of the occupied-virtual pair densities: '// &
            'the estimated long-wavelength part of the static gap error at this cell size is ', &
            -delta*evolt, ' eV. A larger RI basis set may be needed.'
         CALL cp_warn(__LOCATION__, TRIM(message))
      END IF

   END SUBROUTINE q0_corr_leak_diagnostic

! **************************************************************************************************
!> \brief Per-frequency body, wings, Schur complement and wing vector of q0_corr_response:
!>        E = F_dᵀ Zᵀ X (n_RI x 3), x = B⁻¹ E with the body B = 1 + F_dᵀ χ(iω) F_d (by conjugate
!>        gradients, B is not formed), S −= Eᵀ x and T = G_extern x. Wire, with the profile p and
!>        y = G_externᵀ p solved as a fourth right-hand side of the same B,
!>
!>          π̃(iω) = L [V(0) p − G_extern (y − B⁻¹ y)],  C_eff = pᵀ π̃,  π̂ = π̃ − C_eff c .
!> \param bs_env band-structure environment; uses qc%fm_F_density, qc%fm_G_extern (wire: also
!>        qc%fm_V_zero, qc%profile), adds to qc%S_head and fills qc%T_RI (wire: qc%pi_hat, qc%C_eff)
!> \param fm_chi work matrix in the RI x RI layout
!> \param mat_chi_Gamma_tau χ_PQ(Γ, iτ)
!> \param leak_v0 v0 = M⁺_c(Γ) ĉ, replicated (charge-leak diagnostic)
!> \param leak_cc χ_cc = v0ᵀ χ_PQ(iω_1) v0 (charge-leak diagnostic)
!> \param X_freq X_ℓα(iω), replicated over grid rows (RI-RS grid route)
!> \param ZX_freq (Zᵀ X)_Pα(iω), n_RI x 3 x qc%n_w, replicated (route without grid); one of the two
! **************************************************************************************************
   SUBROUTINE q0_corr_response_fm(bs_env, fm_chi, mat_chi_Gamma_tau, leak_v0, leak_cc, &
                                  X_freq, ZX_freq)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_chi
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_chi_Gamma_tau
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: leak_v0
      REAL(KIND=dp), INTENT(OUT)                         :: leak_cc
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN), &
         OPTIONAL                                        :: X_freq, ZX_freq

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_response_fm'

      INTEGER                                            :: handle, i_dir, i_w, j_dir, n_rhs, n_RI
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: chi_v0, E_rep, G_r, p_rep, r_rep, V0_p, &
                                                            x_rep, y_rep, ZX_rep
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)

      qc => bs_env%q0_corr
      n_RI = bs_env%n_RI
      CPASSERT(PRESENT(X_freq) .NEQV. PRESENT(ZX_freq))

      ! right-hand sides of B: the three wing columns, plus y = G_externᵀ p for a wire
      n_rhs = 3
      IF (qc%geometry == q0_corr_wire) n_rhs = 4
      ALLOCATE (E_rep(n_RI, n_rhs), x_rep(n_RI, n_rhs), ZX_rep(n_RI, 3))

      IF (qc%geometry == q0_corr_wire) THEN
         CPASSERT(ALLOCATED(qc%profile) .AND. qc%V_zero_cached)
         ALLOCATE (p_rep(n_RI, 1), y_rep(n_RI, 1), V0_p(n_RI, 1), r_rep(n_RI, 1), G_r(n_RI, 1))
         p_rep(:, 1) = qc%profile(:)
         ! y = G_externᵀ p and V(0) p, both frequency independent
         CALL q0_corr_fm_times_rep('T', qc%fm_G_extern, p_rep, y_rep)
         CALL q0_corr_fm_times_rep('N', qc%fm_V_zero, p_rep, V0_p)
         IF (ALLOCATED(qc%pi_hat)) DEALLOCATE (qc%pi_hat)
         IF (ALLOCATED(qc%C_eff)) DEALLOCATE (qc%C_eff)
         ALLOCATE (qc%pi_hat(n_RI, qc%n_w), qc%C_eff(qc%n_w))
      END IF

      DO i_w = 1, qc%n_w
         ! χ_PQ(Γ, iω) distributed in fm_chi.
         CALL dbcsr_weighted_sum_to_fm(bs_env%mat_RI_RI%matrix, mat_chi_Gamma_tau, &
                                       qc%t2w(i_w, 1:bs_env%num_time_freq_points), fm_chi)
         ! Charge-leak diagnostic: χ_cc = v0ᵀ χ_PQ(iω_1) v0.
         IF (i_w == 1) THEN
            ALLOCATE (chi_v0(n_RI, 1))
            CALL q0_corr_fm_times_rep('N', fm_chi, leak_v0, chi_v0)
            leak_cc = DOT_PRODUCT(leak_v0(:, 1), chi_v0(:, 1))
            DEALLOCATE (chi_v0)
         END IF

         ! E = F_dᵀ (Zᵀ X), with Zᵀ X (n_RI x 3) replicated: projected from the grid or given.
         IF (PRESENT(X_freq)) THEN
            CALL q0_corr_project_grid_to_RI(bs_env, X_freq(:, :, i_w), ZX_rep)
         ELSE
            ZX_rep(:, :) = ZX_freq(:, :, i_w)
         END IF
         CALL q0_corr_fm_times_rep('T', qc%fm_F_density, ZX_rep, E_rep(:, 1:3))
         ! wire: fourth right-hand side y = G_externᵀ p
         IF (qc%geometry == q0_corr_wire) E_rep(:, 4) = y_rep(:, 1)

         ! x = B⁻¹ E, B = 1 + F_dᵀ χ F_d, by conjugate gradients
         CALL q0_corr_body_cg(qc%fm_F_density, fm_chi, E_rep, x_rep)

         ! S_αβ = Y_αβ − Σ_P E_Pα x_Pβ
         DO j_dir = 1, 3
            DO i_dir = 1, 3
               qc%S_head(i_dir, j_dir, i_w) = qc%S_head(i_dir, j_dir, i_w) - &
                                              DOT_PRODUCT(E_rep(:, i_dir), x_rep(:, j_dir))
            END DO
         END DO

         ! T_Pα(iω) = [G_extern x]_Pα, the wing vector in the RI projection representation.
         CALL q0_corr_fm_times_rep('N', qc%fm_G_extern, x_rep(:, 1:3), qc%T_RI(:, :, i_w))

         IF (qc%geometry == q0_corr_wire) THEN
            ! π̃ = L [V(0) p − G_extern (y − B⁻¹ y)] = L W_0 p
            r_rep(:, 1) = y_rep(:, 1) - x_rep(:, 4)
            CALL q0_corr_fm_times_rep('N', qc%fm_G_extern, r_rep, G_r)
            qc%pi_hat(:, i_w) = qc%measure*(V0_p(:, 1) - G_r(:, 1))
            ! C_eff = pᵀ π̃,  π̂ = π̃ − C_eff c with the charges c = |c| ĉ (pᵀ π̂ = 0 as cᵀ p = 1)
            qc%C_eff(i_w) = DOT_PRODUCT(qc%profile, qc%pi_hat(:, i_w))
            qc%pi_hat(:, i_w) = qc%pi_hat(:, i_w) - qc%C_eff(i_w)*qc%charge_norm*qc%charge(:)
         END IF
      END DO

      DEALLOCATE (E_rep, x_rep, ZX_rep)
      IF (qc%geometry == q0_corr_wire) DEALLOCATE (p_rep, y_rep, V0_p, r_rep, G_r)

      CALL timestop(handle)

   END SUBROUTINE q0_corr_response_fm

! **************************************************************************************************
!> \brief x = B⁻¹ E for the dielectric body B = 1 + F_dᵀ χ F_d without forming B: conjugate
!>        gradients on the columns of E in lockstep with B p = p + F_dᵀ (χ (F_d p)), until
!>        |r_j| ≤ 1e-12 |E_j| for every column. Aborts after 300 iterations or if p·Bp ≤ 0.
!> \param fm_F F_d, n_RI x n_RI distributed
!> \param fm_chi χ(iω), n_RI x n_RI distributed
!> \param E right-hand sides, n_RI x n_k replicated
!> \param x solutions, n_RI x n_k replicated
! **************************************************************************************************
   SUBROUTINE q0_corr_body_cg(fm_F, fm_chi, E, x)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_F, fm_chi
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: E
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: x

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'q0_corr_body_cg'
      INTEGER, PARAMETER                                 :: max_iter = 300
      REAL(KIND=dp), PARAMETER                           :: tol = 1.0E-12_dp

      CHARACTER(LEN=2*default_string_length)             :: msg
      INTEGER                                            :: handle, iter, j, n_k
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: active
      REAL(KIND=dp)                                      :: alpha, beta, pq, rr_new
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: rr, rr0
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: p, q, r, y1, y2

      CALL timeset(routineN, handle)

      n_k = SIZE(E, 2)
      ALLOCATE (p(SIZE(E, 1), n_k), q(SIZE(E, 1), n_k), r(SIZE(E, 1), n_k), &
                y1(SIZE(E, 1), n_k), y2(SIZE(E, 1), n_k), rr(n_k), rr0(n_k), active(n_k))
      x(:, :) = 0.0_dp
      r(:, :) = E(:, :)
      p(:, :) = E(:, :)
      rr(:) = SUM(r**2, DIM=1)
      rr0(:) = rr(:)
      active(:) = rr0(:) > 0.0_dp

      iter = 0
      DO WHILE (ANY(active))
         iter = iter + 1
         IF (iter > max_iter) THEN
            WRITE (msg, '(A,I0,A,ES10.2)') 'Gamma-point correction: CG for the dielectric body did '// &
               'not converge in ', max_iter, ' iterations; largest relative residual ', &
               MAXVAL(SQRT(rr/MAX(rr0, TINY(1.0_dp))), MASK=active)
            CPABORT(TRIM(msg))
         END IF
         ! q = B p = p + F_dᵀ (χ (F_d p))
         CALL q0_corr_fm_times_rep('N', fm_F, p, y1)
         CALL q0_corr_fm_times_rep('N', fm_chi, y1, y2)
         CALL q0_corr_fm_times_rep('T', fm_F, y2, q)
         q(:, :) = q(:, :) + p(:, :)
         DO j = 1, n_k
            IF (.NOT. active(j)) CYCLE
            pq = SUM(p(:, j)*q(:, j))
            IF (pq <= 0.0_dp) THEN
               CALL cp_abort(__LOCATION__, 'Gamma-point correction: '// &
                             'dielectric body not positive definite')
            END IF
            alpha = rr(j)/pq
            x(:, j) = x(:, j) + alpha*p(:, j)
            r(:, j) = r(:, j) - alpha*q(:, j)
            rr_new = SUM(r(:, j)**2)
            IF (rr_new <= tol*tol*rr0(j)) THEN
               active(j) = .FALSE.
            ELSE
               beta = rr_new/rr(j)
               p(:, j) = r(:, j) + beta*p(:, j)
            END IF
            rr(j) = rr_new
         END DO
      END DO

      DEALLOCATE (p, q, r, y1, y2, rr, rr0, active)
      CALL timestop(handle)

   END SUBROUTINE q0_corr_body_cg

! **************************************************************************************************
!> \brief Adds one spin channel to the head tensor Y_αβ(iτ) and the wing grid vectors X_ℓα(iτ)
!>        (A = qc%measure, e_i = e^(−|ε_i−ε_F|τ), e_a = e^(−|ε_a−ε_F|τ), so e^(−Δ_ia τ) = e_i e_a):
!>
!>          Y_αβ(iτ) = (2/n_spin/A) Σ_ia µ^α_ia µ^β_ia e_i e_a
!>          X_ℓα(iτ) = (2/n_spin/√A) Σ_ia ψ_i(r_ℓ) ψ_a(r_ℓ) µ^α_ia e_i e_a
!>                   = (2/n_spin/√A) Σ_i A_ℓi B^α_ℓi ,
!>          A = Φ C_occ ,   B^α = Φ (C_vir D^αᵀ) ,   D^α = diag(e_i) µ^α diag(e_a) .
!>
!>        X is partial over the grid rows of this rank; the caller sums it over the ranks. Without
!>        X_time only Y is accumulated and the grid is not used.
!> \param bs_env band-structure environment, for eigenvalues, ε_F, MO coefficients, τ grid,
!>        Φ = mat_phi_mu_l and the measure A
!> \param i_spin spin channel
!> \param n_dir number of Cartesian directions in fm_mu
!> \param dir_active directions α of X (q0_corr_active_dirs); X_ℓα stays zero for the others
!> \param fm_mu µ^α_ia, fm_mu(α, spin) distributed n_occ x n_vir (q0_corr_transition_dipoles)
!> \param spin_factor 2/n_spin
!> \param Y_time accumulated head tensor, Y(α,β,iτ)
!> \param X_time accumulated wing grid vectors, X(ℓ,α,iτ), partial over grid rows (optional)
! **************************************************************************************************
   SUBROUTINE q0_corr_accumulate_response(bs_env, i_spin, n_dir, dir_active, fm_mu, &
                                          spin_factor, Y_time, X_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin, n_dir
      LOGICAL, DIMENSION(3), INTENT(IN)                  :: dir_active
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: fm_mu
      REAL(KIND=dp), INTENT(IN)                          :: spin_factor
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT)   :: Y_time
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: X_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_accumulate_response'

      INTEGER                                            :: handle, i_a, i_col, i_dir, i_i, i_row, &
                                                            i_t, j_dir, n_ao, n_grid, n_mo, n_occ, &
                                                            n_vir, ncol_ab, ncol_local, nrow_ab, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, col_indices_ab, &
                                                            row_indices, row_indices_ab
      REAL(KIND=dp)                                      :: prefactor, tau, weight
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: exp_occ, exp_vir, x_partial
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: Y_loc
      TYPE(cp_fm_struct_type), POINTER                   :: struct_ao_occ, struct_grid_occ
      TYPE(cp_fm_type)                                   :: fm_A, fm_B, fm_D, fm_Q

      CALL timeset(routineN, handle)

      ! MO range: occupied 1..n_occ, empty n_occ+1..n_mo (retained MOs, all n_ao if no window).
      n_ao = bs_env%n_ao
      n_occ = bs_env%n_occ(i_spin)
      n_mo = bs_env%n_mo_retained
      IF (n_mo <= 0) n_mo = n_ao
      n_vir = n_mo - n_occ
      CPASSERT(n_occ > 0 .AND. n_vir > 0)

      ! Local (i, a) elements of µ^α (layout of fm_mu).
      CALL cp_fm_get_info(fm_mu(1, i_spin), nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)

      IF (PRESENT(X_time)) THEN
         n_grid = bs_env%ri_rs%n_grid_points
         ! Work: A, B (n_grid x n_occ), Q (n_AO x n_occ), D (n_occ x n_vir, layout of fm_mu).
         NULLIFY (struct_grid_occ, struct_ao_occ)
         CALL cp_fm_struct_create(struct_grid_occ, &
                                  template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                                  nrow_global=n_grid, ncol_global=n_occ)
         CALL cp_fm_struct_create(struct_ao_occ, &
                                  template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                                  ncol_global=n_occ)
         CALL cp_fm_create(fm_A, struct_grid_occ)
         CALL cp_fm_create(fm_B, struct_grid_occ)
         CALL cp_fm_create(fm_Q, struct_ao_occ)
         CALL cp_fm_create(fm_D, fm_mu(1, i_spin)%matrix_struct)
         CALL cp_fm_struct_release(struct_grid_occ)
         CALL cp_fm_struct_release(struct_ao_occ)
         CALL cp_fm_get_info(fm_A, nrow_local=nrow_ab, ncol_local=ncol_ab, &
                             row_indices=row_indices_ab, col_indices=col_indices_ab)

         ! A = Φ C_occ, the occupied orbitals on the grid (C_occ copied into fm_Q)
         CALL cp_fm_to_fm_submat(bs_env%fm_mo_coeff_Gamma(i_spin), fm_Q, n_ao, n_occ, 1, 1, 1, 1)
         CALL cp_dbcsr_sm_fm_multiply(bs_env%ri_rs%mat_phi_mu_l, fm_Q, fm_A, ncol=n_occ)
         ALLOCATE (x_partial(n_grid))
      END IF

      ! prefactor = (2/n_spin)/√A of X
      ALLOCATE (exp_occ(n_occ), exp_vir(n_vir), Y_loc(3, 3, SIZE(Y_time, 3)))
      Y_loc(:, :, :) = 0.0_dp
      prefactor = spin_factor/SQRT(bs_env%q0_corr%measure)

      DO i_t = 1, bs_env%num_time_freq_points
         ! τ_k of the minimax grid (Hartree⁻¹).
         tau = bs_env%time_frequency_grid%imaginary_time(i_t)
         ! e_i e_a = e^(−Δ_ia τ)
         CALL q0_corr_mo_exponentials(bs_env, i_spin, tau, exp_occ, exp_vir)

         ! Y_αβ(iτ) += (2/n_spin/A) Σ_ia µ^α_ia µ^β_ia e^(−Δ_ia τ) on the local elements
         DO i_col = 1, ncol_local
            i_a = col_indices(i_col)
            DO i_row = 1, nrow_local
               i_i = row_indices(i_row)
               weight = spin_factor*exp_occ(i_i)*exp_vir(i_a)/bs_env%q0_corr%measure
               DO j_dir = 1, n_dir
                  DO i_dir = 1, n_dir
                     Y_loc(i_dir, j_dir, i_t) = Y_loc(i_dir, j_dir, i_t) + &
                                                weight*fm_mu(i_dir, i_spin)%local_data(i_row, i_col)* &
                                                fm_mu(j_dir, i_spin)%local_data(i_row, i_col)
                  END DO
               END DO
            END DO
         END DO

         IF (.NOT. PRESENT(X_time)) CYCLE
         DO i_dir = 1, n_dir
            ! µ^α = 0 for an inactive α: X_ℓα stays zero
            IF (.NOT. dir_active(i_dir)) CYCLE
            ! Q = C_vir D^αᵀ (n_AO x n_occ), D^α_ia = e_i µ^α_ia e_a
            CALL q0_corr_vir_dipole_product(bs_env, i_spin, fm_mu(i_dir, i_spin), exp_occ, &
                                            exp_vir, fm_D, fm_Q)
            ! B = Φ Q
            CALL cp_dbcsr_sm_fm_multiply(bs_env%ri_rs%mat_phi_mu_l, fm_Q, fm_B, ncol=n_occ)
            ! X_ℓα += (2/n_spin/√A) Σ_i A_ℓi B^α_ℓi on this rank's elements
            x_partial(:) = 0.0_dp
            DO i_row = 1, nrow_ab
               x_partial(row_indices_ab(i_row)) = DOT_PRODUCT(fm_A%local_data(i_row, 1:ncol_ab), &
                                                              fm_B%local_data(i_row, 1:ncol_ab))
            END DO
            X_time(:, i_dir, i_t) = X_time(:, i_dir, i_t) + prefactor*x_partial
         END DO
      END DO

      ! Complete Y over the (i, a) elements held by the other ranks.
      CALL fm_mu(1, i_spin)%matrix_struct%para_env%sum(Y_loc)
      Y_time(:, :, :) = Y_time + Y_loc

      DEALLOCATE (exp_occ, exp_vir, Y_loc)
      IF (PRESENT(X_time)) THEN
         DEALLOCATE (x_partial)
         CALL cp_fm_release(fm_A)
         CALL cp_fm_release(fm_B)
         CALL cp_fm_release(fm_Q)
         CALL cp_fm_release(fm_D)
      END IF

      CALL timestop(handle)

   END SUBROUTINE q0_corr_accumulate_response

! **************************************************************************************************
!> \brief Wire: adds one spin channel of the static electron-hole density of the response on the
!>        RI-RS grid (the grid twin of (P|ρ_eh)_m),
!>
!>          y_ia = 2 (µ_ia)²/(ε_a − ε_i) ,   y_n = Σ_a y_na (n occupied) or Σ_i y_in (n empty) ,
!>          ρ_eh(r_ℓ) += Σ_n y_n ψ_n(r_ℓ)² ,   ψ_n(r_ℓ) = Σ_µ Φ_ℓµ C_µn ,   n = 1 .. n_mo .
!>
!>        The MO columns are swept in batches of at most n_occ, A = Φ C_batch diag(√y_batch), so no
!>        n_grid x n_mo matrix is formed. ρ_eh is partial over the grid rows of this rank; the caller
!>        sums it over the ranks.
!> \param bs_env band-structure environment, for eigenvalues, MO coefficients and Φ = mat_phi_mu_l
!> \param i_spin spin channel
!> \param fm_mu_wire µ_ia along the wire axis, n_occ x n_vir (layout of q0_corr_transition_dipoles)
!> \param rho_eh ρ_eh(r_ℓ), n_grid, accumulated, partial over grid rows
! **************************************************************************************************
   SUBROUTINE q0_corr_eh_density_grid(bs_env, i_spin, fm_mu_wire, rho_eh)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mu_wire
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: rho_eh

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_eh_density_grid'

      INTEGER                                            :: handle, i_col, i_row, n_ao, n_batch, &
                                                            n_first, n_grid, n_mo, n_occ, ncol_ab, &
                                                            nrow_ab
      INTEGER, DIMENSION(:), POINTER                     :: col_indices_ab, row_indices_ab
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: sqrt_y, y_mo
      TYPE(cp_fm_struct_type), POINTER                   :: struct_ao_occ, struct_grid_occ
      TYPE(cp_fm_type)                                   :: fm_A, fm_Q

      CALL timeset(routineN, handle)

      ! MO range as in q0_corr_accumulate_response: occupied 1..n_occ, empty n_occ+1..n_mo.
      n_ao = bs_env%n_ao
      n_occ = bs_env%n_occ(i_spin)
      n_mo = bs_env%n_mo_retained
      IF (n_mo <= 0) n_mo = n_ao
      n_grid = bs_env%ri_rs%n_grid_points
      CPASSERT(SIZE(rho_eh) == n_grid)
      CPASSERT(n_occ > 0 .AND. n_mo > n_occ)

      ! y_i = Σ_a y_ia, y_a = Σ_i y_ia (y_mo(n_occ + a))
      ALLOCATE (y_mo(n_mo))
      CALL q0_corr_eh_weights(bs_env, i_spin, fm_mu_wire, y_mo)

      ! Work: Q (n_AO x n_occ) and A (n_grid x n_occ), the layouts of q0_corr_accumulate_response
      NULLIFY (struct_grid_occ, struct_ao_occ)
      CALL cp_fm_struct_create(struct_grid_occ, &
                               template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                               nrow_global=n_grid, ncol_global=n_occ)
      CALL cp_fm_struct_create(struct_ao_occ, &
                               template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                               ncol_global=n_occ)
      CALL cp_fm_create(fm_A, struct_grid_occ)
      CALL cp_fm_create(fm_Q, struct_ao_occ)
      CALL cp_fm_struct_release(struct_grid_occ)
      CALL cp_fm_struct_release(struct_ao_occ)
      CALL cp_fm_get_info(fm_A, nrow_local=nrow_ab, ncol_local=ncol_ab, &
                          row_indices=row_indices_ab, col_indices=col_indices_ab)

      ALLOCATE (sqrt_y(n_occ))
      DO n_first = 1, n_mo, n_occ
         n_batch = MIN(n_occ, n_mo - n_first + 1)
         ! Q = C(:, n_first : n_first + n_batch − 1) diag(√y), zero beyond the batch width
         CALL cp_fm_to_fm_submat(bs_env%fm_mo_coeff_Gamma(i_spin), fm_Q, n_ao, n_batch, &
                                 1, n_first, 1, 1)
         sqrt_y(:) = 0.0_dp
         sqrt_y(1:n_batch) = SQRT(y_mo(n_first:n_first + n_batch - 1))
         CALL cp_fm_column_scale(fm_Q, sqrt_y)
         ! A = Φ Q, A_ℓn = √y_n ψ_n(r_ℓ)
         CALL cp_dbcsr_sm_fm_multiply(bs_env%ri_rs%mat_phi_mu_l, fm_Q, fm_A, ncol=n_batch)
         ! ρ_eh(r_ℓ) += Σ_n A_ℓn² on this rank's elements of the batch columns
         DO i_col = 1, ncol_ab
            IF (col_indices_ab(i_col) > n_batch) CYCLE
            DO i_row = 1, nrow_ab
               rho_eh(row_indices_ab(i_row)) = rho_eh(row_indices_ab(i_row)) + &
                                               fm_A%local_data(i_row, i_col)**2
            END DO
         END DO
      END DO

      DEALLOCATE (sqrt_y, y_mo)
      CALL cp_fm_release(fm_A)
      CALL cp_fm_release(fm_Q)

      CALL timestop(handle)

   END SUBROUTINE q0_corr_eh_density_grid

! **************************************************************************************************
!> \brief (Zᵀ X)_Qα = Σ_ℓ Z_ℓQ X_ℓα for a three-column grid quantity X, from the local blocks of
!>        the sparse Z and one sum over the ranks.
!> \param bs_env band-structure environment, for mat_Z_lP and the communicator
!> \param X_grid X_ℓα, replicated over grid rows
!> \param X_RI result, n_RI x 3, replicated
! **************************************************************************************************
   SUBROUTINE q0_corr_project_grid_to_RI(bs_env, X_grid, X_RI)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: X_grid
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: X_RI

      INTEGER                                            :: col, col_end, col_start, row, row_end, &
                                                            row_start
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      X_RI(:, :) = 0.0_dp

      ! X_RI(Q, α) += Σ_{ℓ∈block} Z_ℓQ X_ℓα for each local block of Z
      CALL dbcsr_iterator_start(iter, bs_env%ri_rs%mat_Z_lP)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block, &
                                        row_offset=row_start, col_offset=col_start)
         row_end = row_start + SIZE(block, 1) - 1
         col_end = col_start + SIZE(block, 2) - 1
         X_RI(col_start:col_end, :) = X_RI(col_start:col_end, :) + &
                                      MATMUL(TRANSPOSE(block), X_grid(row_start:row_end, :))
      END DO
      CALL dbcsr_iterator_stop(iter)

      ! Each rank summed only its blocks of Z; complete the ℓ sum across ranks.
      CALL bs_env%para_env%sum(X_RI)

   END SUBROUTINE q0_corr_project_grid_to_RI

! **************************************************************************************************
!> \brief Bulk cell: head, head-dipole and wing corrections of the Γ-point as orbital-diagonal
!>        shifts ΔΣ^c_n(±i|τ|) (dynamic) or ΔΣ^c_n(iω = 0) (static COHSEX, qc%static), from the
!>        orbital-pair kernel at the correction frequencies ω_k of q0_corr_init
!>
!>          Ŵ_nm(iω) = w(iω) δ_nm + Σ_αβ B_αβ(iω) d_nm,α d_nm,β − 2√Ω Σ_αβ A_αβ(iω) V_nm,α(iω) d_nm,β
!>                   + Ω Σ_αβ A_αβ(iω) V_nm,α(iω) V_nm,β(iω),
!>
!>        with w, A and B of q0_corr_direction_coefficients (the B term only without TAIL_3D),
!>        the dipoles d_nm = ⟨n|[H,r]|m⟩/(ε_n − ε_m) (zero in degenerate manifolds, clipped to
!>        |d_nm| ≤ 1/q_max) and the wing potential V_nm,α = Σ_ℓ ψ_n(r_ℓ) ψ_m(r_ℓ) w̃_ℓα, w̃ = Z M⁺_c T.
!>        Dynamic, with Ŵ(iτ_t) = Σ_k w2t_tk Ŵ(iω_k) (cosine transform of the minimax grid),
!>
!>          ΔΣ^c_n(−i|τ|) = −Σ_{m occ} e^{−|τ|(ε_F − ε_m)} Ŵ_nm(iτ),
!>          ΔΣ^c_n(+i|τ|) = +Σ_{m vir} e^{−|τ|(ε_m − ε_F)} Ŵ_nm(iτ).
!>
!>        Without the RI-RS grid, V_nm,α = [Cᵀ Ω^α C]_nm with the AO matrix of the caller,
!>
!>          Ω^α_µν(iω) = Σ_Q (µν|Q)_m [M⁺_c T(iω)]_Qα .
!>
!>        Static COHSEX (single frequency ω = 0; τ → 0 limit of both branches):
!>
!>          ΔΣ^c_n(iω = 0) = ½ Σ_m sgn(ε_m − ε_F) Ŵ_nm(iω = 0) .
!> \param bs_env band-structure environment: head potential w, tensors A and B, T_RI, q_max,
!>        MOs, levels and (without mat_wing_ao) the grid maps Φ = mat_phi_mu_l, Z = mat_Z_lP
!> \param dSigma ΔΣ^c_n(±i|τ_j|), (n_mo, n_t, sector 1 = + / 2 = −, n_spin); allocated here;
!>        dynamic mode only
!> \param mat_wing_ao Ω^α_µν(iω_k), (3, qc%n_w), AO x AO, any DBCSR symmetry; replaces the grid
!>        route
!> \param dSigma_static ΔΣ^c_n(iω = 0), (n_mo, n_spin); allocated here; static mode only
! **************************************************************************************************
   SUBROUTINE q0_corr_sigma_shifts(bs_env, dSigma, mat_wing_ao, dSigma_static)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :), INTENT(OUT), OPTIONAL    :: dSigma
      TYPE(dbcsr_p_type), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: mat_wing_ao
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT), OPTIONAL                           :: dSigma_static

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_sigma_shifts'
      REAL(KIND=dp), PARAMETER                           :: eps_degenerate = 1.0E-5_dp

      INTEGER                                            :: handle, i_col, i_dir, i_row, i_sector, &
                                                            i_spin, i_t, i_w, j_dir, m, n, n_ao, &
                                                            n_grid, n_mo, n_occ, n_out, n_RI, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: d_max, d_norm, delta, sign_m, sqrt_V, &
                                                            start_time, tau, tau_E, w_hat
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: g_branch, y_loc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: u_RI, w_grid
      REAL(KIND=dp), DIMENSION(3)                        :: d_nm, v_nm
      TYPE(cp_fm_struct_type), POINTER                   :: struct_mo_mo
      TYPE(cp_fm_type)                                   :: fm_ao_ao, fm_ao_mo, fm_What
      TYPE(cp_fm_type), DIMENSION(3)                     :: fm_d, fm_V
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: moments
      TYPE(dbcsr_type)                                   :: mat_Omega, mat_phi_scaled
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)
      start_time = m_walltime()

      qc => bs_env%q0_corr
      CPASSERT(qc%ready .AND. qc%geometry == q0_corr_bulk)
      CPASSERT(ALLOCATED(qc%head_pot_freq))
      CPASSERT(ALLOCATED(qc%T_RI) .AND. ALLOCATED(qc%A_wing))
      ! dynamic: ΔΣ^c(±i|τ|) only; static: ΔΣ^c(iω = 0) only
      CPASSERT(PRESENT(dSigma) .NEQV. qc%static)
      CPASSERT(PRESENT(dSigma_static) .EQV. qc%static)
      n_ao = bs_env%n_ao
      n_RI = bs_env%n_RI
      ! outputs of the frequency set: the τ points (dynamic) or ω = 0 (static)
      n_out = SIZE(qc%w2t, 1)
      n_mo = bs_env%n_mo_retained
      IF (n_mo <= 0) n_mo = n_ao
      n_grid = 0
      IF (PRESENT(mat_wing_ao)) THEN
         CPASSERT(SIZE(mat_wing_ao, 1) == 3)
         CPASSERT(SIZE(mat_wing_ao, 2) == qc%n_w)
      ELSE
         n_grid = bs_env%ri_rs%n_grid_points
      END IF
      ! √Ω of the prefactor 2√Ω of the wing-dipole term (Ω = qc%measure)
      sqrt_V = SQRT(qc%measure)

      ! Work matrices: n_MO x n_MO for d, V and Ŵ; n_AO x n_AO and n_AO x n_MO intermediates
      NULLIFY (struct_mo_mo)
      CALL cp_fm_struct_create(struct_mo_mo, &
                               context=bs_env%fm_mo_coeff_Gamma(1)%matrix_struct%context, &
                               para_env=bs_env%fm_mo_coeff_Gamma(1)%matrix_struct%para_env, &
                               nrow_global=n_mo, ncol_global=n_mo)
      DO i_dir = 1, 3
         CALL cp_fm_create(fm_d(i_dir), struct_mo_mo)
         CALL cp_fm_create(fm_V(i_dir), struct_mo_mo)
      END DO
      CALL cp_fm_create(fm_What, struct_mo_mo)
      CALL cp_fm_create(fm_ao_ao, bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_fm_create(fm_ao_mo, bs_env%fm_mo_coeff_Gamma(1)%matrix_struct)
      CALL cp_fm_get_info(fm_What, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      ALLOCATE (g_branch(n_mo), y_loc(n_mo))
      IF (PRESENT(dSigma)) ALLOCATE (dSigma(n_mo, n_out, 2, bs_env%n_spin))
      IF (PRESENT(dSigma_static)) THEN
         ALLOCATE (dSigma_static(n_mo, bs_env%n_spin))
         dSigma_static(:, :) = 0.0_dp
      END IF

      IF (.NOT. PRESENT(mat_wing_ao)) THEN
         ALLOCATE (u_RI(n_RI, 3), w_grid(n_grid, 3))
         ! Scratch and result matrices of Φᵀ diag(w̃_α) Φ
         CALL dbcsr_create(mat_phi_scaled, template=bs_env%ri_rs%mat_phi_mu_l)
         CALL dbcsr_create(mat_Omega, template=bs_env%mat_ao_ao%matrix)
      END IF

      ! [H, r^α] in the AO basis, shared by the spins (built once in create_and_init_bs_env_for_gw,
      ! before the SCF environment is released).
      moments => bs_env%q0_corr%mat_commutator
      CPASSERT(ASSOCIATED(moments))

      ! d_nm needs the Kohn-Sham eigenvalues of the H in the commutator: copy them on the first call,
      ! before evGW0 replaces eigenval_scf_Gamma by QP energies (g_m(τ) uses the current ones)
      IF (.NOT. ALLOCATED(qc%eigenval_dipole)) THEN
         ALLOCATE (qc%eigenval_dipole, SOURCE=bs_env%eigenval_scf_Gamma)
      END IF

      DO i_spin = 1, bs_env%n_spin
         n_occ = bs_env%n_occ(i_spin)

         ! ---------------------------------------------------------------------------------
         ! 1. Dipoles d_nm = ⟨n|[H,r^α]|m⟩/(ε_n − ε_m) of the retained MOs, clipped to |d_nm| ≤ 1/q_max
         ! ---------------------------------------------------------------------------------
         DO i_dir = 1, 3
            CALL cp_fm_set_all(fm_ao_ao, 0.0_dp)
            CALL copy_dbcsr_to_fm(moments(i_dir)%matrix, fm_ao_ao)
            CALL parallel_gemm('N', 'N', n_ao, n_mo, n_ao, 1.0_dp, fm_ao_ao, &
                               bs_env%fm_mo_coeff_Gamma(i_spin), 0.0_dp, fm_ao_mo)
            CALL parallel_gemm('T', 'N', n_mo, n_mo, n_ao, 1.0_dp, &
                               bs_env%fm_mo_coeff_Gamma(i_spin), fm_ao_mo, 0.0_dp, fm_d(i_dir))
            DO i_col = 1, ncol_local
               m = col_indices(i_col)
               DO i_row = 1, nrow_local
                  n = row_indices(i_row)
                  ! Kohn-Sham ε_n − ε_m (frozen at the first call); d_nm = 0 for degenerate pairs
                  delta = qc%eigenval_dipole(n, i_spin) - qc%eigenval_dipole(m, i_spin)
                  IF (ABS(delta) > eps_degenerate) THEN
                     fm_d(i_dir)%local_data(i_row, i_col) = fm_d(i_dir)%local_data(i_row, i_col)/delta
                  ELSE
                     fm_d(i_dir)%local_data(i_row, i_col) = 0.0_dp
                  END IF
               END DO
            END DO
         END DO
         ! Clip |d_nm| at d_max = 1/q_max along the direction of d_nm.
         d_max = 1.0_dp/qc%q_max
         DO i_col = 1, ncol_local
            DO i_row = 1, nrow_local
               d_norm = SQRT(fm_d(1)%local_data(i_row, i_col)**2 + fm_d(2)%local_data(i_row, i_col)**2 + &
                             fm_d(3)%local_data(i_row, i_col)**2)
               IF (d_norm > d_max) THEN
                  DO i_dir = 1, 3
                     fm_d(i_dir)%local_data(i_row, i_col) = fm_d(i_dir)%local_data(i_row, i_col)*d_max/d_norm
                  END DO
               END IF
            END DO
         END DO

         IF (PRESENT(dSigma)) dSigma(:, :, :, i_spin) = 0.0_dp
         DO i_w = 1, qc%n_w
            ! ------------------------------------------------------------------------------
            ! 2. Wing potential on the grid, w̃_ℓα = Σ_Q Z_ℓQ [M⁺_c T(iω)]_Qα, and its orbital
            !    matrix V_nm,α = Σ_ℓ ψ_n(r_ℓ) ψ_m(r_ℓ) w̃_ℓα = [Cᵀ (Φᵀ diag(w̃_α) Φ) C]_nm.
            ! ------------------------------------------------------------------------------
            ! u = M⁺_c T(iω), replicated n_RI x 3
            IF (.NOT. PRESENT(mat_wing_ao)) THEN
               CALL q0_corr_minv_c_rep(bs_env, qc%T_RI(:, :, i_w), u_RI)
               CALL q0_corr_project_RI_to_grid(bs_env, u_RI, w_grid)
            END IF
            DO i_dir = 1, 3
               CALL cp_fm_set_all(fm_ao_ao, 0.0_dp)
               IF (PRESENT(mat_wing_ao)) THEN
                  ! Ω^α_µν = Σ_Q (µν|Q)_m u_Qα from the caller
                  CALL copy_dbcsr_to_fm(mat_wing_ao(i_dir, i_w)%matrix, fm_ao_ao)
               ELSE
                  CALL dbcsr_copy(mat_phi_scaled, bs_env%ri_rs%mat_phi_mu_l)
                  CALL dbcsr_scale_by_vector(mat_phi_scaled, w_grid(:, i_dir), side='left')
                  CALL dbcsr_multiply('T', 'N', 1.0_dp, mat_phi_scaled, bs_env%ri_rs%mat_phi_mu_l, &
                                      0.0_dp, mat_Omega, filter_eps=bs_env%eps_filter)
                  CALL copy_dbcsr_to_fm(mat_Omega, fm_ao_ao)
               END IF
               CALL parallel_gemm('N', 'N', n_ao, n_mo, n_ao, 1.0_dp, fm_ao_ao, &
                                  bs_env%fm_mo_coeff_Gamma(i_spin), 0.0_dp, fm_ao_mo)
               CALL parallel_gemm('T', 'N', n_mo, n_mo, n_ao, 1.0_dp, &
                                  bs_env%fm_mo_coeff_Gamma(i_spin), fm_ao_mo, 0.0_dp, fm_V(i_dir))
            END DO

            ! ------------------------------------------------------------------------------
            ! 3. Ŵ_nm(iω) on the local elements.
            ! ------------------------------------------------------------------------------
            DO i_col = 1, ncol_local
               m = col_indices(i_col)
               DO i_row = 1, nrow_local
                  n = row_indices(i_row)
                  DO i_dir = 1, 3
                     d_nm(i_dir) = fm_d(i_dir)%local_data(i_row, i_col)
                     v_nm(i_dir) = fm_V(i_dir)%local_data(i_row, i_col)
                  END DO
                  w_hat = 0.0_dp
                  DO j_dir = 1, 3
                     DO i_dir = 1, 3
                        ! B:dd − 2√Ω A:Vd + Ω A:VV (the body screens the pair dipole, d → d − √Ω V);
                        ! with TAIL_3D, B:dd is part of the sphere-tail term in W
                        IF (.NOT. qc%tail_3d) THEN
                           w_hat = w_hat + qc%B_hd(i_dir, j_dir, i_w)*d_nm(i_dir)*d_nm(j_dir)
                        END IF
                        w_hat = w_hat - &
                                2.0_dp*sqrt_V*qc%A_wing(i_dir, j_dir, i_w)*v_nm(i_dir)*d_nm(j_dir) + &
                                qc%measure*qc%A_wing(i_dir, j_dir, i_w)*v_nm(i_dir)*v_nm(j_dir)
                     END DO
                  END DO
                  IF (n == m) w_hat = w_hat + qc%head_pot_freq(i_w)
                  fm_What%local_data(i_row, i_col) = w_hat
               END DO
            END DO

            ! ------------------------------------------------------------------------------
            ! 4. Static COHSEX (single frequency ω = 0), g_m = 1 in both branches:
            !      ΔΣ_n(iω=0) = ½ Σ_m sgn(ε_m − ε_F) Ŵ_nm(iω=0)
            ! ------------------------------------------------------------------------------
            IF (qc%static) THEN
               y_loc(:) = 0.0_dp
               DO i_col = 1, ncol_local
                  m = col_indices(i_col)
                  sign_m = MERGE(1.0_dp, -1.0_dp, m > n_occ)
                  DO i_row = 1, nrow_local
                     n = row_indices(i_row)
                     y_loc(n) = y_loc(n) + sign_m*fm_What%local_data(i_row, i_col)
                  END DO
               END DO
               CALL bs_env%para_env%sum(y_loc)
               dSigma_static(:, i_spin) = dSigma_static(:, i_spin) + 0.5_dp*y_loc(:)
               CYCLE
            END IF

            ! ------------------------------------------------------------------------------
            ! 5. Dynamic: branch sums per time point, with g_m(τ) = e^{−|τ(ε_m − ε_F)|}:
            !      ΔΣ_n(+i|τ_t|) += w2t_tw Σ_{m vir} g_m Ŵ_nm(iω_w)   (sector 1)
            !      ΔΣ_n(−i|τ_t|) −= w2t_tw Σ_{m occ} g_m Ŵ_nm(iω_w)   (sector 2)
            ! ------------------------------------------------------------------------------
            DO i_t = 1, n_out
               tau = bs_env%time_frequency_grid%imaginary_time(i_t)
               DO i_sector = 1, 2
                  DO m = 1, n_mo
                     g_branch(m) = 0.0_dp
                     IF ((i_sector == 1 .AND. m > n_occ) .OR. (i_sector == 2 .AND. m <= n_occ)) THEN
                        tau_E = ABS(tau*(bs_env%eigenval_scf_Gamma(m, i_spin) - bs_env%e_fermi(i_spin)))
                        IF (tau_E < stabilize_exp) g_branch(m) = EXP(-tau_E)
                     END IF
                  END DO
                  y_loc(:) = 0.0_dp
                  DO i_col = 1, ncol_local
                     m = col_indices(i_col)
                     IF (g_branch(m) == 0.0_dp) CYCLE
                     DO i_row = 1, nrow_local
                        n = row_indices(i_row)
                        y_loc(n) = y_loc(n) + fm_What%local_data(i_row, i_col)*g_branch(m)
                     END DO
                  END DO
                  CALL bs_env%para_env%sum(y_loc)
                  dSigma(:, i_t, i_sector, i_spin) = dSigma(:, i_t, i_sector, i_spin) + &
                                                     MERGE(1.0_dp, -1.0_dp, i_sector == 1)* &
                                                     qc%w2t(i_t, i_w)*y_loc(:)
               END DO
            END DO
         END DO ! i_w
      END DO ! i_spin

      IF (.NOT. PRESENT(mat_wing_ao)) THEN
         CALL dbcsr_release(mat_phi_scaled)
         CALL dbcsr_release(mat_Omega)
         DEALLOCATE (u_RI, w_grid)
      END IF
      DO i_dir = 1, 3
         CALL cp_fm_release(fm_d(i_dir))
         CALL cp_fm_release(fm_V(i_dir))
      END DO
      CALL cp_fm_release(fm_What)
      CALL cp_fm_release(fm_ao_ao)
      CALL cp_fm_release(fm_ao_mo)
      CALL cp_fm_struct_release(struct_mo_mo)
      DEALLOCATE (g_branch, y_loc)
      ! head_pot_*, A_wing, B_hd, T_RI and eigenval_dipole stay allocated for the next evGW0 iteration

      ! One timing line for the whole 3D correction (maps, response, tensors, tail, ΔΣ^c)
      qc%wall_time = qc%wall_time + m_walltime() - start_time
      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T59,A,F7.1,A)') &
         'Computed Γ-point correction of W (3D bulk),', 'Execution time', qc%wall_time, ' s'

      CALL timestop(handle)

   END SUBROUTINE q0_corr_sigma_shifts

! **************************************************************************************************
!> \brief w_ℓα = Σ_Q Z_ℓQ u_Qα for a three-column RI quantity (the transpose of
!>        q0_corr_project_grid_to_RI), by walking the local blocks of Z.
!> \param bs_env band-structure environment, for mat_Z_lP and the communicator
!> \param u_RI u_Qα, replicated, n_RI x 3
!> \param w_grid result, replicated over grid rows, n_grid x 3
! **************************************************************************************************
   SUBROUTINE q0_corr_project_RI_to_grid(bs_env, u_RI, w_grid)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: u_RI
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: w_grid

      INTEGER                                            :: col, col_start, n_col, n_row, row, &
                                                            row_start
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      w_grid(:, :) = 0.0_dp
      CALL dbcsr_iterator_start(iter, bs_env%ri_rs%mat_Z_lP)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block, &
                                        row_offset=row_start, col_offset=col_start)
         n_row = SIZE(block, 1)
         n_col = SIZE(block, 2)
         w_grid(row_start:row_start + n_row - 1, :) = w_grid(row_start:row_start + n_row - 1, :) + &
                                                      MATMUL(block, u_RI(col_start:col_start + n_col - 1, :))
      END DO
      CALL dbcsr_iterator_stop(iter)
      CALL bs_env%para_env%sum(w_grid)

   END SUBROUTINE q0_corr_project_RI_to_grid
END MODULE gw_ri_rs_Gamma_q0_corr
