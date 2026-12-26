!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief GW using the RI-RS approximation for large periodic cells at the Γ-point
!> \par History
!>      04.2026 created [Ritaj Tyagi]
! **************************************************************************************************
MODULE gw_ri_rs_Gamma
   USE cp_cfm_diag,                     ONLY: cp_cfm_geeig
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_release,&
                                              cp_cfm_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE gw_gamma_q0_corr_types,          ONLY: q0_corr_bulk
   USE gw_ri_rs_Gamma_q0_corr,          ONLY: q0_corr_sigma_shifts
   USE gw_ri_rs_chi_sigma_kernels,      ONLY: compute_Sigma_c,&
                                              compute_Sigma_x,&
                                              get_mat_chi_Gamma_tau,&
                                              sigma_mo_diag_at_k,&
                                              sigma_mo_diag_release,&
                                              sigma_mo_diag_type
   USE gw_ri_rs_evgw0,                  ONLY: init_evGW0,&
                                              print_evGW0_band_edges,&
                                              reset_and_clean_bs_env,&
                                              update_eigenvalues_G
   USE gw_ri_rs_setup,                  ONLY: gamma_only_q0_corr_setup,&
                                              gamma_only_restore_work_matrices,&
                                              gamma_only_setup
   USE gw_utils,                        ONLY: de_init_bs_env,&
                                              qp_energies_at_k
   USE gw_utils_compute_V_and_W,        ONLY: delete_unnecessary_files,&
                                              get_W_MIC
   USE gw_utils_nevanlinna,             ONLY: gw_qp_summary_type
   USE input_constants,                 ONLY: G0W0
   USE kinds,                           ONLY: dp
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE post_scf_bandstructure_utils,    ONLY: cfm_ikp_from_fm_Gamma,&
                                              get_all_VBM_CBM_bandgaps
   USE qs_environment_types,            ONLY: qs_environment_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_Gamma'

   PUBLIC :: gw_calc_ri_rs_Gamma

CONTAINS

! **************************************************************************************************
!> \brief G0W0 / evGW0 with the RI-RS approximation for large periodic cells at the Γ-point, with
!>        the Γ-point head-and-wing correction (1D wires, 2D slabs, 3D bulk); at the band/DOS k-points
!>          ϵ_nk^GW = ϵ_nk^DFT + Re Σ^c_nn(k, ϵ_nk^GW) + Σ^x_nn(k) − v^xc_nn(k).
!>        M⁺ is the smooth regularized inverse of the RI metric at the Γ-point.
!> \param qs_env QS environment (cell, basis sets, integrals, input)
!> \param bs_env band-structure environment containing the GW parameters, MOs and grids
! **************************************************************************************************

   SUBROUTINE gw_calc_ri_rs_Gamma(qs_env, bs_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gw_calc_ri_rs_Gamma'
      REAL(KIND=dp), PARAMETER                           :: eps_k = 1.0E-10_dp

      INTEGER                                            :: handle, i_kd, ikp, nkp
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_ao
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_Sigma_x_Gamma, fm_W_time
      TYPE(sigma_mo_diag_type)                           :: mo_diag

      CALL timeset(routineN, handle)

      ! The memory estimate and the MO cache must count the same band/DOS representatives.
      nkp = bs_env%nkp_bs_and_DOS
      ALLOCATE (mo_diag%i_kd_of_ikp(nkp), mo_diag%ikp_distinct(nkp))
      ASSOCIATE (xkp => bs_env%kpoints_DOS%xkp)
         DO ikp = 1, nkp
            DO i_kd = 1, mo_diag%n_kp_distinct
               IF (MAXVAL(ABS(xkp(:, ikp) - xkp(:, mo_diag%ikp_distinct(i_kd)))) < eps_k) EXIT
            END DO
            IF (i_kd > mo_diag%n_kp_distinct) THEN
               mo_diag%n_kp_distinct = i_kd
               mo_diag%ikp_distinct(i_kd) = ikp
            END IF
            mo_diag%i_kd_of_ikp(ikp) = i_kd
         END DO
      END ASSOCIATE

      ! ==============================================================================
      ! 1.-3. RI-RS grid r_l, AOs on the grid and fit coefficients Z_lP (periodic cell)
      !      ϕ_µ(r_l)  = Σ_R ϕ_µ(r_l − A_µ − R)                   (Γ-point Bloch sums)
      !      D_ll'     = [Σ_µ ϕ_µ(r_l) ϕ_µ(r_l')]²
      !      d_lP      = Σ_µν ϕ_µ(r_l) ϕ_ν(r_l) (µν|P)_m           (RI metric m)
      !      Σ_l' D_ll' Z_l'P = d_lP                               (Tikhonov-regularized)
      !      Z_lP -> Z_lP + m_l c_P,  c_P = ∫ φ_P(r) dr           (conserves the charge ∫ ϕ_µ(r) ϕ_ν(r) dr;
      !                                                            m_l: gw_ri_rs_gamma_charge_correction)
      !    and the Γ-point correction set-up (q0_corr_init), with the memory estimates
      ! ==============================================================================
      CALL gamma_only_setup(qs_env, bs_env, fm_struct_ao, mo_diag%n_kp_distinct)

      ! ==============================================================================
      ! 4. Polarizability matrix χ on the imaginary-time grid
      !      G^occ_µλ(i|τ|)  = Σ_n^occ C_µn e^(-|(ϵ_n-ϵ_F)τ|) C_λn
      !      G^vir_µλ(i|τ|)  = Σ_n^vir C_µn e^(-|(ϵ_n-ϵ_F)τ|) C_λn
      !      G^occ_ll'(i|τ|) = Σ_µν ϕ_µ(r_l) G^occ_µν ϕ_ν(r_l')  (G^vir analogous)
      !      χ_ll'(iτ)       = G^occ_ll'(i|τ|) ∘ G^vir_ll'(i|τ|) (element-wise)
      !      χ_PQ(iτ)        = Σ_ll' Z_lP χ_ll'(iτ) Z_l'Q
      ! ==============================================================================
      ! CUTOFF_RADIUS_RL_W > 0: only grid-block pairs with |c_b − c_b'|_mic ≤ r_c enter the
      ! point-wise products of χ, Σ^x and Σ^c (not the dense W_PQ(iτ)); otherwise all pairs.
      CALL get_mat_chi_Gamma_tau(bs_env, bs_env%mat_chi_Gamma_tau)

      ! ==============================================================================
      ! 5. Γ-point head-and-wing correction
      !      V(0)      = Ewald sum without its G = 0 term (1D/2D Ewald sum for wires/slabs)
      !      ĉ = c/|c|, c_P = ∫φ_P;  Π = 1 − ĉ ĉᵀ (1D, 2D), Π = 1 (3D);  V_b = Π V(0) Π
      !      F_density = M⁺_c Π V_b^(1/2),   G_extern = V(0) Π V_b^(-1/2)
      !      µ^α_ai    = ⟨a|[H,r^α]|i⟩/(ϵ_a − ϵ_i)          (velocity-gauge dipoles)
      !      Y_αβ(iτ)  = (2/A) Σ_ia µ^α_ai µ^β_ai e^(-(ϵ_a-ϵ_i)τ)
      !      X_lα(iτ)  = (2/√A) Σ_ia ψ_i(r_l) ψ_a(r_l) µ^α_ai e^(-(ϵ_a-ϵ_i)τ)
      !      B(iω)     = 1 + F_densityᵀ χ(Γ,iω) F_density,   E(iω) = F_densityᵀ Zᵀ X(iω)
      !      S_αβ(iω)  = Y_αβ − [Eᵀ B⁻¹ E]_αβ,               T_Pα(iω) = [G_extern B⁻¹ E]_Pα
      !      2D: K_h, K_w,α, K_h1, K_h2, K_w1 (R, iω), integrals over the Wigner-Seitz cell
      !          of the reciprocal supercell lattice, tabulated on in-plane displacements R
      !      3D: head constant w(iω), A_αβ(iω), B_αβ(iω), 1/ε0(iω) − 1 = −4πā/(1 + 4πā),
      !          ā = tr S/3;  tail operator K = V^tr − V^E − ξ c cᵀ
      !      1D: only α = i_wire; profile p = M⁺_c z/(cᵀ M⁺_c z), z_P = Σ_l Z_lP ρ_eh(r_l) of the
      !          static electron-hole density, C_eff = pᵀ L W_0 p, π̂ = L W_0 p − C_eff c, and
      !          K_1 .. K_5 (R, iω) tabulated on displacements R along the wire
      !    (A: repeat L in 1D, cell area in 2D, volume Ω in 3D; α, β Cartesian; i occupied, a empty.)
      ! ==============================================================================
      CALL gamma_only_q0_corr_setup(qs_env, bs_env)

      ! ==============================================================================
      ! 6. Screened Coulomb interaction, real at k = 0 and folded with M⁺ (W_f = M⁺ W M⁺)
      !      χ_PQ(iω_k) = Σ_j γ^cos_kj χ_PQ(iτ_j)
      !      ε(iω)      = 1 + V(0)^(1/2) M⁺ χ(iω) M⁺ V(0)^(1/2)
      !      W^c(iω)    = V(0)^(1/2) (ε⁻¹(iω) − 1) V(0)^(1/2)
      !      W_f(iτ_j)  = M⁺ [Σ_k γ̃^cos_jk W^c(iω_k)] M⁺
      !    with the Γ-point correction added in the same folded representation:
      !      2D: W_f(iτ) += M⁺_c ΔW(iτ) M⁺_c = F K(iτ) Fᵀ, the head and wings
      !            ΔW_PQ = (1/A) c_P c_Q K_h(R_PQ) + (1/√A) Σ_α [T_Pα c_Q − c_P T_Qα] K_w,α(R_PQ)
      !                    + the out-of-plane moment terms with K_h1, K_h2, K_w1
      !          (GAPW only; for GPW the head enters Σ^c in step 8)
      !      1D: W_f(iτ) += M⁺_c ΔW(iτ) M⁺_c with ΔW_PQ = (1/L) [c_P c_Q K_1 + (π̂_P c_Q + c_P π̂_Q) K_2
      !            + π̂_P π̂_Q K_3] + (1/√L) [(T_P c_Q − c_P T_Q) K_4 + (T_P π̂_Q − π̂_P T_Q) K_5]
      !      3D: W_f(iτ) += [Σ_k γ̃^cos(τ, ω_k) (1/ε0(iω_k) − 1)] M⁺ K M⁺   (sphere tail);
      !          head and wings enter Σ^c in step 8
      ! ==============================================================================
      CALL get_W_MIC(bs_env, qs_env, fm_W_time)

      ! ==============================================================================
      ! 7. Exact-exchange self-energy Σ^x (truncated Coulomb operator V^tr, radius R_c)
      !      D_µν          = Σ_n^occ C_µn C_νn                (density matrix)
      !      D_ll'         = Σ_µν ϕ_µ(r_l) D_µν ϕ_ν(r_l')
      !      V^tr_ll'      = Σ_PQ Z_lP (M⁺ V^tr M⁺)_PQ Z_l'Q
      !      Σ^x_ll'       = D_ll' ∘ V^tr_ll'
      !      Σ^x_λσ(k=0)   = -Σ_ll' ϕ_λ(r_l) Σ^x_ll' ϕ_σ(r_l')
      ! ==============================================================================
      CALL compute_Sigma_x(bs_env, qs_env, fm_Sigma_x_Gamma)

      ! ==============================================================================
      ! 8. Correlation self-energy Σ^c and quasiparticle energies, in a single pass for G0W0
      !    and iterated to eigenvalue self-consistency for evGW0 (&EVGW0 section)
      !
      !    (a) W_ll'(iτ)   =  Σ_PQ Z_lP W_PQ(iτ) Z_l'Q
      !        Σ^c_ll'(iτ) = -G^occ_ll'(i|τ|) ∘ W_ll'(iτ),  τ < 0
      !        Σ^c_ll'(iτ) =  G^vir_ll'(i|τ|) ∘ W_ll'(iτ),  τ > 0
      !        Σ^c_λσ(iτ)  =  Σ_ll' ϕ_λ(r_l) Σ^c_ll'(iτ) ϕ_σ(r_l')
      !        3D: Σ^c_λσ(±i|τ|) += Σ_n (SC)_λn ΔΣ^c_n(±i|τ|) (SC)_σn  (head and wings)
      !        2D (GPW): Σ^c_λσ(∓i|τ|) ∓= Σ_n K^(n)(iτ; A(λ), A(σ)) [E^n G^occ/vir(i|τ|) E^n]_λσ, E^n = ⟨ϕ_λ| e^{−nκ|z − z_s|} |ϕ_σ⟩
      !    (b) Σ^c_nn(k, iτ) = Σ_µ C*_µn(k) [Σ^c(k, iτ) C(k)]_µn  at the band/DOS k-points
      !        Σ^c_nn(k, iτ) -> Σ^c_nn(k, iω) -> Σ^c_nn(k, ϵ)   (ANALYTIC_CONTINUATION)
      !        ϵ_nk^GW,(i) = ϵ_nk^DFT + Σ^c_nn[G^(i-1),W](ϵ_nk^GW,(i)) + Σ^x_nn(k) - v^xc_nn(k)
      ! ==============================================================================
      CALL compute_Sigma_c_and_QP_energies(bs_env, qs_env, fm_W_time, fm_Sigma_x_Gamma, mo_diag)

      ! recreate the AO and RI work matrices released at the start
      CALL gamma_only_restore_work_matrices(bs_env, fm_struct_ao)

      CALL de_init_bs_env(bs_env)

      CALL timestop(handle)

   END SUBROUTINE gw_calc_ri_rs_Gamma

! **************************************************************************************************
!> \brief Correlation self-energy and quasiparticle energies at the band/DOS k-points: one pass
!>        for G0W0, iterated to eigenvalue self-consistency in G for evGW0 (W_f, Σ^x frozen):
!>          ϵ_nk^GW,(i) = ϵ_nk^DFT + Re Σ^c_nn[G^(i-1),W](ϵ_nk^GW,(i)) + Σ^x_nn(k) − v^xc_nn(k)
!> \param bs_env band-structure environment (MOs, energies, time grid, Γ-point correction)
!> \param qs_env QS environment, for the k-point phases and the dipoles of the Γ-point correction
!> \param fm_W_time W_f(iτ_j) = M⁺ W(iτ_j) M⁺, one dense RI x RI matrix per time point;
!>        released here
!> \param fm_Sigma_x_Gamma Σ^x_λσ at the Γ-point per spin; released after its MO diagonals are taken
!> \param mo_diag distinct k-point map and storage for the projected self-energy
! **************************************************************************************************
   SUBROUTINE compute_Sigma_c_and_QP_energies(bs_env, qs_env, fm_W_time, fm_Sigma_x_Gamma, mo_diag)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_time, fm_Sigma_x_Gamma
      TYPE(sigma_mo_diag_type), INTENT(INOUT)            :: mo_diag

      CHARACTER(LEN=*), PARAMETER :: routineN = 'compute_Sigma_c_and_QP_energies'

      INTEGER                                            :: handle, i_iter, n_iter
      LOGICAL                                            :: converged
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eigenval_scf_Gamma_dft
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: Sigma_x_n, V_xc_n
      REAL(KIND=dp), DIMENSION(2)                        :: e_fermi_dft
      REAL(KIND=dp), DIMENSION(3, 2)                     :: band_prev
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :, :)  :: fm_Sigma_c_Gamma_time

      CALL timeset(routineN, handle)

      converged = .FALSE.

      CALL init_evGW0(bs_env, n_iter, band_prev, eigenval_scf_Gamma_dft, e_fermi_dft)

      ! H(k) C(k) = S(k) C(k) ϵ(k), Σ^x_nn(k), v^xc_nn(k) at the distinct band/DOS k-points, once:
      ! evGW0 changes only the energies in G, not H^KS, C(k), Σ^x or v^xc
      CALL sigma_mo_diag_setup(bs_env, qs_env, fm_Sigma_x_Gamma, mo_diag, Sigma_x_n, V_xc_n)

      ! evGW0 self-consistency loop; for G0W0 the loop is terminated after one iteration
      DO i_iter = 1, n_iter

         ! 3D Γ-point correction through the orbital-pair kernel Ŵ_nm, per iteration (it depends on
         ! the energies in G): ΔΣ^c_n(∓i|τ|) = ∓ Σ_m^occ/vir e^(-|τ||ϵ_m-ϵ_F|) Ŵ_nm(iτ).
         ! The 1D and 2D corrections are part of W_f, except the 2D head of a GPW slab (added in compute_Sigma_c).
         IF (bs_env%q0_corr%geometry == q0_corr_bulk) THEN
            CALL q0_corr_sigma_shifts(bs_env, mo_diag%dSigma)
         END IF

         ! W_ll'(iτ)   =  Σ_PQ Z_lP W_PQ(iτ) Z_l'Q
         ! Σ^c_ll'(iτ) = -G^occ_ll'(i|τ|) ∘ W_ll'(iτ),  τ < 0
         ! Σ^c_ll'(iτ) =  G^vir_ll'(i|τ|) ∘ W_ll'(iτ),  τ > 0
         ! Σ^c_λσ(iτ)  =  Σ_ll' ϕ_λ(r_l) Σ^c_ll'(iτ) ϕ_σ(r_l') (+ (SC) diag(ΔΣ^c_n) (SC)ᵀ in 3D)
         ! Σ^c_nn(k, iτ) = Σ_µ C*_µn(k) [Σ^c(k, iτ) C(k)]_µn, per time point; the AO matrices
         ! are not kept
         CALL compute_Sigma_c(bs_env, fm_W_time, fm_Sigma_c_Gamma_time, &
                              release_w_per_time=(bs_env%gw_flavour == G0W0), mo_diag=mo_diag)

         ! Σ^c_nn(k, iτ) -> Σ^c_nn(k, iω) -> Σ^c_nn(k, ϵ) at every band and DOS k-point
         ! ϵ_nk^GW,(i) = ϵ_nk^DFT + Σ^c_nn[G^(i-1),W](ϵ_nk^GW,(i)) + Σ^x_nn - v^xc_nn
         CALL qp_energies_from_mo_diag(bs_env, mo_diag, Sigma_x_n, V_xc_n, i_iter)

         IF (bs_env%gw_flavour == G0W0) EXIT

         CALL print_evGW0_band_edges(bs_env, band_prev, i_iter, n_iter, converged)

         IF (i_iter == n_iter .OR. converged) EXIT

         ! eigenvalues ϵ_n to be updated in G:
         ! G^occ_µλ(i|τ|) = Σ_n^occ C_µn e^(-|(ϵ_n-ϵ_F)τ|) C_λn
         ! G^vir_µλ(i|τ|) = Σ_n^vir C_µn e^(-|(ϵ_n-ϵ_F)τ|) C_λn
         CALL update_eigenvalues_G(bs_env)

      END DO

      CALL cp_fm_release(fm_W_time)
      CALL sigma_mo_diag_release(mo_diag)
      DEALLOCATE (Sigma_x_n, V_xc_n)

      CALL reset_and_clean_bs_env(bs_env, eigenval_scf_Gamma_dft, e_fermi_dft, fm_Sigma_x_Gamma)

      CALL delete_unnecessary_files(bs_env)

      CALL timestop(handle)

   END SUBROUTINE compute_Sigma_c_and_QP_energies

! **************************************************************************************************
!> \brief Everything the streamed MO-diagonal Σ^c needs before the Σ^c loop, at the distinct
!>        band/DOS k-points: H(k) C(k) = S(k) C(k) ϵ(k) with H(k), S(k) from the Γ-point matrices by the
!>        MIC phase, Σ^x_nn(k) = Re[C^H(k) Σ^x(k) C(k)]_nn, v^xc_nn(k) likewise, and S C in 3D.
!> \param bs_env band-structure environment (H^KS, S, v^xc and MOs at the Γ-point, k-point list)
!> \param qs_env QS environment, for the MIC phases of cfm_ikp_from_fm_Gamma
!> \param fm_Sigma_x_Gamma Σ^x_µν at the Γ-point per spin; released here after its MO diagonals are taken
!> \param mo_diag k-point map on entry, MO cache and storage for compute_Sigma_c on return
!> \param Sigma_x_n Σ^x_nn(k), (n_ao, n_kp_distinct, n_spin)
!> \param V_xc_n v^xc_nn(k), (n_ao, n_kp_distinct, n_spin)
! **************************************************************************************************
   SUBROUTINE sigma_mo_diag_setup(bs_env, qs_env, fm_Sigma_x_Gamma, mo_diag, Sigma_x_n, V_xc_n)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_Sigma_x_Gamma
      TYPE(sigma_mo_diag_type), INTENT(INOUT)            :: mo_diag
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: Sigma_x_n, V_xc_n

      CHARACTER(LEN=*), PARAMETER :: routineN = 'sigma_mo_diag_setup'

      INTEGER                                            :: handle, i_kd, ikp, ispin, n_ao, n_kd, nkp
      TYPE(cp_cfm_type)                                  :: cfm_ks_ikp, cfm_s_ikp

      CALL timeset(routineN, handle)

      n_ao = bs_env%n_ao
      nkp = bs_env%nkp_bs_and_DOS
      n_kd = mo_diag%n_kp_distinct
      mo_diag%qs_env => qs_env

      CALL cp_cfm_create(mo_diag%cfm_ikp, bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_cfm_create(mo_diag%cfm_work, bs_env%fm_s_Gamma%matrix_struct)
      ALLOCATE (mo_diag%cfm_mos(n_kd, bs_env%n_spin))
      ALLOCATE (Sigma_x_n(n_ao, n_kd, bs_env%n_spin), V_xc_n(n_ao, n_kd, bs_env%n_spin))
      ALLOCATE (mo_diag%Sigma_c_n_time(n_ao, bs_env%num_time_freq_points, 2, n_kd, bs_env%n_spin))
      mo_diag%Sigma_c_n_time(:, :, :, :, :) = 0.0_dp

      DO ispin = 1, bs_env%n_spin
         DO i_kd = 1, n_kd
            ikp = mo_diag%ikp_distinct(i_kd)

            ! H^KS_µν(k), S_µν(k) from the Γ-point matrices
            CALL cfm_ikp_from_fm_Gamma(cfm_ks_ikp, bs_env%fm_ks_Gamma(ispin), &
                                       ikp, qs_env, bs_env%kpoints_DOS, "ORB")
            CALL cfm_ikp_from_fm_Gamma(cfm_s_ikp, bs_env%fm_s_Gamma, &
                                       ikp, qs_env, bs_env%kpoints_DOS, "ORB")

            ! Roothaan-Hall: H(k) C(k) = S(k) C(k) ϵ(k)
            CALL cp_cfm_create(mo_diag%cfm_mos(i_kd, ispin), bs_env%fm_s_Gamma%matrix_struct)
            CALL cp_cfm_geeig(cfm_ks_ikp, cfm_s_ikp, mo_diag%cfm_mos(i_kd, ispin), &
                              bs_env%eigenval_scf(:, ikp, ispin), mo_diag%cfm_work)

            ! v^xc_nn(k), Σ^x_nn(k)
            CALL sigma_mo_diag_at_k(bs_env, mo_diag, bs_env%fm_V_xc_Gamma(ispin), i_kd, ispin, &
                                    V_xc_n(:, i_kd, ispin))
            CALL sigma_mo_diag_at_k(bs_env, mo_diag, fm_Sigma_x_Gamma(ispin), i_kd, ispin, &
                                    Sigma_x_n(:, i_kd, ispin))
         END DO
         DO ikp = 1, nkp
            bs_env%eigenval_scf(:, ikp, ispin) = &
               bs_env%eigenval_scf(:, mo_diag%ikp_distinct(mo_diag%i_kd_of_ikp(ikp)), ispin)
         END DO
      END DO
      CALL cp_cfm_release(cfm_ks_ikp)
      CALL cp_cfm_release(cfm_s_ikp)
      ! the work matrices are created again inside every diagonal step (sigma_mo_diag_add)
      CALL cp_cfm_release(mo_diag%cfm_ikp)
      CALL cp_cfm_release(mo_diag%cfm_work)
      ! v^xc and Σ^x enter only through their MO diagonals taken above: release the dense AO
      ! matrices (bs_env%fm_V_xc_Gamma is used by no later step of the Γ-only driver)
      DO ispin = 1, bs_env%n_spin
         CALL cp_fm_release(bs_env%fm_V_xc_Gamma(ispin))
      END DO
      CALL cp_fm_release(fm_Sigma_x_Gamma)

      ! 3D: S C for Σ^c_µν += (S C) diag(ΔΣ^c_n) (S C)ᵀ per time point; ΔΣ^c_n itself is
      ! computed per evGW0 iteration (q0_corr_sigma_shifts)
      IF (bs_env%q0_corr%geometry == q0_corr_bulk) THEN
         ALLOCATE (mo_diag%fm_SC(bs_env%n_spin))
         DO ispin = 1, bs_env%n_spin
            CALL cp_fm_create(mo_diag%fm_SC(ispin), bs_env%fm_mo_coeff_Gamma(1)%matrix_struct)
            CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, bs_env%fm_s_Gamma, &
                               bs_env%fm_mo_coeff_Gamma(ispin), 0.0_dp, mo_diag%fm_SC(ispin))
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE sigma_mo_diag_setup

! **************************************************************************************************
!> \brief Quasiparticle energies from the stored MO diagonals at every band/DOS k-point:
!>          Σ^c_nn(k, iτ) -> Σ^c_nn(k, iω) -> Σ^c_nn(k, ϵ)   (analytic continuation)
!>          ϵ_nk^GW = ϵ_nk^DFT + Re Σ^c_nn(k, ϵ_nk^GW) + Σ^x_nn(k) − v^xc_nn(k)
!> \param bs_env band-structure environment (time-frequency grid, KS energies, k-point list)
!> \param mo_diag filled by compute_Sigma_c
!> \param Sigma_x_n Σ^x_nn(k)
!> \param V_xc_n v^xc_nn(k)
!> \param i_iter evGW0 iteration
! **************************************************************************************************
   SUBROUTINE qp_energies_from_mo_diag(bs_env, mo_diag, Sigma_x_n, V_xc_n, i_iter)

      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(sigma_mo_diag_type), INTENT(INOUT)            :: mo_diag
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: Sigma_x_n, V_xc_n
      INTEGER, INTENT(IN)                                :: i_iter

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qp_energies_from_mo_diag'

      INTEGER                                            :: handle, i_kd, ikp, ispin
      TYPE(gw_qp_summary_type)                           :: qp_summary

      CALL timeset(routineN, handle)

      qp_summary%n_kpoints = bs_env%nkp_bs_and_DOS
      DO ispin = 1, bs_env%n_spin
         DO ikp = 1, bs_env%nkp_bs_and_DOS
            i_kd = mo_diag%i_kd_of_ikp(ikp)

            ! Σ^c_nn(k_i,iτ) -> Σ^c_nn(k_i,iω) -> Σ^c_nn(k_i,ϵ) and
            ! ϵ_nk_i^GW = ϵ_nk_i^DFT + Σ^c_nn(k_i,ϵ) + Σ^x_nn(k_i) - v^xc_nn(k_i)
            CALL qp_energies_at_k(bs_env, mo_diag%Sigma_c_n_time(:, :, :, i_kd, ispin), &
                                  Sigma_x_n(:, i_kd, ispin), &
                                  V_xc_n(:, i_kd, ispin), ikp, ispin, qp_summary, i_iter)
         END DO
      END DO

      CALL get_all_VBM_CBM_bandgaps(bs_env)

      CALL timestop(handle)

   END SUBROUTINE qp_energies_from_mo_diag

END MODULE gw_ri_rs_Gamma
