!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief RPA correlation energy and exact exchange energy with the real-space resolution of the
!>        identity (RI-RS) for molecules and for periodic cells at the Γ-point (no k-points),
!>        input section WF_CORRELATION%RI_RS_RPA. Grid, ϕ_µ(r_l), Z_lP and χ_PQ(iτ) are those of the
!>        Γ-only and molecular RI-RS GW.
! **************************************************************************************************
MODULE rpa_ri_rs_gamma
   USE auto_ri_types,                   ONLY: auto_ri_contract_ri_vector
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_filter,&
                                              dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_type
   USE cp_dbcsr_contrib,                ONLY: dbcsr_dot
   USE cp_dbcsr_operations,             ONLY: copy_fm_to_dbcsr
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE gw_gamma_q0_corr,                ONLY: q0_corr_coulomb_at_zero,&
                                              q0_corr_fm_times_rep,&
                                              q0_corr_init
   USE gw_ri_rs_chi_sigma_kernels,      ONLY: get_mat_chi_Gamma_tau
   USE gw_ri_rs_setup,                  ONLY: print_ri_rs_memory_estimate
   USE gw_utils,                        ONLY: de_init_bs_env
   USE gw_utils_compute_V_and_W,        ONLY: compute_coulomb_factors,&
                                              dielectric_matrix_cholesky
   USE gw_utils_dbcsr,                  ONLY: dbcsr_weighted_sum_to_fm
   USE gw_utils_fm,                     ONLY: fm_sqrt
   USE input_constants,                 ONLY: do_potential_coulomb
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE machine,                         ONLY: m_flush,&
                                              m_walltime
   USE mathconstants,                   ONLY: pi
   USE message_passing,                 ONLY: mp_print_mem_per_rank
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE ri_rs_api,                       ONLY: add_madelung_exchange_term,&
                                              build_ri_rs_grid_and_Z_lP_gamma,&
                                              charges_of_ri_functions,&
                                              choose_grid_block_batches,&
                                              create_ao_matrix_in_phi_layout,&
                                              exchange_interaction_in_ri_basis,&
                                              exchange_matrix_gamma,&
                                              ri_2c_matrix_gamma
   USE scf_control_types,               ONLY: scf_control_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'rpa_ri_rs_gamma'

   PUBLIC :: rpa_calc_ri_rs_gamma

CONTAINS

! **************************************************************************************************
!> \brief RPA with RI-RS for a molecule or a periodic cell at the Γ-point (one k-point):
!>
!>          χ_PQ(iτ)   = g_s Σ_ll' Z_lP G^occ_ll'(i|τ|) G^vir_ll'(i|τ|) Z_l'Q
!>          χ_PQ(iω_j) = Σ_i T^(τ→ω)_ji χ_PQ(iτ_i)
!>          ε(iω)      = Id + B M⁺ χ'(iω) M⁺ Bᵀ,   Bᵀ B = V
!>          E_c^RPA    = (1/2π) ∫_0^∞ dω Tr[ln ε − ε + Id] = Σ_j (w_j/8π) Σ_P [2 ln U_PP − ε_PP + 1]
!>          E^EXX      = −(g_s/2) Σ_σ Σ_ll' V_ll' (D^σ_ll')²   (+ Madelung term in 3D)
!>
!>        V and χ' per periodicity: molecule (P|1/r|Q), χ' = χ; 3D the Ewald sum without G = 0 and
!>        the χ of charge-neutralised fitted densities; 1D, 2D the in-plane/along-wire Ewald form,
!>        projected on neutral densities, Π V Π. E^EXX: molecule plain Coulomb, 1D and 2D truncated
!>        Coulomb with R_c = ½ × shortest lattice vector, 3D Ewald without G = 0 plus the Madelung
!>        term. No q → 0 head of ε, as the k-point code. Integer occupations only.
!> \param qs_env Quickstep environment containing the converged SCF state.
!> \param bs_env band-structure environment of RI_RS_RPA (MOs, RI basis, M⁺, minimax grid)
!> \param e_exx exact-exchange energy of the cell
!> \param e_c_rpa RPA correlation energy of the cell
! **************************************************************************************************
   SUBROUTINE rpa_calc_ri_rs_gamma(qs_env, bs_env, e_exx, e_c_rpa)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(OUT)                         :: e_exx, e_c_rpa

      CHARACTER(LEN=*), PARAMETER :: routineN = 'rpa_calc_ri_rs_gamma'

      INTEGER                                            :: handle
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL timeset(routineN, handle)

      ! Occupations: integer (0 or 1 per spin orbital), as G^occ, G^vir and D^σ assume
      NULLIFY (scf_control, dft_control)
      CALL get_qs_env(qs_env, scf_control=scf_control, dft_control=dft_control)
      IF (scf_control%smear%do_smear) THEN
         CALL cp_abort(__LOCATION__, "RI_RS_RPA without k-points needs integer occupations: "// &
                       "remove SCF%SMEAR or use DFT%KPOINTS")
      END IF
      ! G^occ and G^vir need the orbitals and orbital energies of a KS matrix of each spin (RKS, UKS)
      IF (dft_control%roks) THEN
         CALL cp_abort(__LOCATION__, "RI_RS_RPA without k-points: DFT%ROKS is not available; "// &
                       "use RKS or UKS")
      END IF

      ! Periodic cell: wire, slab or bulk and the reciprocal vectors of V(0) (q0_corr_init); the
      ! Γ-point correction of W itself is not used
      IF (bs_env%do_periodic) CALL q0_corr_init(bs_env)

      ! RI-RS grid r_l, ϕ_µ(r_l) (Γ-point Bloch sums in a periodic cell) and Z_lP:
      ! Σ_l' D_ll' Z_l'P = d_lP, local fit per RI atom
      CALL build_ri_rs_grid_and_Z_lP_gamma(qs_env, bs_env%ri_rs, bs_env%auto_ri, bs_env%mat_ao_ao%matrix)
      CALL print_ri_rs_memory_estimate(bs_env)
      CALL mp_print_mem_per_rank(bs_env%para_env, bs_env%unit_nr, &
                                 label='Memory per MPI process after computing Z_lP:')

      ! χ_PQ(iτ) = g_s Σ_ll' Z_lP [G^occ_ll'(i|τ|) G^vir_ll'(i|τ|)] Z_l'Q
      CALL get_mat_chi_Gamma_tau(bs_env, bs_env%mat_chi_Gamma_tau)

      CALL exact_exchange_energy_gamma(qs_env, bs_env, e_exx)

      ! V_PQ(q = 0) of E_c^RPA in a periodic cell: Ewald sum without G = 0 (1D, 2D: along-wire and
      ! in-plane Ewald forms with their finite G = 0 part), in bs_env%q0_corr%fm_V_zero
      IF (bs_env%do_periodic) CALL q0_corr_coulomb_at_zero(qs_env, bs_env)

      CALL rpa_correlation_energy_gamma(qs_env, bs_env, e_c_rpa)

      IF (bs_env%do_periodic) THEN
         CALL cp_fm_release(bs_env%q0_corr%fm_V_zero)
         bs_env%q0_corr%V_zero_cached = .FALSE.
      END IF

      CALL de_init_bs_env(bs_env)

      CALL timestop(handle)

   END SUBROUTINE rpa_calc_ri_rs_gamma

! **************************************************************************************************
!> \brief Exact exchange energy of the SCF orbitals with the RI-RS exchange kernel of the SCF
!>        (ri_rs_gamma_exchange), eq. (2) of the exchange with P^σ = D^σ:
!>
!>          K^σ_λκ = −Σ_ll' ϕ_λ(r_l) [D^σ_ll' V_ll'] ϕ_κ(r_l')  [+ m (S D^σ S)_λκ],
!>          D^σ_µν = Σ_n^occ C^σ_µn C^σ_νn,
!>          E^EXX  = (g_s/2) Σ_σ Tr[D^σ K^σ],
!>
!>        V_ll' = Σ_PQ Z_lP (M⁺ V M⁺)_PQ Z_l'Q with v the Coulomb operator: molecule plain (P|1/r|Q)
!>        (AUTO_RI: of the optimized RI basis); 1D, 2D truncated Coulomb, R_c = ½ × shortest
!>        lattice vector (the operator of the Γ-only GW Σ^x); 3D Ewald sum without G = 0 plus the
!>        Madelung term m = ξ < 0, Tr[D^σ S D^σ S] = n_occ^σ, i.e. E^EXX += ½ ξ N_e as the
!>        Gygi-Baldereschi term of the k-point code on one q-point; 2D m = −κ = −2π R_c/A, the
!>        constant part of the G_∥ = 0 term of the truncated Coulomb operator (ri_rs_gamma_exchange).
!> \param qs_env QS environment
!> \param bs_env band-structure environment (MOs, S, M⁺, grid, ϕ_µ(r_l) and Z_lP)
!> \param e_exx E^EXX
! **************************************************************************************************
   SUBROUTINE exact_exchange_energy_gamma(qs_env, bs_env, e_exx)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(OUT)                         :: e_exx

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exact_exchange_energy_gamma'

      INTEGER                                            :: handle, ispin, n_spin, u
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: pan_first, pan_last
      REAL(KIND=dp)                                      :: e_grid, madelung_scale, t1, trace_D_K
      TYPE(coulomb_operator_type)                        :: coulomb
      TYPE(cp_fm_type)                                   :: fm_D
      TYPE(dbcsr_p_type), ALLOCATABLE, DIMENSION(:)      :: matrix_K_p
      TYPE(dbcsr_type)                                   :: matrix_S, matrix_V_aux
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:)        :: matrix_D
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: matrix_K

      CALL timeset(routineN, handle)

      t1 = m_walltime()
      u = bs_env%unit_nr
      n_spin = bs_env%n_spin

      ! v of E^EXX: Coulomb (molecule; 3D as Ewald sum with the G = 0 factor m = ξ, a + b = 1)
      ! or the truncated Coulomb operator of the Γ-only GW Σ^x (1D, 2D)
      IF (bs_env%do_periodic .AND. COUNT(bs_env%periodic /= 0) < 3) THEN
         coulomb = bs_env%trunc_coulomb
      ELSE
         coulomb%potential_type = do_potential_coulomb
      END IF

      ! Ṽ = M⁺ V M⁺ in the column layout of Z_lP
      CALL exchange_interaction_in_ri_basis(qs_env, bs_env%fm_Minv_Gamma, coulomb, bs_env%auto_ri, &
                                            bs_env%ri_rs%mat_Z_lP, matrix_V_aux, madelung_scale, u)
      CALL dbcsr_filter(matrix_V_aux, bs_env%eps_filter)

      ! D^σ = C^σ_occ C^σ_occᵀ in the AO layout of ϕ_µ(r_l)
      ALLOCATE (matrix_D(n_spin), matrix_K(n_spin), matrix_K_p(n_spin))
      CALL cp_fm_create(fm_D, bs_env%fm_s_Gamma%matrix_struct)
      DO ispin = 1, n_spin
         CALL parallel_gemm('N', 'T', bs_env%n_ao, bs_env%n_ao, bs_env%n_occ(ispin), 1.0_dp, &
                            bs_env%fm_mo_coeff_Gamma(ispin), bs_env%fm_mo_coeff_Gamma(ispin), &
                            0.0_dp, fm_D)
         CALL create_ao_matrix_in_phi_layout(bs_env%ri_rs, matrix_D(ispin), "D")
         CALL copy_fm_to_dbcsr(fm_D, matrix_D(ispin), keep_sparsity=.FALSE.)
         CALL dbcsr_filter(matrix_D(ispin), bs_env%eps_filter)
         CALL create_ao_matrix_in_phi_layout(bs_env%ri_rs, matrix_K(ispin), "K")
         matrix_K_p(ispin)%matrix => matrix_K(ispin)
      END DO
      CALL cp_fm_release(fm_D)

      ! K^σ = −ϕᵀ [(ϕ D^σ ϕᵀ) ∘ (Z Ṽ Zᵀ)] ϕ, one pass over the grid panels for all spins
      CALL choose_grid_block_batches(bs_env%ri_rs, bs_env%para_env, pan_first, pan_last, 0.0_dp, &
                                     unit_nr=u)
      CALL exchange_matrix_gamma(bs_env%ri_rs, matrix_D, matrix_V_aux, matrix_K_p, -1.0_dp, &
                                 bs_env%eps_filter, bs_env%para_env, pan_first, pan_last)
      CALL dbcsr_release(matrix_V_aux)
      DEALLOCATE (pan_first, pan_last)

      ! E^EXX = (g_s/2) Σ_σ Tr[D^σ K^σ], 2D and 3D: K^σ += m S D^σ S before the trace
      IF (madelung_scale /= 0.0_dp) THEN
         CALL create_ao_matrix_in_phi_layout(bs_env%ri_rs, matrix_S, "S")
         CALL copy_fm_to_dbcsr(bs_env%fm_s_Gamma, matrix_S, keep_sparsity=.FALSE.)
      END IF
      e_grid = 0.0_dp
      e_exx = 0.0_dp
      DO ispin = 1, n_spin
         CALL dbcsr_dot(matrix_D(ispin), matrix_K(ispin), trace_D_K)
         e_grid = e_grid + 0.5_dp*bs_env%spin_degeneracy*trace_D_K
         IF (madelung_scale /= 0.0_dp) THEN
            CALL add_madelung_exchange_term(matrix_S, matrix_D(ispin), matrix_K(ispin), &
                                            madelung_scale, bs_env%eps_filter)
            CALL dbcsr_dot(matrix_D(ispin), matrix_K(ispin), trace_D_K)
         END IF
         e_exx = e_exx + 0.5_dp*bs_env%spin_degeneracy*trace_D_K
         CALL dbcsr_release(matrix_D(ispin))
         CALL dbcsr_release(matrix_K(ispin))
      END DO
      IF (madelung_scale /= 0.0_dp) CALL dbcsr_release(matrix_S)
      DEALLOCATE (matrix_D, matrix_K, matrix_K_p)

      IF (u > 0) THEN
         IF (madelung_scale /= 0.0_dp) THEN
            WRITE (u, '(T2,A,T55,F26.10)') 'RI-RS-RPA| G = 0 term of E^EXX', e_exx - e_grid
         END IF
         WRITE (u, '(T2,A,T58,A,F7.1,A)') 'Computed E^EXX,', ' Execution time', m_walltime() - t1, ' s'
         CALL m_flush(u)
      END IF

      CALL timestop(handle)

   END SUBROUTINE exact_exchange_energy_gamma

! **************************************************************************************************
!> \brief RPA correlation energy at the single point q = 0, one frequency at a time:
!>
!>          χ(iω_j)  = Σ_i T^(τ→ω)_ji χ(iτ_i)
!>          ε(iω_j)  = Id + Aᵀ χ'(iω_j) A = Uᵀ U,   A = M⁺ Bᵀ,   Bᵀ B = V
!>          E_c^RPA  = Σ_j (w_j/8π) Σ_P [2 ln U_PP − ε_PP + 1]
!>
!>        Molecule: V = (P|1/r|Q), χ' = χ (compute_coulomb_factors). Periodic cell: V = V(0) (3D),
!>        V = Π V(0) Π with Π = 1 − ĉ ĉᵀ (1D, 2D), and the fitted charge of the pair densities is
!>        removed from χ as in the k-point code at q = 0 (neutralise_fitted_ll_charge):
!>
!>          ĉ = c/|c|, c_P = ∫φ_P,  e = M ĉ,  v0 = M⁺ ĉ,  X0 = χ v0,  L0 = v0ᵀ X0,  X = M M⁺ X0,
!>          χ' = χ + L0 e eᵀ − e Xᵀ − X eᵀ.
!> \param qs_env QS environment
!> \param bs_env band-structure environment; χ_PQ(iτ) in mat_chi_Gamma_tau, V(0) in q0_corr%fm_V_zero
!> \param e_c_rpa E_c^RPA
! **************************************************************************************************
   SUBROUTINE rpa_correlation_energy_gamma(qs_env, bs_env, e_c_rpa)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(OUT)                         :: e_c_rpa

      CHARACTER(LEN=*), PARAMETER :: routineN = 'rpa_correlation_energy_gamma'

      INTEGER                                            :: handle, i_col, i_row, info, j_w, n_RI, &
                                                            n_t, ncol_local, nrow_local, u
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: L0, rpa_integrand, t1
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: e, v0, X, X0
      TYPE(cp_fm_type)                                   :: fm_A, fm_chi, fm_eps, fm_M, fm_work

      CALL timeset(routineN, handle)

      t1 = m_walltime()
      u = bs_env%unit_nr
      n_RI = bs_env%n_RI
      n_t = bs_env%num_time_freq_points

      IF (bs_env%do_periodic) THEN
         CALL cp_fm_create(fm_A, bs_env%fm_struct_RI_RI)
         ! A = M⁺ Bᵀ, Bᵀ B = V(0) (3D) or Π V(0) Π (1D, 2D); e = M ĉ, v0 = M⁺ ĉ
         CALL coulomb_factor_and_charge_vectors_periodic(qs_env, bs_env, fm_A, fm_M, e, v0)
         ALLOCATE (X0(n_RI, 1), X(n_RI, 1))
      ELSE
         ! A = M⁻¹ Bᵀ, Bᵀ B = (P|1/r|Q)
         CALL compute_coulomb_factors(bs_env, qs_env, fm_work, fm_A)
         CALL cp_fm_release(fm_work)
      END IF

      CALL cp_fm_create(fm_chi, bs_env%fm_struct_RI_RI)
      CALL cp_fm_create(fm_eps, bs_env%fm_struct_RI_RI)
      CALL cp_fm_create(fm_work, bs_env%fm_struct_RI_RI)
      CALL cp_fm_get_info(fm_chi, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)

      e_c_rpa = 0.0_dp
      DO j_w = 1, n_t

         ! χ(iω_j) = Σ_i T^(τ→ω)_ji χ(iτ_i)
         CALL dbcsr_weighted_sum_to_fm(bs_env%mat_RI_RI%matrix, bs_env%mat_chi_Gamma_tau, &
                                       bs_env%time_frequency_grid%cosine_time_to_frequency( &
                                       j_w, 1:n_t), fm_chi)

         IF (bs_env%do_periodic) THEN
            ! X0 = χ v0, L0 = v0ᵀ X0, X = M (M⁺ X0)
            CALL q0_corr_fm_times_rep('N', fm_chi, v0, X0)
            L0 = SUM(v0(:, 1)*X0(:, 1))
            CALL q0_corr_fm_times_rep('N', bs_env%fm_Minv_Gamma, X0, X)
            X0(:, :) = X(:, :)
            CALL q0_corr_fm_times_rep('N', fm_M, X0, X)
            ! χ' = χ + L0 e eᵀ − e Xᵀ − X eᵀ
            DO i_col = 1, ncol_local
               DO i_row = 1, nrow_local
                  fm_chi%local_data(i_row, i_col) = fm_chi%local_data(i_row, i_col) + &
                                                    L0*e(row_indices(i_row), 1)*e(col_indices(i_col), 1) - &
                                                    e(row_indices(i_row), 1)*X(col_indices(i_col), 1) - &
                                                    X(row_indices(i_row), 1)*e(col_indices(i_col), 1)
               END DO
            END DO
         END IF

         ! ε = Id + Aᵀ χ' A = Uᵀ U and Σ_P [2 ln U_PP − ε_PP + 1]
         CALL dielectric_matrix_cholesky(fm_chi, fm_A, fm_work, fm_eps, info, symmetrize=.TRUE., &
                                         rpa_integrand=rpa_integrand)
         IF (info /= 0) THEN
            CALL cp_abort(__LOCATION__, "RI_RS_RPA: Cholesky factorization of the dielectric "// &
                          "matrix failed")
         END IF

         ! E_c^RPA = Σ_j (w_j/8π) Tr[ln ε − ε + Id]; the minimax weights integrate 4 ∫_0^∞ dω
         e_c_rpa = e_c_rpa + bs_env%time_frequency_grid%frequency_weights(j_w)*rpa_integrand/ &
                   (8.0_dp*pi)

      END DO

      CALL cp_fm_release(fm_A)
      CALL cp_fm_release(fm_chi)
      CALL cp_fm_release(fm_eps)
      CALL cp_fm_release(fm_work)
      IF (bs_env%do_periodic) THEN
         CALL cp_fm_release(fm_M)
         DEALLOCATE (e, v0, X0, X)
      END IF

      IF (u > 0) THEN
         WRITE (u, '(T2,A,T58,A,F7.1,A)') 'Computed E_c^RPA,', ' Execution time', m_walltime() - t1, ' s'
         CALL m_flush(u)
      END IF

      CALL timestop(handle)

   END SUBROUTINE rpa_correlation_energy_gamma

! **************************************************************************************************
!> \brief Coulomb factor and charge vectors of the periodic Γ-point RPA:
!>
!>          V = V(0) (3D),  V = Π V(0) Π,  Π = 1 − ĉ ĉᵀ (1D, 2D),   Bᵀ B = V,   A = M⁺ Bᵀ,
!>          e = M ĉ,  v0 = M⁺ ĉ,  ĉ = c/|c|,  c_P = ∫φ_P,
!>
!>        with M the bare RI metric and M⁺ = bs_env%fm_Minv_Gamma. Π V(0) Π is positive semidefinite
!>        in 1D and 2D: the Coulomb energy of a neutral density is non-negative.
!> \param qs_env QS environment
!> \param bs_env band-structure environment; V(0) in q0_corr%fm_V_zero (unchanged)
!> \param fm_A A = M⁺ Bᵀ, created by the caller
!> \param fm_M M, created here
!> \param e e = M ĉ, replicated (n_RI, 1)
!> \param v0 v0 = M⁺ ĉ, replicated (n_RI, 1)
! **************************************************************************************************
   SUBROUTINE coulomb_factor_and_charge_vectors_periodic(qs_env, bs_env, fm_A, fm_M, e, v0)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_A
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_M
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: e, v0

      CHARACTER(LEN=*), PARAMETER :: routineN = 'coulomb_factor_and_charge_vectors_periodic'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: charge
      INTEGER                                            :: handle, i_col, i_row, n_RI, ncol_local, &
                                                            nrow_local, u
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: project
      REAL(KIND=dp)                                      :: c_V_c
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: c_hat, V_c
      TYPE(cp_fm_type)                                   :: fm_B, fm_V
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_metric

      CALL timeset(routineN, handle)

      u = bs_env%unit_nr
      n_RI = bs_env%n_RI
      project = COUNT(bs_env%periodic /= 0) < 3

      ! ĉ = c/|c|, c_P = ∫φ_P; with AUTO_RI c_p = Σ_P U_Pp c_P of the reference functions φ_P
      ALLOCATE (c_hat(n_RI, 1))
      IF (bs_env%auto_ri%enabled) THEN
         ALLOCATE (charge(SUM(bs_env%auto_ri%sizes_ref_RI)))
         CALL charges_of_ri_functions(qs_env, charge)
         CALL auto_ri_contract_ri_vector(bs_env%auto_ri, REAL(charge, dp), c_hat(:, 1))
      ELSE
         ALLOCATE (charge(n_RI))
         CALL charges_of_ri_functions(qs_env, charge)
         c_hat(:, 1) = REAL(charge, dp)
      END IF
      c_hat(:, 1) = c_hat(:, 1)/NORM2(c_hat(:, 1))
      DEALLOCATE (charge)

      ! bare RI metric M (the one inverted to M⁺ in compute_Minv_Gamma)
      CALL ri_2c_matrix_gamma(qs_env, fm_metric, bs_env%fm_struct_RI_RI, bs_env%ri_metric, &
                              bs_env%auto_ri)
      CALL cp_fm_create(fm_M, bs_env%fm_struct_RI_RI)
      CALL cp_fm_to_fm(fm_metric(1, 1), fm_M)
      CALL cp_fm_release(fm_metric)

      ! e = M ĉ,  v0 = M⁺ ĉ
      ALLOCATE (e(n_RI, 1), v0(n_RI, 1))
      CALL q0_corr_fm_times_rep('N', fm_M, c_hat, e)
      CALL q0_corr_fm_times_rep('N', bs_env%fm_Minv_Gamma, c_hat, v0)

      CALL cp_fm_create(fm_V, bs_env%fm_struct_RI_RI)
      CALL cp_fm_to_fm(bs_env%q0_corr%fm_V_zero, fm_V)
      IF (project) THEN
         ! Π V Π = V − ĉ (V ĉ)ᵀ − (V ĉ) ĉᵀ + (ĉᵀ V ĉ) ĉ ĉᵀ
         ALLOCATE (V_c(n_RI, 1))
         CALL q0_corr_fm_times_rep('N', fm_V, c_hat, V_c)
         c_V_c = SUM(c_hat(:, 1)*V_c(:, 1))
         CALL cp_fm_get_info(fm_V, nrow_local=nrow_local, ncol_local=ncol_local, &
                             row_indices=row_indices, col_indices=col_indices)
         DO i_col = 1, ncol_local
            DO i_row = 1, nrow_local
               fm_V%local_data(i_row, i_col) = fm_V%local_data(i_row, i_col) - &
                                               c_hat(row_indices(i_row), 1)*V_c(col_indices(i_col), 1) - &
                                               V_c(row_indices(i_row), 1)*c_hat(col_indices(i_col), 1) + &
                                               c_V_c*c_hat(row_indices(i_row), 1)*c_hat(col_indices(i_col), 1)
            END DO
         END DO
         DEALLOCATE (V_c)
      END IF

      ! Bᵀ B = V (Cholesky, or V_+^½ of the positive eigenvalues), A = M⁺ Bᵀ
      CALL cp_fm_create(fm_B, bs_env%fm_struct_RI_RI)
      CALL fm_sqrt(fm_V, fm_B, unit_nr=u)
      CALL parallel_gemm('N', 'T', n_RI, n_RI, n_RI, 1.0_dp, bs_env%fm_Minv_Gamma, fm_B, &
                         0.0_dp, fm_A)
      CALL cp_fm_release(fm_B)
      CALL cp_fm_release(fm_V)
      DEALLOCATE (c_hat)

      CALL timestop(handle)

   END SUBROUTINE coulomb_factor_and_charge_vectors_periodic

END MODULE rpa_ri_rs_gamma
