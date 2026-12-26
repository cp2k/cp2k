!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief RPA correlation energy and exact exchange energy with the real-space resolution of the
!>        identity (RI-RS) for molecules and periodic cells at the Γ-point (WF_CORRELATION%RI_RS_RPA)
! **************************************************************************************************
MODULE rpa_ri_rs_gamma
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
                                              q0_corr_init,&
                                              q0_corr_ri_charge_vector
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
                                              choose_grid_block_batches,&
                                              create_ao_matrix_in_phi_layout,&
                                              exchange_interaction_in_ri_basis,&
                                              exchange_matrix_gamma
   USE scf_control_types,               ONLY: scf_control_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'rpa_ri_rs_gamma'

   PUBLIC :: rpa_calc_ri_rs_gamma

CONTAINS

! **************************************************************************************************
!> \brief RI-RS RPA of a molecule or a periodic cell at the Γ-point: E^EXX and
!>        E_c^RPA = (1/2π) ∫_0^∞ dω Tr[ln ε(iω) − ε(iω) + Id], ε = Id + B Π M⁺ χ M⁺ Π Bᵀ, Bᵀ B = V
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

      ! G^occ, G^vir and D^σ need integer occupations
      NULLIFY (scf_control, dft_control)
      CALL get_qs_env(qs_env, scf_control=scf_control, dft_control=dft_control)
      IF (scf_control%smear%do_smear) THEN
         CALL cp_abort(__LOCATION__, "RI_RS_RPA without k-points needs integer occupations: "// &
                       "remove SCF%SMEAR or use DFT%KPOINTS")
      END IF
      ! G^occ and G^vir need the orbitals of a KS matrix of each spin (RKS, UKS)
      IF (dft_control%roks) THEN
         CALL cp_abort(__LOCATION__, "RI_RS_RPA without k-points: DFT%ROKS is not available; "// &
                       "use RKS or UKS")
      END IF

      ! Periodic cell: wire, slab or bulk and the reciprocal vectors of V(0)
      IF (bs_env%do_periodic) CALL q0_corr_init(bs_env)

      ! RI-RS grid r_l, ϕ_µ(r_l) and Z_lP from Σ_l' D_ll' Z_l'P = d_lP
      CALL build_ri_rs_grid_and_Z_lP_gamma(qs_env, bs_env%ri_rs, bs_env%auto_ri, bs_env%mat_ao_ao%matrix)
      CALL print_ri_rs_memory_estimate(bs_env)
      CALL mp_print_mem_per_rank(bs_env%para_env, bs_env%unit_nr, &
                                 label='Memory per MPI process after computing Z_lP:')

      ! E^EXX
      CALL exact_exchange_energy_gamma(qs_env, bs_env, e_exx)

      ! χ_PQ(iτ) = g_s Σ_ll' Z_lP [G^occ_ll'(i|τ|) G^vir_ll'(i|τ|)] Z_l'Q
      CALL get_mat_chi_Gamma_tau(bs_env, bs_env%mat_chi_Gamma_tau)

      ! V_PQ(q = 0) of a periodic cell: Ewald sum without G = 0, in bs_env%q0_corr%fm_V_zero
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
!> \brief Exact exchange energy E^EXX = (g_s/2) Σ_σ Tr[D^σ K^σ], D^σ = C^σ_occ C^σ_occᵀ,
!>        K^σ_λκ = −Σ_ll' ϕ_λ(r_l) D^σ_ll' V_ll' ϕ_κ(r_l') + m (S D^σ S)_λκ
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
      REAL(KIND=dp)                                      :: e_grid, madelung_scale, t1, trace_D_K
      TYPE(coulomb_operator_type)                        :: coulomb
      TYPE(cp_fm_type)                                   :: fm_D
      TYPE(dbcsr_p_type), ALLOCATABLE, DIMENSION(:)      :: matrix_K_p
      TYPE(dbcsr_type)                                   :: matrix_M_inverse, matrix_S, matrix_VM
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:)        :: matrix_D
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:), &
         TARGET                                          :: matrix_K

      CALL timeset(routineN, handle)

      t1 = m_walltime()
      u = bs_env%unit_nr
      n_spin = bs_env%n_spin

      ! v of E^EXX: Coulomb (molecule, 3D) or the truncated Coulomb operator (1D, 2D)
      IF (bs_env%do_periodic .AND. COUNT(bs_env%periodic /= 0) < 3) THEN
         coulomb = bs_env%trunc_coulomb
      ELSE
         coulomb%potential_type = do_potential_coulomb
      END IF

      ! M⁺ and V M⁺ in the column layout of Z_lP
      CALL exchange_interaction_in_ri_basis(qs_env, bs_env%fm_Minv_Gamma, coulomb, bs_env%auto_ri, &
                                            bs_env%ri_rs%mat_Z_lP, matrix_M_inverse, matrix_VM, &
                                            madelung_scale, u)
      CALL dbcsr_filter(matrix_VM, bs_env%eps_filter)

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

      ! K^σ = −ϕᵀ [(ϕ D^σ ϕᵀ) ∘ (Z M⁺ V M⁺ Zᵀ)] ϕ, one pass over the grid panels for all spins
      CALL choose_grid_block_batches(bs_env%ri_rs, bs_env%para_env, cutoff=0.0_dp, unit_nr=u)
      CALL exchange_matrix_gamma(bs_env%ri_rs, matrix_D, matrix_M_inverse, matrix_VM, matrix_K_p, &
                                 -1.0_dp, bs_env%eps_filter, bs_env%para_env)
      CALL dbcsr_release(matrix_M_inverse)
      CALL dbcsr_release(matrix_VM)

      ! E^EXX = (g_s/2) Σ_σ Tr[D^σ K^σ], with K^σ += m S D^σ S in 2D and 3D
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
         WRITE (u, '(T2,A,T57,A,F7.1,A)') 'Computed E^EXX,', ' Execution time', m_walltime() - t1, ' s'
         CALL m_flush(u)
      END IF

      CALL timestop(handle)

   END SUBROUTINE exact_exchange_energy_gamma

! **************************************************************************************************
!> \brief RPA correlation energy at q = 0, E_c^RPA = Σ_j (w_j/8π) Σ_P [2 ln U_PP − ε_PP + 1],
!>        ε(iω_j) = Id + Aᵀ χ(iω_j) A = Uᵀ U, A = M⁺ Π Bᵀ, Bᵀ B = V (Π = 1 for a molecule)
!> \param qs_env QS environment
!> \param bs_env band-structure environment; χ_PQ(iτ) in mat_chi_Gamma_tau, V(0) in q0_corr%fm_V_zero
!> \param e_c_rpa E_c^RPA
! **************************************************************************************************
   SUBROUTINE rpa_correlation_energy_gamma(qs_env, bs_env, e_c_rpa)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(OUT)                         :: e_c_rpa

      CHARACTER(LEN=*), PARAMETER :: routineN = 'rpa_correlation_energy_gamma'

      INTEGER                                            :: handle, info, j_w, n_t, u
      REAL(KIND=dp)                                      :: rpa_integrand, t1
      TYPE(cp_fm_type)                                   :: fm_A, fm_chi, fm_eps, fm_work

      CALL timeset(routineN, handle)

      t1 = m_walltime()
      u = bs_env%unit_nr
      n_t = bs_env%num_time_freq_points

      IF (bs_env%do_periodic) THEN
         CALL cp_fm_create(fm_A, bs_env%fm_struct_RI_RI)
         ! A = M⁺ Π Bᵀ, Bᵀ B = V(0)
         CALL coulomb_factor_periodic(qs_env, bs_env, fm_A)
      ELSE
         ! A = M⁻¹ Bᵀ, Bᵀ B = (P|1/r|Q)
         CALL compute_coulomb_factors(bs_env, qs_env, fm_Minv_coulomb_factor=fm_A)
      END IF

      CALL cp_fm_create(fm_chi, bs_env%fm_struct_RI_RI)
      CALL cp_fm_create(fm_eps, bs_env%fm_struct_RI_RI)
      CALL cp_fm_create(fm_work, bs_env%fm_struct_RI_RI)

      e_c_rpa = 0.0_dp
      DO j_w = 1, n_t

         ! χ(iω_j) = Σ_i T^(τ→ω)_ji χ(iτ_i)
         CALL dbcsr_weighted_sum_to_fm(bs_env%mat_RI_RI%matrix, bs_env%mat_chi_Gamma_tau, &
                                       bs_env%time_frequency_grid%cosine_time_to_frequency( &
                                       j_w, 1:n_t), fm_chi)

         ! ε = Id + Aᵀ χ A = Uᵀ U and Σ_P [2 ln U_PP − ε_PP + 1]
         CALL dielectric_matrix_cholesky(fm_chi, fm_A, fm_work, fm_eps, info, symmetrize=.TRUE., &
                                         rpa_integrand=rpa_integrand)
         IF (info /= 0) THEN
            CALL cp_abort(__LOCATION__, "RI_RS_RPA: Cholesky factorization of the dielectric "// &
                          "matrix failed")
         END IF

         ! E_c^RPA = Σ_j (w_j/8π) Tr[ln ε − ε + Id]
         e_c_rpa = e_c_rpa + bs_env%time_frequency_grid%frequency_weights(j_w)*rpa_integrand/ &
                   (8.0_dp*pi)

      END DO

      CALL cp_fm_release(fm_A)
      CALL cp_fm_release(fm_chi)
      CALL cp_fm_release(fm_eps)
      CALL cp_fm_release(fm_work)

      IF (u > 0) THEN
         WRITE (u, '(T2,A,T57,A,F7.1,A)') 'Computed E_c^RPA,', ' Execution time', m_walltime() - t1, ' s'
         CALL m_flush(u)
      END IF

      CALL timestop(handle)

   END SUBROUTINE rpa_correlation_energy_gamma

! **************************************************************************************************
!> \brief Coulomb factor A = M⁺ Π Bᵀ = M⁺ Bᵀ − (M⁺ ĉ)(B ĉ)ᵀ, Π = 1 − ĉ ĉᵀ, ĉ = c/|c|, c_P = ∫φ_P,
!>        with Bᵀ B = V(0) (3D) or Π V(0) Π (1D, 2D)
!> \param qs_env QS environment
!> \param bs_env band-structure environment; V(0) in q0_corr%fm_V_zero (unchanged)
!> \param fm_A A = M⁺ Π Bᵀ, created by the caller
! **************************************************************************************************
   SUBROUTINE coulomb_factor_periodic(qs_env, bs_env, fm_A)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_A

      CHARACTER(LEN=*), PARAMETER :: routineN = 'coulomb_factor_periodic'

      INTEGER                                            :: handle, i_col, i_row, n_RI, ncol_local, &
                                                            nrow_local, u
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: c_V_c
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: B_c, c_hat, Minv_c, V_c
      TYPE(cp_fm_type)                                   :: fm_B, fm_V

      CALL timeset(routineN, handle)

      u = bs_env%unit_nr
      n_RI = bs_env%n_RI

      ! ĉ = c/|c|, c_P = ∫φ_P; with AUTO_RI c_p = Σ_P U_Pp c_P of the reference functions φ_P
      ALLOCATE (c_hat(n_RI, 1))
      CALL q0_corr_ri_charge_vector(qs_env, bs_env, c_hat(:, 1))

      CALL cp_fm_create(fm_V, bs_env%fm_struct_RI_RI)
      CALL cp_fm_to_fm(bs_env%q0_corr%fm_V_zero, fm_V)
      CALL cp_fm_get_info(fm_V, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      IF (COUNT(bs_env%periodic /= 0) < 3) THEN
         ! Π V Π = V − ĉ (V ĉ)ᵀ − (V ĉ) ĉᵀ + (ĉᵀ V ĉ) ĉ ĉᵀ
         ALLOCATE (V_c(n_RI, 1))
         CALL q0_corr_fm_times_rep('N', fm_V, c_hat, V_c)
         c_V_c = SUM(c_hat(:, 1)*V_c(:, 1))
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

      ! Bᵀ B = V (Cholesky, or V_+^½ of the positive eigenvalues)
      CALL cp_fm_create(fm_B, bs_env%fm_struct_RI_RI)
      CALL fm_sqrt(fm_V, fm_B, unit_nr=u)
      CALL cp_fm_release(fm_V)

      ! A = M⁺ Bᵀ − (M⁺ ĉ)(B ĉ)ᵀ
      ALLOCATE (Minv_c(n_RI, 1), B_c(n_RI, 1))
      CALL q0_corr_fm_times_rep('N', bs_env%fm_Minv_Gamma, c_hat, Minv_c)
      CALL q0_corr_fm_times_rep('N', fm_B, c_hat, B_c)
      CALL parallel_gemm('N', 'T', n_RI, n_RI, n_RI, 1.0_dp, bs_env%fm_Minv_Gamma, fm_B, &
                         0.0_dp, fm_A)
      CALL cp_fm_get_info(fm_A, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         DO i_row = 1, nrow_local
            fm_A%local_data(i_row, i_col) = fm_A%local_data(i_row, i_col) - &
                                            Minv_c(row_indices(i_row), 1)*B_c(col_indices(i_col), 1)
         END DO
      END DO
      CALL cp_fm_release(fm_B)
      DEALLOCATE (c_hat, Minv_c, B_c)

      CALL timestop(handle)

   END SUBROUTINE coulomb_factor_periodic

END MODULE rpa_ri_rs_gamma
