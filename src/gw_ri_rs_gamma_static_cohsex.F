!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Static COHSEX band structure with the RI-RS approximation, for molecules and for large
!>        periodic cells at the Γ-point (PERIODIC X, Y, Z, XY, XZ, YZ or XYZ, no k-points in the
!>        SCF):
!>
!>          χ_PQ(iτ)  = Σ_ll' Z_lP [(ϕ G^occ(iτ) ϕᵀ)_ll' ∘ (ϕ G^vir(iτ) ϕᵀ)_ll'] Z_l'Q
!>          χ_PQ(0)   = Σ_t w⁰_t χ_PQ(iτ_t)
!>          molecule:  W_f(0) = M⁻¹ W^c(0) M⁻¹ = A (ε⁻¹(0) − 1) Aᵀ,
!>                     ε(0) = 1 + Aᵀ χ(0) A,  A = M⁻¹ Bᵀ,  Bᵀ B = V (bare Coulomb)
!>          periodic:  W_f(0) = A (ε⁻¹(0) − 1) Aᵀ + Γ-point correction at ω = 0,
!>                     ε(0) = 1 + Aᵀ χ(0) A,  A = M⁺(0) Bᵀ,  Bᵀ B = V(0)
!>          Σ^x_λσ    = −Σ_ll' ϕ_λ(r_l) [(ϕ D ϕᵀ)_ll' ∘ (Z V^tr Zᵀ)_ll'] ϕ_σ(r_l')
!>          Σ^c_λσ(0) = ½ Σ_ll' ϕ_λ(r_l) [(ϕ (G^vir − G^occ) ϕᵀ)_ll' ∘ (Z W_f(0) Zᵀ)_ll'] ϕ_σ(r_l')
!>          3D:  Σ^c_λσ(0) += Σ_n (S C)_λn ΔΣ^c_n(0) (S C)_σn,  ΔΣ^c_n(0) = ½ Σ_m sgn(ϵ_m − ϵ_F) Ŵ_nm(0)
!>          H^QP_mn(k) = ϵ_n δ_mn + Σ^x_mn − v^xc_mn + α_mn Σ^c_mn   (occ-vir blocks zero)
!>
!>        G^occ/vir = Σ_n^occ/vir C_n e^(−|(ϵ_n − ϵ_F) τ|) C_nᵀ; the same physics and output as the
!>        tensor-based static COHSEX (with the Γ-point W for periodic cells), with the
!>        contractions on the RI-RS grid.
!> \author Ritaj Tyagi
! **************************************************************************************************
MODULE gw_ri_rs_Gamma_static_cohsex
   USE cp_fm_struct,                    ONLY: cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_release,&
                                              cp_fm_type
   USE gw_ri_rs_Gamma,                  ONLY: gamma_only_gamma_corr_setup,&
                                              gamma_only_memory_estimate,&
                                              gamma_only_peak_estimate,&
                                              gamma_only_release_work_matrices,&
                                              gamma_only_restore_work_matrices
   USE gw_ri_rs_Gamma_q0_corr,          ONLY: gamma_corr_add_mo_diag_to_ao,&
                                              gamma_corr_sigma_shifts
   USE gw_ri_rs_chi_sigma_kernels,      ONLY: compute_Sigma_c_static,&
                                              compute_Sigma_x,&
                                              get_mat_chi_Gamma_tau
   USE gw_ri_rs_non_periodic,           ONLY: print_ri_rs_memory_estimate
   USE gw_tensor_Gamma,                 ONLY: delete_unnecessary_files
   USE gw_utils,                        ONLY: de_init_bs_env
   USE gw_utils_compute_V_and_W,        ONLY: compute_W_MIC_freq_zero_Gamma,&
                                              compute_W_freq_zero
   USE gw_utils_static_cohsex,          ONLY: cite_static_cohsex,&
                                              read_Sigma_c_freq_zero,&
                                              static_cohsex_QP_energies,&
                                              write_Sigma_c_freq_zero
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_print_mem_per_rank
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE qs_environment_types,            ONLY: qs_environment_type
   USE ri_rs_setup,                     ONLY: build_ri_rs_grid_and_Z_lP_gamma
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_Gamma_static_cohsex'

   PUBLIC :: gw_calc_ri_rs_Gamma_static_cohsex, gw_calc_ri_rs_non_periodic_static_cohsex

CONTAINS

! **************************************************************************************************
!> \brief Static COHSEX (COHSEX DIAGONAL or QP_UPDATE) with the RI-RS approximation at the Γ-point
!>        of a periodic cell:
!>          W_f(0) = A (ε⁻¹(0) − 1) Aᵀ + Γ-point correction at ω = 0,  A = M⁺(0) Bᵀ,
!>          χ(0) = Σ_t w⁰_t χ(iτ_t)  (3D: head and wings as an orbital-diagonal shift of Σ^c(0))
!>        Σ^c(0), Σ^x and H^QP as in the module description.
!> \param qs_env QS environment (cell, basis sets, integrals, input)
!> \param bs_env band-structure environment containing the GW parameters, MOs and grids
! **************************************************************************************************
   SUBROUTINE gw_calc_ri_rs_Gamma_static_cohsex(qs_env, bs_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gw_calc_ri_rs_Gamma_static_cohsex'

      INTEGER                                            :: handle, ispin
      REAL(KIND=dp)                                      :: dense_GB, panels_GB
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dSigma_static
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_ao
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_Sigma_c_Gamma, fm_W_MIC_freq_zero

      CALL timeset(routineN, handle)

      CALL cite_static_cohsex(bs_env)

      ! ==============================================================================
      ! 1. Set-up as in gw_calc_ri_rs_Gamma: release of unused work matrices, dense
      !    estimate, RI-RS grid r_l, ϕ_µ(r_l), Z_lP (Σ_l' D_ll' Z_l'P = d_lP), gamma_corr_init,
      !    memory and peak estimates
      ! ==============================================================================
      NULLIFY (fm_struct_ao)
      CALL gamma_only_release_work_matrices(bs_env, fm_struct_ao)
      CALL gamma_only_memory_estimate(qs_env, bs_env, dense_GB)
      CALL build_ri_rs_grid_and_Z_lP_gamma(qs_env, bs_env)
      CALL print_ri_rs_memory_estimate(bs_env, panels_GB=panels_GB)
      CALL mp_print_mem_per_rank(bs_env%para_env, bs_env%unit_nr, &
                                 label='Memory per MPI process after computing Z_lP:')
      CALL gamma_only_peak_estimate(bs_env, dense_GB, panels_GB)

      IF (bs_env%Sigma_c_freq_zero_exists) THEN

         ! restart: Σ^c_λσ(iω=0,k=0) from file (3D shift included); χ and W are not needed
         CALL read_Sigma_c_freq_zero(bs_env, fm_Sigma_c_Gamma)

      ELSE

         ! ===========================================================================
         ! 2. χ_PQ(iτ) = Σ_ll' Z_lP [G^occ_ll'(i|τ|) ∘ G^vir_ll'(i|τ|)] Z_l'Q
         ! ===========================================================================
         CALL get_mat_chi_Gamma_tau(bs_env, bs_env%mat_chi_Gamma_tau, &
                                    cutoff=bs_env%ri_rs%cutoff_radius_v_w)

         ! ===========================================================================
         ! 3. Γ-point correction at ω = 0: S_αβ(0), T_Pα(0) from Y(0) = Σ_t w⁰_t Y(iτ_t),
         !    X(0) = Σ_t w⁰_t X(iτ_t); 1D, 2D kernel tables, 3D coefficients and tail operator
         ! ===========================================================================
         CALL gamma_only_gamma_corr_setup(qs_env, bs_env)
         CPASSERT(bs_env%ri_rs%gamma_corr%static)

         ! ===========================================================================
         ! 4. W_f(0) = A (ε⁻¹(0) − 1) Aᵀ + M⁺_c ΔW(0) M⁺_c (1D, 2D) or (1/ε_0(0) − 1) M⁺ K M⁺ (3D);
         !    χ(iτ) is released
         ! ===========================================================================
         CALL compute_W_MIC_freq_zero_Gamma(bs_env, qs_env, bs_env%mat_chi_Gamma_tau, &
                                            fm_W_MIC_freq_zero)

         ! 5. Σ^c_λσ(0) from W_f(0)
         CALL ri_rs_Sigma_c_freq_zero(bs_env, fm_W_MIC_freq_zero, fm_Sigma_c_Gamma)

         ! ===========================================================================
         ! 6. 3D: head and wings as the orbital-diagonal shift (grid route of the wing potential)
         !      ΔΣ^c_n(0) = ½ Σ_m sgn(ϵ_m − ϵ_F) Ŵ_nm(iω=0)
         !      Σ^c_λσ(0) += Σ_n (S C)_λn ΔΣ^c_n(0) (S C)_σn
         ! ===========================================================================
         IF (bs_env%ri_rs%gamma_corr%bulk) THEN
            CALL gamma_corr_sigma_shifts(bs_env, dSigma_static=dSigma_static)
            DO ispin = 1, bs_env%n_spin
               CALL gamma_corr_add_mo_diag_to_ao(bs_env, ispin, dSigma_static(:, ispin), &
                                                 fm_Sigma_c_Gamma(ispin))
            END DO
            DEALLOCATE (dSigma_static)
         END IF

         CALL write_Sigma_c_freq_zero(bs_env, qs_env, fm_Sigma_c_Gamma)

      END IF

      ! 7., 8. Σ^x and H^QP at the band/DOS k-points
      CALL ri_rs_Sigma_x_and_QP_energies(qs_env, bs_env, fm_Sigma_c_Gamma)

      ! recreate the AO and RI work matrices released at the start
      CALL gamma_only_restore_work_matrices(bs_env, fm_struct_ao)

      CALL de_init_bs_env(qs_env, bs_env)

      CALL timestop(handle)

   END SUBROUTINE gw_calc_ri_rs_Gamma_static_cohsex

! **************************************************************************************************
!> \brief Static COHSEX (COHSEX DIAGONAL or QP_UPDATE) with the RI-RS approximation for a molecule:
!>          W_f(0) = A (ε⁻¹(0) − 1) Aᵀ,  ε(0) = 1 + Aᵀ χ(0) A,  A = M⁻¹ Bᵀ,  Bᵀ B = V,
!>          χ(0) = Σ_t w⁰_t χ(iτ_t)
!>        Σ^c(0), Σ^x and H^QP as in the module description.
!> \param qs_env QS environment (basis sets, integrals, input)
!> \param bs_env band-structure environment containing the GW parameters, MOs and grids
! **************************************************************************************************
   SUBROUTINE gw_calc_ri_rs_non_periodic_static_cohsex(qs_env, bs_env)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gw_calc_ri_rs_non_periodic_static_cohsex'

      INTEGER                                            :: handle
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_Sigma_c_Gamma, fm_W_freq_zero

      CALL timeset(routineN, handle)

      CALL cite_static_cohsex(bs_env)

      ! ==============================================================================
      ! 1. Set-up: RI-RS grid r_l, ϕ_µ(r_l), Z_lP (Σ_l' D_ll' Z_l'P = d_lP) and memory estimate
      ! ==============================================================================
      CALL build_ri_rs_grid_and_Z_lP_gamma(qs_env, bs_env)
      CALL print_ri_rs_memory_estimate(bs_env)
      CALL mp_print_mem_per_rank(bs_env%para_env, bs_env%unit_nr, &
                                 label='Memory per MPI process after computing Z_lP:')

      IF (bs_env%Sigma_c_freq_zero_exists) THEN

         ! restart: Σ^c_λσ(iω=0) from file; χ and W are not needed
         CALL read_Sigma_c_freq_zero(bs_env, fm_Sigma_c_Gamma)

      ELSE

         ! ===========================================================================
         ! 2. χ_PQ(iτ) = Σ_ll' Z_lP [G^occ_ll'(i|τ|) ∘ G^vir_ll'(i|τ|)] Z_l'Q
         ! ===========================================================================
         CALL get_mat_chi_Gamma_tau(bs_env, bs_env%mat_chi_Gamma_tau, &
                                    cutoff=bs_env%ri_rs%cutoff_radius_v_w)

         ! ===========================================================================
         ! 3. χ_PQ(0) = Σ_t w⁰_t χ_PQ(iτ_t), ε(0) = 1 + Aᵀ χ(0) A,
         !    W_f(0) = A (ε⁻¹(0) − 1) Aᵀ, A = M⁻¹ Bᵀ, Bᵀ B = V; χ(iτ) is released
         ! ===========================================================================
         CALL compute_W_freq_zero(bs_env, qs_env, bs_env%mat_chi_Gamma_tau, fm_W_freq_zero)

         ! 4. Σ^c_λσ(0) from W_f(0)
         CALL ri_rs_Sigma_c_freq_zero(bs_env, fm_W_freq_zero, fm_Sigma_c_Gamma)

         CALL write_Sigma_c_freq_zero(bs_env, qs_env, fm_Sigma_c_Gamma)

      END IF

      ! 5., 6. Σ^x and H^QP
      CALL ri_rs_Sigma_x_and_QP_energies(qs_env, bs_env, fm_Sigma_c_Gamma)

      CALL de_init_bs_env(qs_env, bs_env)

      CALL timestop(handle)

   END SUBROUTINE gw_calc_ri_rs_non_periodic_static_cohsex

! **************************************************************************************************
!> \brief Σ^c_λσ(0) = ½ Σ_ll' ϕ_λ(r_l) [(ϕ (G^vir − G^occ) ϕᵀ)_ll' ∘ (Z W_f(0) Zᵀ)_ll'] ϕ_σ(r_l'),
!>        symmetrized; W_f(0) is released.
!> \param bs_env band-structure environment
!> \param fm_W_freq_zero W_f(iω = 0); released here
!> \param fm_Sigma_c_Gamma Σ^c_λσ(iω = 0), one per spin; allocated here
! **************************************************************************************************
   SUBROUTINE ri_rs_Sigma_c_freq_zero(bs_env, fm_W_freq_zero, fm_Sigma_c_Gamma)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_freq_zero, fm_Sigma_c_Gamma

      CALL compute_Sigma_c_static(bs_env, fm_W_freq_zero(1), fm_Sigma_c_Gamma, &
                                  cutoff=bs_env%ri_rs%cutoff_radius_v_w)
      CALL cp_fm_release(fm_W_freq_zero)

   END SUBROUTINE ri_rs_Sigma_c_freq_zero

! **************************************************************************************************
!> \brief Σ^x and the quasiparticle energies:
!>          Σ^x_λσ(k=0) = −Σ_ll' ϕ_λ(r_l) [(ϕ D ϕᵀ)_ll' ∘ (Z V^tr Zᵀ)_ll'] ϕ_σ(r_l'),
!>          D = Σ_n^occ C_n C_nᵀ,
!>          H^QP_mn(k) = ϵ_n δ_mn + Σ^x_mn − v^xc_mn + α_mn Σ^c_mn at the band/DOS k-points,
!>          ϵ^DG = H^QP_nn (DIAGONAL) or the eigenvalues of H^QP (QP_UPDATE).
!> \param qs_env QS environment
!> \param bs_env band-structure environment
!> \param fm_Sigma_c_Gamma Σ^c_λσ(iω = 0), one per spin; released here
! **************************************************************************************************
   SUBROUTINE ri_rs_Sigma_x_and_QP_energies(qs_env, bs_env, fm_Sigma_c_Gamma)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_Sigma_c_Gamma

      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_Sigma_x_Gamma

      CALL compute_Sigma_x(bs_env, qs_env, fm_Sigma_x_Gamma, cutoff=bs_env%ri_rs%cutoff_radius_v_w)

      CALL delete_unnecessary_files(bs_env)

      ! releases Σ^x and Σ^c
      CALL static_cohsex_QP_energies(bs_env, qs_env, fm_Sigma_x_Gamma, fm_Sigma_c_Gamma)

   END SUBROUTINE ri_rs_Sigma_x_and_QP_energies

END MODULE gw_ri_rs_Gamma_static_cohsex
