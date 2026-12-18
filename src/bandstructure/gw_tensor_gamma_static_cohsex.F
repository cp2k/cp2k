!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Static COHSEX band structure in the tensor-based large-cell Γ-point GW code:
!>        COHSEX DIAGONAL (diagonal energies) or COHSEX QP_UPDATE (canonical energies and MOs)
!> \author Ritaj Tyagi
!> \date Jan 2025
! **************************************************************************************************
MODULE gw_tensor_Gamma_static_cohsex
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_fm_basic_linalg,              ONLY: cp_fm_scale_and_add,&
                                              cp_fm_transpose
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_type
   USE dbt_api,                         ONLY: dbt_type
   USE gw_gamma_q0_corr,                ONLY: q0_corr_add_mo_diag_to_ao,&
                                              q0_corr_ao_head_sigma
   USE gw_gamma_q0_corr_types,          ONLY: q0_corr_bulk
   USE gw_tensor_Gamma,                 ONLY: compute_Sigma_c_occ_vir,&
                                              create_mat_for_Sigma_c,&
                                              destroy_mat_Sigma_c,&
                                              get_Sigma_x,&
                                              get_mat_chi_Gamma_tau,&
                                              print_skipping
   USE gw_tensor_Gamma_3c,              ONLY: store_3c_finish,&
                                              store_3c_init
   USE gw_tensor_Gamma_q0_corr,         ONLY: tensor_q0_corr_prepare,&
                                              tensor_q0_corr_sigma_shifts
   USE gw_utils,                        ONLY: de_init_bs_env
   USE gw_utils_compute_V_and_W,        ONLY: compute_W_MIC_freq_zero_Gamma,&
                                              compute_W_freq_zero,&
                                              delete_unnecessary_files
   USE gw_utils_static_cohsex,          ONLY: cite_static_cohsex,&
                                              read_Sigma_c_freq_zero,&
                                              static_cohsex_QP_energies,&
                                              write_Sigma_c_freq_zero
   USE kinds,                           ONLY: dp
   USE machine,                         ONLY: m_walltime
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE qs_environment_types,            ONLY: qs_environment_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_tensor_Gamma_static_cohsex'

   PUBLIC :: gw_calc_tensor_Gamma_static_cohsex

CONTAINS

! **************************************************************************************************
!> \brief Perform static COHSEX band structure calculation
!> \param qs_env ...
!> \param bs_env ...
!> \par History
!>    * 12.2024 created [Ritaj Tyagi]
! **************************************************************************************************
   SUBROUTINE gw_calc_tensor_Gamma_static_cohsex(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gw_calc_tensor_Gamma_static_cohsex'

      INTEGER                                            :: handle, ispin
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_Sigma_c_Gamma, fm_Sigma_x_Gamma, &
                                                            fm_W_MIC_freq_zero

      CALL timeset(routineN, handle)

      CALL cite_static_cohsex(bs_env)

      IF (bs_env%Sigma_c_freq_zero_exists) THEN

         ! restart: Σ^c_λσ(iω=0,k=0) from file; χ and W are not needed
         CALL read_Sigma_c_freq_zero(bs_env, fm_Sigma_c_Gamma)

      ELSE

         ! G^occ_µλ(i|τ|,k=0) = sum_n^occ C_µn(k=0) e^(-|(ϵ_nk=0-ϵ_F)τ|) C_λn(k=0)
         ! G^vir_µλ(i|τ|,k=0) = sum_n^vir C_µn(k=0) e^(-|(ϵ_nk=0-ϵ_F)τ|) C_λn(k=0)
         ! χ_PQ(iτ,k=0) = sum_λν [sum_µ (µν|P) G^occ_µλ(i|τ|)] [sum_σ (σλ|Q) G^vir_σν(i|τ|)]
         ! (µν|P) kept (compressed) for the time points of χ and the Γ-point correction if they fit
         CALL store_3c_init(bs_env, bs_env%store_3c_chi, bs_env%n_intervals_i + bs_env%n_intervals_j)
         CALL get_mat_chi_Gamma_tau(bs_env, qs_env, bs_env%mat_chi_Gamma_tau)

         ! χ_PQ(iτ,k=0) -> χ_PQ(iω=0,k=0) -> W_f(iω=0) = M⁺ W(q = 0, iω=0) M⁺; periodic cell:
         ! + Γ-point correction at ω = 0 (1D, 2D: ΔW(0), 3D: sphere tail; none for a GPW slab)
         CALL get_W_MIC_freq_zero(bs_env, qs_env, bs_env%mat_chi_Gamma_tau, fm_W_MIC_freq_zero)
         CALL store_3c_finish(bs_env, bs_env%store_3c_chi)

         ! Σ^c_λσ(iω=0,k=0) = 1/2 sum_n sgn(ϵ_n - ϵ_F) sum_νQ [sum_P (νσ|P) W_PQ(iω=0)]
         !                    [sum_µ (λµ|Q) C_µn C_νn]; written to the Σ^c(iω=0) restart file
         ! Γ-point W in 3D: + sum_n (SC)_λn ΔΣ^c_n(iω=0) (SC)_σn (head and wings)
         ! (νσ|P) and (λµ|Q) kept (compressed) for the spins and the Γ-point shifts if they fit
         CALL store_3c_init(bs_env, bs_env%store_3c_W, bs_env%n_intervals_i)
         CALL store_3c_init(bs_env, bs_env%store_3c_Sigma, bs_env%n_intervals_j)
         CALL get_Sigma_c(bs_env, qs_env, fm_W_MIC_freq_zero, fm_Sigma_c_Gamma)
         CALL store_3c_finish(bs_env, bs_env%store_3c_W, bs_env%store_3c_Sigma)
         ! GPW slab: head and zone remainder of the Γ-point correction in the AO basis (no 2D term in
         ! W_f(0)), Σ^c_λσ += 1/2 sum_n K^(n)(A(λ),A(σ)) [E^n (G^vir − G^occ) E^n]_λσ
         IF (bs_env%q0_corr%ao_head) THEN
            DO ispin = 1, bs_env%n_spin
               CALL q0_corr_ao_head_sigma(bs_env, 1, 0.0_dp, ispin, fm_Sigma_c_Gamma(ispin), &
                                          fm_Sigma_c_Gamma(ispin), 0.5_dp)
            END DO
         END IF
         CALL write_Sigma_c_freq_zero(bs_env, qs_env, fm_Sigma_c_Gamma)

      END IF

      ! D_µν = sum_n^occ C_µn(k=0) C_νn(k=0), V^trunc_PQ = sum_cell_R <φ_P,0|V^trunc|φ_Q,R>
      ! Σ^x_λσ(k=0) = sum_νQ [sum_P (νσ|P) V^trunc_PQ] [sum_µ (λµ|Q) D_µν)]
      CALL get_Sigma_x(bs_env, qs_env, fm_Sigma_x_Gamma)

      ! Σ^c_λσ(k=0) -> Σ^c_nn(ϵ,k); ϵ_nk^GW = ϵ_nk^DFT + Σ^c_nn(ϵ,k) + Σ^x_nn(k) - v^xc_nn(k)
      CALL static_cohsex_QP_energies(bs_env, qs_env, fm_Sigma_x_Gamma, fm_Sigma_c_Gamma)

      CALL de_init_bs_env(bs_env)

      CALL timestop(handle)

   END SUBROUTINE gw_calc_tensor_Gamma_static_cohsex

! **************************************************************************************************
!> \brief Static screened Coulomb interaction at iω = 0, in real arithmetic at k = 0:
!>          χ_PQ(iω=0) = sum_i w^0_i χ_PQ(iτ_i)   (w^0: time weights at zero frequency)
!>          ε(0) = Id + Aᵀ χ(0) A,   W_f(iω=0) = M⁺ W(0) M⁺ = A (ε⁻¹(0) − Id) Aᵀ,   A = M⁺ Bᵀ, Bᵀ B = V
!>        Periodic cell: plus the Γ-point correction at ω = 0 (1D, 2D: M⁺_c ΔW(0) M⁺_c; 3D:
!>        (1/ε_0(0) − 1) M⁺ K M⁺; 3D head and wings go to Σ^c, get_Sigma_c), prepared on the static
!>        frequency set with the wing projection (Zᵀ X)(0) = sum_t w^0_t (Zᵀ X)(iτ_t); no W(iτ), no
!>        W restart files. Molecule: compute_W_freq_zero.
!> \param bs_env ...
!> \param qs_env ...
!> \param mat_chi_Gamma_tau χ_PQ(iτ,k=0); deallocated here
!> \param fm_W_MIC_freq_zero W_f(iω=0), allocated here
! **************************************************************************************************
   SUBROUTINE get_W_MIC_freq_zero(bs_env, qs_env, mat_chi_Gamma_tau, fm_W_MIC_freq_zero)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_chi_Gamma_tau
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_MIC_freq_zero

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_W_MIC_freq_zero'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      IF (bs_env%gamma_point_W) THEN
         ! Γ-point correction set-up at ω = 0: response, kernel tables (1D, 2D) or coefficients and
         ! the sphere-tail operator (3D)
         CALL tensor_q0_corr_prepare(qs_env, bs_env, mat_chi_Gamma_tau)
         CPASSERT(bs_env%q0_corr%static)
         ! W_f(iω=0) = A (ε⁻¹(0) − Id) Aᵀ + Γ-point correction at ω = 0
         CALL compute_W_MIC_freq_zero_Gamma(bs_env, qs_env, mat_chi_Gamma_tau, fm_W_MIC_freq_zero)
      ELSE
         CALL compute_W_freq_zero(bs_env, qs_env, mat_chi_Gamma_tau, fm_W_MIC_freq_zero)
      END IF

      CALL timestop(handle)

   END SUBROUTINE get_W_MIC_freq_zero

! **************************************************************************************************
!> \brief Static COHSEX correlation self-energy at the Γ-point in the AO basis,
!>          Σ^c_λσ = 1/2 sum_n sgn(ϵ_n - ϵ_F) sum_νQ [sum_P (νσ|P) W_PQ(iω=0)] [sum_µ (λµ|Q) C_µn C_νn]
!>                 = 1/2 (Σ^neg_λσ(iτ=0) + Σ^pos_λσ(iτ=0))   with W = W_f(iω=0),
!>        i.e. the occupied and virtual self-energy parts of G0W0 at τ = 0 (compute_Sigma_c_occ_vir),
!>        symmetrized. The Γ-point W in 3D adds the head and wings of the Γ-point correction
!>        (q0_corr_sigma_shifts, static frequency set: Ŵ_nm evaluated directly at ω = 0) as an
!>        orbital-diagonal shift,
!>          Σ^c_λσ += sum_n (SC)_λn ΔΣ^c_n(iω=0) (SC)_σn,
!>          ΔΣ^c_n(iω=0) = 1/2 sum_m sgn(ϵ_m - ϵ_F) Ŵ_nm(iω=0)
!> \param bs_env ...
!> \param qs_env ...
!> \param fm_W_MIC_freq_zero ...
!> \param fm_Sigma_c_Gamma ...
! **************************************************************************************************
   SUBROUTINE get_Sigma_c(bs_env, qs_env, fm_W_MIC_freq_zero, fm_Sigma_c_Gamma)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_W_MIC_freq_zero, fm_Sigma_c_Gamma

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_Sigma_c'

      INTEGER                                            :: handle, ispin
      LOGICAL                                            :: add_gamma_shift
      REAL(KIND=dp)                                      :: t1
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dSigma_static
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mat_Sigma_neg, mat_Sigma_pos
      TYPE(dbt_type)                                     :: t_2c_Gocc, t_2c_Gvir, t_2c_Sigma_neg, &
                                                            t_2c_Sigma_pos, t_2c_W, t_3c_x_W

      CALL timeset(routineN, handle)

      ! 3D Γ-point W: ΔΣ^c_n(iω=0) per spin, directly at ω = 0
      add_gamma_shift = bs_env%gamma_point_W .AND. bs_env%q0_corr%geometry == q0_corr_bulk
      IF (add_gamma_shift) THEN
         CALL tensor_q0_corr_sigma_shifts(qs_env, bs_env, dSigma_static=dSigma_static)
      END IF

      CALL create_mat_for_Sigma_c(bs_env, t_2c_Gocc, t_2c_Gvir, t_2c_W, t_2c_Sigma_neg, &
                                  t_2c_Sigma_pos, t_3c_x_W, mat_Sigma_neg, mat_Sigma_pos)

      ALLOCATE (fm_Sigma_c_Gamma(bs_env%n_spin))
      DO ispin = 1, bs_env%n_spin

         t1 = m_walltime()

         ! Σ^neg(iτ=0) = -G^occ(0) W_f(iω=0),  Σ^pos(iτ=0) = G^vir(0) W_f(iω=0)
         CALL compute_Sigma_c_occ_vir(bs_env, qs_env, 0.0_dp, ispin, fm_W_MIC_freq_zero(1), &
                                      t_2c_Gocc, t_2c_Gvir, t_2c_W, t_2c_Sigma_neg, &
                                      t_2c_Sigma_pos, t_3c_x_W, mat_Sigma_neg(1, ispin)%matrix, &
                                      mat_Sigma_pos(1, ispin)%matrix, count_skipped=.FALSE.)

         ! Σ^c = 1/2 (Σ^neg + Σ^pos), symmetrized
         CALL cp_fm_create(fm_Sigma_c_Gamma(ispin), bs_env%fm_s_Gamma%matrix_struct)
         CALL copy_dbcsr_to_fm(mat_Sigma_neg(1, ispin)%matrix, fm_Sigma_c_Gamma(ispin))
         CALL copy_dbcsr_to_fm(mat_Sigma_pos(1, ispin)%matrix, bs_env%fm_work_mo(1))
         CALL cp_fm_scale_and_add(0.5_dp, fm_Sigma_c_Gamma(ispin), 0.5_dp, bs_env%fm_work_mo(1))
         CALL cp_fm_transpose(fm_Sigma_c_Gamma(ispin), bs_env%fm_work_mo(1))
         CALL cp_fm_scale_and_add(0.5_dp, fm_Sigma_c_Gamma(ispin), 0.5_dp, bs_env%fm_work_mo(1))

         ! Σ^c_λσ += sum_n (SC)_λn ΔΣ^c_n(iω=0) (SC)_σn, before the restart file is written
         IF (add_gamma_shift) THEN
            CALL q0_corr_add_mo_diag_to_ao(bs_env, ispin, dSigma_static(:, ispin), &
                                           fm_Sigma_c_Gamma(ispin))
         END IF

         IF (bs_env%unit_nr > 0) THEN
            WRITE (bs_env%unit_nr, '(T2,A,T55,A,F10.1,A)') &
               'Computed Σ^c(k=0),', ' Execution time', m_walltime() - t1, ' s'
         END IF

      END DO

      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(A)') ' '
      IF (add_gamma_shift) DEALLOCATE (dSigma_static)

      CALL print_skipping(bs_env)

      CALL destroy_mat_Sigma_c(t_2c_Gocc, t_2c_Gvir, t_2c_W, t_2c_Sigma_neg, t_2c_Sigma_pos, &
                               t_3c_x_W, fm_W_MIC_freq_zero, mat_Sigma_neg, mat_Sigma_pos)

      CALL delete_unnecessary_files(bs_env)

      CALL timestop(handle)

   END SUBROUTINE get_Sigma_c

END MODULE gw_tensor_Gamma_static_cohsex
