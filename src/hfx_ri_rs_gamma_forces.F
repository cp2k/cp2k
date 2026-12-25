!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Forces and stress of the RI-RS Hartree-Fock exchange (HFX) of molecules and at the
!>        Γ-point. The exchange energy of hfx_ri_rs_gamma is
!>
!>          E_x = -(α s/2) Σ_σ Σ_ll' [Σ_μν ϕ_μ(r_l) P^σ_μν ϕ_ν(r_l')]² Σ_PQ Z_lP Ṽ_PQ Z_l'Q
!>                + (α s m/2) Σ_σ Σ_μνλκ P^σ_μν S_νλ P^σ_λκ S_κμ,
!>
!>          Ṽ_PQ = Σ_RS M⁺_PR V_RS M⁺_SQ
!>
!>        and depends on the geometry through ϕ_μ(r_l), Z_lP, M_PQ, V_PQ, S_μν and m.
!> \par History
!>      12.2026 created
! **************************************************************************************************
MODULE hfx_ri_rs_gamma_forces
   USE auto_ri_integrals,               ONLY: compute_contracted_RI_matrix,&
                                              copy_M_pq_AA_blocks
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_copy,&
                                              dbcsr_get_info,&
                                              dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_set,&
                                              dbcsr_type
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_scale_and_add,&
                                              cp_fm_transpose
   USE cp_fm_diag,                      ONLY: cp_fm_geeig
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE hfx_ri_rs_gamma,                 ONLY: ao_basis_overlap
   USE hfx_ri_rs_gamma_types,           ONLY: hfx_ri_rs_gamma_type
   USE hfx_ri_rs_kp,                    ONLY: add_hfx_forces_and_virial_to_fock_4c
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: fm_contract_ABA,&
                                              parallel_gemm
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_overlap,                      ONLY: build_overlap_force
   USE ri_rs_api,                       ONLY: dbcsr_to_rows_of_rank,&
                                              exchange_energy_derivatives_on_grid,&
                                              exchange_interaction_forces_stress,&
                                              forces_stress_from_ao_values_gamma,&
                                              forces_stress_from_fit_coefficients_gamma,&
                                              forces_stress_from_two_centre_integrals,&
                                              regularized_inverse_eigenvalues
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_gamma_forces'

   PUBLIC :: hfx_ri_rs_gamma_forces_stress, forces_stress_from_ri_rs_derivatives

CONTAINS

! **************************************************************************************************
!> \brief Adds the forces and the stress of the HFX energy to those of the Fock matrix. With a
!>        response density matrix P'^σ, E_x[P^σ] is replaced by E_x[P^σ] + Σ_σμν P'^σ_μν K^σ_μν, or
!>        by the second term alone. As in derivatives_four_center, rho_ao is P^σ + P'^σ for both
!>        terms and P^σ for the second term alone.
!> \param qs_env forces, virial and overlap
!> \param ri_rs_hfx RI-RS HFX data of the current geometry
!> \param rho_ao density matrix, indexed (spin, 1)
!> \param rho_ao_response P'^σ, may be not associated
!> \param hf_fraction fraction α of the HFX
!> \param potential_parameter interaction v (HF%INTERACTION_POTENTIAL)
!> \param use_virial the stress tensor is computed
!> \param response_only without E_x[P^σ]
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_gamma_forces_stress(qs_env, ri_rs_hfx, rho_ao, rho_ao_response, hf_fraction, &
                                            potential_parameter, use_virial, response_only)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: rho_ao_response
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      LOGICAL, INTENT(IN)                                :: use_virial, response_only

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_rs_gamma_forces_stress'

      INTEGER                                            :: handle, ispin, n_ao, n_l, n_RI, natom, &
                                                            nspins
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: grid_rows
      REAL(KIND=dp)                                      :: alpha_s, dE_dm, virial(3, 3)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dE_dphi, dE_dR, dE_dZ, FZ, phi, V, Z_lP, &
                                                            ZV
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: P, P_response
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env, blacs_env_rows
      TYPE(cp_fm_type)                                   :: dE_dV
      TYPE(mp_para_env_type), POINTER                    :: para_env

      IF (hf_fraction == 0.0_dp) RETURN
      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env, natom=natom)
      nspins = SIZE(rho_ao, 1)
      alpha_s = hf_fraction*MERGE(0.5_dp, 1.0_dp, nspins == 1)
      ALLOCATE (dE_dR(3, natom))
      dE_dR(:, :) = 0.0_dp
      virial(:, :) = 0.0_dp

      ! 1. ϕ_μ(r_l) and Z_lP of the grid points of this rank, P^σ_μν and P'^σ_μν
      NULLIFY (blacs_env_rows)
      CALL cp_blacs_env_create(blacs_env_rows, para_env, grid_2d=[para_env%num_pe, 1])
      CALL dbcsr_to_rows_of_rank(ri_rs_hfx%ri_rs%mat_phi_mu_l, blacs_env, blacs_env_rows, phi, &
                                 grid_rows)
      CALL dbcsr_to_rows_of_rank(ri_rs_hfx%ri_rs%mat_Z_lP, blacs_env, blacs_env_rows, Z_lP)
      n_ao = SIZE(phi, 2)
      ALLOCATE (P(n_ao, n_ao, nspins))
      DO ispin = 1, nspins
         CALL full_matrix(rho_ao(ispin, 1)%matrix, blacs_env, P(:, :, ispin))
      END DO
      IF (ASSOCIATED(rho_ao_response)) THEN
         ALLOCATE (P_response(n_ao, n_ao, nspins))
         DO ispin = 1, nspins
            CALL full_matrix(rho_ao_response(ispin)%matrix, blacs_env, P_response(:, :, ispin))
         END DO
         IF (.NOT. response_only) P(:, :, :) = P - P_response
      END IF

      ! 2. ∂E_x/∂ϕ_μ(r_l) and, with F_ll' = ∂E_x/∂W_ll', the derivatives
      !    ∂E_x/∂Z_lP = 2 Σ_Q [Σ_l' F_ll' Z_l'Q] Ṽ_QP and ∂E_x/∂Ṽ_PQ = Σ_l Z_lP Σ_l' F_ll' Z_l'Q
      n_l = SIZE(Z_lP, 1)
      n_RI = SIZE(Z_lP, 2)
      ALLOCATE (V(n_RI, n_RI), ZV(n_l, n_RI), dE_dZ(n_l, n_RI), FZ(n_l, n_RI), dE_dphi(n_l, n_ao))
      CALL full_matrix(ri_rs_hfx%matrix_V_aux, blacs_env, V)
      IF (n_l > 0) CALL dgemm("N", "N", n_l, n_RI, n_RI, 1.0_dp, Z_lP, n_l, V, n_RI, 0.0_dp, ZV, n_l)
      dE_dphi(:, :) = 0.0_dp
      CALL exchange_energy_derivatives_on_grid(para_env, phi, Z_lP, ZV, P, alpha_s, &
                                               response_only, dE_dphi, FZ, P_response)
      IF (n_l > 0) CALL dgemm("N", "N", n_l, n_RI, n_RI, 2.0_dp, FZ, n_l, V, n_RI, 0.0_dp, dE_dZ, n_l)
      CALL transposed_rows_times_rows(Z_lP, FZ, para_env, blacs_env, dE_dV)
      DEALLOCATE (FZ, V, ZV)

      ! 3. Term of the overlap, E = α s m Σ_σ [½ Σ P^σ S P^σ S + Σ P'^σ S P^σ S]
      dE_dm = 0.0_dp
      IF (ANY(ri_rs_hfx%ri_rs%cell%perd /= 0)) THEN
         CALL overlap_forces_stress(qs_env, P, alpha_s, ri_rs_hfx%madelung_scale, response_only, &
                                    dE_dm, dE_dR, P_response)
      END IF

      ! 4. dE/dR_A and -dE/dε_ij from the changes of ϕ_μ(r_l), Z_lP, M_PQ, V_PQ and m
      CALL forces_stress_from_ri_rs_derivatives(qs_env, ri_rs_hfx, potential_parameter, grid_rows, &
                                                phi, Z_lP, dE_dphi, dE_dZ, dE_dV, dE_dm, dE_dR, &
                                                virial)
      CALL cp_fm_release(dE_dV)
      CALL cp_blacs_env_release(blacs_env_rows)

      CALL para_env%sum(dE_dR)
      CALL para_env%sum(virial)
      CALL add_hfx_forces_and_virial_to_fock_4c(qs_env, dE_dR, virial, use_virial)

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_rs_gamma_forces_stress

! **************************************************************************************************
!> \brief Forces and stress of an energy E from its derivatives with respect to the RI-RS
!>        quantities. The parts of all ranks have to be summed.
!> \param qs_env cell, atoms and basis sets
!> \param ri_rs_hfx RI-RS HFX data of the current geometry
!> \param potential_parameter interaction v
!> \param grid_rows grid points l of this rank
!> \param phi ϕ_μ(r_l) of the grid points of this rank
!> \param Z_lP Z_lP of the grid points of this rank
!> \param dE_dphi ∂E/∂ϕ_μ(r_l); the changes of the fit coefficients are added
!> \param dE_dZ ∂E/∂Z_lP
!> \param dE_dV ∂E/∂Ṽ_PQ, symmetric
!> \param dE_dm ∂E/∂m with the factor m of the G = 0 term
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_ri_rs_derivatives(qs_env, ri_rs_hfx, potential_parameter, &
                                                   grid_rows, phi, Z_lP, dE_dphi, dE_dZ, dE_dV, &
                                                   dE_dm, dE_dR, virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      INTEGER, DIMENSION(:), INTENT(IN)                  :: grid_rows
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: phi, Z_lP
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: dE_dphi
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: dE_dZ
      TYPE(cp_fm_type), INTENT(IN)                       :: dE_dV
      REAL(KIND=dp), INTENT(IN)                          :: dE_dm
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_ri_rs_derivatives'

      INTEGER                                            :: handle
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: gamma_M, gamma_V

      CALL timeset(routineN, handle)

      ! 1. Z_lP from Σ_l' [D_ll' + λ δ_ll' max(D_ll, D_min)] Z_l'P = Σ_μν ϕ_μ(r_l) ϕ_ν(r_l) (μν|m|P)
      CALL forces_stress_from_fit_coefficients_gamma(ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, grid_rows, &
                                                     phi, Z_lP, dE_dZ, dE_dphi, dE_dR, virial)

      ! 2. ϕ_μ(r_l)
      CALL forces_stress_from_ao_values_gamma(ri_rs_hfx%ri_rs, grid_rows, dE_dphi, dE_dR, virial)

      ! 3. Ṽ_PQ = Σ_RS M⁺_PR V_RS M⁺_SQ:  Σ_PQ ∂E/∂Ṽ_PQ dṼ_PQ = Σ_PQ [Γ^M_PQ dM_PQ + Γ^V_PQ dV_PQ]
      CALL metric_and_interaction_derivatives(qs_env, ri_rs_hfx, dE_dV, gamma_M, gamma_V)

      ! 4. M_PQ = Σ_T (P|m|Q T)
      CALL forces_stress_from_two_centre_integrals(ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, &
                                                   ri_rs_hfx%ri_rs%ri_metric, 1.0_dp, gamma_M, &
                                                   dE_dR, virial)

      ! 5. V_PQ and m
      CALL exchange_interaction_forces_stress(qs_env, ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, &
                                              potential_parameter, gamma_V, dE_dm, dE_dR, virial)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_ri_rs_derivatives

! **************************************************************************************************
!> \brief Derivatives with respect to the RI metric M_PQ and the interaction V_PQ,
!>
!>          Γ^V_PQ = Σ_RS M⁺_PR Γ_RS M⁺_SQ,   Γ_RS = ∂E/∂Ṽ_RS,
!>          Γ^M_PQ = Σ_ij X_Pi X_Qj F_ij Σ_RS X_Ri [Σ_TU (Γ_RT M⁺_TU V_US + V_RT M⁺_TU Γ_US)] X_Sj
!>                   + δ_PQ (ε/n) ∂E/∂µ,
!>          F_ij = (µ² - λ_i λ_j)/[(λ_i² + µ²)(λ_j² + µ²)]
!>
!>        with M⁺_PQ = Σ_i X_Pi λ_i/(λ_i² + µ²) X_Qi, µ = ε Σ_i λ_i/n and the eigenvalues λ_i and
!>        eigenvectors X_Pi of M_PQ. For a molecule with AUTO_RI, Σ_Q M_PQ X_Qi = λ_i Σ_Q M^A_PQ X_Qi
!>        with the blocks M^A_PQ of M_PQ on one atom; they and µ do not change with the geometry.
!> \param qs_env cell, atoms and RI basis
!> \param ri_rs_hfx RI-RS HFX data of the current geometry with V_PQ and ε
!> \param dE_dV Γ_PQ
!> \param gamma_M Γ^M_PQ, complete on every rank
!> \param gamma_V Γ^V_PQ, complete on every rank
! **************************************************************************************************
   SUBROUTINE metric_and_interaction_derivatives(qs_env, ri_rs_hfx, dE_dV, gamma_M, gamma_V)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(cp_fm_type), INTENT(IN)                       :: dE_dV
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: gamma_M, gamma_V

      CHARACTER(LEN=*), PARAMETER :: routineN = 'metric_and_interaction_derivatives'

      INTEGER                                            :: handle, i, i_col, i_row, j, n, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: atom_blocks
      REAL(KIND=dp)                                      :: dE_dmu, mu
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: lambda
      TYPE(cp_fm_struct_type), POINTER                   :: ri_struct
      TYPE(cp_fm_type)                                   :: fm_1, fm_2, fm_D, fm_M, M_inverse, X

      CALL timeset(routineN, handle)

      ri_struct => dE_dV%matrix_struct
      n = ri_struct%nrow_global
      ALLOCATE (lambda(n), gamma_M(n, n), gamma_V(n, n))
      CALL cp_fm_create(X, ri_struct)
      CALL cp_fm_create(M_inverse, ri_struct)
      CALL cp_fm_create(fm_1, ri_struct)
      CALL cp_fm_create(fm_2, ri_struct)
      CALL cp_fm_get_info(X, nrow_local=nrow_local, ncol_local=ncol_local, row_indices=row_indices, &
                          col_indices=col_indices)

      ! 1. Eigenvalues λ_i and eigenvectors X_Pi of M_PQ
      atom_blocks = ri_rs_hfx%auto_ri%enabled .AND. ALL(ri_rs_hfx%ri_rs%cell%perd == 0)
      IF (atom_blocks) THEN
         ! M_PQ of the energy, with the constant AUTO_RI regularization of its atom blocks
         CALL cp_fm_create(fm_M, ri_struct)
         CALL compute_contracted_RI_matrix(qs_env, ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs, fm_D, &
                                           coulomb=.FALSE.)
         CALL cp_fm_to_fm(fm_D, fm_M)
         CALL cp_fm_release(fm_D)
         CALL cp_fm_create(fm_D, ri_struct)
         CALL copy_M_pq_AA_blocks(fm_M%local_data(:nrow_local, :ncol_local), &
                                  fm_D%local_data(:nrow_local, :ncol_local), &
                                  row_indices(:nrow_local), col_indices(:ncol_local), &
                                  ri_rs_hfx%auto_ri%sizes_opt_RI)
         CALL cp_fm_geeig(fm_M, fm_D, X, lambda, fm_1)
         ! λ_i < 0 is round-off and contributes 0 to M⁺ of the energy (compute_optimized_M_pq_inv_factors)
         lambda(:) = MAX(lambda, 0.0_dp)
         CALL cp_fm_release(fm_D)
         CALL cp_fm_release(fm_M)
      ELSE
         CALL cp_fm_to_fm(ri_rs_hfx%metric_eigenvectors, X)
         lambda(:) = ri_rs_hfx%metric_eigenvalues
      END IF

      ! 2. M⁺_PQ = Σ_i X_Pi λ_i/(λ_i² + µ²) X_Qi
      CALL cp_fm_to_fm(X, fm_1)
      CALL cp_fm_column_scale(fm_1, regularized_inverse_eigenvalues(lambda, &
                                                                    ri_rs_hfx%regularization_RI))
      CALL parallel_gemm("N", "T", n, n, n, 1.0_dp, fm_1, X, 0.0_dp, M_inverse)

      ! 3. Γ^V_PQ
      CALL cp_fm_to_fm(dE_dV, fm_1)
      CALL fm_contract_ABA(M_inverse, fm_1)
      CALL cp_fm_get_submatrix(fm_1, gamma_V)

      ! 4. ∂E/∂M⁺_PQ = Σ_TU [Γ_PT M⁺_TU V_UQ + V_PT M⁺_TU Γ_UQ] in the basis of the X_Pi
      CALL parallel_gemm("N", "N", n, n, n, 1.0_dp, M_inverse, ri_rs_hfx%interaction, 0.0_dp, fm_1)
      CALL parallel_gemm("N", "N", n, n, n, 1.0_dp, dE_dV, fm_1, 0.0_dp, fm_2)
      CALL cp_fm_transpose(fm_2, fm_1)
      CALL cp_fm_scale_and_add(1.0_dp, fm_1, 1.0_dp, fm_2)
      CALL fm_contract_ABA(X, fm_1)

      ! 5. Γ^M_PQ
      mu = ri_rs_hfx%regularization_RI*SUM(lambda)/REAL(n, dp)
      dE_dmu = 0.0_dp
      DO i_col = 1, ncol_local
         j = col_indices(i_col)
         DO i_row = 1, nrow_local
            i = row_indices(i_row)
            IF (i == j) dE_dmu = dE_dmu - fm_1%local_data(i_row, i_col)*2.0_dp*mu*lambda(i)/ &
                                 (lambda(i)**2 + mu**2)**2
            fm_1%local_data(i_row, i_col) = fm_1%local_data(i_row, i_col)* &
                                            (mu**2 - lambda(i)*lambda(j))/ &
                                            ((lambda(i)**2 + mu**2)*(lambda(j)**2 + mu**2))
         END DO
      END DO
      CALL ri_struct%para_env%sum(dE_dmu)
      CALL parallel_gemm("N", "N", n, n, n, 1.0_dp, X, fm_1, 0.0_dp, fm_2)
      CALL parallel_gemm("N", "T", n, n, n, 1.0_dp, fm_2, X, 0.0_dp, fm_1)
      CALL cp_fm_get_submatrix(fm_1, gamma_M)
      IF (.NOT. atom_blocks) THEN
         DO i = 1, n
            gamma_M(i, i) = gamma_M(i, i) + ri_rs_hfx%regularization_RI*dE_dmu/REAL(n, dp)
         END DO
      END IF

      CALL cp_fm_release(X)
      CALL cp_fm_release(M_inverse)
      CALL cp_fm_release(fm_1)
      CALL cp_fm_release(fm_2)

      CALL timestop(handle)

   END SUBROUTINE metric_and_interaction_derivatives

! **************************************************************************************************
!> \brief Forces and stress of the G = 0 term through the overlap,
!>
!>          dE = Σ_μν X_μν dS_μν,
!>          X_μν = α s m Σ_σ Σ_λκ [P^σ_μλ S_λκ P^σ_κν + P^σ_μλ S_λκ P'^σ_κν + P'^σ_μλ S_λκ P^σ_κν],
!>
!>        and ∂E/∂m. The stress is added to the virial of qs_env by build_overlap_force.
!> \param qs_env overlap and its neighbour list
!> \param P P^σ_μν
!> \param alpha_s α s
!> \param madelung_scale m
!> \param response_only without the first term
!> \param dE_dm ∂E/∂m
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param P_response P'^σ_μν
! **************************************************************************************************
   SUBROUTINE overlap_forces_stress(qs_env, P, alpha_s, madelung_scale, response_only, dE_dm, dE_dR, &
                                    P_response)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :, :), &
         INTENT(IN)                                      :: P
      REAL(KIND=dp), INTENT(IN)                          :: alpha_s, madelung_scale
      LOGICAL, INTENT(IN)                                :: response_only
      REAL(KIND=dp), INTENT(OUT)                         :: dE_dm
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :)
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :, :), &
         INTENT(IN), OPTIONAL                            :: P_response

      CHARACTER(LEN=7)                                   :: ao_basis_type
      INTEGER                                            :: ispin, n_ao
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: PS, PSP, PSP_response, S, X
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: ao_struct
      TYPE(cp_fm_type)                                   :: fm_X
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dbcsr_type)                                   :: minus_X
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_ao
      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      CALL get_qs_env(qs_env, blacs_env=blacs_env, ks_env=ks_env)
      CALL ao_basis_overlap(qs_env, matrix_s, ao_basis_type, sab_ao)
      n_ao = SIZE(P, 1)
      ALLOCATE (S(n_ao, n_ao), X(n_ao, n_ao), PS(n_ao, n_ao), PSP(n_ao, n_ao))
      IF (PRESENT(P_response)) ALLOCATE (PSP_response(n_ao, n_ao))
      CALL full_matrix(matrix_s(1, 1)%matrix, blacs_env, S)
      X(:, :) = 0.0_dp
      dE_dm = 0.0_dp
      DO ispin = 1, SIZE(P, 3)
         CALL dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_dp, P(:, :, ispin), n_ao, S, n_ao, 0.0_dp, PS, &
                    n_ao)
         CALL dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_dp, PS, n_ao, P(:, :, ispin), n_ao, 0.0_dp, PSP, &
                    n_ao)
         IF (.NOT. response_only) THEN
            X(:, :) = X + alpha_s*madelung_scale*PSP
            dE_dm = dE_dm + 0.5_dp*alpha_s*SUM(PSP*S)
         END IF
         IF (PRESENT(P_response)) THEN
            CALL dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_dp, PS, n_ao, P_response(:, :, ispin), n_ao, &
                       0.0_dp, PSP_response, n_ao)
            X(:, :) = X + alpha_s*madelung_scale*(PSP_response + TRANSPOSE(PSP_response))
            dE_dm = dE_dm + alpha_s*SUM(PSP_response*S)
         END IF
      END DO

      ! build_overlap_force adds -Σ_μν W_μν dS_μν for W_μν = -X_μν
      NULLIFY (ao_struct)
      CALL cp_fm_struct_create(ao_struct, context=blacs_env, nrow_global=n_ao, ncol_global=n_ao)
      CALL cp_fm_create(fm_X, ao_struct)
      CALL cp_fm_struct_release(ao_struct)
      X(:, :) = -X
      CALL cp_fm_set_submatrix(fm_X, X)
      CALL dbcsr_copy(minus_X, matrix_s(1, 1)%matrix)
      CALL dbcsr_set(minus_X, 0.0_dp)
      CALL copy_fm_to_dbcsr(fm_X, minus_X, keep_sparsity=.TRUE.)
      CALL build_overlap_force(ks_env, dE_dR, TRIM(ao_basis_type), TRIM(ao_basis_type), sab_ao, &
                               matrix_p=minus_X)
      CALL dbcsr_release(minus_X)
      CALL cp_fm_release(fm_X)

   END SUBROUTINE overlap_forces_stress

! **************************************************************************************************
!> \brief A sparse square matrix, complete on every rank
!> \param matrix the sparse matrix
!> \param blacs_env square process grid
!> \param full the complete matrix
! **************************************************************************************************
   SUBROUTINE full_matrix(matrix, blacs_env, full)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: full

      INTEGER                                            :: n
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type)                                   :: fm

      CALL dbcsr_get_info(matrix, nfullrows_total=n)
      NULLIFY (fm_struct)
      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=n, ncol_global=n)
      CALL cp_fm_create(fm, fm_struct)
      CALL cp_fm_struct_release(fm_struct)
      CALL copy_dbcsr_to_fm(matrix, fm)
      CALL cp_fm_get_submatrix(fm, full)
      CALL cp_fm_release(fm)

   END SUBROUTINE full_matrix

! **************************************************************************************************
!> \brief Symmetric part of Σ_l A_lP B_lQ from the rows l of all ranks
!> \param A rows of this rank
!> \param B rows of this rank
!> \param para_env ranks that share the rows
!> \param blacs_env process grid of the product
!> \param product the product, created here
! **************************************************************************************************
   SUBROUTINE transposed_rows_times_rows(A, B, para_env, blacs_env, product)
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: A, B
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: product

      INTEGER                                            :: n, n_l
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: AB
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct

      n_l = SIZE(A, 1)
      n = SIZE(A, 2)
      ALLOCATE (AB(n, n))
      AB(:, :) = 0.0_dp
      IF (n_l > 0) CALL dgemm("T", "N", n, n, n_l, 1.0_dp, A, n_l, B, n_l, 0.0_dp, AB, n)
      CALL para_env%sum(AB)
      AB(:, :) = 0.5_dp*(AB + TRANSPOSE(AB))
      NULLIFY (fm_struct)
      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=n, ncol_global=n)
      CALL cp_fm_create(product, fm_struct)
      CALL cp_fm_struct_release(fm_struct)
      CALL cp_fm_set_submatrix(product, AB)

   END SUBROUTINE transposed_rows_times_rows

END MODULE hfx_ri_rs_gamma_forces
