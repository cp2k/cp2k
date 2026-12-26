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
!>          E_x = -(α s/2) Σ_σ Σ_ll' [Σ_μν ϕ_μ(r_l) P^σ_μν ϕ_ν(r_l')]² Σ_PQ Z̃_lP V_PQ Z̃_l'Q
!>                + (α s m/2) Σ_σ Σ_μνλκ P^σ_μν S_νλ P^σ_λκ S_κμ,
!>
!>          Z̃_lP = Σ_Q Z_lQ M⁺_QP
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
   USE hfx_ri_rs_common,                ONLY: add_hfx_forces_and_virial_to_fock_4c
   USE hfx_ri_rs_gamma,                 ONLY: ao_basis_overlap
   USE hfx_ri_rs_gamma_types,           ONLY: hfx_ri_rs_gamma_type
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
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

      INTEGER                                            :: handle, ispin, ld, n_ao, n_l, n_RI, &
                                                            natom, nspins
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: grid_rows
      REAL(KIND=dp)                                      :: alpha_s, dE_dm, virial(3, 3)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dE_dphi, dE_dR, dE_dV, dE_dZ_M_inverse, &
                                                            FZ, M_inverse, phi, V, Z_lP, &
                                                            Z_M_inverse, Z_M_inverse_V
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: P, P_response
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env, blacs_env_rows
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

      ! 2. ∂E_x/∂ϕ_μ(r_l) and, with F_ll' = ∂E_x/∂W_ll' and W_ll' = Σ_PQ Z̃_lP V_PQ Z̃_l'Q,
      !    ∂E_x/∂Z̃_lP = 2 Σ_Q [Σ_l' F_ll' Z̃_l'Q] V_QP and ∂E_x/∂V_PQ = Σ_l Z̃_lP Σ_l' F_ll' Z̃_l'Q
      n_l = SIZE(Z_lP, 1)
      ld = MAX(1, n_l)
      n_RI = SIZE(Z_lP, 2)
      ALLOCATE (M_inverse(n_RI, n_RI), Z_M_inverse(n_l, n_RI))
      CALL full_matrix(ri_rs_hfx%matrix_M_inverse, blacs_env, M_inverse)
      CALL dgemm("N", "N", n_l, n_RI, n_RI, 1.0_dp, Z_lP, ld, M_inverse, n_RI, 0.0_dp, Z_M_inverse, ld)
      DEALLOCATE (M_inverse)
      ALLOCATE (V(n_RI, n_RI), Z_M_inverse_V(n_l, n_RI), FZ(n_l, n_RI), dE_dphi(n_l, n_ao))
      CALL cp_fm_get_submatrix(ri_rs_hfx%interaction, V)
      CALL dgemm("N", "N", n_l, n_RI, n_RI, 1.0_dp, Z_M_inverse, ld, V, n_RI, 0.0_dp, Z_M_inverse_V, ld)
      dE_dphi(:, :) = 0.0_dp
      CALL exchange_energy_derivatives_on_grid(para_env, phi, Z_M_inverse, Z_M_inverse_V, P, alpha_s, &
                                               response_only, dE_dphi, FZ, P_response)
      DEALLOCATE (Z_M_inverse_V)
      ALLOCATE (dE_dZ_M_inverse(n_l, n_RI), dE_dV(n_RI, n_RI))
      CALL dgemm("N", "N", n_l, n_RI, n_RI, 2.0_dp, FZ, ld, V, n_RI, 0.0_dp, dE_dZ_M_inverse, ld)
      DEALLOCATE (V)
      CALL dgemm("T", "N", n_RI, n_RI, n_l, 1.0_dp, Z_M_inverse, ld, FZ, ld, 0.0_dp, dE_dV, n_RI)
      DEALLOCATE (FZ, Z_M_inverse)
      CALL para_env%sum(dE_dV)
      CALL symmetrize(dE_dV)

      ! 3. Term of the overlap, E = α s m Σ_σ [½ Σ P^σ S P^σ S + Σ P'^σ S P^σ S]
      dE_dm = 0.0_dp
      IF (ANY(ri_rs_hfx%ri_rs%cell%perd /= 0)) THEN
         CALL overlap_forces_stress(qs_env, P, alpha_s, ri_rs_hfx%madelung_scale, response_only, &
                                    dE_dm, dE_dR, P_response)
      END IF

      ! 4. dE/dR_A and -dE/dε_ij from the changes of ϕ_μ(r_l), Z_lP, M_PQ, V_PQ and m
      CALL forces_stress_from_ri_rs_derivatives(qs_env, ri_rs_hfx, potential_parameter, grid_rows, &
                                                phi, Z_lP, dE_dphi, dE_dZ_M_inverse, dE_dV, &
                                                dE_dm, dE_dR, virial)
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
!> \param dE_dZ_M_inverse ∂E/∂Z̃_lP with Z̃_lP = Σ_Q Z_lQ M⁺_QP, deallocated to save memory
!> \param dE_dV ∂E/∂V_PQ, symmetric and complete on every rank, deallocated to save memory
!> \param dE_dm ∂E/∂m with the factor m of the G = 0 term
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE forces_stress_from_ri_rs_derivatives(qs_env, ri_rs_hfx, potential_parameter, &
                                                   grid_rows, phi, Z_lP, dE_dphi, &
                                                   dE_dZ_M_inverse, dE_dV, dE_dm, dE_dR, virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      INTEGER, DIMENSION(:), INTENT(IN)                  :: grid_rows
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: phi, Z_lP
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: dE_dphi
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: dE_dZ_M_inverse, dE_dV
      REAL(KIND=dp), INTENT(IN)                          :: dE_dm
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'forces_stress_from_ri_rs_derivatives'

      INTEGER                                            :: handle
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: dE_dmetric, dE_dZ

      CALL timeset(routineN, handle)

      ! 1. V_PQ and m
      CALL exchange_interaction_forces_stress(qs_env, ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, &
                                              potential_parameter, dE_dV, dE_dm, dE_dR, virial)
      DEALLOCATE (dE_dV)

      ! 2. Z̃_lP = Σ_Q Z_lQ M⁺_QP:  Σ_lP ∂E/∂Z̃_lP dZ̃_lP = Σ_lP ∂E/∂Z_lP dZ_lP + Σ_PQ ∂E/∂M_PQ dM_PQ
      !    with M_PQ = Σ_T (P|m|Q T)
      CALL fit_and_metric_derivatives(qs_env, ri_rs_hfx, Z_lP, dE_dZ_M_inverse, dE_dZ, dE_dmetric)
      CALL forces_stress_from_two_centre_integrals(ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, &
                                                   ri_rs_hfx%ri_rs%ri_metric, 1.0_dp, dE_dmetric, &
                                                   dE_dR, virial)
      DEALLOCATE (dE_dmetric)

      ! 3. Z_lP from Σ_l' [D_ll' + λ δ_ll' max(D_ll, D_min)] Z_l'P = Σ_μν ϕ_μ(r_l) ϕ_ν(r_l) (μν|m|P)
      CALL forces_stress_from_fit_coefficients_gamma(ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, grid_rows, &
                                                     phi, Z_lP, dE_dZ, dE_dphi, dE_dR, virial)

      ! 4. ϕ_μ(r_l)
      CALL forces_stress_from_ao_values_gamma(ri_rs_hfx%ri_rs, grid_rows, dE_dphi, dE_dR, virial)

      CALL timestop(handle)

   END SUBROUTINE forces_stress_from_ri_rs_derivatives

! **************************************************************************************************
!> \brief Derivatives with respect to Z_lP and to the RI metric M_PQ of an energy that depends on
!>        Z̃_lP = Σ_Q Z_lQ M⁺_QP. With the eigenvalues λ_i and eigenvectors X_Pi of M_PQ,
!>
!>          M⁺_PQ = Σ_i X_Pi f_i X_Qi,   f_i = λ_i/(λ_i² + µ²),   µ = ε Σ_i λ_i/n,
!>          A_li = Σ_P Z_lP X_Pi,   B_li = Σ_P ∂E/∂Z̃_lP X_Pi,   G_ij = Σ_l A_li B_lj,
!>          ∂E/∂Z_lP = Σ_i B_li f_i X_Pi,
!>          ∂E/∂M_PQ = Σ_ij X_Pi G_ij F_ij X_Qj + δ_PQ (ε/n) ∂E/∂µ,   symmetrised in P and Q,
!>          F_ij = (f_i - f_j)/(λ_i - λ_j) = (µ² - λ_i λ_j)/[(λ_i² + µ²)(λ_j² + µ²)],
!>          ∂E/∂µ = -2 Σ_i G_ii µ λ_i/(λ_i² + µ²)².
!>
!>        For a molecule with AUTO_RI, Σ_Q M_PQ X_Qi = λ_i Σ_Q M^A_PQ X_Qi with the blocks M^A_PQ of
!>        M_PQ on one atom; they and µ do not change with the geometry. The energy sets f_i = 0 for
!>        λ_i < 0 (compute_optimized_M_pq_inv_factors), so F_ij = 0 for λ_i, λ_j < 0 and
!>        F_ij = f_i/(λ_i - λ_j) for λ_j < 0 <= λ_i.
!> \param qs_env cell, atoms and RI basis
!> \param ri_rs_hfx X_Pi, λ_i and ε of the current geometry
!> \param Z_lP Z_lP of the grid points of this rank
!> \param dE_dZ_M_inverse ∂E/∂Z̃_lP, deallocated to save memory
!> \param dE_dZ ∂E/∂Z_lP
!> \param dE_dmetric ∂E/∂M_PQ, complete on every rank
! **************************************************************************************************
   SUBROUTINE fit_and_metric_derivatives(qs_env, ri_rs_hfx, Z_lP, dE_dZ_M_inverse, dE_dZ, dE_dmetric)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: Z_lP
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT)                                   :: dE_dZ_M_inverse
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: dE_dZ, dE_dmetric

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fit_and_metric_derivatives'

      INTEGER                                            :: handle, i, i_col, i_row, j, ld, n, n_l, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: atom_blocks
      REAL(KIND=dp)                                      :: dE_dmu, mu
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: f, lambda
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: A, B, G, X
      TYPE(cp_fm_struct_type), POINTER                   :: ri_struct
      TYPE(cp_fm_type)                                   :: fm_D, fm_G, fm_work, fm_X
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CALL timeset(routineN, handle)

      ri_struct => ri_rs_hfx%interaction%matrix_struct
      para_env => ri_struct%para_env
      n = ri_struct%nrow_global
      n_l = SIZE(Z_lP, 1)
      ld = MAX(1, n_l)
      ALLOCATE (f(n), lambda(n))

      ! 1. Eigenvalues λ_i and eigenvectors X_Pi of M_PQ
      CALL cp_fm_create(fm_G, ri_struct)
      CALL cp_fm_create(fm_work, ri_struct)
      CALL cp_fm_create(fm_X, ri_struct)
      CALL cp_fm_get_info(fm_G, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      atom_blocks = ri_rs_hfx%auto_ri%enabled .AND. ALL(ri_rs_hfx%ri_rs%cell%perd == 0)
      IF (atom_blocks) THEN
         ! M_PQ of the energy (in fm_G), with the constant AUTO_RI regularization of its atom blocks
         CALL compute_contracted_RI_matrix(qs_env, ri_rs_hfx%auto_ri, ri_rs_hfx%ri_rs, fm_D, &
                                           coulomb=.FALSE.)
         CALL cp_fm_to_fm(fm_D, fm_G)
         CALL cp_fm_release(fm_D)
         CALL cp_fm_create(fm_D, ri_struct)
         CALL copy_M_pq_AA_blocks(fm_G%local_data(:nrow_local, :ncol_local), &
                                  fm_D%local_data(:nrow_local, :ncol_local), &
                                  row_indices(:nrow_local), col_indices(:ncol_local), &
                                  ri_rs_hfx%auto_ri%sizes_opt_RI)
         CALL cp_fm_geeig(fm_G, fm_D, fm_X, lambda, fm_work)
         CALL cp_fm_release(fm_D)
      ELSE
         CALL cp_fm_to_fm(ri_rs_hfx%metric_eigenvectors, fm_X)
         lambda(:) = ri_rs_hfx%metric_eigenvalues
      END IF
      f(:) = regularized_inverse_eigenvalues(lambda, ri_rs_hfx%regularization_RI)
      IF (atom_blocks) f(:) = MAX(f, 0.0_dp)

      ! 2. A_li, B_li and G_ij
      ALLOCATE (A(n_l, n), B(n_l, n), G(n, n), X(n, n))
      CALL cp_fm_get_submatrix(fm_X, X)
      CALL dgemm("N", "N", n_l, n, n, 1.0_dp, Z_lP, ld, X, n, 0.0_dp, A, ld)
      CALL dgemm("N", "N", n_l, n, n, 1.0_dp, dE_dZ_M_inverse, ld, X, n, 0.0_dp, B, ld)
      DEALLOCATE (dE_dZ_M_inverse)
      CALL dgemm("T", "N", n, n, n_l, 1.0_dp, A, ld, B, ld, 0.0_dp, G, n)
      DEALLOCATE (A)
      CALL para_env%sum(G)

      ! 3. ∂E/∂Z_lP
      DO i = 1, n
         B(:, i) = B(:, i)*f(i)
      END DO
      ALLOCATE (dE_dZ(n_l, n))
      CALL dgemm("N", "T", n_l, n, n, 1.0_dp, B, ld, X, n, 0.0_dp, dE_dZ, ld)
      DEALLOCATE (B, X)

      ! 4. ∂E/∂M_PQ
      mu = ri_rs_hfx%regularization_RI*SUM(lambda)/REAL(n, dp)
      dE_dmu = 0.0_dp
      IF (.NOT. atom_blocks) THEN
         DO i = 1, n
            dE_dmu = dE_dmu - 2.0_dp*G(i, i)*mu*lambda(i)/(lambda(i)**2 + mu**2)**2
         END DO
      END IF
      DO i_col = 1, ncol_local
         j = col_indices(i_col)
         DO i_row = 1, nrow_local
            i = row_indices(i_row)
            IF (.NOT. atom_blocks .OR. MIN(lambda(i), lambda(j)) >= 0.0_dp) THEN
               fm_G%local_data(i_row, i_col) = G(i, j)*(mu**2 - lambda(i)*lambda(j))/ &
                                               ((lambda(i)**2 + mu**2)*(lambda(j)**2 + mu**2))
            ELSE IF (MAX(lambda(i), lambda(j)) >= 0.0_dp) THEN
               fm_G%local_data(i_row, i_col) = G(i, j)*(f(i) - f(j))/(lambda(i) - lambda(j))
            ELSE
               fm_G%local_data(i_row, i_col) = 0.0_dp
            END IF
         END DO
      END DO
      DEALLOCATE (G)
      CALL parallel_gemm("N", "N", n, n, n, 1.0_dp, fm_X, fm_G, 0.0_dp, fm_work)
      CALL parallel_gemm("N", "T", n, n, n, 1.0_dp, fm_work, fm_X, 0.0_dp, fm_G)
      CALL cp_fm_release(fm_work)
      CALL cp_fm_release(fm_X)
      ALLOCATE (dE_dmetric(n, n))
      CALL cp_fm_get_submatrix(fm_G, dE_dmetric)
      CALL cp_fm_release(fm_G)
      CALL symmetrize(dE_dmetric)
      IF (.NOT. atom_blocks) THEN
         DO i = 1, n
            dE_dmetric(i, i) = dE_dmetric(i, i) + ri_rs_hfx%regularization_RI*dE_dmu/REAL(n, dp)
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE fit_and_metric_derivatives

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
!> \brief Replaces a square matrix by its symmetric part (A + Aᵀ)/2
!> \param A the matrix
! **************************************************************************************************
   PURE SUBROUTINE symmetrize(A)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: A

      INTEGER                                            :: i, j

      DO j = 1, SIZE(A, 2)
         DO i = 1, j - 1
            A(i, j) = 0.5_dp*(A(i, j) + A(j, i))
            A(j, i) = A(i, j)
         END DO
      END DO

   END SUBROUTINE symmetrize

END MODULE hfx_ri_rs_gamma_forces
