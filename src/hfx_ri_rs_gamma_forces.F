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
!>        and depends on the geometry through ϕ_μ(r_l), Z_lP, M_PQ, V_PQ, S_μν and m. The
!>        matrices are distributed over the ranks; only a fit on all grid points needs ϕ_μ(r_l) and
!>        ∂E/∂ϕ_μ(r_l) on every rank, as in the energy. Further symbols: orbitals ϕ_μ and RI basis functions φ_P,
!>        grid points r_l with the fit coefficients Z_lP, density matrix P^σ_μν of the spin σ,
!>        fraction α of the exchange, s = 1/2 for one spin (P^σ of both spins) and 1 for two spins,
!>        interaction V_PQ, overlap S_μν, metric M_PQ of the fit and its regularized inverse M⁺_PQ,
!>        factor m of the G = 0 term, position R_A of the atom A, strain ε_ij.
!>        With SEPARATE_CORE_VALENCE_BASIS, ϕ_μ in the first term is the diffuse part of the atomic
!>        orbitals; ri_rs_steep_products_forces adds the products with a steep part.
!> \par History
!>      12.2026 created
! **************************************************************************************************
MODULE hfx_ri_rs_gamma_forces
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_copy, dbcsr_create, dbcsr_multiply, dbcsr_p_type, dbcsr_release, dbcsr_scale, &
        dbcsr_set, dbcsr_type, dbcsr_type_no_symmetry
   USE cp_dbcsr_contrib,                ONLY: dbcsr_dot
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_scale_and_add,&
                                              cp_fm_transpose
   USE cp_fm_struct,                    ONLY: cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_diag,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE hfx_ri_rs_common,                ONLY: add_hfx_forces_and_virial_to_fock_4c,&
                                              ao_basis_overlap
   USE hfx_ri_rs_types,                 ONLY: hfx_ri_rs_gamma_type
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_overlap,                      ONLY: build_overlap_force
   USE ri_rs_api,                       ONLY: &
        add_elementwise_product_times_matrix, create_fm_from_dbcsr, &
        density_matrix_of_steep_products, exchange_interaction_forces_stress, &
        forces_stress_from_ao_values_gamma, forces_stress_from_fit_coefficients_gamma, &
        forces_stress_from_two_centre_integrals, interaction_forces_stress_with_steep_functions, &
        regularized_inverse_eigenvalues, steep_products_forces_stress
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_ri_rs_gamma_forces'

   PUBLIC :: hfx_ri_rs_gamma_forces_stress

CONTAINS

! **************************************************************************************************
!> \brief Adds the forces and the stress of the HFX energy to those of the Fock matrix
!> \param qs_env forces, virial and overlap
!> \param ri_rs_hfx RI-RS HFX data of the current geometry
!> \param rho_ao density matrix P^σ_μν, indexed (spin, 1)
!> \param hf_fraction fraction α of the HFX
!> \param potential_parameter interaction v (HF%INTERACTION_POTENTIAL)
!> \param use_virial the stress tensor is computed
! **************************************************************************************************
   SUBROUTINE hfx_ri_rs_gamma_forces_stress(qs_env, ri_rs_hfx, rho_ao, hf_fraction, &
                                            potential_parameter, use_virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), POINTER                :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      REAL(KIND=dp), INTENT(IN)                          :: hf_fraction
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential_parameter
      LOGICAL, INTENT(IN)                                :: use_virial

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hfx_ri_rs_gamma_forces_stress'

      INTEGER                                            :: handle
      LOGICAL                                            :: steep_products
      REAL(KIND=dp)                                      :: alpha_s, dE_dm, virial(3, 3)
      REAL(KIND=dp), ALLOCATABLE                         :: dE_dR(:, :)
      TYPE(cp_fm_type)                                   :: dE_dmetric, dE_dphi, dE_dV, dE_dZ, &
                                                            dE_dZtilde
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: P_diffuse
      TYPE(dbcsr_type)                                   :: dE_dV_Ps, dE_dW
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:)        :: P_e_ao, P_ee, P_v_ao, P_ve

      IF (hf_fraction == 0.0_dp) RETURN
      CALL timeset(routineN, handle)

      alpha_s = hf_fraction*MERGE(0.5_dp, 1.0_dp, SIZE(rho_ao, 1) == 1)

      ! P^σ_μν; all-electron basis sets: of the diffuse parts, and of the products with a steep part
      steep_products = ALLOCATED(ri_rs_hfx%steep%atoms)
      CALL density_matrices_of_all_products(ri_rs_hfx, rho_ao, steep_products, P_diffuse, P_ve, P_ee, &
                                            P_v_ao, P_e_ao)

      ! ∂E/∂ϕ_μ(r_l), ∂E/∂Z̃_lP and ∂E/∂V_PQ
      CALL exchange_energy_derivatives(ri_rs_hfx, P_diffuse, alpha_s, dE_dphi, dE_dZtilde, dE_dV)

      ! dE/dR_A = Σ_μν ∂E/∂S_μν dS_μν/dR_A (its stress is added inside), and ∂E/∂m
      ALLOCATE (dE_dR(3, ri_rs_hfx%ri_rs%n_atom), SOURCE=0.0_dp)
      CALL overlap_forces_stress(qs_env, ri_rs_hfx, rho_ao, alpha_s, dE_dm, dE_dR)

      ! products with a steep part: dE/dR_A += Σ_Sμλ ∂E/∂D^S_μλ dD^S_μλ/dR_A, and their part of the
      ! derivatives of E for v_ν(r_l), Z̃_lP and the interactions V_Ps and W_ss'
      virial(:, :) = 0.0_dp
      IF (steep_products) THEN
         CALL steep_products_forces_stress(qs_env, ri_rs_hfx%ri_rs, ri_rs_hfx%steep, &
                                           ri_rs_hfx%basis_set_RI, ri_rs_hfx%auto_ri, &
                                           ri_rs_hfx%matrix_M_inverse, potential_parameter, P_ve, &
                                           P_ee, P_v_ao, P_e_ao, -alpha_s, dE_dphi, dE_dZtilde, &
                                           dE_dV_Ps, dE_dW, dE_dR, virial)
      END IF
      CALL release_density_matrices(steep_products, P_diffuse, P_ve, P_ee, P_v_ao, P_e_ao)

      ! dE/dR_A += Σ_PQ ∂E/∂V_PQ dV_PQ/dR_A,   -dE/dε_ij += -Σ_PQ ∂E/∂V_PQ dV_PQ/dε_ij - ∂E/∂m dm/dε_ij
      IF (steep_products) THEN
         CALL interaction_forces_stress_with_steep_functions(qs_env, ri_rs_hfx%ri_rs, ri_rs_hfx%steep, &
                                                             ri_rs_hfx%basis_set_RI, &
                                                             ri_rs_hfx%auto_ri, potential_parameter, &
                                                             dE_dV, dE_dV_Ps, dE_dW, dE_dm, dE_dR, &
                                                             virial)
         CALL dbcsr_release(dE_dV_Ps)
         CALL dbcsr_release(dE_dW)
      ELSE
         CALL exchange_interaction_forces_stress(qs_env, ri_rs_hfx%ri_rs, &
                                                 ri_rs_hfx%ri_rs%basis_set_RI, "RI_AUX", &
                                                 ri_rs_hfx%auto_ri, potential_parameter, dE_dV, &
                                                 dE_dm, dE_dR, virial)
      END IF

      ! Σ_lP ∂E/∂Z̃_lP dZ̃_lP = Σ_lP ∂E/∂Z_lP dZ_lP + Σ_PQ ∂E/∂M_PQ dM_PQ for Z̃_lP = Σ_Q Z_lQ M⁺_QP
      CALL fit_and_metric_derivatives(ri_rs_hfx, dE_dZtilde, dE_dZ, dE_dmetric)

      ! dE/dR_A += Σ_PQ ∂E/∂M_PQ dM_PQ/dR_A
      CALL forces_stress_from_two_centre_integrals(ri_rs_hfx%ri_rs, &
                                                   ri_rs_hfx%ri_rs%basis_set_RI, ri_rs_hfx%auto_ri, &
                                                   ri_rs_hfx%ri_rs%ri_metric, 1.0_dp, dE_dmetric, &
                                                   dE_dR, virial)

      ! dE/dR_A += Σ_lP ∂E/∂Z_lP dZ_lP/dR_A at fixed ϕ_μ(r_l); the change of Z_lP with ϕ_μ(r_l) is added
      ! to ∂E/∂ϕ_μ(r_l)
      CALL forces_stress_from_fit_coefficients_gamma(ri_rs_hfx%ri_rs, ri_rs_hfx%auto_ri, dE_dZ, &
                                                     dE_dphi, dE_dR, virial)

      ! dE/dR_A += Σ_lμ ∂E/∂ϕ_μ(r_l) dϕ_μ(r_l)/dR_A
      CALL forces_stress_from_ao_values_gamma(ri_rs_hfx%ri_rs, dE_dphi, dE_dR, virial)

      CALL add_hfx_forces_and_virial_to_fock_4c(qs_env, dE_dR, virial, use_virial, &
                                                summed_over_ranks=.FALSE.)

      CALL cp_fm_release(dE_dV)
      CALL cp_fm_release(dE_dmetric)

      CALL timestop(handle)

   END SUBROUTINE hfx_ri_rs_gamma_forces_stress

! **************************************************************************************************
!> \brief Density matrices of every spin for the forces
!> \param ri_rs_hfx RI-RS HFX data of the current geometry
!> \param rho_ao density matrix P^σ_μν, indexed (spin, 1)
!> \param steep_products all-electron basis set with products with a steep part
!> \param P_diffuse P^σ of the functions on the RI-RS grid: rho_ao itself, or P^σ of the diffuse parts
!> \param P_ve P^σ_νe, P_ee, P_v_ao and P_e_ao: see density_matrix_of_steep_products
!> \param P_ee ...
!> \param P_v_ao ...
!> \param P_e_ao ...
! **************************************************************************************************
   SUBROUTINE density_matrices_of_all_products(ri_rs_hfx, rho_ao, steep_products, P_diffuse, P_ve, &
                                               P_ee, P_v_ao, P_e_ao)
      TYPE(hfx_ri_rs_gamma_type), INTENT(IN)             :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      LOGICAL, INTENT(IN)                                :: steep_products
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: P_diffuse
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: P_ve, P_ee, P_v_ao, P_e_ao

      INTEGER                                            :: ispin, nspins

      nspins = SIZE(rho_ao, 1)
      ALLOCATE (P_diffuse(nspins), P_ve(nspins), P_ee(nspins), P_v_ao(nspins), P_e_ao(nspins))
      DO ispin = 1, nspins
         IF (steep_products) THEN
            ALLOCATE (P_diffuse(ispin)%matrix)
            CALL density_matrix_of_steep_products(ri_rs_hfx%ri_rs, ri_rs_hfx%steep, &
                                                  rho_ao(ispin, 1)%matrix, P_diffuse(ispin)%matrix, &
                                                  P_ve(ispin), P_ee(ispin), P_v_ao(ispin), &
                                                  P_e_ao(ispin))
         ELSE
            P_diffuse(ispin)%matrix => rho_ao(ispin, 1)%matrix
         END IF
      END DO

   END SUBROUTINE density_matrices_of_all_products

! **************************************************************************************************
!> \brief Releases the matrices of density_matrices_of_all_products
!> \param steep_products ...
!> \param P_diffuse ...
!> \param P_ve ...
!> \param P_ee ...
!> \param P_v_ao ...
!> \param P_e_ao ...
! **************************************************************************************************
   SUBROUTINE release_density_matrices(steep_products, P_diffuse, P_ve, P_ee, P_v_ao, P_e_ao)
      LOGICAL, INTENT(IN)                                :: steep_products
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: P_diffuse
      TYPE(dbcsr_type), DIMENSION(:), INTENT(INOUT)      :: P_ve, P_ee, P_v_ao, P_e_ao

      INTEGER                                            :: ispin

      IF (steep_products) THEN
         DO ispin = 1, SIZE(P_ve)
            CALL dbcsr_release(P_diffuse(ispin)%matrix)
            DEALLOCATE (P_diffuse(ispin)%matrix)
            CALL dbcsr_release(P_ve(ispin))
            CALL dbcsr_release(P_ee(ispin))
            CALL dbcsr_release(P_v_ao(ispin))
            CALL dbcsr_release(P_e_ao(ispin))
         END DO
      END IF
      DEALLOCATE (P_diffuse)

   END SUBROUTINE release_density_matrices

! **************************************************************************************************
!> \brief Derivatives of the exchange energy without its G = 0 term,
!>
!>          E = -(α s/2) Σ_σ Σ_ll' D^σ_ll' D^σ_ll' W_ll',
!>          D^σ_ll' = Σ_μν ϕ_μ(r_l) P^σ_μν ϕ_ν(r_l'),   W_ll' = Σ_PQ Z̃_lP V_PQ Z̃_l'Q,
!>
!>          ∂E/∂ϕ_μ(r_l) = -2 α s Σ_σ Σ_l' W_ll' D^σ_ll' Σ_ν P^σ_μν ϕ_ν(r_l'),
!>          F_lP = Σ_l' ∂E/∂W_ll' Z̃_l'P = -(α s/2) Σ_σ Σ_l' D^σ_ll' D^σ_ll' Z̃_l'P,
!>          ∂E/∂Z̃_lP = 2 Σ_Q F_lQ V_QP,   ∂E/∂V_PQ = Σ_l Z̃_lP F_lQ.
!> \param ri_rs_hfx ϕ_μ(r_l), Z_lP, M⁺_PQ and V_PQ
!> \param density_matrix P^σ_μν of the ϕ_μ on the RI-RS grid, for every spin
!> \param alpha_s α s
!> \param dE_dphi ∂E/∂ϕ_μ(r_l), created here
!> \param dE_dZtilde ∂E/∂Z̃_lP with Z̃_lP = Σ_Q Z_lQ M⁺_QP, created here
!> \param dE_dV ∂E/∂V_PQ, created here
! **************************************************************************************************
   SUBROUTINE exchange_energy_derivatives(ri_rs_hfx, density_matrix, alpha_s, dE_dphi, dE_dZtilde, &
                                          dE_dV)
      TYPE(hfx_ri_rs_gamma_type), INTENT(IN)             :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: density_matrix
      REAL(KIND=dp), INTENT(IN)                          :: alpha_s
      TYPE(cp_fm_type), INTENT(OUT)                      :: dE_dphi, dE_dZtilde, dE_dV

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_energy_derivatives'

      INTEGER                                            :: handle, ispin, n_ao, n_l, n_RI
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type)                                   :: F, M_inverse, P, phi, phi_P, Z_lP, &
                                                            Z_M_inverse, Z_M_inverse_V

      CALL timeset(routineN, handle)

      blacs_env => ri_rs_hfx%interaction%matrix_struct%context
      CALL create_fm_from_dbcsr(ri_rs_hfx%ri_rs%mat_phi_mu_l, blacs_env, phi)
      CALL create_fm_from_dbcsr(ri_rs_hfx%ri_rs%mat_Z_lP, blacs_env, Z_lP)
      CALL create_fm_from_dbcsr(ri_rs_hfx%matrix_M_inverse, blacs_env, M_inverse)
      CALL cp_fm_get_info(phi, nrow_global=n_l, ncol_global=n_ao)
      CALL cp_fm_get_info(M_inverse, nrow_global=n_RI)

      ! Z̃_lP = Σ_Q Z_lQ M⁺_QP and Σ_Q Z̃_lQ V_QP
      CALL cp_fm_create(Z_M_inverse, Z_lP%matrix_struct)
      CALL parallel_gemm("N", "N", n_l, n_RI, n_RI, 1.0_dp, Z_lP, M_inverse, 0.0_dp, Z_M_inverse)
      CALL cp_fm_create(Z_M_inverse_V, Z_lP%matrix_struct)
      CALL cp_fm_release(Z_lP)
      CALL parallel_gemm("N", "N", n_l, n_RI, n_RI, 1.0_dp, Z_M_inverse, ri_rs_hfx%interaction, &
                         0.0_dp, Z_M_inverse_V)

      CALL cp_fm_create(dE_dphi, phi%matrix_struct, set_zero=.TRUE.)
      CALL cp_fm_create(phi_P, phi%matrix_struct)
      CALL cp_fm_create(F, Z_M_inverse%matrix_struct, set_zero=.TRUE.)
      DO ispin = 1, SIZE(density_matrix)
         ! Σ_ν P^σ_μν ϕ_ν(r_l)
         CALL create_fm_from_dbcsr(density_matrix(ispin)%matrix, blacs_env, P)
         CALL parallel_gemm("N", "N", n_l, n_ao, n_ao, 1.0_dp, phi, P, 0.0_dp, phi_P)
         CALL cp_fm_release(P)
         ! ∂E/∂ϕ_μ(r_l) -= 2 α s Σ_l' W_ll' D^σ_ll' Σ_ν P^σ_μν ϕ_ν(r_l')
         CALL add_elementwise_product_times_matrix(-2.0_dp*alpha_s, Z_M_inverse_V, Z_M_inverse, &
                                                   phi_P, dE_dphi, C=phi)
         ! F_lP -= (α s/2) Σ_l' D^σ_ll' D^σ_ll' Z̃_l'P
         CALL add_elementwise_product_times_matrix(-0.5_dp*alpha_s, phi, phi_P, Z_M_inverse, F)
      END DO
      CALL cp_fm_release(phi)
      CALL cp_fm_release(phi_P)
      CALL cp_fm_release(Z_M_inverse_V)

      ! ∂E/∂Z̃_lP = 2 Σ_Q F_lQ V_QP and ∂E/∂V_PQ = Σ_l Z̃_lP F_lQ
      CALL cp_fm_create(dE_dZtilde, F%matrix_struct)
      CALL parallel_gemm("N", "N", n_l, n_RI, n_RI, 2.0_dp, F, ri_rs_hfx%interaction, 0.0_dp, &
                         dE_dZtilde)
      CALL cp_fm_create(dE_dV, M_inverse%matrix_struct)
      CALL parallel_gemm("T", "N", n_RI, n_RI, n_l, 1.0_dp, Z_M_inverse, F, 0.0_dp, dE_dV)
      CALL cp_fm_release(F)
      CALL cp_fm_release(Z_M_inverse)
      CALL cp_fm_release(M_inverse)

      CALL timestop(handle)

   END SUBROUTINE exchange_energy_derivatives

! **************************************************************************************************
!> \brief Derivatives with respect to Z_lP and to the RI metric M_PQ of an energy that depends on
!>        Z̃_lP = Σ_Q Z_lQ M⁺_QP. With the eigenvalues λ_i and eigenvectors X_Pi of M_PQ,
!>
!>          M⁺_PQ = Σ_i X_Pi f_i X_Qi,   f_i = λ_i/(λ_i² + µ²),   µ = ε Σ_i λ_i/n,
!>          B_li = Σ_P ∂E/∂Z̃_lP X_Pi,   G_ij = Σ_P X_Pi Σ_l Z_lP B_lj,
!>          ∂E/∂Z_lP = Σ_i B_li f_i X_Pi,
!>          ∂E/∂M_PQ = Σ_ij X_Pi [G_ij F_ij + δ_ij (ε/n) ∂E/∂µ] X_Qj,   symmetrised in P and Q,
!>          F_ij = (f_i - f_j)/(λ_i - λ_j) = (µ² - λ_i λ_j)/[(λ_i² + µ²)(λ_j² + µ²)],
!>          ∂E/∂µ = -2 Σ_i G_ii µ λ_i/(λ_i² + µ²)².
!>
!>        For a molecule with AUTO_RI, Σ_Q M_PQ X_Qi = λ_i Σ_Q M^A_PQ X_Qi with the blocks M^A_PQ of
!>        M_PQ on one atom; they and µ do not change with the geometry.
!> \param ri_rs_hfx Z_lP and X_Pi, λ_i, ε of the current geometry
!> \param dE_dZtilde ∂E/∂Z̃_lP, released here to save memory
!> \param dE_dZ ∂E/∂Z_lP, created here
!> \param dE_dmetric ∂E/∂M_PQ, created here
! **************************************************************************************************
   SUBROUTINE fit_and_metric_derivatives(ri_rs_hfx, dE_dZtilde, dE_dZ, dE_dmetric)
      TYPE(hfx_ri_rs_gamma_type), INTENT(IN), TARGET     :: ri_rs_hfx
      TYPE(cp_fm_type), INTENT(INOUT)                    :: dE_dZtilde
      TYPE(cp_fm_type), INTENT(OUT)                      :: dE_dZ, dE_dmetric

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fit_and_metric_derivatives'

      INTEGER                                            :: handle, i, i_col, i_row, j, n, n_l, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: atom_blocks
      REAL(KIND=dp)                                      :: dE_dmu, mu
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: G_ii
      REAL(KIND=dp), DIMENSION(:), POINTER               :: lambda
      TYPE(cp_fm_struct_type), POINTER                   :: grid_struct, ri_struct
      TYPE(cp_fm_type)                                   :: B, G, work, Z_lP
      TYPE(cp_fm_type), POINTER                          :: X

      CALL timeset(routineN, handle)

      ri_struct => ri_rs_hfx%interaction%matrix_struct
      grid_struct => dE_dZtilde%matrix_struct
      n = ri_struct%nrow_global
      n_l = grid_struct%nrow_global
      CALL cp_fm_create(G, ri_struct)
      CALL cp_fm_get_info(G, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      CALL cp_fm_create(work, ri_struct)

      ! 1. λ_i and X_Pi
      atom_blocks = ri_rs_hfx%auto_ri%enabled .AND. ALL(ri_rs_hfx%ri_rs%cell%perd == 0)
      IF (atom_blocks) THEN
         X => ri_rs_hfx%auto_ri%metric_eigenvectors
         lambda => ri_rs_hfx%auto_ri%metric_eigenvalues
      ELSE
         X => ri_rs_hfx%metric_eigenvectors
         lambda => ri_rs_hfx%metric_eigenvalues
      END IF

      ! 2. B_li and G_ij
      CALL create_fm_from_dbcsr(ri_rs_hfx%ri_rs%mat_Z_lP, ri_struct%context, Z_lP)
      CALL cp_fm_create(B, grid_struct)
      CALL parallel_gemm("N", "N", n_l, n, n, 1.0_dp, dE_dZtilde, X, 0.0_dp, B)
      CALL cp_fm_release(dE_dZtilde)
      CALL parallel_gemm("T", "N", n, n, n_l, 1.0_dp, Z_lP, B, 0.0_dp, work)
      CALL cp_fm_release(Z_lP)
      CALL parallel_gemm("T", "N", n, n, n, 1.0_dp, X, work, 0.0_dp, G)

      ! 3. ∂E/∂Z_lP
      CALL cp_fm_column_scale(B, regularized_inverse_eigenvalues(lambda, ri_rs_hfx%regularization_RI))
      CALL cp_fm_create(dE_dZ, grid_struct)
      CALL parallel_gemm("N", "T", n_l, n, n, 1.0_dp, B, X, 0.0_dp, dE_dZ)
      CALL cp_fm_release(B)

      ! 4. ∂E/∂M_PQ
      mu = ri_rs_hfx%regularization_RI*SUM(lambda)/REAL(n, dp)
      ALLOCATE (G_ii(n))
      CALL cp_fm_get_diag(G, G_ii)
      dE_dmu = 0.0_dp
      IF (.NOT. atom_blocks) dE_dmu = -2.0_dp*mu*SUM(G_ii*lambda/(lambda**2 + mu**2)**2)
      DO i_col = 1, ncol_local
         j = col_indices(i_col)
         DO i_row = 1, nrow_local
            i = row_indices(i_row)
            G%local_data(i_row, i_col) = G%local_data(i_row, i_col)*(mu**2 - lambda(i)*lambda(j))/ &
                                         ((lambda(i)**2 + mu**2)*(lambda(j)**2 + mu**2))
            IF (i == j) G%local_data(i_row, i_col) = G%local_data(i_row, i_col) + &
                                                     ri_rs_hfx%regularization_RI*dE_dmu/REAL(n, dp)
         END DO
      END DO
      CALL parallel_gemm("N", "N", n, n, n, 1.0_dp, X, G, 0.0_dp, work)
      CALL parallel_gemm("N", "T", n, n, n, 1.0_dp, work, X, 0.0_dp, G)
      CALL cp_fm_create(dE_dmetric, ri_struct)
      CALL cp_fm_transpose(G, dE_dmetric)
      CALL cp_fm_scale_and_add(0.5_dp, dE_dmetric, 0.5_dp, G)
      CALL cp_fm_release(G)
      CALL cp_fm_release(work)

      CALL timestop(handle)

   END SUBROUTINE fit_and_metric_derivatives

! **************************************************************************************************
!> \brief Forces and stress of the G = 0 term E = (α s m/2) Σ_σ Σ_μνλκ P^σ_μν S_νλ P^σ_λκ S_κμ,
!>
!>          dE = m Σ_μν X_μν dS_μν,   X_μν = α s Σ_σ Σ_λκ P^σ_μλ S_λκ P^σ_κν,
!>          ∂E/∂m = ½ Σ_μν X_μν S_μν.
!>
!>        The stress is added to the virial of qs_env by build_overlap_force.
!> \param qs_env overlap and its neighbour list
!> \param ri_rs_hfx cell and m
!> \param rho_ao P^σ_μν, indexed (spin, 1)
!> \param alpha_s α s
!> \param dE_dm ∂E/∂m
!> \param dE_dR dE/dR_A, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE overlap_forces_stress(qs_env, ri_rs_hfx, rho_ao, alpha_s, dE_dm, dE_dR)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(hfx_ri_rs_gamma_type), INTENT(IN)             :: ri_rs_hfx
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rho_ao
      REAL(KIND=dp), INTENT(IN)                          :: alpha_s
      REAL(KIND=dp), INTENT(OUT)                         :: dE_dm
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :)

      CHARACTER(LEN=7)                                   :: ao_basis_type
      INTEGER                                            :: ispin
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s
      TYPE(dbcsr_type)                                   :: PS, X
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_ao
      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      dE_dm = 0.0_dp
      IF (ALL(ri_rs_hfx%ri_rs%cell%perd == 0)) RETURN

      CALL get_qs_env(qs_env, ks_env=ks_env)
      CALL ao_basis_overlap(qs_env, matrix_s, ao_basis_type, sab_ao)

      ! X_μν for the pairs of atomic orbitals with an overlap
      CALL dbcsr_copy(X, matrix_s(1, 1)%matrix)
      CALL dbcsr_set(X, 0.0_dp)
      CALL dbcsr_create(PS, template=matrix_s(1, 1)%matrix, matrix_type=dbcsr_type_no_symmetry)
      DO ispin = 1, SIZE(rho_ao, 1)
         CALL dbcsr_multiply("N", "N", 1.0_dp, rho_ao(ispin, 1)%matrix, matrix_s(1, 1)%matrix, 0.0_dp, PS)
         CALL dbcsr_multiply("N", "N", alpha_s, PS, rho_ao(ispin, 1)%matrix, 1.0_dp, X, &
                             retain_sparsity=.TRUE.)
      END DO
      CALL dbcsr_release(PS)
      CALL dbcsr_dot(X, matrix_s(1, 1)%matrix, dE_dm)
      dE_dm = 0.5_dp*dE_dm

      ! build_overlap_force adds -Σ_μν X_μν dS_μν for the matrix X_μν that it is called with
      CALL dbcsr_scale(X, -ri_rs_hfx%madelung_scale)
      CALL build_overlap_force(ks_env, dE_dR, TRIM(ao_basis_type), TRIM(ao_basis_type), sab_ao, &
                               matrix_p=X)
      CALL dbcsr_release(X)

   END SUBROUTINE overlap_forces_stress

END MODULE hfx_ri_rs_gamma_forces
