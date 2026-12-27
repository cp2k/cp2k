!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Forces and stress of the exchange energy of the products of atomic orbitals with a steep
!>        part (all-electron basis sets, functions S, s, a and coefficients Q_Ss, X^s_aλ, T_aμ:
!>        ri_rs_steep_products). With f = -α/2 (closed shell) or -α (spin-polarised), α the fraction of
!>        exact exchange, and the functions e = {a, λ} of one atom, these products give for one spin
!>
!>          E = 2 f Σ_ls U_ls Σ_aλ X^s_aλ ρ_la ρ_lλ
!>              + (f/2) Σ_ss' W_ss' Σ_ee'gg' B^s_eg B^s'_e'g' P_ee' P_gg',
!>
!>          ρ_le = Σ_ν v_ν(r_l) P_νe,   U_ls = Σ_P Z̃_lP V_Ps,   Z̃_lP = Σ_P' Z_lP' M⁺_P'P,
!>
!>          V_Ps = (P|v|s),   W_ss' = (s|v|s'),   B^s_aλ = B^s_λa = X^s_aλ, all other B^s_ee' = 0.
!>
!>        When the atoms move, the integrals (S|m_μ h_λ) also change outside the space of the few s and
!>        a; therefore the forces sum over all functions S and all atomic orbitals μ.
!> \par History
!>      12.2026 created
! **************************************************************************************************
MODULE ri_rs_steep_products_forces
   USE auto_ri_types,                   ONLY: auto_ri_contraction_of_atom,&
                                              auto_ri_type
   USE basis_set_types,                 ONLY: gto_basis_set_p_type
   USE cell_types,                      ONLY: pbc
   USE cp_array_utils,                  ONLY: cp_2d_r_p_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_copy, dbcsr_create, dbcsr_distribution_get, dbcsr_distribution_type, dbcsr_get_info, &
        dbcsr_multiply, dbcsr_release, dbcsr_set, dbcsr_type
   USE cp_dbcsr_contrib,                ONLY: dbcsr_reserve_all_blocks
   USE cp_dbcsr_operations,             ONLY: copy_fm_to_dbcsr
   USE cp_fm_basic_linalg,              ONLY: cp_fm_scale_and_add,&
                                              cp_fm_transpose
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE input_constants,                 ONLY: do_potential_coulomb
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_integral_utils,               ONLY: basis_set_list_setup
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE ri_rs_gamma_dbcsr_matrices,      ONLY: create_fm_from_dbcsr
   USE ri_rs_gamma_exchange,            ONLY: exchange_interaction_forces_stress
   USE ri_rs_steep_products,            ONLY: &
        atoms_of_functions, basis_type_RI_and_S, blocks_at, blocks_of_this_rank, &
        create_grid_matrix_of_e, create_matrix_of_atoms, images_near_steep_atom, &
        interaction_of_ri_and_steep_functions, interaction_with_fit_functions, &
        potential_of_steep_functions, potential_times_density_on_grid, &
        products_with_density_matrix, register_ri_and_steep_functions, &
        remove_ri_and_steep_functions, writable_blocks_at
   USE ri_rs_three_centre_integrals,    ONLY: three_centre_context_create,&
                                              three_centre_context_release,&
                                              three_centre_integral_derivatives_of_atom_triple,&
                                              three_centre_workspace_create,&
                                              three_centre_workspace_release
   USE ri_rs_types,                     ONLY: ri_rs_env,&
                                              steep_products_type,&
                                              three_centre_context_type,&
                                              three_centre_workspace_type
   USE virial_methods,                  ONLY: virial_pair_force
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_steep_products_forces'

   PUBLIC :: interaction_forces_stress_with_steep_functions, steep_products_forces_stress

   ! grid points of a matrix product that one thread takes at a time
   INTEGER, PARAMETER, PRIVATE :: grid_points_per_chunk = 256

CONTAINS

! **************************************************************************************************
!> \brief Exchange energy E of the products with a steep part (module header): the part of the
!>        forces and of the stress from the integrals D^S_μλ = (S|m_μ h_λ) of the steep products,
!>        and the derivatives of E for the parts that the diffuse products have as well
!> \param qs_env ...
!> \param ri_rs v_ν(r_l), Z_lP, atoms, cell and ranks
!> \param steep ...
!> \param basis_set_RI RI functions of every element
!> \param auto_ri AUTO_RI contraction of the RI functions
!> \param matrix_M_inverse M⁺
!> \param potential interaction v
!> \param P_ve P_νe of every spin (density_matrix_of_steep_products)
!> \param P_ee P_ee' of every spin
!> \param P_v_ao P_νμ of every spin
!> \param P_e_ao P_eμ of every spin
!> \param factor f
!> \param dE_dphi ∂E/∂v_ν(r_l), added
!> \param dE_dZ_M_inverse ∂E/∂Z̃_lP, added
!> \param dE_dV_Ps ∂E/∂V_Ps, created here
!> \param dE_dW ∂E/∂W_ss', created here
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE steep_products_forces_stress(qs_env, ri_rs, steep, basis_set_RI, auto_ri, &
                                           matrix_M_inverse, potential, P_ve, P_ee, P_v_ao, &
                                           P_e_ao, factor, dE_dphi, dE_dZ_M_inverse, dE_dV_Ps, &
                                           dE_dW, dE_dR, virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: basis_set_RI
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_M_inverse
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      TYPE(dbcsr_type), DIMENSION(:), INTENT(IN)         :: P_ve, P_ee, P_v_ao, P_e_ao
      REAL(KIND=dp), INTENT(IN)                          :: factor
      TYPE(cp_fm_type), INTENT(IN)                       :: dE_dphi, dE_dZ_M_inverse
      TYPE(dbcsr_type), INTENT(OUT)                      :: dE_dV_Ps, dE_dW
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'steep_products_forces_stress'

      INTEGER                                            :: handle, i
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_RI_of_kind
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(dbcsr_type)                                   :: matrix_V, V_Ps

      CALL timeset(routineN, handle)

      ! 1. v between all RI functions P (AUTO_RI: reference functions) and S, V_Ps = Σ_S (P|v|S)
      ! Q_Ss
      blacs_env => dE_dphi%matrix_struct%context
      CALL interaction_of_ri_and_steep_functions(qs_env, ri_rs, basis_set_RI, steep%basis_set_S, &
                                                 blacs_env, potential, n_RI_of_kind, matrix_V)
      CALL interaction_with_fit_functions(ri_rs, auto_ri, steep, matrix_M_inverse, matrix_V, &
                                          n_RI_of_kind, [(i, i=1, SIZE(steep%atoms))], V_Ps)

      ! 2. ∂E/∂v_ν(r_l), ∂E/∂Z̃_lP, ∂E/∂V_Ps and ∂E/∂W_ss'
      CALL steep_exchange_energy_derivatives(ri_rs, steep, matrix_M_inverse, V_Ps, P_ve, P_ee, &
                                             factor, dE_dphi, dE_dZ_M_inverse, dE_dV_Ps, dE_dW)
      CALL dbcsr_release(V_Ps)

      ! 3. dE/dR_A += Σ_Sμλ ∂E/∂D^S_μλ dD^S_μλ/dR_A
      CALL steep_integrals_forces_stress(ri_rs, steep, auto_ri, matrix_M_inverse, matrix_V, &
                                         n_RI_of_kind, P_v_ao, P_e_ao, P_ee, factor, dE_dR, virial)
      CALL dbcsr_release(matrix_V)

      CALL timestop(handle)

   END SUBROUTINE steep_products_forces_stress

! **************************************************************************************************
!> \brief Derivatives of the exchange energy E of the products with a steep part (module header),
!>        summed over the spins. With F_le = Σ_e's U_ls B^s_ee' ρ_le' and Y^s_eg' = Σ_g B^s_eg
!>        P_gg',
!>
!>          ∂E/∂v_ν(r_l) = 2 f Σ_e F_le P_eν,
!>
!>          ∂E/∂U_ls = 2 f Σ_aλ X^s_aλ ρ_la ρ_lλ,
!>
!>          ∂E/∂Z̃_lP = Σ_s ∂E/∂U_ls V_Ps,   ∂E/∂V_Ps = Σ_l Z̃_lP ∂E/∂U_ls,
!>
!>          ∂E/∂W_ss' = f Σ_bσ X^s'_bσ Σ_e P_eb Y^s_eσ
!> \param ri_rs v_ν(r_l) and Z_lP
!> \param steep X^s_aλ and U_ls
!> \param matrix_M_inverse M⁺
!> \param V_Ps V_Ps
!> \param P_ve P_νe of every spin
!> \param P_ee P_ee' of every spin
!> \param factor f
!> \param dE_dphi ∂E/∂v_ν(r_l), added
!> \param dE_dZ_M_inverse ∂E/∂Z̃_lP, added
!> \param dE_dV_Ps ∂E/∂V_Ps, created here
!> \param dE_dW ∂E/∂W_ss', created here
! **************************************************************************************************
   SUBROUTINE steep_exchange_energy_derivatives(ri_rs, steep, matrix_M_inverse, V_Ps, P_ve, P_ee, &
                                                factor, dE_dphi, dE_dZ_M_inverse, dE_dV_Ps, dE_dW)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_M_inverse, V_Ps
      TYPE(dbcsr_type), DIMENSION(:), INTENT(IN)         :: P_ve, P_ee
      REAL(KIND=dp), INTENT(IN)                          :: factor
      TYPE(cp_fm_type), INTENT(IN)                       :: dE_dphi, dE_dZ_M_inverse
      TYPE(dbcsr_type), INTENT(OUT)                      :: dE_dV_Ps, dE_dW

      CHARACTER(LEN=*), PARAMETER :: routineN = 'steep_exchange_energy_derivatives'

      INTEGER                                            :: handle, ispin
      TYPE(dbcsr_type)                                   :: dE_dphi_steep, dE_dU, dE_dZ_steep, F, &
                                                            rho, Z_dE_dU

      CALL timeset(routineN, handle)

      ! with the blocks of U_ls and W_ss'
      CALL dbcsr_copy(dE_dU, steep%potential_on_grid)
      CALL dbcsr_set(dE_dU, 0.0_dp)
      CALL dbcsr_copy(dE_dW, steep%interaction)
      CALL dbcsr_set(dE_dW, 0.0_dp)
      CALL dbcsr_create(dE_dphi_steep, template=ri_rs%mat_phi_mu_l)
      DO ispin = 1, SIZE(P_ve)
         ! ρ_le = Σ_ν v_ν(r_l) P_νe
         CALL create_grid_matrix_of_e(ri_rs, steep, rho)
         CALL dbcsr_multiply("N", "N", 1.0_dp, ri_rs%mat_phi_mu_l, P_ve(ispin), 0.0_dp, rho)

         ! ∂E/∂v_ν(r_l) = 2 f Σ_e F_le P_eν
         CALL potential_times_density_on_grid(steep, rho, F)
         CALL dbcsr_multiply("N", "T", 2.0_dp*factor, F, P_ve(ispin), 1.0_dp, dE_dphi_steep)
         CALL dbcsr_release(F)

         ! ∂E/∂U_ls = 2 f Σ_aλ X^s_aλ ρ_la ρ_lλ
         CALL add_derivative_potential_on_grid(steep, rho, 2.0_dp*factor, dE_dU)
         CALL dbcsr_release(rho)

         ! ∂E/∂W_ss' = f Σ_bσ X^s'_bσ Σ_e P_eb Y^s_eσ
         CALL add_derivative_interaction(steep, P_ee(ispin), factor, dE_dW)
      END DO
      CALL add_dbcsr_to_fm(dE_dphi_steep, dE_dphi)
      CALL dbcsr_release(dE_dphi_steep)

      ! ∂E/∂Z̃_lP = Σ_s ∂E/∂U_ls V_Ps
      CALL dbcsr_create(dE_dZ_steep, template=ri_rs%mat_Z_lP)
      CALL dbcsr_multiply("N", "T", 1.0_dp, dE_dU, V_Ps, 0.0_dp, dE_dZ_steep)
      CALL add_dbcsr_to_fm(dE_dZ_steep, dE_dZ_M_inverse)
      CALL dbcsr_release(dE_dZ_steep)

      ! ∂E/∂V_Ps = Σ_P' M⁺_PP' Σ_l Z_lP' ∂E/∂U_ls
      CALL dbcsr_create(Z_dE_dU, template=V_Ps)
      CALL dbcsr_multiply("T", "N", 1.0_dp, ri_rs%mat_Z_lP, dE_dU, 0.0_dp, Z_dE_dU)
      CALL dbcsr_create(dE_dV_Ps, template=V_Ps)
      CALL dbcsr_multiply("N", "N", 1.0_dp, matrix_M_inverse, Z_dE_dU, 0.0_dp, dE_dV_Ps)
      CALL dbcsr_release(Z_dE_dU)
      CALL dbcsr_release(dE_dU)

      CALL timestop(handle)

   END SUBROUTINE steep_exchange_energy_derivatives

! **************************************************************************************************
!> \brief fm += matrix
!> \param matrix ...
!> \param fm ...
! **************************************************************************************************
   SUBROUTINE add_dbcsr_to_fm(matrix, fm)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      TYPE(cp_fm_type), INTENT(IN)                       :: fm

      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type)                                   :: term

      blacs_env => fm%matrix_struct%context
      CALL create_fm_from_dbcsr(matrix, blacs_env, term)
      CALL cp_fm_scale_and_add(1.0_dp, fm, 1.0_dp, term)
      CALL cp_fm_release(term)

   END SUBROUTINE add_dbcsr_to_fm

! **************************************************************************************************
!> \brief ∂E/∂U_ls += c Σ_aλ X^s_aλ ρ_la ρ_lλ for every atom with steep products
!> \param steep X^s_aλ
!> \param rho ρ_le
!> \param factor c
!> \param dE_dU ∂E/∂U_ls
! **************************************************************************************************
   SUBROUTINE add_derivative_potential_on_grid(steep, rho, factor, dE_dU)
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(dbcsr_type), INTENT(IN)                       :: rho
      REAL(KIND=dp), INTENT(IN)                          :: factor
      TYPE(dbcsr_type), INTENT(INOUT)                    :: dE_dU

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_derivative_potential_on_grid'

      INTEGER                                            :: a, handle, i_block, lambda, n_a, &
                                                            n_blocks, n_l, n_steep
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: col, row
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: rho_rho
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: dU_block, rho_block

      CALL timeset(routineN, handle)

      CALL blocks_of_this_rank(rho, row, col, rho_block)
      CALL writable_blocks_at(dE_dU, row, col, dU_block)
      n_blocks = SIZE(row)
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
!$OMP    PRIVATE(A, i_block, lambda, n_a, n_l, n_steep, rho_rho) &
!$OMP    SHARED(col, dU_block, factor, n_blocks, rho_block, steep)
      DO i_block = 1, n_blocks
         IF (.NOT. ASSOCIATED(dU_block(i_block)%array)) CYCLE
         ASSOCIATE (atom => steep%atoms(col(i_block)), rho_l => rho_block(i_block)%array)
            n_l = SIZE(rho_l, 1)
            n_a = atom%n_a
            n_steep = SIZE(atom%steep_aos)
            ALLOCATE (rho_rho(n_l, n_a, n_steep))
            DO lambda = 1, n_steep
               DO a = 1, n_a
                  rho_rho(:, a, lambda) = rho_l(:, a)*rho_l(:, n_a + lambda)
               END DO
            END DO
            CALL dgemm("N", "T", n_l, atom%n_fit, n_a*n_steep, factor, rho_rho, n_l, atom%X, &
                       atom%n_fit, 1.0_dp, dU_block(i_block)%array, n_l)
            DEALLOCATE (rho_rho)
         END ASSOCIATE
      END DO
!$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE add_derivative_potential_on_grid

! **************************************************************************************************
!> \brief ∂E/∂W_ss' += f Σ_bσ X^s'_bσ Σ_e P_eb Y^s_eσ with Y^s_eσ = Σ_g B^s_eg P_gσ for all pairs of
!>        atoms with steep products
!> \param steep X^s_aλ
!> \param P_ee P_ee'
!> \param factor f
!> \param dE_dW ∂E/∂W_ss'
! **************************************************************************************************
   SUBROUTINE add_derivative_interaction(steep, P_ee, factor, dE_dW)
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(dbcsr_type), INTENT(IN)                       :: P_ee
      REAL(KIND=dp), INTENT(IN)                          :: factor
      TYPE(dbcsr_type), INTENT(INOUT)                    :: dE_dW

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_derivative_interaction'

      INTEGER                                            :: handle, i_block, n_b, n_blocks, n_e, &
                                                            n_s, n_sigma, sigma
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: col, row
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: R, Y
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: dW_block, P_block

      CALL timeset(routineN, handle)

      CALL blocks_of_this_rank(P_ee, row, col, P_block)
      CALL writable_blocks_at(dE_dW, row, col, dW_block)
      n_blocks = SIZE(row)
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) &
!$OMP    PRIVATE(i_block, n_b, n_e, n_s, n_sigma, R, sigma, Y) &
!$OMP    SHARED(col, dW_block, factor, n_blocks, P_block, row, steep)
      DO i_block = 1, n_blocks
         IF (.NOT. ASSOCIATED(dW_block(i_block)%array)) CYCLE
         ASSOCIATE (atom_i => steep%atoms(row(i_block)), atom_j => steep%atoms(col(i_block)), &
                    P => P_block(i_block)%array)
            n_e = SIZE(P, 1)
            n_s = atom_i%n_fit
            n_b = atom_j%n_a
            n_sigma = SIZE(atom_j%steep_aos)
            CALL products_with_density_matrix(atom_i, P(:, n_b + 1:), Y)
            ALLOCATE (R(n_s, n_b, n_sigma))
            DO sigma = 1, n_sigma
               CALL dgemm("N", "N", n_s, n_b, n_e, 1.0_dp, Y(1, 1, sigma), n_s, P, SIZE(P, 1), &
                          0.0_dp, R(1, 1, sigma), n_s)
            END DO
            CALL dgemm("N", "T", n_s, atom_j%n_fit, n_b*n_sigma, factor, R, n_s, atom_j%X, &
                       atom_j%n_fit, 1.0_dp, dW_block(i_block)%array, n_s)
            DEALLOCATE (R)
         END ASSOCIATE
      END DO
!$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE add_derivative_interaction

! **************************************************************************************************
!> \brief Forces and stress from the interaction between all RI functions P and steep functions s,
!>
!>          dE = Σ_PQ ∂E/∂V_PQ dV_PQ + Σ_Ps ∂E/∂V_Ps dV_Ps + Σ_ss' ∂E/∂W_ss' dW_ss',
!>          s  = Σ_S Q_Ss S
!> \param qs_env ...
!> \param ri_rs atoms, cell and ranks
!> \param steep Q_Ss and the functions S
!> \param basis_set_RI RI functions of every element
!> \param auto_ri AUTO_RI contraction of the RI functions
!> \param potential interaction v
!> \param dE_dV ∂E/∂V_PQ
!> \param dE_dV_Ps ∂E/∂V_Ps
!> \param dE_dW ∂E/∂W_ss'
!> \param dE_dm ∂E/∂m of the G = 0 term
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE interaction_forces_stress_with_steep_functions(qs_env, ri_rs, steep, basis_set_RI, &
                                                             auto_ri, potential, dE_dV, dE_dV_Ps, &
                                                             dE_dW, dE_dm, dE_dR, virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: basis_set_RI
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      TYPE(cp_fm_type), INTENT(IN)                       :: dE_dV
      TYPE(dbcsr_type), INTENT(IN)                       :: dE_dV_Ps, dE_dW
      REAL(KIND=dp), INTENT(IN)                          :: dE_dm
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'interaction_forces_stress_with_steep_functions'

      INTEGER                                            :: handle
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_RI_of_kind, n_S_of_kind
      TYPE(auto_ri_type)                                 :: contraction
      TYPE(cp_fm_type)                                   :: gamma_V
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL register_ri_and_steep_functions(qs_env, basis_set_RI, steep%basis_set_S, &
                                           ri_rs%eps_filter, n_RI_of_kind, n_S_of_kind)
      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set)
      ALLOCATE (basis_set(SIZE(n_RI_of_kind)))
      CALL basis_set_list_setup(basis_set, basis_type_RI_and_S, qs_kind_set)

      ! the functions {P, s} of every atom are contractions of the reference functions {P', S}
      CALL contraction_of_ri_and_fit_functions(ri_rs, steep, auto_ri, n_RI_of_kind, n_S_of_kind, &
                                               contraction)
      CALL derivative_of_all_interactions(ri_rs, steep, contraction, dE_dV, dE_dV_Ps, dE_dW, &
                                          gamma_V)
      CALL exchange_interaction_forces_stress(qs_env, ri_rs, basis_set, basis_type_RI_and_S, &
                                              contraction, potential, gamma_V, dE_dm, dE_dR, virial)

      CALL cp_fm_release(gamma_V)
      CALL remove_ri_and_steep_functions(qs_env)
      DEALLOCATE (basis_set)

      CALL timestop(handle)

   END SUBROUTINE interaction_forces_stress_with_steep_functions

! **************************************************************************************************
!> \brief Contraction of the functions {P', S} of every atom to {P, s}: the one of AUTO_RI (without
!>        AUTO_RI the unit matrix) for the RI functions and Q_Ss for the steep functions
!> \param ri_rs atoms
!> \param steep Q_Ss
!> \param auto_ri AUTO_RI contraction of the RI functions
!> \param n_RI_of_kind number of the P' of every element
!> \param n_S_of_kind number of the S of every element
!> \param contraction the contraction in the form of AUTO_RI
! **************************************************************************************************
   SUBROUTINE contraction_of_ri_and_fit_functions(ri_rs, steep, auto_ri, n_RI_of_kind, &
                                                  n_S_of_kind, contraction)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_RI_of_kind, n_S_of_kind
      TYPE(auto_ri_type), INTENT(OUT)                    :: contraction

      INTEGER                                            :: first, i, iatom, n, n_atom, n_fit, n_P, &
                                                            n_RI, n_S
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: kind_of
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: U, U_Pp

      n_atom = ri_rs%n_atom
      ALLOCATE (kind_of(n_atom))
      kind_of(:) = [(ri_rs%particle_set(iatom)%atomic_kind%kind_number, iatom=1, n_atom)]
      contraction%enabled = .TRUE.
      contraction%ready = .TRUE.
      ALLOCATE (contraction%sizes_ref_RI(n_atom), contraction%sizes_opt_RI(n_atom), &
                contraction%U_Pp_atom_offset(n_atom))
      contraction%sizes_ref_RI(:) = n_RI_of_kind(kind_of) + n_S_of_kind(kind_of)
      contraction%sizes_opt_RI(:) = n_RI_of_kind(kind_of)
      IF (auto_ri%enabled) contraction%sizes_opt_RI(:) = auto_ri%sizes_opt_RI
      DO i = 1, SIZE(steep%atoms)
         iatom = steep%atoms(i)%atom
         contraction%sizes_opt_RI(iatom) = contraction%sizes_opt_RI(iatom) + steep%atoms(i)%n_fit
      END DO
      ALLOCATE (contraction%U_Pp_atom(SUM(contraction%sizes_ref_RI*contraction%sizes_opt_RI)))

      first = 1
      DO iatom = 1, n_atom
         n_RI = n_RI_of_kind(kind_of(iatom))
         n_S = n_S_of_kind(kind_of(iatom))
         i = FINDLOC(steep%atoms(:)%atom, iatom, DIM=1)
         n_fit = 0
         IF (i > 0) n_fit = steep%atoms(i)%n_fit
         n_P = contraction%sizes_opt_RI(iatom) - n_fit
         ALLOCATE (U(n_RI + n_S, n_P + n_fit))
         U(:, :) = 0.0_dp
         IF (auto_ri%enabled) THEN
            CALL auto_ri_contraction_of_atom(auto_ri, iatom, U_Pp)
            U(:n_RI, :n_P) = U_Pp
         ELSE
            DO n = 1, n_RI
               U(n, n) = 1.0_dp
            END DO
         END IF
         IF (i > 0) U(n_RI + 1:, n_P + 1:) = steep%atoms(i)%Q
         contraction%U_Pp_atom_offset(iatom) = first
         contraction%U_Pp_atom(first:first + SIZE(U) - 1) = RESHAPE(U, [SIZE(U)])
         first = first + SIZE(U)
         DEALLOCATE (U)
      END DO

   END SUBROUTINE contraction_of_ri_and_fit_functions

! **************************************************************************************************
!> \brief Symmetric matrix with the blocks {∂E/∂V_PQ, ½ ∂E/∂V_Ps; ½ ∂E/∂V_Qs', ∂E/∂W_ss'} for the
!>        functions {P, s} in the order of the atoms
!> \param ri_rs atoms
!> \param steep the atoms with functions s
!> \param contraction numbers of the functions {P, s} of every atom
!> \param dE_dV ∂E/∂V_PQ
!> \param dE_dV_Ps ∂E/∂V_Ps
!> \param dE_dW ∂E/∂W_ss'
!> \param gamma_V the matrix, created here
! **************************************************************************************************
   SUBROUTINE derivative_of_all_interactions(ri_rs, steep, contraction, dE_dV, dE_dV_Ps, dE_dW, &
                                             gamma_V)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(auto_ri_type), INTENT(IN)                     :: contraction
      TYPE(cp_fm_type), INTENT(IN)                       :: dE_dV
      TYPE(dbcsr_type), INTENT(IN)                       :: dE_dV_Ps, dE_dW
      TYPE(cp_fm_type), INTENT(OUT)                      :: gamma_V

      INTEGER                                            :: i
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: all_atoms, n_P, no_shift
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type)                                   :: gamma_transposed
      TYPE(dbcsr_type)                                   :: gamma_blocks, gamma_PQ

      ALLOCATE (all_atoms, SOURCE=[(i, i=1, ri_rs%n_atom)])
      ALLOCATE (n_P, SOURCE=contraction%sizes_opt_RI)
      n_P(steep%atoms(:)%atom) = n_P(steep%atoms(:)%atom) - steep%atoms(:)%n_fit
      CALL create_matrix_of_atoms(ri_rs, all_atoms, n_P, "PQ", gamma_PQ, row_atoms=all_atoms, &
                                  row_sizes=n_P)
      CALL copy_fm_to_dbcsr(dE_dV, gamma_PQ, keep_sparsity=.FALSE.)

      CALL create_matrix_of_atoms(ri_rs, all_atoms, contraction%sizes_opt_RI, "gamma", &
                                  gamma_blocks, row_atoms=all_atoms, row_sizes=contraction%sizes_opt_RI)
      CALL dbcsr_reserve_all_blocks(gamma_blocks)
      CALL dbcsr_set(gamma_blocks, 0.0_dp)
      ALLOCATE (no_shift(ri_rs%n_atom))
      no_shift(:) = 0
      CALL add_parts_of_blocks(gamma_PQ, all_atoms, all_atoms, no_shift, no_shift, gamma_blocks)
      CALL add_parts_of_blocks(dE_dV_Ps, all_atoms, steep%atoms(:)%atom, no_shift, n_P, &
                               gamma_blocks)
      CALL add_parts_of_blocks(dE_dW, steep%atoms(:)%atom, steep%atoms(:)%atom, n_P, n_P, &
                               gamma_blocks)
      CALL dbcsr_release(gamma_PQ)

      blacs_env => dE_dV%matrix_struct%context
      CALL create_fm_from_dbcsr(gamma_blocks, blacs_env, gamma_V)
      CALL dbcsr_release(gamma_blocks)
      CALL cp_fm_create(gamma_transposed, gamma_V%matrix_struct)
      CALL cp_fm_transpose(gamma_V, gamma_transposed)
      CALL cp_fm_scale_and_add(0.5_dp, gamma_V, 0.5_dp, gamma_transposed)
      CALL cp_fm_release(gamma_transposed)

   END SUBROUTINE derivative_of_all_interactions

! **************************************************************************************************
!> \brief Adds the blocks of a matrix to parts of the blocks (A, B) of a matrix with one block for
!>        every pair of atoms; both blocks belong to the same rank (create_matrix_of_atoms)
!> \param part the matrix with the parts
!> \param atom_of_row atom of every block row of part
!> \param atom_of_col atom of every block column of part
!> \param row_shift row of the first element in the block of every atom, minus one
!> \param col_shift column of the first element in the block of every atom, minus one
!> \param matrix the matrix, all its blocks exist
! **************************************************************************************************
   SUBROUTINE add_parts_of_blocks(part, atom_of_row, atom_of_col, row_shift, col_shift, matrix)
      TYPE(dbcsr_type), INTENT(IN)                       :: part
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_row, atom_of_col, row_shift, &
                                                            col_shift
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

      INTEGER                                            :: first_col, first_row, i, last_col, &
                                                            last_row
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_A, atom_B, col, row
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: block, whole_block

      CALL blocks_of_this_rank(part, row, col, block)
      ALLOCATE (atom_A(SIZE(row)), atom_B(SIZE(col)))
      atom_A(:) = atom_of_row(row)
      atom_B(:) = atom_of_col(col)
      CALL writable_blocks_at(matrix, atom_A, atom_B, whole_block)
      DO i = 1, SIZE(row)
         first_row = row_shift(atom_A(i)) + 1
         last_row = row_shift(atom_A(i)) + SIZE(block(i)%array, 1)
         first_col = col_shift(atom_B(i)) + 1
         last_col = col_shift(atom_B(i)) + SIZE(block(i)%array, 2)
         ASSOCIATE (whole => whole_block(i)%array(first_row:last_row, first_col:last_col))
            whole(:, :) = whole + block(i)%array
         END ASSOCIATE
      END DO

   END SUBROUTINE add_parts_of_blocks

! **************************************************************************************************
!> \brief Forces and stress from the integrals D^S_μλ = (S|m_μ h_λ) of all atoms A with steep
!>        products,
!>
!>          dE = Σ_ASμλ Γ^S_μλ dD^S_μλ,
!>
!>          Γ^S_μλ = 2 f Σ_l U_lS ρ_lλ ρ_lμ + 2 f Σ_e' (Σ_s' W_s'S Y^s'_e'λ) P_e'μ,
!>          ρ_lμ   = Σ_ν v_ν(r_l) P_νμ,
!>
!>        for all functions S of the atom and all atomic orbitals μ: the change of D^S_μλ is not in
!>        the space of the functions s and a
!> \param ri_rs v_ν(r_l), atoms, cell and ranks
!> \param steep ...
!> \param auto_ri AUTO_RI contraction of the RI functions
!> \param matrix_M_inverse M⁺
!> \param matrix_V v between all {P, S} (interaction_of_ri_and_steep_functions)
!> \param n_RI_of_kind number of the P in matrix_V of every element
!> \param P_v_ao P_νμ of every spin
!> \param P_e_ao P_eμ of every spin
!> \param P_ee P_ee' of every spin
!> \param factor f
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE steep_integrals_forces_stress(ri_rs, steep, auto_ri, matrix_M_inverse, matrix_V, &
                                            n_RI_of_kind, P_v_ao, P_e_ao, P_ee, factor, dE_dR, &
                                            virial)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(steep_products_type), INTENT(IN)              :: steep
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_M_inverse, matrix_V
      INTEGER, DIMENSION(:), INTENT(IN)                  :: n_RI_of_kind
      TYPE(dbcsr_type), DIMENSION(:), INTENT(IN)         :: P_v_ao, P_e_ao, P_ee
      REAL(KIND=dp), INTENT(IN)                          :: factor
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'steep_integrals_forces_stress'

      INTEGER                                            :: first, handle, i, iatom, icol_batch, &
                                                            ispin, isteep, last, mypcol, myprow, &
                                                            n_atoms, npcols, nspins
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_ao, atom_of_image, near_aos, &
                                                            shift
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: cell_of_image
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: gamma_D
      TYPE(coulomb_operator_type)                        :: coulomb
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: P_e, rho_l
      TYPE(dbcsr_distribution_type)                      :: distribution
      TYPE(dbcsr_type)                                   :: rho, U_lS, V_PS, W_sS
      TYPE(mp_para_env_type)                             :: process_col, process_row
      TYPE(three_centre_context_type)                    :: context

      CALL timeset(routineN, handle)

      CALL dbcsr_get_info(ri_rs%mat_phi_mu_l, distribution=distribution)
      CALL dbcsr_distribution_get(distribution, npcols=npcols, myprow=myprow, mypcol=mypcol)
      CALL process_row%from_split(ri_rs%para_env, myprow)
      CALL process_col%from_split(ri_rs%para_env, mypcol)
      CALL atoms_of_functions(ri_rs, steep%basis_set_AO_mean, atom_of_ao)
      nspins = SIZE(P_ee)

      ! 1. ρ_lμ = Σ_ν v_ν(r_l) P_νμ and P_eμ for all μ and the l and e of this process row
      ALLOCATE (rho_l(nspins), P_e(nspins))
      DO ispin = 1, nspins
         CALL create_matrix_of_atoms(ri_rs, [(i, i=1, ri_rs%n_atom)], &
                                     [(COUNT(atom_of_ao == i), i=1, ri_rs%n_atom)], "rho", rho)
         CALL dbcsr_multiply("N", "N", 1.0_dp, ri_rs%mat_phi_mu_l, P_v_ao(ispin), 0.0_dp, rho)
         CALL rows_of_process_row(rho, process_row, rho_l(ispin)%array)
         CALL dbcsr_release(rho)
         CALL rows_of_process_row(P_e_ao(ispin), process_row, P_e(ispin)%array)
      END DO

      coulomb%potential_type = do_potential_coulomb
      CALL three_centre_context_create(context, coulomb, steep%basis_set_AO_mean, &
                                       steep%basis_set_AO_steep, steep%basis_set_S, &
                                       ri_rs%atomic_kind_set, ri_rs%cell, ri_rs%n_atom, &
                                       ri_rs%para_env, ri_rs%particle_set, derivative_order=1)

      ! about one atom for each process column at a time. iatom: number among all atoms, isteep: among
      ! the atoms with steep products, icol_batch: among the atoms of this batch (block columns)
      n_atoms = SIZE(steep%atoms)
      DO first = 1, n_atoms, npcols
         last = MIN(first + npcols - 1, n_atoms)

         ! 2. W_s'S and U_lS = Σ_P Z_lP Σ_P' M⁺_PP' V_P'S for all S of these atoms
         CALL interaction_with_fit_functions(ri_rs, auto_ri, steep, matrix_M_inverse, matrix_V, &
                                             n_RI_of_kind, [(i, i=first, last)], V_PS, W_ss=W_sS, &
                                             all_steep_functions=.TRUE.)
         CALL potential_of_steep_functions(ri_rs, matrix_M_inverse, V_PS, U_lS)
         CALL dbcsr_release(V_PS)

         DO isteep = first, last
            iatom = steep%atoms(isteep)%atom
            IF (MOD(iatom - 1, npcols) /= mypcol) CYCLE
            CALL images_near_steep_atom(ri_rs, context, iatom, atom_of_ao, &
                                        atom_of_image, cell_of_image, near_aos, shift)

            ! 3. Γ^S_μλ
            icol_batch = isteep - first + 1
            CALL derivative_of_steep_integrals(steep, isteep, icol_batch, near_aos, U_lS, W_sS, rho_l, P_e, &
                                               P_ee, 2.0_dp*factor, gamma_D)
            CALL process_col%sum(gamma_D)

            ! 4. dE = Σ_Sμλ Γ^S_μλ dD^S_μλ, the images of the atoms are shared among the process
            ! column
            CALL add_forces_of_steep_integrals(ri_rs, context, iatom, atom_of_image, &
                                               cell_of_image, shift, process_col, gamma_D, dE_dR, &
                                               virial)
         END DO
         CALL dbcsr_release(U_lS)
         CALL dbcsr_release(W_sS)
      END DO

      CALL three_centre_context_release(context)
      DO ispin = 1, nspins
         DEALLOCATE (rho_l(ispin)%array, P_e(ispin)%array)
      END DO
      CALL process_row%free()
      CALL process_col%free()

      CALL timestop(handle)

   END SUBROUTINE steep_integrals_forces_stress

! **************************************************************************************************
!> \brief The block rows of a matrix that belong to this process row, with all columns
!> \param matrix ...
!> \param process_row ranks of this process row
!> \param rows the rows in the order of rows_of_block, allocated here
! **************************************************************************************************
   SUBROUTINE rows_of_process_row(matrix, process_row, rows)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      TYPE(mp_para_env_type), INTENT(IN)                 :: process_row
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: rows

      INTEGER                                            :: i, n_cols, n_rows
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: col, first_row, row
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_offset
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: block

      CALL dbcsr_get_info(matrix, col_blk_offset=col_offset, nfullcols_total=n_cols)
      CALL first_rows_of_blocks(matrix, first_row, n_rows)
      ALLOCATE (rows(n_rows, n_cols))
      rows(:, :) = 0.0_dp
      CALL blocks_of_this_rank(matrix, row, col, block)
      DO i = 1, SIZE(row)
         rows(first_row(row(i)):first_row(row(i)) + SIZE(block(i)%array, 1) - 1, &
              col_offset(col(i)):col_offset(col(i)) + SIZE(block(i)%array, 2) - 1) = block(i)%array
      END DO
      CALL process_row%sum(rows)

   END SUBROUTINE rows_of_process_row

! **************************************************************************************************
!> \brief Number of the first row of every block row of this process row among the rows of the
!>        process row
!> \param matrix ...
!> \param first_row the numbers, 0 for the block rows of other process rows
!> \param n_rows number of rows of this process row
! **************************************************************************************************
   SUBROUTINE first_rows_of_blocks(matrix, first_row, n_rows)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: first_row
      INTEGER, INTENT(OUT)                               :: n_rows

      INTEGER                                            :: i, myprow
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: row_dist, row_sizes
      TYPE(dbcsr_distribution_type)                      :: distribution

      CALL dbcsr_get_info(matrix, distribution=distribution, row_blk_size=row_sizes)
      CALL dbcsr_distribution_get(distribution, row_dist=row_dist, myprow=myprow)
      ALLOCATE (first_row(SIZE(row_sizes)))
      first_row(:) = 0
      n_rows = 0
      DO i = 1, SIZE(row_sizes)
         IF (row_dist(i) /= myprow) CYCLE
         first_row(i) = n_rows + 1
         n_rows = n_rows + row_sizes(i)
      END DO

   END SUBROUTINE first_rows_of_blocks

! **************************************************************************************************
!> \brief The part of this process row of
!>
!>          Γ^S_μλ = c Σ_σ [Σ_l U_lS ρ_lλ ρ_lμ + Σ_e' (Σ_s' W_s'S Y^s'_e'λ) P_e'μ]
!>
!>        for one atom, all its S and λ and the μ near the atom; Σ_σ is the sum over the spins
!> \param steep ...
!> \param isteep number of the atom in steep%atoms
!> \param icol_batch block column of the atom in U_lS and W_sS
!> \param near_aos the μ near the atom
!> \param U_lS U_lS
!> \param W_sS W_s'S
!> \param rho_l ρ_lμ of every spin for all μ and the l of this process row
!> \param P_e P_e'μ of every spin for all μ and the e' of this process row
!> \param P_ee P_e'e of every spin
!> \param factor c
!> \param gamma_D Γ^S_μλ as (S, number of μ in near_aos, λ), allocated here
! **************************************************************************************************
   SUBROUTINE derivative_of_steep_integrals(steep, isteep, icol_batch, near_aos, U_lS, W_sS, rho_l, P_e, &
                                            P_ee, factor, gamma_D)
      TYPE(steep_products_type), INTENT(IN)              :: steep
      INTEGER, INTENT(IN)                                :: isteep, icol_batch
      INTEGER, DIMENSION(:), INTENT(IN)                  :: near_aos
      TYPE(dbcsr_type), INTENT(IN)                       :: U_lS, W_sS
      TYPE(cp_2d_r_p_type), DIMENSION(:), INTENT(IN)     :: rho_l, P_e
      TYPE(dbcsr_type), DIMENSION(:), INTENT(IN)         :: P_ee
      REAL(KIND=dp), INTENT(IN)                          :: factor
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :), &
         INTENT(OUT)                                     :: gamma_D

      CHARACTER(LEN=*), PARAMETER :: routineN = 'derivative_of_steep_integrals'

      INTEGER                                            :: e, first, first_l, handle, i, ispin, l, &
                                                            lambda, n, n_e, n_l, n_near, n_rows, &
                                                            n_S, n_steep
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: columns, first_e, first_grid, rows
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: col_sizes
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: P_near, rho_near, U, U_rho, W_Y
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: Y
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: P_block, U_block, W_block

      CALL timeset(routineN, handle)

      CALL dbcsr_get_info(U_lS, col_blk_size=col_sizes)
      n_S = col_sizes(icol_batch)
      n_near = SIZE(near_aos)
      n_steep = SIZE(steep%atoms(isteep)%steep_aos)
      ALLOCATE (gamma_D(n_S, n_near, n_steep))
      gamma_D(:, :, :) = 0.0_dp

      ! 1. Σ_l U_lS ρ_lλ ρ_lμ
      CALL first_rows_of_blocks(U_lS, first_grid, n_rows)
      ALLOCATE (rows, SOURCE=PACK([(i, i=1, SIZE(first_grid))], first_grid > 0))
      ALLOCATE (columns(SIZE(rows)))
      columns(:) = icol_batch
      CALL blocks_at(U_lS, rows, columns, U_block)
      ! U_lS with S as the first index
      ALLOCATE (U(n_S, n_rows))
      U(:, :) = 0.0_dp
      DO i = 1, SIZE(rows)
         IF (.NOT. ASSOCIATED(U_block(i)%array)) CYCLE
         first_l = first_grid(rows(i))
         U(:, first_l:first_l + SIZE(U_block(i)%array, 1) - 1) = TRANSPOSE(U_block(i)%array)
      END DO
      DO ispin = 1, SIZE(rho_l)
         ALLOCATE (rho_near(n_rows, n_near))
         rho_near(:, :) = rho_l(ispin)%array(:, near_aos)
!$OMP PARALLEL DEFAULT(NONE) PRIVATE(first, l, lambda, n_l, U_rho) &
!$OMP    SHARED(factor, gamma_D, ispin, isteep, n_near, n_rows, n_S, n_steep, rho_l, rho_near, &
!$OMP           steep, U)
         ALLOCATE (U_rho(n_S, grid_points_per_chunk))
!$OMP DO SCHEDULE(DYNAMIC)
         DO lambda = 1, n_steep
            DO first = 1, n_rows, grid_points_per_chunk
               n_l = MIN(grid_points_per_chunk, n_rows - first + 1)
               DO l = 1, n_l
                  U_rho(:, l) = U(:, first + l - 1)* &
                                rho_l(ispin)%array(first + l - 1, &
                                                   steep%atoms(isteep)%steep_aos(lambda))
               END DO
               CALL dgemm("N", "N", n_S, n_near, n_l, factor, U_rho, n_S, rho_near(first, 1), &
                          n_rows, 1.0_dp, gamma_D(1, 1, lambda), n_S)
            END DO
         END DO
!$OMP END DO
         DEALLOCATE (U_rho)
!$OMP END PARALLEL
         DEALLOCATE (rho_near)
      END DO

      ! 2. Σ_e' (Σ_s' W_s'S Y^s'_e'λ) P_e'μ, atom by atom of the e'
      CALL first_rows_of_blocks(P_ee(1), first_e, n_rows)
      DEALLOCATE (rows, columns)
      ALLOCATE (rows, SOURCE=PACK([(i, i=1, SIZE(first_e))], first_e > 0))
      ALLOCATE (columns(SIZE(rows)))
      columns(:) = icol_batch
      CALL blocks_at(W_sS, rows, columns, W_block)
      columns(:) = isteep
      DO ispin = 1, SIZE(P_ee)
         CALL blocks_at(P_ee(ispin), rows, columns, P_block)
         DO i = 1, SIZE(rows)
            IF (.NOT. ASSOCIATED(W_block(i)%array)) CYCLE
            IF (.NOT. ASSOCIATED(P_block(i)%array)) CYCLE
            n = steep%atoms(rows(i))%n_fit
            n_e = SIZE(P_block(i)%array, 1)
            ALLOCATE (P_near(n_e, n_near))
            P_near(:, :) = P_e(ispin)%array(first_e(rows(i)):first_e(rows(i)) + n_e - 1, near_aos)
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(DYNAMIC) PRIVATE(e, lambda, W_Y, Y) &
!$OMP    SHARED(factor, gamma_D, i, isteep, n, n_e, n_near, n_S, n_steep, P_block, P_near, rows, &
!$OMP    steep, W_block)
            DO lambda = 1, n_steep
               e = steep%atoms(isteep)%n_a + lambda
               CALL products_with_density_matrix(steep%atoms(rows(i)), P_block(i)%array(:, e:e), Y)
               ALLOCATE (W_Y(n_S, n_e))
               CALL dgemm("T", "N", n_S, n_e, n, factor, W_block(i)%array, n, Y, n, 0.0_dp, W_Y, &
                          n_S)
               CALL dgemm("N", "N", n_S, n_near, n_e, 1.0_dp, W_Y, n_S, P_near, n_e, 1.0_dp, &
                          gamma_D(1, 1, lambda), n_S)
               DEALLOCATE (W_Y)
            END DO
!$OMP END PARALLEL DO
            DEALLOCATE (P_near)
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE derivative_of_steep_integrals

! **************************************************************************************************
!> \brief dE/dR = Σ_Sμλ Γ^S_μλ dD^S_μλ/dR and the stress for one atom A with steep products and the
!>        images of this rank. D^S_μλ = Σ_T (S|m_μ(r - T) h_λ) depends on the distances of the atoms
!>        of μ from A
!> \param ri_rs atoms and cell
!> \param context basis sets m, h and S of the integrals with the Coulomb interaction
!> \param atom_A A
!> \param atom_of_image atom of every image near A
!> \param cell_of_image cell T of every image
!> \param shift the functions of atom j are the numbers shift(j) + 1, ... of the μ in gamma_D
!> \param group ranks that share the images
!> \param gamma_D Γ^S_μλ as (S, μ, λ)
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE add_forces_of_steep_integrals(ri_rs, context, atom_A, atom_of_image, cell_of_image, &
                                            shift, group, gamma_D, dE_dR, virial)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(three_centre_context_type), INTENT(IN)        :: context
      INTEGER, INTENT(IN)                                :: atom_A
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_image
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: cell_of_image
      INTEGER, DIMENSION(:), INTENT(IN)                  :: shift
      TYPE(mp_para_env_type), INTENT(IN)                 :: group
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: gamma_D
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_forces_of_steep_integrals'

      INTEGER                                            :: handle, i, image, j, n_derivatives, &
                                                            n_images, n_mu, n_S, n_steep
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: element
      LOGICAL                                            :: screened
      REAL(KIND=dp)                                      :: largest
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: gamma_1d
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: derivatives, squares
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: integrals
      REAL(KIND=dp), DIMENSION(3)                        :: r_Aj, term
      TYPE(three_centre_workspace_type)                  :: derivative_ws, value_ws

      CALL timeset(routineN, handle)

      n_images = SIZE(atom_of_image)
      n_S = SIZE(gamma_D, 1)
      n_steep = SIZE(gamma_D, 3)
!$OMP PARALLEL DEFAULT(NONE) REDUCTION(+:dE_dR, virial) &
!$OMP    PRIVATE(derivative_ws, derivatives, element, gamma_1d, i, image, integrals, &
!$OMP            j, largest, n_derivatives, n_mu, r_Aj, screened, squares, term, value_ws) &
!$OMP    SHARED(atom_A, atom_of_image, cell_of_image, context, gamma_D, group, n_images, &
!$OMP           n_S, n_steep, ri_rs, shift)
      CALL three_centre_workspace_create(value_ws, context)
      CALL three_centre_workspace_create(derivative_ws, context, derivative_order=1)
!$OMP DO SCHEDULE(DYNAMIC)
      DO image = 1, n_images
         IF (MOD(image, group%num_pe) /= group%mepos) CYCLE
         j = atom_of_image(image)
         n_mu = context%basis_j(context%kind_of(j))%gto_basis_set%nsgf
         ALLOCATE (integrals(n_mu, n_steep, n_S), element(n_mu*n_steep*n_S), &
                   derivatives(6, n_mu*n_steep*n_S))
         CALL three_centre_integral_derivatives_of_atom_triple( &
            derivatives, element, n_derivatives, context, derivative_ws, j, atom_A, atom_A, &
            cell_of_image(:, image), [0, 0, 0], [0, 0, 0], int_3c=integrals, value_ws=value_ws, &
            screened=screened, block_max=largest, squares=squares)
         IF (.NOT. screened) THEN
            ! Γ^S_μλ in the order (μ, λ, S) of the integrals
            ALLOCATE (gamma_1d(n_mu*n_steep*n_S))
            gamma_1d(:) = RESHAPE(RESHAPE(gamma_D(:, shift(j) + 1:shift(j) + n_mu, :), &
                                          [n_mu, n_steep, n_S], ORDER=[3, 1, 2]), [SIZE(gamma_1d)])
            ! derivatives with respect to the position of μ; h_λ and S move against it
            term(:) = 0.0_dp
            DO i = 1, n_derivatives
               term(:) = term + gamma_1d(element(i))*derivatives(1:3, i)
            END DO
            dE_dR(:, j) = dE_dR(:, j) + term
            dE_dR(:, atom_A) = dE_dR(:, atom_A) - term
            r_Aj(:) = pbc(ri_rs%particle_set(j)%r, ri_rs%cell) - &
                      pbc(ri_rs%particle_set(atom_A)%r, ri_rs%cell) + &
                      MATMUL(ri_rs%cell%hmat, REAL(cell_of_image(:, image), KIND=dp))
            CALL virial_pair_force(virial, -1.0_dp, term, r_Aj)
            DEALLOCATE (gamma_1d)
         END IF
         DEALLOCATE (derivatives, element, integrals)
      END DO
!$OMP END DO
      CALL three_centre_workspace_release(value_ws)
      CALL three_centre_workspace_release(derivative_ws)
!$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE add_forces_of_steep_integrals

END MODULE ri_rs_steep_products_forces
