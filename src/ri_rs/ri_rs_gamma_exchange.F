!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Exchange matrix K^σ_λκ = −Σ_ll' ϕ_λ(r_l) P^σ_ll' V_ll' ϕ_κ(r_l') and energy E_x = ½ Σ_σ Tr[P^σ K^σ]
!>        at the Γ-point and for molecules with the real-space RI (RI-RS).
! **************************************************************************************************
MODULE ri_rs_gamma_exchange
   USE ai_contraction,                       ONLY: ab_contract
   USE auto_ri_types,                        ONLY: auto_ri_contract_ri_matrix,&
                                                   auto_ri_contract_ri_vector,&
                                                   auto_ri_type
   USE basis_set_types,                      ONLY: gto_basis_set_p_type,&
                                                   gto_basis_set_type
   USE cell_types,                           ONLY: cell_type,&
                                                   pbc
   USE coulomb_integral_interface,           ONLY: compute_coulomb_2c,&
                                                   coulomb_integral_cleanup,&
                                                   coulomb_integral_context_type,&
                                                   coulomb_integral_init
   USE cp_array_utils,                       ONLY: cp_2d_r_p_type
   USE cp_blacs_env,                         ONLY: cp_blacs_env_create,&
                                                   cp_blacs_env_release,&
                                                   cp_blacs_env_type
   USE cp_dbcsr_api,                         ONLY: &
        dbcsr_add, dbcsr_complete_redistribute, dbcsr_create, dbcsr_desymmetrize, &
        dbcsr_distribution_release, dbcsr_distribution_type, dbcsr_get_block_p, dbcsr_get_info, &
        dbcsr_get_stored_coordinates, dbcsr_multiply, dbcsr_p_type, dbcsr_release, &
        dbcsr_reserve_blocks, dbcsr_type, dbcsr_type_no_symmetry, dbcsr_type_symmetric
   USE cp_dbcsr_operations,                  ONLY: copy_dbcsr_to_fm,&
                                                   copy_fm_to_dbcsr,&
                                                   cp_dbcsr_dist2d_to_dist
   USE cp_fm_basic_linalg,                   ONLY: cp_fm_scale,&
                                                   cp_fm_scale_and_add,&
                                                   cp_fm_transpose
   USE cp_fm_redistribution,                 ONLY: cp_fm_to_array
   USE cp_fm_struct,                         ONLY: cp_fm_struct_create,&
                                                   cp_fm_struct_release,&
                                                   cp_fm_struct_type
   USE cp_fm_types,                          ONLY: &
        cp_fm_copy_general, cp_fm_create, cp_fm_get_info, cp_fm_get_submatrix, cp_fm_release, &
        cp_fm_set_all, cp_fm_to_fm, cp_fm_to_fm_submat_general, cp_fm_type
   USE distribution_2d_types,                ONLY: distribution_2d_type
   USE hfx_types,                            ONLY: eps_long_range_weight,&
                                                   ri_rs_exchange_weights
   USE input_constants,                      ONLY: do_potential_coulomb,&
                                                   do_potential_short,&
                                                   do_potential_truncated
   USE integral_library_types,               ONLY: coulomb_operator_type,&
                                                   cutoff_screen_factor,&
                                                   library_libint
   USE kinds,                                ONLY: dp
   USE kpoint_coulomb_2c,                    ONLY: add_ewald_reciprocal,&
                                                   ewald_reciprocal_forces_stress
   USE kpoint_types,                         ONLY: kpoint_create,&
                                                   kpoint_release,&
                                                   kpoint_type
   USE mathconstants,                        ONLY: fourpi,&
                                                   pi,&
                                                   twopi
   USE mathlib,                              ONLY: det_3x3,&
                                                   erfc_cutoff,&
                                                   inv_3x3,&
                                                   vector_product
   USE message_passing,                      ONLY: mp_mem_avail_per_rank_GB,&
                                                   mp_para_env_type
   USE orbital_pointers,                     ONLY: ncoset
   USE parallel_gemm_api,                    ONLY: parallel_gemm
   USE particle_methods,                     ONLY: get_particle_set
   USE particle_types,                       ONLY: particle_type
   USE physcon,                              ONLY: angstrom
   USE qs_environment_types,                 ONLY: get_qs_env,&
                                                   qs_environment_type
   USE qs_integral_utils,                    ONLY: basis_set_list_setup
   USE qs_kind_types,                        ONLY: qs_kind_type
   USE r12_fundamentals,                     ONLY: r12_fundamentals_init
   USE ri_rs_ao_on_grid,                     ONLY: lattice_images_in_range
   USE ri_rs_gamma_dbcsr_matrices,           ONLY: contract_grid_block_batches,&
                                                   copy_ri_matrix_to_z_layout,&
                                                   create_fm_from_dbcsr,&
                                                   create_square_dbcsr_distribution,&
                                                   release_dbcsr_distribution_and_matrices
   USE ri_rs_gamma_forces_stress,            ONLY: forces_stress_from_two_centre_integrals
   USE ri_rs_kp_metric_and_coulomb_matrices, ONLY: atom_contractions,&
                                                   charges_of_ri_functions
   USE ri_rs_memory_budget,                  ONLY: budget_after_reserve,&
                                                   real_bytes
   USE ri_rs_types,                          ONLY: interaction_on_grid_type,&
                                                   ri_rs_env,&
                                                   rows_of_rank
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_gamma_exchange'

   PUBLIC :: exchange_interaction_in_ri_basis, exchange_matrix_gamma, add_madelung_exchange_term, &
             create_ao_matrix_in_phi_layout, create_ao_matrix_without_symmetry, &
             madelung_constant_3d, exchange_interaction_forces_stress, &
             exchange_interaction_of_basis_functions

   ! Images with erfc(ω r)/r below this value are left out of the lattice sums
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_erfc_range = 1.0E-12_dp
   ! Ewald splitting η = ewald_eta_factor √π/Ω^(1/3) of the 3D Coulomb interaction; a large
   ! factor keeps the lattice sum of erfc(η r)/r short, the more expensive part of the Ewald sum
   REAL(KIND=dp), PARAMETER, PRIVATE :: ewald_eta_factor = 3.0_dp
   ! Largest number of grid points of a block of W_ll' and smallest number of blocks of a rank
   INTEGER, PARAMETER, PRIVATE :: max_points_per_block = 128, min_blocks_per_rank = 3
   ! Rows of W_ll' in one distributed matrix product, in blocks
   INTEGER, PARAMETER, PRIVATE :: blocks_per_slab = 16
   ! Matrices of the size of Z_lP that exist at the same time while W_ll' is calculated
   REAL(KIND=dp), PARAMETER, PRIVATE :: copies_of_Z_lP = 5.0_dp
   ! Largest number of elements of the columns of Γ_PQ on one rank in the reciprocal sum, 160 MB
   REAL(KIND=dp), PARAMETER, PRIVATE :: max_elements_gamma_columns = 1.0E7_dp

CONTAINS

! **************************************************************************************************
!> \brief M⁺ and V M⁺ of v(r) = a/r + b erf(ω r)/r or θ(R_c − r)/r in the column layout of Z_lP, with
!>        V_PQ ← V_PQ − κ c_P c_Q, and the factor m = (a + b) ξ − κ of the G = 0 term m S P S.
!>        The exchange matrix takes (Z M⁺) (V M⁺) Zᵀ: elements of M⁺ are as large as 1/µ, and with
!>        M⁺ V M⁺ the rounding errors of the energy would grow as 1/µ².
!> \param qs_env cell, atoms and the RI_AUX basis
!> \param metric_inverse M⁺, the regularized inverse of the RI metric
!> \param potential interaction v
!> \param auto_ri optimized RI basis and its Coulomb matrix, if enabled
!> \param mat_Z_lP Z_lP, defines the layout
!> \param matrix_M_inverse M⁺, created here
!> \param matrix_VM V M⁺, created here
!> \param madelung_scale m = (a + b) ξ − κ
!> \param unit_nr output unit (> 0 on the writing rank)
!> \param interaction V_PQ, created here (optional)
! **************************************************************************************************
   SUBROUTINE exchange_interaction_in_ri_basis(qs_env, metric_inverse, potential, auto_ri, &
                                               mat_Z_lP, matrix_M_inverse, matrix_VM, &
                                               madelung_scale, unit_nr, interaction)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: metric_inverse
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(dbcsr_type), INTENT(IN)                       :: mat_Z_lP
      TYPE(dbcsr_type), INTENT(OUT)                      :: matrix_M_inverse, matrix_VM
      REAL(KIND=dp), INTENT(OUT)                         :: madelung_scale
      INTEGER, INTENT(IN)                                :: unit_nr
      TYPE(cp_fm_type), INTENT(OUT), OPTIONAL            :: interaction

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_interaction_in_ri_basis'

      INTEGER                                            :: handle, n_RI
      LOGICAL                                            :: contract, use_V_pq
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_struct_type), POINTER                   :: struct_V
      TYPE(cp_fm_type)                                   :: fm_VM
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_V, fm_V_opt

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, cell=cell)
      ! V of the RI_AUX functions (AUTO_RI: reference functions, contracted below); AUTO_RI of a
      ! molecule with the Coulomb interaction: V_pq = (p|1/r|q) of the AUTO_RI basis
      use_V_pq = auto_ri%enabled .AND. ALL(cell%perd == 0) .AND. &
                 potential%potential_type == do_potential_coulomb
      contract = auto_ri%enabled .AND. .NOT. use_V_pq
      IF (auto_ri%enabled) THEN
         CPASSERT(auto_ri%ready)
      END IF
      struct_V => metric_inverse%matrix_struct
      IF (contract) THEN
         NULLIFY (struct_V)
         CALL cp_fm_struct_create(struct_V, context=metric_inverse%matrix_struct%context, &
                                  nrow_global=SUM(auto_ri%sizes_ref_RI), &
                                  ncol_global=SUM(auto_ri%sizes_ref_RI))
      END IF

      IF (use_V_pq) THEN
         ALLOCATE (fm_V(1, 1))
         CALL cp_fm_create(fm_V(1, 1), metric_inverse%matrix_struct)
         CALL cp_fm_to_fm(auto_ri%V_pq, fm_V(1, 1))
         madelung_scale = 0.0_dp
      ELSE
         CALL exchange_interaction_of_basis_functions(qs_env, struct_V, potential, "RI_AUX", unit_nr, &
                                                      fm_V, madelung_scale)
      END IF

      ! AUTO_RI: V_pq = Σ_PQ U_Pp V_PQ U_Qq
      IF (contract) THEN
         ALLOCATE (fm_V_opt(1, 1))
         CALL cp_fm_create(fm_V_opt(1, 1), metric_inverse%matrix_struct)
         CALL auto_ri_contract_ri_matrix(auto_ri, fm_V(1, 1), fm_V_opt(1, 1))
         CALL cp_fm_release(fm_V)
         CALL MOVE_ALLOC(fm_V_opt, fm_V)
         CALL cp_fm_struct_release(struct_V)
      END IF

      IF (PRESENT(interaction)) THEN
         CALL cp_fm_create(interaction, metric_inverse%matrix_struct)
         CALL cp_fm_to_fm(fm_V(1, 1), interaction)
      END IF

      CALL cp_fm_create(fm_VM, metric_inverse%matrix_struct)
      n_RI = metric_inverse%matrix_struct%nrow_global
      CALL parallel_gemm("N", "N", n_RI, n_RI, n_RI, 1.0_dp, fm_V(1, 1), metric_inverse, 0.0_dp, fm_VM)
      CALL cp_fm_release(fm_V)
      CALL copy_ri_matrix_to_z_layout(fm_VM, mat_Z_lP, "V_M_inverse", matrix_VM)
      CALL cp_fm_release(fm_VM)
      CALL copy_ri_matrix_to_z_layout(metric_inverse, mat_Z_lP, "M_inverse", matrix_M_inverse)

      CALL timestop(handle)

   END SUBROUTINE exchange_interaction_in_ri_basis

! **************************************************************************************************
!> \brief V_PQ of v(r) = a/r + b erf(ω r)/r or θ(R_c − r)/r between the functions of one basis set, with
!>        V_PQ ← V_PQ − κ c_P c_Q, and the factor m = (a + b) ξ − κ of the G = 0 term m S P S
!> \param qs_env cell, atoms and basis sets
!> \param struct_V distribution of V_PQ
!> \param potential interaction v
!> \param basis_type basis set of the functions P and Q in KIND
!> \param unit_nr output unit (> 0 on the writing rank)
!> \param fm_V V_PQ, created here
!> \param madelung_scale m = (a + b) ξ − κ
! **************************************************************************************************
   SUBROUTINE exchange_interaction_of_basis_functions(qs_env, struct_V, potential, basis_type, &
                                                      unit_nr, fm_V, madelung_scale)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_struct_type), POINTER                   :: struct_V
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      INTEGER, INTENT(IN)                                :: unit_nr
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: fm_V
      REAL(KIND=dp), INTENT(OUT)                         :: madelung_scale

      INTEGER                                            :: n_periodic
      LOGICAL                                            :: direct_erfc_sum
      REAL(KIND=dp)                                      :: eta, kappa, scale_coulomb, &
                                                            scale_long_range, xi
      TYPE(cell_type), POINTER                           :: cell
      TYPE(coulomb_operator_type)                        :: coulomb

      CALL get_qs_env(qs_env, cell=cell)
      n_periodic = COUNT(cell%perd /= 0)
      madelung_scale = 0.0_dp
      CALL terms_of_exchange_interaction(potential, cell, scale_coulomb, scale_long_range, eta, &
                                         direct_erfc_sum, kappa)

      IF (potential%potential_type == do_potential_truncated) THEN
         ! V_PQ = Σ_T (P|θ(R_c − r)/r|Q T)
         CALL add_two_centre_matrix(qs_env, struct_V, basis_type, potential, 1.0_dp, fm_V)
         IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T72,F10.3)') &
            'RI-RS exchange: truncated Coulomb operator, R_c (Å)', potential%cutoff_radius*angstrom
      ELSE IF (n_periodic == 0) THEN
         ! V_PQ = (a + b) (P|1/r|Q) − b (P|erfc(ω r)/r|Q)
         IF (ABS(scale_coulomb + scale_long_range) > eps_long_range_weight) THEN
            coulomb%potential_type = do_potential_coulomb
            CALL add_two_centre_matrix(qs_env, struct_V, basis_type, coulomb, &
                                       scale_coulomb + scale_long_range, fm_V)
         END IF
         IF (scale_long_range /= 0.0_dp) THEN
            CALL add_two_centre_matrix(qs_env, struct_V, basis_type, erfc_operator(potential%omega), &
                                       -scale_long_range, fm_V)
         END IF
      ELSE IF (direct_erfc_sum) THEN
         ! V_PQ = a Σ_T (P|erfc(ω r)/r|Q T)
         CALL add_two_centre_matrix(qs_env, struct_V, basis_type, erfc_operator(potential%omega), &
                                    scale_coulomb, fm_V)
      ELSE IF (n_periodic == 3) THEN
         ! V = a V^C + b V^erf(ω): V^C as Ewald sum with η, both without the G = 0 term
         IF (scale_coulomb /= 0.0_dp) THEN
            CALL add_two_centre_matrix(qs_env, struct_V, basis_type, erfc_operator(eta), &
                                       scale_coulomb, fm_V)
            CALL add_reciprocal_ewald_term(qs_env, struct_V, basis_type, eta, scale_coulomb, fm_V)
            IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T75,F10.4)') &
               'RI-RS exchange: Ewald splitting η (bohr⁻¹)', eta
         END IF
         IF (scale_long_range /= 0.0_dp) THEN
            CALL add_reciprocal_ewald_term(qs_env, struct_V, basis_type, potential%omega, &
                                           scale_long_range, fm_V)
         END IF
         ! Madelung potential ξ < 0 of a unit point charge in its images and the background
         xi = -madelung_constant_3d(cell%hmat)
         madelung_scale = (scale_coulomb + scale_long_range)*xi
         IF (unit_nr > 0 .AND. madelung_scale /= 0.0_dp) WRITE (unit_nr, '(T2,A,T66,ES15.6)') &
            'RI-RS exchange: Madelung constant of the cell (Hartree)', xi
      ELSE
         CALL cp_abort(__LOCATION__, "RI-RS exchange without k-points in a 1D or 2D periodic "// &
                       "cell: POTENTIAL_TYPE COULOMB and MIX_CL with SCALE_COULOMB + "// &
                       "SCALE_LONGRANGE /= 0 are not available; use POTENTIAL_TYPE TRUNCATED "// &
                       "or SHORTRANGE")
      END IF

      ! V_PQ ← V_PQ − κ c_P c_Q, m = (a + b) ξ − κ
      IF (kappa /= 0.0_dp) THEN
         CALL subtract_charge_outer_product(qs_env, basis_type, kappa, fm_V(1, 1))
         madelung_scale = madelung_scale - kappa
         IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T67,ES15.6)') &
            'RI-RS exchange: G = 0 term κ of the interaction (Hartree)', kappa
      END IF

   END SUBROUTINE exchange_interaction_of_basis_functions

! **************************************************************************************************
!> \brief Forces and stress from the interaction V_PQ of exchange_interaction_in_ri_basis and the
!>        factor m of the G = 0 term,
!>
!>          dE/dR_A += Σ_PQ Γ_PQ dV_PQ/dR_A,   -dE/dε_ij += -Σ_PQ Γ_PQ dV_PQ/dε_ij - E' dm/dε_ij
!> \param qs_env cell, atoms and the RI_AUX basis
!> \param ri_rs cell, atoms, RI basis and ranks
!> \param basis_set functions P and Q of every element
!> \param basis_type name of this basis set in KIND
!> \param auto_ri AUTO_RI contraction
!> \param potential interaction v
!> \param gamma_V Γ_PQ = ∂E/∂V_PQ
!> \param dE_dm E' = ∂E/∂m
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE exchange_interaction_forces_stress(qs_env, ri_rs, basis_set, basis_type, auto_ri, &
                                                 potential, gamma_V, dE_dm, dE_dR, virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(gto_basis_set_p_type), DIMENSION(:), &
         INTENT(IN)                                      :: basis_set
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      TYPE(auto_ri_type), INTENT(IN), TARGET             :: auto_ri
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      TYPE(cp_fm_type), INTENT(IN)                       :: gamma_V
      REAL(KIND=dp), INTENT(IN)                          :: dE_dm
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_interaction_forces_stress'

      INTEGER                                            :: handle, n_periodic
      LOGICAL                                            :: direct_erfc_sum
      REAL(KIND=dp)                                      :: d_minus_xi(3, 3), eta, kappa, minus_xi, &
                                                            scale_coulomb, scale_long_range, &
                                                            strain_projector(3, 3)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(coulomb_operator_type)                        :: coulomb

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, cell=cell)
      n_periodic = COUNT(cell%perd /= 0)
      ! V does not depend on η, which is kept fixed
      CALL terms_of_exchange_interaction(potential, cell, scale_coulomb, scale_long_range, eta, &
                                         direct_erfc_sum, kappa)

      IF (potential%potential_type == do_potential_truncated) THEN
         CALL forces_stress_from_two_centre_integrals(ri_rs, basis_set, auto_ri, potential, 1.0_dp, gamma_V, &
                                                      dE_dR, virial)
      ELSE IF (n_periodic == 0) THEN
         IF (ABS(scale_coulomb + scale_long_range) > eps_long_range_weight) THEN
            coulomb%potential_type = do_potential_coulomb
            CALL forces_stress_from_two_centre_integrals(ri_rs, basis_set, auto_ri, coulomb, &
                                                         scale_coulomb + scale_long_range, &
                                                         gamma_V, dE_dR, virial)
         END IF
         IF (scale_long_range /= 0.0_dp) THEN
            CALL forces_stress_from_two_centre_integrals(ri_rs, basis_set, auto_ri, &
                                                         erfc_operator(potential%omega), &
                                                         -scale_long_range, gamma_V, dE_dR, virial)
         END IF
      ELSE IF (direct_erfc_sum) THEN
         CALL forces_stress_from_two_centre_integrals(ri_rs, basis_set, auto_ri, &
                                                      erfc_operator(potential%omega), &
                                                      scale_coulomb, gamma_V, dE_dR, virial)
      ELSE IF (n_periodic == 3) THEN
         IF (scale_coulomb /= 0.0_dp) THEN
            CALL forces_stress_from_two_centre_integrals(ri_rs, basis_set, auto_ri, erfc_operator(eta), &
                                                         scale_coulomb, gamma_V, dE_dR, virial)
            CALL reciprocal_ewald_forces_stress(qs_env, ri_rs, basis_type, auto_ri, eta, scale_coulomb, &
                                                gamma_V, dE_dR, virial)
         END IF
         IF (scale_long_range /= 0.0_dp) THEN
            CALL reciprocal_ewald_forces_stress(qs_env, ri_rs, basis_type, auto_ri, potential%omega, &
                                                scale_long_range, gamma_V, dE_dR, virial)
         END IF
         ! (a + b) ξ of m
         IF (ri_rs%para_env%is_source()) THEN
            minus_xi = madelung_constant_3d(cell%hmat, d_minus_xi)
            virial(:, :) = virial + dE_dm*(scale_coulomb + scale_long_range)*d_minus_xi
         END IF
      ELSE
         CPABORT("POTENTIAL_TYPE COULOMB and MIX_CL: only for molecules and 3D cells")
      END IF

      ! V_PQ holds -κ c_P c_Q and m holds -κ, dκ/dε_ij = -κ δ_ij (2D: of the periodic plane)
      IF (kappa /= 0.0_dp) THEN
         CALL projector_on_periodic_directions(cell, strain_projector)
         ! the part of this rank of the sum
         virial(:, :) = virial - kappa*strain_projector*sum_over_ri_charges(qs_env, basis_type, auto_ri, &
                                                                            gamma_V)
         IF (ri_rs%para_env%is_source()) virial(:, :) = virial - kappa*strain_projector*dE_dm
      END IF

      CALL timestop(handle)

   END SUBROUTINE exchange_interaction_forces_stress

! **************************************************************************************************
!> \brief Terms of the interaction v(r) = a/r + b erf(ω r)/r or θ(R_c − r)/r for its energy and its
!>        derivatives
!> \param potential interaction v
!> \param cell the cell
!> \param scale_coulomb a
!> \param scale_long_range b
!> \param eta Ewald splitting η of a 3D cell
!> \param direct_erfc_sum a = -b: V_PQ = a Σ_T (P|erfc(ω r)/r|Q T) is summed over the lattice
!> \param kappa κ: V_PQ holds κ c_P c_Q, the finite G = 0 term (2D: its constant part)
! **************************************************************************************************
   SUBROUTINE terms_of_exchange_interaction(potential, cell, scale_coulomb, scale_long_range, eta, &
                                            direct_erfc_sum, kappa)
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp), INTENT(OUT)                         :: scale_coulomb, scale_long_range, eta
      LOGICAL, INTENT(OUT)                               :: direct_erfc_sum
      REAL(KIND=dp), INTENT(OUT)                         :: kappa

      INTEGER                                            :: n_periodic

      n_periodic = COUNT(cell%perd /= 0)
      CALL ri_rs_exchange_weights(potential, scale_coulomb, scale_long_range)
      IF (scale_long_range /= 0.0_dp .AND. potential%omega <= 0.0_dp) THEN
         CALL cp_abort(__LOCATION__, "RI-RS exchange: SHORTRANGE and MIX_CL need "// &
                       "INTERACTION_POTENTIAL%OMEGA > 0")
      END IF
      IF (scale_coulomb == 0.0_dp .AND. scale_long_range == 0.0_dp) THEN
         CALL cp_abort(__LOCATION__, "RI-RS exchange: SCALE_COULOMB and SCALE_LONGRANGE of MIX_CL "// &
                       "are both zero")
      END IF

      ! erfc(ω r)/r with ω < η in a 3D cell is computed as 1/r - erf(ω r)/r because its lattice sum
      ! has more terms than the one of erfc(η r)/r
      eta = ewald_eta_factor*SQRT(pi)/cell%deth**(1.0_dp/3.0_dp)
      direct_erfc_sum = n_periodic > 0 .AND. potential%potential_type /= do_potential_truncated &
                        .AND. ABS(scale_coulomb + scale_long_range) <= eps_long_range_weight &
                        .AND. .NOT. (n_periodic == 3 .AND. potential%omega < eta)

      kappa = 0.0_dp
      IF (potential%potential_type == do_potential_truncated) THEN
         ! (1/Ω) ∫ θ(R_c − r)/r d³r = 2π R_c²/Ω; 2D: (1/A) ∫ θ(R_c − ρ)/ρ d²ρ = 2π R_c/A
         IF (n_periodic == 3) kappa = twopi*potential%cutoff_radius**2/cell%deth
         IF (n_periodic == 2) kappa = twopi*potential%cutoff_radius/periodic_area_2d(cell)
      ELSE IF (scale_long_range /= 0.0_dp) THEN
         ! −(b/Ω) ∫ erfc(ω r)/r d³r = −b π/(Ω ω²); 2D: −(b/A) ∫ erfc(ω ρ)/ρ d²ρ = −2√π b/(A ω)
         IF (n_periodic == 3) kappa = -scale_long_range*pi/(cell%deth*potential%omega**2)
         IF (n_periodic == 2) THEN
            kappa = -scale_long_range*2.0_dp*SQRT(pi)/(periodic_area_2d(cell)*potential%omega)
         END IF
      END IF

   END SUBROUTINE terms_of_exchange_interaction

! **************************************************************************************************
!> \brief Forces and stress from the reciprocal-space part of the Ewald sum of V_PQ at the Γ-point;
!>        groups of ranks share the reciprocal lattice vectors, the ranks of a group the columns of
!>        Γ_PQ
!> \param qs_env cell, atoms and the RI_AUX basis
!> \param ri_rs ranks
!> \param basis_type basis set of the functions P and Q in KIND
!> \param auto_ri AUTO_RI contraction
!> \param eta Ewald splitting η
!> \param factor factor of this part of V_PQ
!> \param gamma_V Γ_PQ = ∂E/∂V_PQ
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE reciprocal_ewald_forces_stress(qs_env, ri_rs, basis_type, auto_ri, eta, factor, gamma_V, &
                                             dE_dR, virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      TYPE(auto_ri_type), INTENT(IN), TARGET             :: auto_ri
      REAL(KIND=dp), INTENT(IN)                          :: eta, factor
      TYPE(cp_fm_type), INTENT(IN)                       :: gamma_V
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: gamma_k
      INTEGER                                            :: first, first_rank, last, max_columns, &
                                                            my_group, n_groups, n_RI, num_pe
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: gamma_columns
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: contraction
      TYPE(cp_fm_type)                                   :: gamma_copy
      TYPE(kpoint_type), POINTER                         :: gamma_point

      NULLIFY (gamma_point)
      CALL kpoint_create(gamma_point)
      gamma_point%nkp = 1
      ALLOCATE (gamma_point%xkp(3, 1), SOURCE=0.0_dp)
      ! as many ranks per group as needed for the memory of the columns of Γ_PQ
      n_RI = gamma_V%matrix_struct%nrow_global
      num_pe = ri_rs%para_env%num_pe
      max_columns = MAX(1, INT(max_elements_gamma_columns/n_RI))
      n_groups = MAX(1, num_pe/((n_RI - 1)/max_columns + 1))
      my_group = ((ri_rs%para_env%mepos + 1)*n_groups - 1)/num_pe
      first_rank = (my_group*num_pe)/n_groups
      CALL rows_of_rank(n_RI, ri_rs%para_env%mepos - first_rank, &
                        ((my_group + 1)*num_pe)/n_groups - first_rank, first, last)
      ! cp_fm_to_array releases its matrix
      CALL cp_fm_create(gamma_copy, gamma_V%matrix_struct)
      CALL cp_fm_to_fm(gamma_V, gamma_copy)
      CALL cp_fm_to_array(gamma_columns, 1, n_RI, first, last, gamma_copy)
      ALLOCATE (gamma_k(n_RI, first:last, 1))
      gamma_k(:, :, 1) = CMPLX(factor*gamma_columns, 0.0_dp, KIND=dp)
      DEALLOCATE (gamma_columns)
      ! allocated only with AUTO_RI
      CALL atom_contractions(auto_ri, contraction)
      CALL ewald_reciprocal_forces_stress(gamma_k, qs_env, gamma_point, basis_type, eta, [1], &
                                          [1.0_dp], dE_dR, virial, contraction=contraction, &
                                          first_col=first, share_of_G=[my_group, n_groups])
      CALL kpoint_release(gamma_point)

   END SUBROUTINE reciprocal_ewald_forces_stress

! **************************************************************************************************
!> \brief Projector on the space of the periodic lattice vectors of a 3D or 2D cell
!> \param cell the cell
!> \param projector δ_ij (3D) or δ_ij - n_i n_j with the normal n of the plane (2D)
! **************************************************************************************************
   SUBROUTINE projector_on_periodic_directions(cell, projector)
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp), INTENT(OUT)                         :: projector(3, 3)

      INTEGER                                            :: i
      INTEGER, DIMENSION(2)                              :: dirs
      REAL(KIND=dp)                                      :: normal(3)

      projector(:, :) = 0.0_dp
      DO i = 1, 3
         projector(i, i) = 1.0_dp
      END DO
      IF (COUNT(cell%perd /= 0) == 2) THEN
         dirs = PACK([1, 2, 3], cell%perd /= 0)
         normal(:) = vector_product(cell%hmat(:, dirs(1)), cell%hmat(:, dirs(2)))
         normal(:) = normal/NORM2(normal)
         projector(:, :) = projector - SPREAD(normal, 2, 3)*SPREAD(normal, 1, 3)
      END IF

   END SUBROUTINE projector_on_periodic_directions

! **************************************************************************************************
!> \brief Σ_PQ Γ_PQ c_P c_Q with the charges c_P = ∫ φ_P(r) dr of the RI basis functions
!> \param qs_env atoms and the RI_AUX basis
!> \param basis_type basis set of the functions
!> \param auto_ri AUTO_RI contraction
!> \param gamma_V Γ_PQ
!> \return the sum over the matrix elements of this rank
! **************************************************************************************************
   FUNCTION sum_over_ri_charges(qs_env, basis_type, auto_ri, gamma_V) RESULT(charge_sum)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(cp_fm_type), INTENT(IN)                       :: gamma_V
      REAL(KIND=dp)                                      :: charge_sum

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: charge_ref
      INTEGER                                            :: i_col, n, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: charge

      CALL cp_fm_get_info(gamma_V, nrow_global=n, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      ALLOCATE (charge(n))
      IF (auto_ri%enabled) THEN
         ALLOCATE (charge_ref(SUM(auto_ri%sizes_ref_RI)))
         CALL charges_of_ri_functions(qs_env, charge_ref, basis_type)
         CALL auto_ri_contract_ri_vector(auto_ri, REAL(charge_ref, dp), charge)
      ELSE
         ALLOCATE (charge_ref(n))
         CALL charges_of_ri_functions(qs_env, charge_ref, basis_type)
         charge(:) = REAL(charge_ref, dp)
      END IF
      charge_sum = 0.0_dp
      DO i_col = 1, ncol_local
         charge_sum = charge_sum + charge(col_indices(i_col))* &
                      DOT_PRODUCT(charge(row_indices(1:nrow_local)), gamma_V%local_data(1:nrow_local, i_col))
      END DO

   END FUNCTION sum_over_ri_charges

! **************************************************************************************************
!> \brief V_PQ ← V_PQ − κ c_P c_Q with the charges c_P = ∫ φ_P(r) dr of the functions of a
!>        basis set
!> \param qs_env atoms and basis sets
!> \param basis_type basis set of the functions
!> \param kappa κ
!> \param fm_V V, n x n with n the functions of the basis set
! **************************************************************************************************
   SUBROUTINE subtract_charge_outer_product(qs_env, basis_type, kappa, fm_V)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: kappa
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_V

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: charge_cplx
      INTEGER                                            :: i_col, i_row, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: charge

      ! c_P, real numbers returned as complex ones
      ALLOCATE (charge_cplx(fm_V%matrix_struct%nrow_global))
      CALL charges_of_ri_functions(qs_env, charge_cplx, basis_type)
      ALLOCATE (charge(SIZE(charge_cplx)))
      charge(:) = REAL(charge_cplx, dp)
      DEALLOCATE (charge_cplx)

      CALL cp_fm_get_info(fm_V, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         DO i_row = 1, nrow_local
            fm_V%local_data(i_row, i_col) = fm_V%local_data(i_row, i_col) - &
                                            kappa*charge(row_indices(i_row))*charge(col_indices(i_col))
         END DO
      END DO
      DEALLOCATE (charge)

   END SUBROUTINE subtract_charge_outer_product

! **************************************************************************************************
!> \brief Area A = |a_i × a_j| of the two periodic lattice vectors of a 2D cell
!> \param cell the cell, two periodic directions
!> \return A (bohr²)
! **************************************************************************************************
   FUNCTION periodic_area_2d(cell) RESULT(area)
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp)                                      :: area

      INTEGER, DIMENSION(2)                              :: dirs

      dirs = PACK([1, 2, 3], cell%perd /= 0)
      area = NORM2(vector_product(cell%hmat(:, dirs(1)), cell%hmat(:, dirs(2))))

   END FUNCTION periodic_area_2d

! **************************************************************************************************
!> \brief The operator erfc(ω r)/r with the range of its lattice sums, erfc(ω r)/r ≥ eps_erfc_range
!> \param omega ω (bohr⁻¹)
!> \return the operator
! **************************************************************************************************
   FUNCTION erfc_operator(omega) RESULT(v_operator)
      REAL(KIND=dp), INTENT(IN)                          :: omega
      TYPE(coulomb_operator_type)                        :: v_operator

      v_operator%potential_type = do_potential_short
      v_operator%omega = omega
      CALL erfc_cutoff(eps_erfc_range, omega, v_operator%cutoff_radius)

   END FUNCTION erfc_operator

! **************************************************************************************************
!> \brief V_PQ += c Σ_T (P|v|Q T), all lattice vectors T within the range of v. The integrals of the
!>        primitive Gaussians are summed over T before they are contracted: for GaAs with pob-TZVP
!>        30 times faster than RI_2c_integral_mat, which contracts them for every T
!> \param qs_env basis sets, cell and atoms
!> \param fm_struct layout of V, n x n with n the functions of the basis set
!> \param basis_type basis set of the functions
!> \param v_operator interaction v
!> \param factor c
!> \param fm_V V, created if not allocated
! **************************************************************************************************
   SUBROUTINE add_two_centre_matrix(qs_env, fm_struct, basis_type, v_operator, factor, fm_V)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      TYPE(coulomb_operator_type), INTENT(IN)            :: v_operator
      REAL(KIND=dp), INTENT(IN)                          :: factor
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_V

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_two_centre_matrix'

      INTEGER                                            :: handle, i_block, i_pass, iatom, ikind, &
                                                            iset, jatom, l_max, max_sets, &
                                                            n_blocks, natom, nkind, owner
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: col, row, sizes
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: blk_sizes
      LOGICAL                                            :: found
      REAL(KIND=dp)                                      :: dr_ab
      TYPE(cell_type), POINTER                           :: cell
      TYPE(coulomb_integral_context_type)                :: context
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: block
      TYPE(cp_fm_type)                                   :: fm_term
      TYPE(dbcsr_distribution_type)                      :: distribution
      TYPE(dbcsr_type)                                   :: matrix
      TYPE(distribution_2d_type), POINTER                :: distribution_2d
      TYPE(gto_basis_set_p_type), DIMENSION(:), POINTER  :: basis_set
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, cell=cell, para_env=para_env, natom=natom, nkind=nkind, &
                      particle_set=particle_set, qs_kind_set=qs_kind_set, &
                      distribution_2d=distribution_2d)
      ALLOCATE (basis_set(nkind), sizes(natom))
      CALL basis_set_list_setup(basis_set, basis_type, qs_kind_set)
      CALL get_particle_set(particle_set, qs_kind_set, nsgf=sizes, basis=basis_set)

      ! one block for each pair of atoms, upper triangle
      CALL cp_dbcsr_dist2d_to_dist(distribution_2d, distribution)
      ALLOCATE (blk_sizes(natom))
      blk_sizes(:) = sizes
      CALL dbcsr_create(matrix, name="V", dist=distribution, matrix_type=dbcsr_type_symmetric, &
                        row_blk_size=blk_sizes, col_blk_size=blk_sizes)
      CALL dbcsr_distribution_release(distribution)
      DEALLOCATE (blk_sizes)
      ! the first pass counts the blocks of this rank
      DO i_pass = 1, 2
         n_blocks = 0
         DO jatom = 1, natom
            DO iatom = 1, jatom
               CALL dbcsr_get_stored_coordinates(matrix, iatom, jatom, owner)
               IF (owner /= para_env%mepos) CYCLE
               n_blocks = n_blocks + 1
               IF (i_pass == 1) CYCLE
               row(n_blocks) = iatom
               col(n_blocks) = jatom
            END DO
         END DO
         IF (i_pass == 1) ALLOCATE (row(n_blocks), col(n_blocks))
      END DO
      CALL dbcsr_reserve_blocks(matrix, rows=row, cols=col)
      ALLOCATE (block(n_blocks))
      DO i_block = 1, n_blocks
         CALL dbcsr_get_block_p(matrix, row(i_block), col(i_block), block(i_block)%array, found)
         CPASSERT(found)
      END DO

      l_max = MAXVAL([(MAXVAL(basis_set(ikind)%gto_basis_set%lmax), ikind=1, nkind)])
      max_sets = MAXVAL([(basis_set(ikind)%gto_basis_set%nset, ikind=1, nkind)])
      CALL r12_fundamentals_init(2*l_max, v_operator, para_env)
      ! range of the interaction, as in the screening of the forces
      dr_ab = HUGE(1.0_dp)
      IF (v_operator%potential_type /= do_potential_coulomb) THEN
         dr_ab = v_operator%cutoff_radius*cutoff_screen_factor
      END IF

!$OMP PARALLEL DEFAULT(NONE) PRIVATE(context, i_block, iset) &
!$OMP    SHARED(basis_set, block, cell, col, dr_ab, l_max, max_sets, n_blocks, particle_set, row, v_operator)
      context = coulomb_integral_context_type()
      CALL coulomb_integral_init(context, max_am_2c=l_max, derivative_order=0, library=library_libint)
!$OMP DO SCHEDULE(DYNAMIC) COLLAPSE(2)
      DO i_block = 1, n_blocks
         DO iset = 1, max_sets
            ASSOCIATE (atom_P => particle_set(row(i_block)), atom_Q => particle_set(col(i_block)))
               CALL two_centre_integrals_of_set(basis_set(atom_P%atomic_kind%kind_number)%gto_basis_set, &
                                                basis_set(atom_Q%atomic_kind%kind_number)%gto_basis_set, &
                                                iset, pbc(atom_P%r, cell), pbc(atom_Q%r, cell), cell, &
                                                dr_ab, v_operator, context, block(i_block)%array)
            END ASSOCIATE
         END DO
      END DO
!$OMP END DO
      CALL coulomb_integral_cleanup(context)
!$OMP END PARALLEL

      IF (ALLOCATED(fm_V)) THEN
         CALL cp_fm_create(fm_term, fm_struct)
         CALL copy_dbcsr_to_fm(matrix, fm_term)
         CALL cp_fm_scale_and_add(1.0_dp, fm_V(1, 1), factor, fm_term)
         CALL cp_fm_release(fm_term)
      ELSE
         ALLOCATE (fm_V(1, 1))
         CALL cp_fm_create(fm_V(1, 1), fm_struct)
         CALL copy_dbcsr_to_fm(matrix, fm_V(1, 1))
         IF (factor /= 1.0_dp) CALL cp_fm_scale(factor, fm_V(1, 1))
      END IF
      CALL dbcsr_release(matrix)
      DEALLOCATE (basis_set)

      CALL timestop(handle)

   END SUBROUTINE add_two_centre_matrix

! **************************************************************************************************
!> \brief Σ_T (P|v|Q T) for the functions P of one set of an atom and all functions Q of another atom
!> \param basis_P ...
!> \param basis_Q ...
!> \param iset the set of basis_P, nothing is done if basis_P has fewer sets
!> \param r_P position of the atom of P
!> \param r_Q position of the atom of Q
!> \param cell ...
!> \param dr_ab range of v
!> \param v_operator v
!> \param context work space of the integral library
!> \param V (P, Q) of the two atoms, the rows of the set are changed
! **************************************************************************************************
   SUBROUTINE two_centre_integrals_of_set(basis_P, basis_Q, iset, r_P, r_Q, cell, dr_ab, v_operator, &
                                          context, V)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis_P, basis_Q
      INTEGER, INTENT(IN)                                :: iset
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: r_P, r_Q
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp), INTENT(IN)                          :: dr_ab
      TYPE(coulomb_operator_type), INTENT(IN)            :: v_operator
      TYPE(coulomb_integral_context_type), INTENT(INOUT) :: context
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: V

      INTEGER                                            :: jset, n_co_P, n_co_Q, n_P, n_Q, sgf_P, &
                                                            sgf_Q, T1, T2, T3
      INTEGER, DIMENSION(3)                              :: T_first, T_last
      REAL(KIND=dp)                                      :: distance, radius
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: contracted, integrals, summed
      REAL(KIND=dp), DIMENSION(3)                        :: r_Q_T

      IF (iset > basis_P%nset) RETURN
      n_co_P = basis_P%npgf(iset)*ncoset(basis_P%lmax(iset))
      n_P = basis_P%nsgf_set(iset)
      sgf_P = basis_P%first_sgf(1, iset)
      DO jset = 1, basis_Q%nset
         n_co_Q = basis_Q%npgf(jset)*ncoset(basis_Q%lmax(jset))
         n_Q = basis_Q%nsgf_set(jset)
         sgf_Q = basis_Q%first_sgf(1, jset)
         ALLOCATE (contracted(n_P, n_Q), integrals(n_co_P, n_co_Q), summed(n_co_P, n_co_Q))
         summed(:, :) = 0.0_dp
         radius = basis_P%set_radius(iset) + basis_Q%set_radius(jset) + dr_ab
         CALL lattice_images_in_range(cell, r_Q - r_P, radius, T_first, T_last)
         DO T1 = T_first(1), T_last(1)
            DO T2 = T_first(2), T_last(2)
               DO T3 = T_first(3), T_last(3)
                  r_Q_T(:) = r_Q + MATMUL(cell%hmat, REAL([T1, T2, T3], KIND=dp))
                  distance = NORM2(r_Q_T - r_P)
                  IF (distance > radius) CYCLE
                  integrals(:, :) = 0.0_dp
                  CALL compute_coulomb_2c(context, basis_P%lmin(iset), basis_P%lmax(iset), &
                                          basis_Q%lmin(jset), basis_Q%lmax(jset), basis_P%npgf(iset), &
                                          basis_Q%npgf(jset), basis_P%zet(:, iset), &
                                          basis_Q%zet(:, jset), basis_P%pgf_radius(:, iset), &
                                          basis_Q%pgf_radius(:, jset), r_P, r_Q_T, integrals, &
                                          v_operator, dab=distance)
                  summed(:, :) = summed + integrals
               END DO
            END DO
         END DO
         CALL ab_contract(contracted, summed, basis_P%sphi(:, sgf_P:), basis_Q%sphi(:, sgf_Q:), &
                          n_co_P, n_co_Q, n_P, n_Q)
         V(sgf_P:sgf_P + n_P - 1, sgf_Q:sgf_Q + n_Q - 1) = contracted
         DEALLOCATE (contracted, integrals, summed)
      END DO

   END SUBROUTINE two_centre_integrals_of_set

! **************************************************************************************************
!> \brief V += f V^erf(ω) of a 3D cell; creates V if not allocated,
!>        V^erf(ω)_PQ = (4π/Ω) Σ_{G≠0} e^{−G²/4ω²}/G² ρ_P(G) ρ_Q(G)* − π/(Ω ω²) c_P c_Q.
!> \param qs_env cell, atoms and basis sets
!> \param fm_struct layout of V, n x n with n the functions of the basis set
!> \param basis_type basis set of the functions
!> \param omega ω
!> \param factor f
!> \param fm_V V, indexed (1, 1)
! **************************************************************************************************
   SUBROUTINE add_reciprocal_ewald_term(qs_env, fm_struct, basis_type, omega, factor, fm_V)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      CHARACTER(LEN=*), INTENT(IN)                       :: basis_type
      REAL(KIND=dp), INTENT(IN)                          :: omega, factor
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_V

      TYPE(cp_fm_type)                                   :: fm_term

      CALL cp_fm_create(fm_term, fm_struct)
      CALL cp_fm_set_all(fm_term, 0.0_dp)
      CALL add_ewald_reciprocal(fm_term, qs_env, basis_type, omega)
      IF (.NOT. ALLOCATED(fm_V)) THEN
         ALLOCATE (fm_V(1, 1))
         CALL cp_fm_create(fm_V(1, 1), fm_struct)
         CALL cp_fm_set_all(fm_V(1, 1), 0.0_dp)
      END IF
      CALL cp_fm_scale_and_add(1.0_dp, fm_V(1, 1), factor, fm_term)
      CALL cp_fm_release(fm_term)

   END SUBROUTINE add_reciprocal_ewald_term

! **************************************************************************************************
!> \brief Exchange matrices K_i = f ϕᵀ [(ϕ P_i ϕᵀ) ∘ (Z M⁺ V M⁺ Zᵀ)] ϕ of the density matrices P_i (spins)
!>        from (Z M⁺ V M⁺ Zᵀ)_ll' of all grid points if it fits into the memory, else in one pass
!>        over the grid panels.
!> \param ri_rs grid, ϕ_µ(r_l), Z_lP and the grid panels (choose_grid_block_batches)
!> \param matrix_P P_i, AO x AO in the layout of create_ao_matrix_in_phi_layout (one or two)
!> \param matrix_M_inverse M⁺ in the column layout of Z_lP
!> \param matrix_VM V M⁺ in the column layout of Z_lP
!> \param matrix_K K_i, created in the layout of matrix_P
!> \param factor f (sign, spin factor and fraction of exact exchange)
!> \param eps_filter filter threshold of the DBCSR multiplications
!> \param para_env ranks of the matrices
!> \param interaction Z M⁺ V M⁺ Zᵀ kept between the calls of one geometry (optional)
! **************************************************************************************************
   SUBROUTINE exchange_matrix_gamma(ri_rs, matrix_P, matrix_M_inverse, matrix_VM, matrix_K, factor, &
                                    eps_filter, para_env, interaction)
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      TYPE(dbcsr_type), DIMENSION(:), INTENT(INOUT)      :: matrix_P
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_M_inverse, matrix_VM
      TYPE(dbcsr_type), DIMENSION(:), INTENT(OUT), &
         TARGET                                          :: matrix_K
      REAL(KIND=dp), INTENT(IN)                          :: factor, eps_filter
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(interaction_on_grid_type), INTENT(INOUT), &
         OPTIONAL                                        :: interaction

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_matrix_gamma'

      INTEGER                                            :: handle, i
      TYPE(dbcsr_p_type)                                 :: outputs(SIZE(matrix_K))

      CALL timeset(routineN, handle)

      CPASSERT(SIZE(matrix_K) == SIZE(matrix_P))
      DO i = 1, SIZE(matrix_K)
         CALL dbcsr_create(matrix_K(i), name="K", template=matrix_P(i))
         outputs(i)%matrix => matrix_K(i)
      END DO

      IF (PRESENT(interaction)) THEN
         CALL interaction_on_grid_points(ri_rs, matrix_M_inverse, matrix_VM, para_env, interaction)
         IF (ALLOCATED(interaction%ao_values)) THEN
            DO i = 1, SIZE(matrix_P)
               CALL exchange_matrix_from_interaction_on_grid(interaction, matrix_P(i), factor, &
                                                             para_env, matrix_K(i))
            END DO
            CALL timestop(handle)
            RETURN
         END IF
      END IF

      CPASSERT(ALLOCATED(ri_rs%pan_first))
      ! K_i = f Σ_p ϕ_pᵀ [(ϕ_p P_i ϕᵀ) ∘ (Z_p M⁺ V M⁺ Zᵀ)] ϕ over the grid panels p
      CALL contract_grid_block_batches(L_A=ri_rs%mat_phi_mu_l, M_A=matrix_P, &
                                       L_B=ri_rs%mat_Z_lP, M_B=matrix_VM, &
                                       L_out=ri_rs%mat_phi_mu_l, mat_out=outputs, &
                                       scale=factor, eps=eps_filter, para_env=para_env, &
                                       pan_first=ri_rs%pan_first, pan_last=ri_rs%pan_last, &
                                       lb_eq_la=.FALSE., lout_eq_la=.TRUE., zero_out=.TRUE., &
                                       M_B_left=matrix_M_inverse)

      CALL timestop(handle)

   END SUBROUTINE exchange_matrix_gamma

! **************************************************************************************************
!> \brief G = 0 term of the exchange matrix, K += f S P S, for AO matrices without symmetry
!> \param matrix_S overlap S
!> \param matrix_P density matrix P
!> \param matrix_K K, f S P S is added
!> \param factor f
!> \param eps_filter filter threshold of the multiplications
! **************************************************************************************************
   SUBROUTINE add_madelung_exchange_term(matrix_S, matrix_P, matrix_K, factor, eps_filter)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_S, matrix_P
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_K
      REAL(KIND=dp), INTENT(IN)                          :: factor, eps_filter

      CHARACTER(LEN=*), PARAMETER :: routineN = 'add_madelung_exchange_term'

      INTEGER                                            :: handle
      TYPE(dbcsr_type)                                   :: matrix_PS, matrix_SPS

      CALL timeset(routineN, handle)

      ! K += f S (P S)
      CALL dbcsr_create(matrix_PS, template=matrix_K)
      CALL dbcsr_create(matrix_SPS, template=matrix_K)
      CALL dbcsr_multiply('N', 'N', 1.0_dp, matrix_P, matrix_S, 0.0_dp, matrix_PS, &
                          filter_eps=eps_filter)
      CALL dbcsr_multiply('N', 'N', 1.0_dp, matrix_S, matrix_PS, 0.0_dp, matrix_SPS, &
                          filter_eps=eps_filter)
      CALL dbcsr_add(matrix_K, matrix_SPS, 1.0_dp, factor)
      CALL dbcsr_release(matrix_PS)
      CALL dbcsr_release(matrix_SPS)

      CALL timestop(handle)

   END SUBROUTINE add_madelung_exchange_term

! **************************************************************************************************
!> \brief Creates an AO x AO matrix without symmetry with the AO blocks and process grid of
!>        the columns of ϕ_µ(r_l)
!> \param ri_rs grid matrices
!> \param matrix the matrix, created here
!> \param name name of the matrix
!> \param source optional symmetric matrix in the SCF layout
! **************************************************************************************************
   SUBROUTINE create_ao_matrix_in_phi_layout(ri_rs, matrix, name, source)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(dbcsr_type), INTENT(OUT)                      :: matrix
      CHARACTER(LEN=*), INTENT(IN)                       :: name
      TYPE(dbcsr_type), INTENT(IN), OPTIONAL             :: source

      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: blk_ao, dist_row_ao
      TYPE(dbcsr_distribution_type)                      :: dist_ao_ao
      TYPE(dbcsr_type)                                   :: full

      CALL create_square_dbcsr_distribution(ri_rs%mat_phi_mu_l, 'COL', dist_ao_ao, blk_ao, dist_row_ao)
      CALL dbcsr_create(matrix, name=name, dist=dist_ao_ao, matrix_type=dbcsr_type_no_symmetry, &
                        row_blk_size=blk_ao, col_blk_size=blk_ao)
      CALL release_dbcsr_distribution_and_matrices(dist=dist_ao_ao, mapped_dist=dist_row_ao)
      IF (PRESENT(source)) THEN
         CALL create_ao_matrix_without_symmetry(source, full)
         CALL dbcsr_complete_redistribute(full, matrix)
         CALL dbcsr_release(full)
      END IF

   END SUBROUTINE create_ao_matrix_in_phi_layout

! **************************************************************************************************
!> \brief Creates a copy of a symmetric AO x AO matrix with all blocks, in the layout of the SCF
!> \param source the symmetric matrix
!> \param matrix the copy without symmetry, created here
! **************************************************************************************************
   SUBROUTINE create_ao_matrix_without_symmetry(source, matrix)
      TYPE(dbcsr_type), INTENT(IN)                       :: source
      TYPE(dbcsr_type), INTENT(OUT)                      :: matrix

      CALL dbcsr_create(matrix, template=source, matrix_type=dbcsr_type_no_symmetry)
      CALL dbcsr_desymmetrize(source, matrix)

   END SUBROUTINE create_ao_matrix_without_symmetry

! **************************************************************************************************
!> \brief Minus the Madelung potential of a 3D lattice (Ewald sum without G = 0), independent of ω,
!>        −ξ = 2ω/√π − Σ_{L≠0} erfc(ω|L|)/|L| − (4π/Ω) Σ_{G≠0} e^{−G²/4ω²}/G² + π/(Ωω²).
!> \param hmat cell matrix, columns are the lattice vectors (bohr)
!> \param strain_derivative derivative of the constant with respect to the strain ε_ij
!> \return −ξ (1/bohr = Hartree for unit charges)
! **************************************************************************************************
   FUNCTION madelung_constant_3d(hmat, strain_derivative) RESULT(minus_xi)
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: hmat
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(OUT), &
         OPTIONAL                                        :: strain_derivative
      REAL(KIND=dp)                                      :: minus_xi

      REAL(KIND=dp), PARAMETER                           :: arg_max = 8.0_dp

      INTEGER                                            :: i1, i2, i3
      INTEGER, DIMENSION(3)                              :: n_g, n_l
      REAL(KIND=dp)                                      :: g2, g_cut, l_cut, omega, r, sum_g, &
                                                            sum_l, volume, weight
      REAL(KIND=dp), DIMENSION(3)                        :: g_vec, l_vec
      REAL(KIND=dp), DIMENSION(3, 3)                     :: b_mat, d_sum_g, d_sum_l, h_inv

      volume = ABS(det_3x3(hmat))
      h_inv = inv_3x3(hmat)
      ! reciprocal vectors b_i = 2π (h⁻¹)_i,: (rows), b_i · a_j = 2π δ_ij
      b_mat = twopi*TRANSPOSE(h_inv)
      omega = SQRT(pi)/volume**(1.0_dp/3.0_dp)
      ! erfc(ω L) < e^{−64} and e^{−G²/4ω²} < e^{−64} beyond these radii
      l_cut = arg_max/omega
      g_cut = 2.0_dp*omega*arg_max
      DO i1 = 1, 3
         ! lattice: |m_i| ≤ L / h_i with the cell height h_i = 2π/|b_i|
         n_l(i1) = CEILING(l_cut*NORM2(b_mat(:, i1))/twopi) + 1
         ! reciprocal: |m_i| = |G·a_i|/2π ≤ G |a_i|/2π
         n_g(i1) = CEILING(g_cut*NORM2(hmat(:, i1))/twopi) + 1
      END DO

      sum_l = 0.0_dp
      d_sum_l(:, :) = 0.0_dp
      DO i1 = -n_l(1), n_l(1)
         DO i2 = -n_l(2), n_l(2)
            DO i3 = -n_l(3), n_l(3)
               IF (i1 == 0 .AND. i2 == 0 .AND. i3 == 0) CYCLE
               l_vec = i1*hmat(:, 1) + i2*hmat(:, 2) + i3*hmat(:, 3)
               r = NORM2(l_vec)
               IF (r > l_cut) CYCLE
               sum_l = sum_l + ERFC(omega*r)/r
               ! r d/dr erfc(ω r)/r, and dr/dε_ij = r_i r_j/r
               weight = -ERFC(omega*r)/r - 2.0_dp*omega/SQRT(pi)*EXP(-(omega*r)**2)
               d_sum_l(:, :) = d_sum_l + weight/r**2*SPREAD(l_vec, 2, 3)*SPREAD(l_vec, 1, 3)
            END DO
         END DO
      END DO

      sum_g = 0.0_dp
      d_sum_g(:, :) = 0.0_dp
      DO i1 = -n_g(1), n_g(1)
         DO i2 = -n_g(2), n_g(2)
            DO i3 = -n_g(3), n_g(3)
               IF (i1 == 0 .AND. i2 == 0 .AND. i3 == 0) CYCLE
               g_vec = i1*b_mat(:, 1) + i2*b_mat(:, 2) + i3*b_mat(:, 3)
               g2 = SUM(g_vec**2)
               IF (g2 > g_cut**2) CYCLE
               weight = EXP(-g2/(4.0_dp*omega**2))/g2
               sum_g = sum_g + weight
               ! dG²/dε_ij = -2 G_i G_j
               d_sum_g(:, :) = d_sum_g + 2.0_dp*weight*(0.25_dp/omega**2 + 1.0_dp/g2)* &
                               SPREAD(g_vec, 2, 3)*SPREAD(g_vec, 1, 3)
            END DO
         END DO
      END DO

      minus_xi = 2.0_dp*omega/SQRT(pi) - sum_l - fourpi/volume*sum_g + pi/(volume*omega**2)

      ! the sum does not depend on ω, which is kept fixed; dΩ/dε_ij = Ω δ_ij
      IF (PRESENT(strain_derivative)) THEN
         strain_derivative(:, :) = -d_sum_l - fourpi/volume*d_sum_g
         DO i1 = 1, 3
            strain_derivative(i1, i1) = strain_derivative(i1, i1) + fourpi/volume*sum_g - &
                                        pi/(volume*omega**2)
         END DO
      END IF

   END FUNCTION madelung_constant_3d

! **************************************************************************************************
!> \brief Coulomb interaction of the RI-RS points, W_l'l = Σ_PQ Z_l'P Ṽ_PQ Z_lQ with Ṽ = M⁺ V M⁺
!>        (blocks needed by density_matrix_times_interaction_times_ao_values), and ϕ_μ(r_l) of every
!>        block of grid points, if not calculated before for this geometry and if they fit into memory
!> \param ri_rs Z_lP and ϕ_μ(r_l)
!> \param matrix_M_inverse M⁺
!> \param matrix_VM V M⁺
!> \param para_env ranks
!> \param interaction W_l'l and ϕ_μ(r_l)
! **************************************************************************************************
   SUBROUTINE interaction_on_grid_points(ri_rs, matrix_M_inverse, matrix_VM, para_env, interaction)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_M_inverse, matrix_VM
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(interaction_on_grid_type), INTENT(INOUT)      :: interaction

      CHARACTER(LEN=*), PARAMETER :: routineN = 'interaction_on_grid_points'

      INTEGER                                            :: col_range(2, 2), first, first_col, &
                                                            handle, I, i_range, mu, n, n_ao, &
                                                            n_blocks, n_col, n_grid, n_RI, n_slab
      REAL(KIND=dp)                                      :: free_GB, needed_bytes
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: phi
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env, blacs_env_columns
      TYPE(cp_fm_struct_type), POINTER                   :: columns_struct, slab_struct
      TYPE(cp_fm_type)                                   :: fm_M_inverse, fm_slab, fm_VM, fm_Z, &
                                                            fm_ZM, fm_ZV

      IF (ALLOCATED(interaction%ao_values)) RETURN
      CALL timeset(routineN, handle)

      CALL dbcsr_get_info(ri_rs%mat_Z_lP, nfullrows_total=n_grid, nfullcols_total=n_RI)
      CALL dbcsr_get_info(ri_rs%mat_phi_mu_l, nfullcols_total=n_ao)
      n = MAX(1, MIN(max_points_per_block, n_grid/(min_blocks_per_rank*para_env%num_pe)))
      n_slab = MIN(n_grid, blocks_per_slab*n)

      ! memory of W_l'l, ϕ_μ(r_l) of all grid points on every rank, a slab of W_l'l, and Z_lP
      CALL mp_mem_avail_per_rank_GB(para_env, free_GB)
      needed_bytes = real_bytes*REAL(n_grid, dp)* &
                     (REAL(n_grid, dp)/para_env%num_pe + REAL(n + n_ao, dp) + &
                      copies_of_Z_lP*REAL(n_RI, dp)/para_env%num_pe)
      ! 32-bit indices of the part of W_l'l of one rank
      IF ((free_GB > 0.0_dp .AND. needed_bytes > budget_after_reserve(free_GB)) .OR. &
          REAL(n_grid, dp)*REAL(n_grid + n, dp)/para_env%num_pe > REAL(HUGE(1), dp)) THEN
         CALL timestop(handle)
         RETURN
      END IF

      ! 1. (Z Ṽ)_lP = Σ_Q (Z M⁺)_lQ (V M⁺)_QP
      NULLIFY (blacs_env, blacs_env_columns, columns_struct, slab_struct)
      CALL cp_blacs_env_create(blacs_env, para_env)
      CALL create_fm_from_dbcsr(ri_rs%mat_Z_lP, blacs_env, fm_Z)
      CALL create_fm_from_dbcsr(matrix_M_inverse, blacs_env, fm_M_inverse)
      CALL cp_fm_create(fm_ZM, fm_Z%matrix_struct)
      CALL parallel_gemm("N", "N", n_grid, n_RI, n_RI, 1.0_dp, fm_Z, fm_M_inverse, 0.0_dp, fm_ZM)
      CALL cp_fm_release(fm_M_inverse)
      CALL create_fm_from_dbcsr(matrix_VM, blacs_env, fm_VM)
      CALL cp_fm_create(fm_ZV, fm_Z%matrix_struct)
      CALL parallel_gemm("N", "N", n_grid, n_RI, n_RI, 1.0_dp, fm_ZM, fm_VM, 0.0_dp, fm_ZV)
      CALL cp_fm_release(fm_ZM)
      CALL cp_fm_release(fm_VM)

      ! 2. W_l'l = Σ_P Z_l'P (Z Ṽ)_lP, slabs of rows l', with complete columns l on every rank
      interaction%points_per_block = n
      n_blocks = (n_grid - 1)/n + 1
      CALL cp_blacs_env_create(blacs_env_columns, para_env, grid_2d=[1, para_env%num_pe])
      CALL cp_fm_struct_create(columns_struct, context=blacs_env_columns, nrow_global=n_grid, &
                               ncol_global=n_grid, ncol_block=n, square_blocks=.FALSE., &
                               force_block=.TRUE.)
      CALL cp_fm_create(interaction%W, columns_struct)
      CALL cp_fm_struct_create(slab_struct, context=blacs_env, nrow_global=n_slab, &
                               ncol_global=n_grid)
      CALL cp_fm_create(fm_slab, slab_struct)
      DO first = 1, n_grid, n_slab
         n = MIN(n_slab, n_grid - first + 1)
         ! density_matrix_times_interaction_times_ao_values uses in a column block J only the
         ! row blocks J, ..., J + n_blocks/2 (block 1 follows the last block), so a slab of rows
         ! needs its own columns and the n_blocks/2 blocks before them
         first_col = first - n_blocks/2*interaction%points_per_block
         col_range(:, 1) = [MAX(1, first_col), first + n - 1]
         col_range(:, 2) = [MAX(first + n, first_col + n_blocks*interaction%points_per_block), n_grid]
         DO i_range = 1, 2
            first_col = col_range(1, i_range)
            n_col = col_range(2, i_range) - first_col + 1
            IF (n_col < 1) CYCLE
            CALL parallel_gemm("N", "T", n, n_col, n_RI, 1.0_dp, fm_Z, fm_ZV, 0.0_dp, fm_slab, &
                               a_first_row=first, b_first_row=first_col, c_first_col=first_col)
            CALL cp_fm_to_fm_submat_general(fm_slab, interaction%W, n, n_col, 1, first_col, first, &
                                            first_col, blacs_env)
         END DO
      END DO
      CALL cp_fm_release(fm_slab)
      CALL cp_fm_release(fm_Z)
      CALL cp_fm_release(fm_ZV)

      ! 3. ϕ_μ(r_l) of the atomic orbitals μ that are not zero in a block I of grid points l
      CALL create_fm_from_dbcsr(ri_rs%mat_phi_mu_l, blacs_env, interaction%fm_phi)
      ALLOCATE (interaction%ao_values(n_blocks))
      DO I = 1, n_blocks
         first = (I - 1)*interaction%points_per_block + 1
         n = MIN(interaction%points_per_block, n_grid - first + 1)
         ALLOCATE (phi(n, n_ao))
         CALL cp_fm_get_submatrix(interaction%fm_phi, phi, start_row=first, n_rows=n)
         ALLOCATE (interaction%ao_values(I)%ao, &
                   SOURCE=PACK([(mu, mu=1, n_ao)], MAXVAL(ABS(phi), DIM=1) > 0.0_dp))
         ALLOCATE (interaction%ao_values(I)%phi, SOURCE=TRANSPOSE(phi(:, interaction%ao_values(I)%ao)))
         DEALLOCATE (phi)
      END DO
      CALL cp_fm_struct_release(slab_struct)
      CALL cp_fm_struct_release(columns_struct)
      CALL cp_blacs_env_release(blacs_env_columns)
      CALL cp_blacs_env_release(blacs_env)

      CALL timestop(handle)

   END SUBROUTINE interaction_on_grid_points

! **************************************************************************************************
!> \brief K_μν = f Σ_ll' ϕ_μ(r_l) D_ll' W_ll' ϕ_ν(r_l') with D_ll' = Σ_λκ ϕ_λ(r_l) P_λκ ϕ_κ(r_l')
!>        for symmetric P_λκ: K_μν = Y_μν + Y_νμ with the sum Y_μν over every pair of grid points once
!> \param interaction W_l'l and ϕ_μ(r_l)
!> \param matrix_P P_λκ
!> \param factor f
!> \param para_env ranks
!> \param matrix_K K_μν, overwritten
! **************************************************************************************************
   SUBROUTINE exchange_matrix_from_interaction_on_grid(interaction, matrix_P, factor, para_env, &
                                                       matrix_K)
      TYPE(interaction_on_grid_type), INTENT(IN)         :: interaction
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_P
      REAL(KIND=dp), INTENT(IN)                          :: factor
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_K

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_matrix_from_interaction_on_grid'

      INTEGER                                            :: handle, n_ao, n_grid
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: columns_struct, struct
      TYPE(cp_fm_type)                                   :: fm_K, fm_P, fm_P_phi, fm_X, &
                                                            fm_X_columns, fm_Y

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(interaction%fm_phi, nrow_global=n_grid, ncol_global=n_ao, context=blacs_env)
      NULLIFY (columns_struct, struct)
      CALL cp_fm_struct_create(struct, context=blacs_env, nrow_global=n_ao, ncol_global=n_grid)
      CALL cp_fm_struct_create(columns_struct, template_fmstruct=interaction%W%matrix_struct, &
                               nrow_global=n_ao, square_blocks=.FALSE., force_block=.TRUE.)

      ! 1. (P ϕ)_κl = Σ_λ P_κλ ϕ_λ(r_l), complete columns l on every rank
      CALL create_fm_from_dbcsr(matrix_P, blacs_env, fm_P)
      CALL cp_fm_create(fm_X, struct)
      CALL parallel_gemm("N", "T", n_ao, n_grid, n_ao, 1.0_dp, fm_P, interaction%fm_phi, 0.0_dp, fm_X)
      CALL cp_fm_create(fm_P_phi, columns_struct)
      CALL cp_fm_copy_general(fm_X, fm_P_phi, para_env)

      ! 2. X_νl = Σ_l' [W_l'l Σ_κ ϕ_κ(r_l') (P ϕ)_κl] ϕ_ν(r_l') over half of the l'
      CALL cp_fm_create(fm_X_columns, columns_struct, set_zero=.TRUE.)
      CALL density_matrix_times_interaction_times_ao_values(interaction, fm_P_phi, fm_X_columns)
      CALL cp_fm_release(fm_P_phi)
      CALL cp_fm_copy_general(fm_X_columns, fm_X, para_env)
      CALL cp_fm_release(fm_X_columns)

      ! 3. Y_νμ = f Σ_l X_νl ϕ_μ(r_l) and K_μν = Y_μν + Y_νμ
      CALL cp_fm_create(fm_Y, fm_P%matrix_struct)
      CALL parallel_gemm("N", "N", n_ao, n_ao, n_grid, factor, fm_X, interaction%fm_phi, 0.0_dp, fm_Y)
      CALL cp_fm_create(fm_K, fm_P%matrix_struct)
      CALL cp_fm_transpose(fm_Y, fm_K)
      CALL cp_fm_scale_and_add(1.0_dp, fm_K, 1.0_dp, fm_Y)
      CALL copy_fm_to_dbcsr(fm_K, matrix_K)

      CALL cp_fm_release(fm_K)
      CALL cp_fm_release(fm_P)
      CALL cp_fm_release(fm_X)
      CALL cp_fm_release(fm_Y)
      CALL cp_fm_struct_release(columns_struct)
      CALL cp_fm_struct_release(struct)

      CALL timestop(handle)

   END SUBROUTINE exchange_matrix_from_interaction_on_grid

! **************************************************************************************************
!> \brief X_νl += Σ_l' [W_l'l Σ_κ ϕ_κ(r_l') (P ϕ)_κl] ϕ_ν(r_l') over every pair of grid points once:
!>        a block J of points l takes the points l' of the blocks I = J, J+1, ..., J+n_blocks/2
!>        (block 1 follows the last block). Pairs that are met twice have the factor 1/2.
!> \param interaction W_l'l and ϕ_ν(r_l')
!> \param P_phi (P ϕ)_κl with complete columns l on every rank
!> \param X X_νl with complete columns l on every rank
! **************************************************************************************************
   SUBROUTINE density_matrix_times_interaction_times_ao_values(interaction, P_phi, X)
      TYPE(interaction_on_grid_type), INTENT(IN)         :: interaction
      TYPE(cp_fm_type), INTENT(IN)                       :: P_phi, X

      CHARACTER(LEN=*), PARAMETER :: routineN = 'density_matrix_times_interaction_times_ao_values'

      INTEGER                                            :: handle, I, J, l, l_0, l_2, n, n_2, n_ao, &
                                                            n_block, n_blocks, n_grid, n_ranks, &
                                                            offset, rank
      REAL(KIND=dp)                                      :: weight
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: D_W, P_phi_block, X_block

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(X, nrow_global=n_ao, ncol_global=n_grid)
      rank = X%matrix_struct%context%mepos(2)
      n_ranks = X%matrix_struct%context%num_pe(2)
      n_block = interaction%points_per_block
      n_blocks = SIZE(interaction%ao_values)
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP    SHARED(interaction, n_ao, n_block, n_blocks, n_grid, n_ranks, P_phi, rank, X) &
!$OMP    PRIVATE(D_W, I, J, l, l_0, l_2, n, n_2, offset, P_phi_block, weight, X_block)
      ALLOCATE (D_W(n_block, n_block), P_phi_block(n_ao, n_block), X_block(n_ao, n_block))
!$OMP DO SCHEDULE(DYNAMIC)
      DO J = rank + 1, n_blocks, n_ranks
         l_0 = (J - 1)/n_ranks*n_block
         n = MIN(n_block, n_grid - (J - 1)*n_block)
         DO offset = 0, n_blocks/2
            I = MODULO(J + offset - 1, n_blocks) + 1
            l_2 = (I - 1)*n_block
            n_2 = MIN(n_block, n_grid - l_2)
            weight = MERGE(0.5_dp, 1.0_dp, offset == 0 .OR. 2*offset == n_blocks)
            ASSOCIATE (ao => interaction%ao_values(I)%ao, phi => interaction%ao_values(I)%phi)
               IF (SIZE(ao) == 0) CYCLE
               DO l = 1, n
                  P_phi_block(1:SIZE(ao), l) = P_phi%local_data(ao, l_0 + l)
               END DO
               CALL dgemm("T", "N", n_2, n, SIZE(ao), weight, phi, SIZE(ao), P_phi_block, n_ao, &
                          0.0_dp, D_W, n_block)
               DO l = 1, n
                  D_W(1:n_2, l) = D_W(1:n_2, l)*interaction%W%local_data(l_2 + 1:l_2 + n_2, l_0 + l)
               END DO
               CALL dgemm("N", "N", SIZE(ao), n, n_2, 1.0_dp, phi, SIZE(ao), D_W, n_block, 0.0_dp, &
                          X_block, n_ao)
               DO l = 1, n
                  X%local_data(ao, l_0 + l) = X%local_data(ao, l_0 + l) + X_block(1:SIZE(ao), l)
               END DO
            END ASSOCIATE
         END DO
      END DO
!$OMP END DO
      DEALLOCATE (D_W, P_phi_block, X_block)
!$OMP END PARALLEL

      CALL timestop(handle)

   END SUBROUTINE density_matrix_times_interaction_times_ao_values

END MODULE ri_rs_gamma_exchange
