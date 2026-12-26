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
   USE auto_ri_types,                        ONLY: auto_ri_contract_ri_matrix,&
                                                   auto_ri_type
   USE cell_types,                           ONLY: cell_type
   USE cp_array_utils,                       ONLY: cp_2d_r_p_type
   USE cp_dbcsr_api,                         ONLY: dbcsr_add,&
                                                   dbcsr_create,&
                                                   dbcsr_distribution_type,&
                                                   dbcsr_multiply,&
                                                   dbcsr_p_type,&
                                                   dbcsr_release,&
                                                   dbcsr_type,&
                                                   dbcsr_type_no_symmetry
   USE cp_fm_basic_linalg,                   ONLY: cp_fm_scale,&
                                                   cp_fm_scale_and_add
   USE cp_fm_struct,                         ONLY: cp_fm_struct_create,&
                                                   cp_fm_struct_release,&
                                                   cp_fm_struct_type
   USE cp_fm_types,                          ONLY: cp_fm_create,&
                                                   cp_fm_get_info,&
                                                   cp_fm_release,&
                                                   cp_fm_set_all,&
                                                   cp_fm_to_fm,&
                                                   cp_fm_type
   USE hfx_types,                            ONLY: eps_long_range_weight
   USE input_constants,                      ONLY: do_potential_coulomb,&
                                                   do_potential_mix_cl,&
                                                   do_potential_short,&
                                                   do_potential_truncated
   USE integral_library_types,               ONLY: coulomb_operator_type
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
   USE message_passing,                      ONLY: mp_para_env_type
   USE mp2_ri_2c,                            ONLY: RI_2c_integral_mat
   USE parallel_gemm_api,                    ONLY: parallel_gemm
   USE physcon,                              ONLY: angstrom
   USE qs_environment_types,                 ONLY: get_qs_env,&
                                                   qs_environment_type
   USE ri_rs_gamma_dbcsr_matrices,           ONLY: contract_grid_block_batches,&
                                                   copy_ri_matrix_to_z_layout,&
                                                   create_square_dbcsr_distribution,&
                                                   release_dbcsr_distribution_and_matrices
   USE ri_rs_gamma_forces_stress,            ONLY: forces_stress_from_two_centre_integrals
   USE ri_rs_kp_metric_and_coulomb_matrices, ONLY: atom_contractions,&
                                                   charges_of_ri_functions
   USE ri_rs_types,                          ONLY: grid_panel_cache_type,&
                                                   ri_rs_env
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_gamma_exchange'

   PUBLIC :: exchange_interaction_in_ri_basis, exchange_matrix_gamma, add_madelung_exchange_term, &
             create_ao_matrix_in_phi_layout, madelung_constant_3d, &
             exchange_interaction_forces_stress

   ! Images with erfc(ω r)/r below this value are left out of the lattice sums
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_erfc_range = 1.0E-12_dp
   ! Ewald splitting η = ewald_eta_factor √π/Ω^(1/3) of the 3D Coulomb interaction; a large
   ! factor keeps the lattice sum of erfc(η r)/r short, the more expensive part of the Ewald sum
   REAL(KIND=dp), PARAMETER, PRIVATE :: ewald_eta_factor = 3.0_dp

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

      INTEGER                                            :: handle, n_periodic, n_RI
      LOGICAL                                            :: contract, direct_erfc_sum, use_V_pq
      REAL(KIND=dp)                                      :: eta, kappa, scale_coulomb, &
                                                            scale_long_range, xi
      TYPE(cell_type), POINTER                           :: cell
      TYPE(coulomb_operator_type)                        :: coulomb
      TYPE(cp_fm_struct_type), POINTER                   :: struct_V
      TYPE(cp_fm_type)                                   :: fm_V_opt, fm_VM
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_V

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, cell=cell)
      n_periodic = COUNT(cell%perd /= 0)
      madelung_scale = 0.0_dp
      CALL terms_of_exchange_interaction(potential, cell, scale_coulomb, scale_long_range, eta, &
                                         direct_erfc_sum, kappa)

      ! V of the RI_AUX functions (AUTO_RI: reference functions, contracted below); AUTO_RI of a
      ! molecule with the Coulomb interaction: V_pq = (p|1/r|q) of the AUTO_RI basis
      use_V_pq = auto_ri%enabled .AND. n_periodic == 0 .AND. &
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
      ELSE IF (potential%potential_type == do_potential_truncated) THEN
         ! V_PQ = Σ_T (P|θ(R_c − r)/r|Q T)
         CALL add_two_centre_matrix(qs_env, struct_V, potential, 1.0_dp, fm_V)
         IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T72,F10.3)') &
            'RI-RS exchange: truncated Coulomb operator, R_c (Å)', potential%cutoff_radius*angstrom
      ELSE IF (n_periodic == 0) THEN
         ! V_PQ = (a + b) (P|1/r|Q) − b (P|erfc(ω r)/r|Q)
         IF (ABS(scale_coulomb + scale_long_range) > eps_long_range_weight) THEN
            coulomb%potential_type = do_potential_coulomb
            CALL add_two_centre_matrix(qs_env, struct_V, coulomb, &
                                       scale_coulomb + scale_long_range, fm_V)
         END IF
         IF (scale_long_range /= 0.0_dp) THEN
            CALL add_two_centre_matrix(qs_env, struct_V, erfc_operator(potential%omega), &
                                       -scale_long_range, fm_V)
         END IF
      ELSE IF (direct_erfc_sum) THEN
         ! V_PQ = a Σ_T (P|erfc(ω r)/r|Q T)
         CALL add_two_centre_matrix(qs_env, struct_V, erfc_operator(potential%omega), &
                                    scale_coulomb, fm_V)
      ELSE IF (n_periodic == 3) THEN
         ! V = a V^C + b V^erf(ω): V^C as Ewald sum with η, both without the G = 0 term
         IF (scale_coulomb /= 0.0_dp) THEN
            CALL add_two_centre_matrix(qs_env, struct_V, erfc_operator(eta), &
                                       scale_coulomb, fm_V)
            CALL add_reciprocal_ewald_term(qs_env, struct_V, eta, scale_coulomb, fm_V)
            IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T75,F10.4)') &
               'RI-RS exchange: Ewald splitting η (bohr⁻¹)', eta
         END IF
         IF (scale_long_range /= 0.0_dp) THEN
            CALL add_reciprocal_ewald_term(qs_env, struct_V, potential%omega, &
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
         CALL subtract_charge_outer_product(qs_env, kappa, fm_V(1, 1))
         madelung_scale = madelung_scale - kappa
         IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T67,ES15.6)') &
            'RI-RS exchange: G = 0 term κ of the interaction (Hartree)', kappa
      END IF

      ! AUTO_RI: V_pq = Σ_PQ U_Pp V_PQ U_Qq
      IF (contract) THEN
         CALL cp_fm_create(fm_V_opt, metric_inverse%matrix_struct)
         CALL auto_ri_contract_ri_matrix(auto_ri, fm_V(1, 1), fm_V_opt)
         CALL cp_fm_release(fm_V(1, 1))
         CALL cp_fm_create(fm_V(1, 1), metric_inverse%matrix_struct)
         CALL cp_fm_to_fm(fm_V_opt, fm_V(1, 1))
         CALL cp_fm_release(fm_V_opt)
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
!> \brief Forces and stress from the interaction V_PQ of exchange_interaction_in_ri_basis and the
!>        factor m of the G = 0 term,
!>
!>          dE/dR_A += Σ_PQ Γ_PQ dV_PQ/dR_A,   -dE/dε_ij += -Σ_PQ Γ_PQ dV_PQ/dε_ij - E' dm/dε_ij
!> \param qs_env cell, atoms and the RI_AUX basis
!> \param ri_rs cell, atoms, RI basis and ranks
!> \param auto_ri AUTO_RI contraction
!> \param potential interaction v
!> \param gamma_V Γ_PQ = ∂E/∂V_PQ, complete on every rank
!> \param dE_dm E' = ∂E/∂m
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE exchange_interaction_forces_stress(qs_env, ri_rs, auto_ri, potential, gamma_V, dE_dm, &
                                                 dE_dR, virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(auto_ri_type), INTENT(IN), TARGET             :: auto_ri
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: gamma_V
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
         CALL forces_stress_from_two_centre_integrals(ri_rs, auto_ri, potential, 1.0_dp, gamma_V, &
                                                      dE_dR, virial)
      ELSE IF (n_periodic == 0) THEN
         IF (ABS(scale_coulomb + scale_long_range) > eps_long_range_weight) THEN
            coulomb%potential_type = do_potential_coulomb
            CALL forces_stress_from_two_centre_integrals(ri_rs, auto_ri, coulomb, &
                                                         scale_coulomb + scale_long_range, &
                                                         gamma_V, dE_dR, virial)
         END IF
         IF (scale_long_range /= 0.0_dp) THEN
            CALL forces_stress_from_two_centre_integrals(ri_rs, auto_ri, &
                                                         erfc_operator(potential%omega), &
                                                         -scale_long_range, gamma_V, dE_dR, virial)
         END IF
      ELSE IF (direct_erfc_sum) THEN
         CALL forces_stress_from_two_centre_integrals(ri_rs, auto_ri, &
                                                      erfc_operator(potential%omega), &
                                                      scale_coulomb, gamma_V, dE_dR, virial)
      ELSE IF (n_periodic == 3) THEN
         IF (scale_coulomb /= 0.0_dp) THEN
            CALL forces_stress_from_two_centre_integrals(ri_rs, auto_ri, erfc_operator(eta), &
                                                         scale_coulomb, gamma_V, dE_dR, virial)
            CALL reciprocal_ewald_forces_stress(qs_env, ri_rs, auto_ri, eta, scale_coulomb, &
                                                gamma_V, dE_dR, virial)
         END IF
         IF (scale_long_range /= 0.0_dp) THEN
            CALL reciprocal_ewald_forces_stress(qs_env, ri_rs, auto_ri, potential%omega, &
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
      IF (kappa /= 0.0_dp .AND. ri_rs%para_env%is_source()) THEN
         CALL projector_on_periodic_directions(cell, strain_projector)
         virial(:, :) = virial - kappa*strain_projector* &
                        (dE_dm + sum_over_ri_charges(qs_env, auto_ri, gamma_V))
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
      scale_coulomb = 1.0_dp
      scale_long_range = 0.0_dp
      SELECT CASE (potential%potential_type)
      CASE (do_potential_coulomb, do_potential_truncated)
      CASE (do_potential_short)
         scale_long_range = -1.0_dp
      CASE (do_potential_mix_cl)
         scale_coulomb = potential%scale_coulomb
         scale_long_range = potential%scale_longrange
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, "RI-RS exchange without k-points: POTENTIAL_TYPE must be "// &
                       "COULOMB, TRUNCATED, SHORTRANGE or MIX_CL")
      END SELECT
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
!>        the reciprocal lattice vectors are shared among the ranks
!> \param qs_env cell, atoms and the RI_AUX basis
!> \param ri_rs ranks
!> \param auto_ri AUTO_RI contraction
!> \param eta Ewald splitting η
!> \param factor factor of this part of V_PQ
!> \param gamma_V Γ_PQ = ∂E/∂V_PQ
!> \param dE_dR dE/dR_A, the part of this rank is added
!> \param virial -dE/dε_ij, the part of this rank is added
! **************************************************************************************************
   SUBROUTINE reciprocal_ewald_forces_stress(qs_env, ri_rs, auto_ri, eta, factor, gamma_V, dE_dR, &
                                             virial)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(auto_ri_type), INTENT(IN), TARGET             :: auto_ri
      REAL(KIND=dp), INTENT(IN)                          :: eta, factor
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: gamma_V
      REAL(KIND=dp), INTENT(INOUT)                       :: dE_dR(:, :), virial(3, 3)

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: gamma_k
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: contraction
      TYPE(kpoint_type), POINTER                         :: gamma_point

      NULLIFY (gamma_point)
      CALL kpoint_create(gamma_point)
      gamma_point%nkp = 1
      ALLOCATE (gamma_point%xkp(3, 1), gamma_point%wkp(1))
      gamma_point%xkp(:, :) = 0.0_dp
      gamma_point%wkp(:) = 1.0_dp
      ALLOCATE (gamma_k(SIZE(gamma_V, 1), SIZE(gamma_V, 2), 1))
      gamma_k(:, :, 1) = CMPLX(factor*gamma_V, 0.0_dp, KIND=dp)
      ! allocated only with AUTO_RI
      CALL atom_contractions(auto_ri, contraction)
      CALL ewald_reciprocal_forces_stress(gamma_k, qs_env, gamma_point, "RI_AUX", eta, [1], &
                                          [1.0_dp], dE_dR, virial, contraction=contraction, &
                                          para_env_k=ri_rs%para_env)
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
!> \param auto_ri AUTO_RI contraction
!> \param gamma_V Γ_PQ
!> \return the sum
! **************************************************************************************************
   FUNCTION sum_over_ri_charges(qs_env, auto_ri, gamma_V) RESULT(charge_sum)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(auto_ri_type), INTENT(IN), TARGET             :: auto_ri
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: gamma_V
      REAL(KIND=dp)                                      :: charge_sum

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: charge_cplx
      INTEGER                                            :: atom, first, first_ref, n, n_ref
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: charge, charge_ref
      TYPE(cp_2d_r_p_type), ALLOCATABLE, DIMENSION(:)    :: contraction

      n = SIZE(gamma_V, 1)
      n_ref = n
      IF (auto_ri%enabled) n_ref = SUM(auto_ri%sizes_ref_RI)
      ALLOCATE (charge_cplx(n_ref), charge_ref(n_ref))
      CALL charges_of_ri_functions(qs_env, charge_cplx)
      charge_ref(:) = REAL(charge_cplx, dp)
      IF (auto_ri%enabled) THEN
         ! c_p = Σ_P c_P U_Pp
         CALL atom_contractions(auto_ri, contraction)
         ALLOCATE (charge(n))
         first = 0
         first_ref = 0
         DO atom = 1, SIZE(contraction)
            ASSOCIATE (U_Pp => contraction(atom)%array)
               charge(first + 1:first + SIZE(U_Pp, 2)) = &
                  MATMUL(charge_ref(first_ref + 1:first_ref + SIZE(U_Pp, 1)), U_Pp)
               first = first + SIZE(U_Pp, 2)
               first_ref = first_ref + SIZE(U_Pp, 1)
            END ASSOCIATE
         END DO
      ELSE
         CALL MOVE_ALLOC(charge_ref, charge)
      END IF
      charge_sum = DOT_PRODUCT(charge, MATMUL(gamma_V, charge))

   END FUNCTION sum_over_ri_charges

! **************************************************************************************************
!> \brief V_PQ ← V_PQ − κ c_P c_Q with the charges c_P = ∫ φ_P(r) dr of the RI_AUX functions
!> \param qs_env atoms and the RI_AUX basis
!> \param kappa κ
!> \param fm_V V, n x n with n the functions of the RI_AUX basis
! **************************************************************************************************
   SUBROUTINE subtract_charge_outer_product(qs_env, kappa, fm_V)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      REAL(KIND=dp), INTENT(IN)                          :: kappa
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_V

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: charge_cplx
      INTEGER                                            :: i_col, i_row, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: charge

      ! c_P, real numbers returned as complex ones
      ALLOCATE (charge_cplx(fm_V%matrix_struct%nrow_global))
      CALL charges_of_ri_functions(qs_env, charge_cplx)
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
!> \brief V += f (P|v|Q), lattice-summed in a periodic cell; creates V if not allocated
!> \param qs_env RI_AUX basis, cell and atoms
!> \param fm_struct layout of V, n x n with n the functions of the RI_AUX basis
!> \param v_operator v
!> \param factor f
!> \param fm_V V, indexed (1, 1)
! **************************************************************************************************
   SUBROUTINE add_two_centre_matrix(qs_env, fm_struct, v_operator, factor, fm_V)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(coulomb_operator_type), INTENT(IN)            :: v_operator
      REAL(KIND=dp), INTENT(IN)                          :: factor
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_V

      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_term

      IF (ALLOCATED(fm_V)) THEN
         CALL RI_2c_integral_mat(qs_env, fm_term, fm_struct, fm_struct%nrow_global, v_operator)
         CALL cp_fm_scale_and_add(1.0_dp, fm_V(1, 1), factor, fm_term(1, 1))
         CALL cp_fm_release(fm_term)
      ELSE
         CALL RI_2c_integral_mat(qs_env, fm_V, fm_struct, fm_struct%nrow_global, v_operator)
         IF (factor /= 1.0_dp) CALL cp_fm_scale(factor, fm_V(1, 1))
      END IF

   END SUBROUTINE add_two_centre_matrix

! **************************************************************************************************
!> \brief V += f V^erf(ω) of a 3D cell; creates V if not allocated,
!>        V^erf(ω)_PQ = (4π/Ω) Σ_{G≠0} e^{−G²/4ω²}/G² ρ_P(G) ρ_Q(G)* − π/(Ω ω²) c_P c_Q.
!> \param qs_env cell, atoms and RI_AUX basis
!> \param fm_struct layout of V, n x n with n the functions of the RI_AUX basis
!> \param omega ω
!> \param factor f
!> \param fm_V V, indexed (1, 1)
! **************************************************************************************************
   SUBROUTINE add_reciprocal_ewald_term(qs_env, fm_struct, omega, factor, fm_V)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      REAL(KIND=dp), INTENT(IN)                          :: omega, factor
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_V

      TYPE(cp_fm_type)                                   :: fm_term

      CALL cp_fm_create(fm_term, fm_struct)
      CALL cp_fm_set_all(fm_term, 0.0_dp)
      CALL add_ewald_reciprocal(fm_term, qs_env, "RI_AUX", omega)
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
!>        in one pass over the grid panels.
!> \param ri_rs grid, ϕ_µ(r_l), Z_lP and the grid panels (choose_grid_block_batches)
!> \param matrix_P P_i, AO x AO in the layout of create_ao_matrix_in_phi_layout (one or two)
!> \param matrix_M_inverse M⁺ in the column layout of Z_lP
!> \param matrix_VM V M⁺ in the column layout of Z_lP
!> \param matrix_K K_i in the layout of create_ao_matrix_in_phi_layout, overwritten
!> \param factor f (sign, spin factor and fraction of exact exchange)
!> \param eps_filter filter threshold of the DBCSR multiplications
!> \param para_env ranks of the matrices
!> \param panel_cache panels Z_p M⁺ V M⁺ Zᵀ kept between calls (optional)
! **************************************************************************************************
   SUBROUTINE exchange_matrix_gamma(ri_rs, matrix_P, matrix_M_inverse, matrix_VM, matrix_K, factor, &
                                    eps_filter, para_env, panel_cache)
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      TYPE(dbcsr_type), DIMENSION(:), INTENT(INOUT)      :: matrix_P
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_M_inverse, matrix_VM
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: matrix_K
      REAL(KIND=dp), INTENT(IN)                          :: factor, eps_filter
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(grid_panel_cache_type), INTENT(INOUT), &
         OPTIONAL                                        :: panel_cache

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_matrix_gamma'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CPASSERT(ALLOCATED(ri_rs%pan_first))
      ! K_i = f Σ_p ϕ_pᵀ [(ϕ_p P_i ϕᵀ) ∘ (Z_p M⁺ V M⁺ Zᵀ)] ϕ over the grid panels p
      CALL contract_grid_block_batches(L_A=ri_rs%mat_phi_mu_l, M_A=matrix_P, &
                                       L_B=ri_rs%mat_Z_lP, M_B=matrix_VM, &
                                       L_out=ri_rs%mat_phi_mu_l, mat_out=matrix_K, &
                                       scale=factor, eps=eps_filter, para_env=para_env, &
                                       pan_first=ri_rs%pan_first, pan_last=ri_rs%pan_last, &
                                       lb_eq_la=.FALSE., lout_eq_la=.TRUE., zero_out=.TRUE., &
                                       cache=panel_cache, unit_nr=ri_rs%unit_nr, &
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
!> \brief Creates an empty AO x AO matrix without symmetry with the AO blocks and process grid of
!>        the columns of ϕ_µ(r_l)
!> \param ri_rs grid matrices
!> \param matrix the matrix, created here
!> \param name name of the matrix
! **************************************************************************************************
   SUBROUTINE create_ao_matrix_in_phi_layout(ri_rs, matrix, name)
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(dbcsr_type), INTENT(OUT)                      :: matrix
      CHARACTER(LEN=*), INTENT(IN)                       :: name

      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: blk_ao, dist_row_ao
      TYPE(dbcsr_distribution_type)                      :: dist_ao_ao

      CALL create_square_dbcsr_distribution(ri_rs%mat_phi_mu_l, 'COL', dist_ao_ao, blk_ao, dist_row_ao)
      CALL dbcsr_create(matrix, name=name, dist=dist_ao_ao, matrix_type=dbcsr_type_no_symmetry, &
                        row_blk_size=blk_ao, col_blk_size=blk_ao)
      CALL release_dbcsr_distribution_and_matrices(dist=dist_ao_ao, mapped_dist=dist_row_ao)

   END SUBROUTINE create_ao_matrix_in_phi_layout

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

END MODULE ri_rs_gamma_exchange
