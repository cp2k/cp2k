!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Exchange matrix and exchange energy of a density matrix at the Γ-point and for molecules
!>        with the real-space resolution of the identity (RI-RS). Indices: µ, ν AOs ϕ_µ (Γ-point:
!>        image sums Φ_µ(r) = Σ_T ϕ_µ(r − T)); l, l' RI-RS grid points r_l; P, Q RI functions φ_P;
!>        σ spin. With the RI-RS fit (µν|m|P) ≈ Σ_l ϕ_µ(r_l) ϕ_ν(r_l) Z_lP of the RI metric m and
!>        M⁺ the regularized inverse of the metric M_PQ = (P|m|Q),
!>
!>          Ṽ = M⁺ V M⁺,   V_PQ = (P|v|Q),   V_ll' = Σ_PQ Z_lP Ṽ_PQ Z_l'Q,
!>          P^σ_ll' = Σ_µν ϕ_µ(r_l) P^σ_µν ϕ_ν(r_l'),
!>          K^σ_λκ = −Σ_ll' ϕ_λ(r_l) [P^σ_ll' V_ll'] ϕ_κ(r_l'),
!>          E_x    = ½ Σ_σ Tr[P^σ K^σ],
!>
!>        for the interaction v(r) = a/r + b erf(ω r)/r (COULOMB a = 1, b = 0; SHORTRANGE a = 1,
!>        b = −1; MIX_CL) or the truncated Coulomb operator θ(R_c − r)/r, lattice-summed in a
!>        periodic cell. The G = 0 term of the interaction is not fitted but added through the
!>        overlap S, the pair densities ϕ_µ ϕ_ν having the charges S_µν:
!>
!>          E_x += ½ m Σ_σ Tr[P^σ S P^σ S],   K^σ += m S P^σ S,   m = (a + b) ξ − κ.
!>
!>        (a + b) ξ is the singular G = 0 term of a 3D cell with the long-range weight a + b ≠ 0 (V is
!>        then the Ewald sum without G = 0), ξ < 0 the Madelung potential of the cell: the potential
!>        at a unit point charge from its periodic images and a neutralising background (ξ =
!>        −2.837297/L for a simple cubic cell), which equals the Gygi-Baldereschi term of the k-point
!>        RI-RS exchange on the equivalent k mesh. κ c_P c_Q, c_P = ∫ φ_P(r) dr, is taken out of V,
!>        V_PQ − κ c_P c_Q, for a finite-range interaction: 3D the whole finite G = 0 term,
!>        κ = ṽ(G = 0)/Ω, as the k-point code leaves it out of V(q = 0); 2D the constant part
!>        κ = v₀(Δz = 0)/A of the G_∥ = 0 term v₀(Δz)/A (the Δz-dependent rest stays in V); 1D and
!>        molecules nothing.
! **************************************************************************************************
MODULE ri_rs_gamma_exchange
   USE auto_ri_types,                        ONLY: auto_ri_contract_ri_matrix,&
                                                   auto_ri_type
   USE cell_types,                           ONLY: cell_type
   USE cp_dbcsr_api,                         ONLY: dbcsr_add,&
                                                   dbcsr_create,&
                                                   dbcsr_distribution_type,&
                                                   dbcsr_multiply,&
                                                   dbcsr_p_type,&
                                                   dbcsr_release,&
                                                   dbcsr_type,&
                                                   dbcsr_type_no_symmetry
   USE cp_dbcsr_operations,                  ONLY: copy_fm_to_dbcsr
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
   USE kpoint_coulomb_2c,                    ONLY: add_ewald_reciprocal
   USE mathconstants,                        ONLY: fourpi,&
                                                   pi,&
                                                   twopi
   USE mathlib,                              ONLY: det_3x3,&
                                                   erfc_cutoff,&
                                                   inv_3x3,&
                                                   vector_product
   USE message_passing,                      ONLY: mp_para_env_type
   USE mp2_ri_2c,                            ONLY: RI_2c_integral_mat
   USE parallel_gemm_api,                    ONLY: fm_contract_ABA
   USE physcon,                              ONLY: angstrom
   USE qs_environment_types,                 ONLY: get_qs_env,&
                                                   qs_environment_type
   USE ri_rs_gamma_dbcsr_matrices,           ONLY: contract_grid_block_batches,&
                                                   create_square_dbcsr_distribution,&
                                                   release_dbcsr_distribution_and_matrices
   USE ri_rs_kp_metric_and_coulomb_matrices, ONLY: charges_of_ri_functions
   USE ri_rs_types,                          ONLY: grid_panel_cache_type,&
                                                   ri_rs_env
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_gamma_exchange'

   PUBLIC :: exchange_interaction_in_ri_basis, exchange_matrix_gamma, add_madelung_exchange_term, &
             create_ao_matrix_in_phi_layout, madelung_constant_3d

   ! Range of the erfc(ω r)/r lattice sums (short-range interaction, real-space Ewald part):
   ! images with erfc(ω r)/r below this value are left out
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_erfc_range = 1.0E-12_dp
   ! Ewald splitting η = ewald_eta_factor √π/Ω^(1/3) of the 3D Coulomb interaction; the
   ! exchange does not depend on it (Ewald sum without G = 0), 2 shortens the real-space sum
   REAL(KIND=dp), PARAMETER, PRIVATE :: ewald_eta_factor = 2.0_dp

CONTAINS

! **************************************************************************************************
!> \brief Interaction of the RI-RS exchange in the RI basis, Ṽ = M⁺ V M⁺, in the column layout
!>        of Z_lP, and the factor m = (a + b) ξ − κ of the G = 0 term m S P S. V_PQ of the
!>        interaction of HF%INTERACTION_POTENTIAL, v(r) = a/r + b erf(ω r)/r or θ(R_c − r)/r:
!>
!>          truncated, any cell:     V = Σ_T (P|θ(R_c − r)/r|Q T)
!>          molecule:                V = (a + b) (P|1/r|Q) − b (P|erfc(ω r)/r|Q)
!>          periodic, a + b = 0:     V = a Σ_T (P|erfc(ω r)/r|Q T)
!>          3D, a + b ≠ 0:           V = a V^C + b V^erf(ω),
!>            V^C_PQ      = Σ_T (P|erfc(η r)/r|Q T) + V^erf(η)_PQ            (Ewald, η arbitrary)
!>            V^erf(ω)_PQ = (4π/Ω) Σ_{G≠0} e^{−G²/4ω²}/G² ρ_P(G) ρ_Q(G)* − π/(Ω ω²) c_P c_Q
!>
!>        with ρ_P(G) = ∫ φ_P(r) e^{−iG·r} dr and c_P = ρ_P(0): both are free of the singular G = 0
!>        term (a + b) 4π/(Ω G²), which enters through ξ (madelung_constant_3d). The finite G = 0
!>        term κ c_P c_Q of these V is then taken out, V_PQ ← V_PQ − κ c_P c_Q, and enters through
!>        m = (a + b) ξ − κ:
!>
!>          3D, θ(R_c − r)/r:        κ = 2π R_c²/Ω
!>          3D, otherwise:           κ = −b π/(Ω ω²)        (a + b = 0: κ = a π/(Ω ω²))
!>          2D, θ(R_c − r)/r:        κ = 2π R_c/A           (A the cell area)
!>          2D, a erfc(ω r)/r:       κ = 2√π a/(A ω)
!>
!>        1D and 2D cells with a + b ≠ 0 abort (no treatment of the 1/q² term yet). With AUTO_RI,
!>        V is computed for the reference functions φ_P and contracted, V_pq = Σ_PQ U_Pp V_PQ U_Qq;
!>        the Coulomb interaction of a molecule is the V_pq of the AUTO_RI basis (auto_ri%V_pq).
!> \param qs_env cell, atoms and the RI_AUX basis
!> \param metric_inverse M⁺, the regularized inverse of the RI metric
!> \param potential interaction (HF%INTERACTION_POTENTIAL, or the Coulomb operator of E^EXX)
!> \param auto_ri optimized RI basis and its Coulomb matrix, if enabled
!> \param mat_Z_lP Z_lP, its column blocks and process grid define the layout of Ṽ
!> \param matrix_V_aux Ṽ = M⁺ V M⁺, created here (unfiltered)
!> \param madelung_scale m = (a + b) ξ − κ, minus the G = 0 matrix element of the interaction
!>        that is not in V: 3D the whole G = 0 term, 2D the constant κ = v₀(0)/A of the G_∥ = 0
!>        term v₀(Δz)/A, zero for 1D cells and molecules
!> \param unit_nr output unit (> 0 on the writing rank)
! **************************************************************************************************
   SUBROUTINE exchange_interaction_in_ri_basis(qs_env, metric_inverse, potential, auto_ri, &
                                               mat_Z_lP, matrix_V_aux, madelung_scale, unit_nr)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: metric_inverse
      TYPE(coulomb_operator_type), INTENT(IN)            :: potential
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri
      TYPE(dbcsr_type), INTENT(IN)                       :: mat_Z_lP
      TYPE(dbcsr_type), INTENT(OUT)                      :: matrix_V_aux
      REAL(KIND=dp), INTENT(OUT)                         :: madelung_scale
      INTEGER, INTENT(IN)                                :: unit_nr

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_interaction_in_ri_basis'

      INTEGER                                            :: handle, n_periodic
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: blk_aux, dist_row_aux
      LOGICAL                                            :: contract, use_V_pq
      REAL(KIND=dp)                                      :: eta, kappa, scale_coulomb, &
                                                            scale_long_range, volume, xi
      TYPE(cell_type), POINTER                           :: cell
      TYPE(coulomb_operator_type)                        :: coulomb
      TYPE(cp_fm_struct_type), POINTER                   :: struct_V
      TYPE(cp_fm_type)                                   :: fm_V_opt
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_V
      TYPE(dbcsr_distribution_type)                      :: dist_aux_aux

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, cell=cell)
      n_periodic = COUNT(cell%perd /= 0)
      madelung_scale = 0.0_dp
      ! Ω; κ c_P c_Q the finite G = 0 term of V (2D: its constant part), taken out below
      volume = ABS(det_3x3(cell%hmat))
      kappa = 0.0_dp

      ! v(r) = a/r + b erf(ω r)/r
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

      ! V of the functions of the RI_AUX basis: the RI functions φ_P, or with AUTO_RI the
      ! reference functions, contracted to the AUTO_RI functions below; a molecule with the
      ! Coulomb interaction and AUTO_RI takes the V_pq of the AUTO_RI basis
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
         ! V_pq = (p|1/r|q) of the AUTO_RI basis of a molecule
         ALLOCATE (fm_V(1, 1))
         CALL cp_fm_create(fm_V(1, 1), metric_inverse%matrix_struct)
         CALL cp_fm_to_fm(auto_ri%V_pq, fm_V(1, 1))
      ELSE IF (potential%potential_type == do_potential_truncated) THEN
         ! V_PQ = Σ_T (P|θ(R_c − r)/r|Q T)
         CALL add_two_centre_matrix(qs_env, struct_V, potential, 1.0_dp, fm_V)
         IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T71,F10.3)') &
            'RI-RS exchange: truncated Coulomb operator, R_c (Å)', potential%cutoff_radius*angstrom
         ! κ = (1/Ω) ∫ θ(R_c − r)/r d³r = 2π R_c²/Ω; 2D: (1/A) ∫ θ(R_c − ρ)/ρ d²ρ = 2π R_c/A
         IF (n_periodic == 3) kappa = twopi*potential%cutoff_radius**2/volume
         IF (n_periodic == 2) kappa = twopi*potential%cutoff_radius/periodic_area_2d(cell)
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
      ELSE IF (ABS(scale_coulomb + scale_long_range) <= eps_long_range_weight) THEN
         ! V_PQ = a Σ_T (P|erfc(ω r)/r|Q T)
         CALL add_two_centre_matrix(qs_env, struct_V, erfc_operator(potential%omega), &
                                    scale_coulomb, fm_V)
         ! κ = (a/Ω) ∫ erfc(ω r)/r d³r = a π/(Ω ω²); 2D: (a/A) ∫ erfc(ω ρ)/ρ d²ρ = 2√π a/(A ω)
         IF (n_periodic == 3) kappa = scale_coulomb*pi/(volume*potential%omega**2)
         IF (n_periodic == 2) THEN
            kappa = scale_coulomb*2.0_dp*SQRT(pi)/(periodic_area_2d(cell)*potential%omega)
         END IF
      ELSE IF (n_periodic == 3) THEN
         ! V = a V^C + b V^erf(ω): V^C as Ewald sum with η, both without the G = 0 term
         IF (scale_coulomb /= 0.0_dp) THEN
            eta = ewald_eta_factor*SQRT(pi)/ABS(det_3x3(cell%hmat))**(1.0_dp/3.0_dp)
            CALL add_two_centre_matrix(qs_env, struct_V, erfc_operator(eta), &
                                       scale_coulomb, fm_V)
            CALL add_reciprocal_ewald_term(qs_env, struct_V, eta, scale_coulomb, fm_V)
            IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T71,F10.4)') &
               'RI-RS exchange: Ewald splitting η (bohr⁻¹)', eta
         END IF
         IF (scale_long_range /= 0.0_dp) THEN
            CALL add_reciprocal_ewald_term(qs_env, struct_V, potential%omega, &
                                           scale_long_range, fm_V)
            ! b V^erf(ω) holds κ c_P c_Q with κ = −b π/(Ω ω²) (V^C is free of it for any η)
            kappa = -scale_long_range*pi/(volume*potential%omega**2)
         END IF
         ! Madelung potential ξ < 0 of a unit point charge in its images and the background
         xi = -madelung_constant_3d(cell%hmat)
         madelung_scale = (scale_coulomb + scale_long_range)*xi
         IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T66,ES15.6)') &
            'RI-RS exchange: Madelung constant of the cell (Hartree)', xi
      ELSE
         CALL cp_abort(__LOCATION__, "RI-RS exchange without k-points in a 1D or 2D periodic "// &
                       "cell: POTENTIAL_TYPE COULOMB and MIX_CL with SCALE_COULOMB + "// &
                       "SCALE_LONGRANGE /= 0 are not available; use POTENTIAL_TYPE TRUNCATED "// &
                       "or SHORTRANGE")
      END IF

      ! G = 0 term through the overlap: V_PQ ← V_PQ − κ c_P c_Q (functions of the RI_AUX basis,
      ! before the AUTO_RI contraction), m = (a + b) ξ − κ
      IF (kappa /= 0.0_dp) THEN
         CALL subtract_charge_outer_product(qs_env, kappa, fm_V(1, 1))
         madelung_scale = madelung_scale - kappa
         IF (unit_nr > 0) WRITE (unit_nr, '(T2,A,T66,ES15.6)') &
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

      ! Ṽ = M⁺ V M⁺, copied to the column layout of Z_lP
      CALL fm_contract_ABA(metric_inverse, fm_V(1, 1))
      CALL create_square_dbcsr_distribution(mat_Z_lP, 'COL', dist_aux_aux, blk_aux, dist_row_aux)
      CALL dbcsr_create(matrix_V_aux, "V_aux", dist_aux_aux, dbcsr_type_no_symmetry, blk_aux, blk_aux)
      CALL copy_fm_to_dbcsr(fm_V(1, 1), matrix_V_aux, keep_sparsity=.FALSE.)
      CALL cp_fm_release(fm_V)
      CALL release_dbcsr_distribution_and_matrices(dist=dist_aux_aux, mapped_dist=dist_row_aux)

      CALL timestop(handle)

   END SUBROUTINE exchange_interaction_in_ri_basis

! **************************************************************************************************
!> \brief V_PQ ← V_PQ − κ c_P c_Q with the charges c_P = ∫ φ_P(r) dr of the functions of the
!>        RI_AUX basis (with AUTO_RI the reference functions)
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
!> \brief V += f (P|v|Q), lattice-summed in a periodic cell; V is created (with f (P|v|Q)) if it
!>        is not allocated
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
!> \brief V += f V^erf(ω) of a 3D cell, the reciprocal Ewald sum without G = 0,
!>          V^erf(ω)_PQ = (4π/Ω) Σ_{G≠0} e^{−G²/4ω²}/G² ρ_P(G) ρ_Q(G)* − π/(Ω ω²) c_P c_Q ;
!>        V is created (with f V^erf(ω)) if it is not allocated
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
!> \brief Exchange matrices of the density matrices P_i (spins) on the RI-RS grid,
!>          K_i = f ϕᵀ [(ϕ P_i ϕᵀ) ∘ (Z Ṽ Zᵀ)] ϕ,
!>        one pass over the grid panels for all P_i (contract_grid_block_batches): the panels of
!>        Z Ṽ Zᵀ are shared by the spins.
!> \param ri_rs grid, ϕ_µ(r_l) and Z_lP
!> \param matrix_P P_i, AO x AO in the layout of create_ao_matrix_in_phi_layout (one or two)
!> \param matrix_V_aux Ṽ in the column layout of Z_lP
!> \param matrix_K K_i in the layout of create_ao_matrix_in_phi_layout, overwritten
!> \param factor f (sign, spin factor and fraction of exact exchange)
!> \param eps_filter filter threshold of the DBCSR multiplications
!> \param para_env ranks of the matrices
!> \param pan_first first grid row block of every panel (choose_grid_block_batches)
!> \param pan_last last grid row block of every panel
!> \param panel_cache panels Z_p Ṽ Zᵀ kept between the calls of one geometry (optional, the
!>        caller releases it when Z_lP, Ṽ or the panels change)
! **************************************************************************************************
   SUBROUTINE exchange_matrix_gamma(ri_rs, matrix_P, matrix_V_aux, matrix_K, factor, eps_filter, &
                                    para_env, pan_first, pan_last, panel_cache)
      TYPE(ri_rs_env), INTENT(INOUT)                     :: ri_rs
      TYPE(dbcsr_type), DIMENSION(:), INTENT(INOUT)      :: matrix_P
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_V_aux
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: matrix_K
      REAL(KIND=dp), INTENT(IN)                          :: factor, eps_filter
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, DIMENSION(:), INTENT(IN)                  :: pan_first, pan_last
      TYPE(grid_panel_cache_type), INTENT(INOUT), &
         OPTIONAL                                        :: panel_cache

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_matrix_gamma'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! K_i = f Σ_p ϕ_pᵀ [(ϕ_p P_i ϕᵀ) ∘ (Z_p Ṽ Zᵀ)] ϕ over the grid panels p
      CALL contract_grid_block_batches(L_A=ri_rs%mat_phi_mu_l, M_A=matrix_P, &
                                       L_B=ri_rs%mat_Z_lP, M_B=matrix_V_aux, &
                                       L_out=ri_rs%mat_phi_mu_l, mat_out=matrix_K, &
                                       scale=factor, eps=eps_filter, para_env=para_env, &
                                       pan_first=pan_first, pan_last=pan_last, &
                                       lb_eq_la=.FALSE., lout_eq_la=.TRUE., zero_out=.TRUE., &
                                       cache=panel_cache)

      CALL timestop(handle)

   END SUBROUTINE exchange_matrix_gamma

! **************************************************************************************************
!> \brief G = 0 term of the exchange matrix, K += f S P S, for AO matrices without symmetry
!>        in one layout (f = α s m, m = (a + b) ξ − κ of exchange_interaction_in_ri_basis)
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
!> \brief Creates an empty AO x AO matrix without symmetry in the layout of the operands of
!>        exchange_matrix_gamma: AO blocks and process grid of the columns of ϕ_µ(r_l)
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
!> \brief Minus the Madelung potential, −ξ > 0, of a 3D lattice in the Ewald convention of
!>        V(q = 0) (no G = 0 term),
!>
!>          v_E(x) = Σ_L erfc(ω|x+L|)/|x+L| + (4π/Ω) Σ_{G≠0} e^{−G²/4ω²} cos(G·x)/G² − π/(Ωω²)
!>          −ξ     = lim_{x→0} [1/|x| − v_E(x)]
!>                 = 2ω/√π − Σ_{L≠0} erfc(ω|L|)/|L| − (4π/Ω) Σ_{G≠0} e^{−G²/4ω²}/G² + π/(Ωω²),
!>
!>        independent of ω (here ω = √π/Ω^{1/3}); −ξ = 2.837297/L for a simple cubic cell. The
!>        potential at a unit point charge from its images and the neutralising background is ξ.
!> \param hmat cell matrix, columns are the lattice vectors (bohr)
!> \return −ξ (1/bohr = Hartree for unit charges)
! **************************************************************************************************
   FUNCTION madelung_constant_3d(hmat) RESULT(minus_xi)
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: hmat
      REAL(KIND=dp)                                      :: minus_xi

      REAL(KIND=dp), PARAMETER                           :: arg_max = 8.0_dp

      INTEGER                                            :: i1, i2, i3
      INTEGER, DIMENSION(3)                              :: n_g, n_l
      REAL(KIND=dp)                                      :: g2, g_cut, l_cut, omega, r, sum_g, &
                                                            sum_l, volume
      REAL(KIND=dp), DIMENSION(3)                        :: g_vec, l_vec
      REAL(KIND=dp), DIMENSION(3, 3)                     :: b_mat, h_inv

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
      DO i1 = -n_l(1), n_l(1)
         DO i2 = -n_l(2), n_l(2)
            DO i3 = -n_l(3), n_l(3)
               IF (i1 == 0 .AND. i2 == 0 .AND. i3 == 0) CYCLE
               l_vec = i1*hmat(:, 1) + i2*hmat(:, 2) + i3*hmat(:, 3)
               r = NORM2(l_vec)
               IF (r > l_cut) CYCLE
               sum_l = sum_l + ERFC(omega*r)/r
            END DO
         END DO
      END DO

      sum_g = 0.0_dp
      DO i1 = -n_g(1), n_g(1)
         DO i2 = -n_g(2), n_g(2)
            DO i3 = -n_g(3), n_g(3)
               IF (i1 == 0 .AND. i2 == 0 .AND. i3 == 0) CYCLE
               g_vec = i1*b_mat(:, 1) + i2*b_mat(:, 2) + i3*b_mat(:, 3)
               g2 = SUM(g_vec**2)
               IF (g2 > g_cut**2) CYCLE
               sum_g = sum_g + EXP(-g2/(4.0_dp*omega**2))/g2
            END DO
         END DO
      END DO

      minus_xi = 2.0_dp*omega/SQRT(pi) - sum_l - fourpi/volume*sum_g + pi/(volume*omega**2)

   END FUNCTION madelung_constant_3d

END MODULE ri_rs_gamma_exchange
