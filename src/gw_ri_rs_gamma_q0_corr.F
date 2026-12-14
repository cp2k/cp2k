!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Γ-point (q → 0) head-and-wing correction of W for the Γ-only large-cell GW codes, RI-RS
!>        and tensor-based (1D wires, 2D slabs and 3D bulk cells), following
!>        J. Wilhelm, *Periodic real-space RI for full-k GW band structures*. The charge channel is
!>        split off the auxiliary basis and the dielectric head and wings are integrated over the
!>        Wigner-Seitz cell of the supercell Brillouin zone:
!>
!>          c_P   = ∫ dr φ_P0(r)                                     auxiliary charge
!>          Π_PQ  = δ_PQ − c_P c_Q / Σ_S |c_S|²                      neutral projector
!>          V_b   = Π V(0) Π                                          neutral body
!>          M⁺    = Σ_i u_i u_iᵀ λ_i/(λ_i² + μ²),   μ = ε Tr(M)/n     smooth inverse of the RI metric
!>          M⁺_c  = the same with ε_c = max(ε, 1.0E-4) (compute_Minv_Gamma)
!>
!>        V(0) is the Ewald sum without its G = 0 term, (u_i, m_i) the eigenpairs of the RI metric,
!>        ε = REGULARIZATION_RI; M⁺_c is used by the correction. 2D: charge mode φ_0 = 1/√A,
!>        v(q) = 2π/q; ΔW is added to the folded W, M⁺ W M⁺.
!>        3D: φ_0 = 1/√Ω, v(q) = 4π/q², Π = 1; the sphere-tail term is added to W, head and wings to
!>        Σ^c in the orbital basis. 1D (wire of repeat L along one Cartesian axis): Π as in 2D,
!>        v(q) = E_1(q²/4β) = −2 ln(qL) + C_eff + O(q²) with the profile p of the electron-hole
!>        density and C_eff = pᵀ L W_0(Γ) p; ΔW is a sum of five kernels K_i(R, iω) (∫dq minus
!>        the g ≠ 0 sum) times c, π̂ = L W_0 p − C_eff c and the wings T, added to the folded W.
!>        Atomic units; P, Q: RI_AUX functions; i (a): occupied (empty) states; α, β: x, y, z;
!>        ℓ, ℓ': RI-RS grid points r_ℓ. A caller without the RI-RS grid (tensor route) passes the
!>        grid quantities through optional arguments as 3-center RI integrals (P|ia)_m, (P|ρ_eh)_m.
!>        All per-frequency quantities live on the frequency set of gamma_corr_init: the minimax
!>        ω_k with outputs at the τ points (G0W0, evGW0), or the single ω = 0 (static COHSEX).
!>        Kernel tables and cell geometry: gw_ri_rs_Gamma_q0_corr_kernels.
!> \author Ritaj Tyagi
! **************************************************************************************************
MODULE gw_ri_rs_Gamma_q0_corr
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE commutator_rpnl,                 ONLY: build_com_mom_nl
   USE constants_operator,              ONLY: operator_verfc
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_copy, dbcsr_create, dbcsr_desymmetrize, dbcsr_iterator_blocks_left, &
        dbcsr_iterator_next_block, dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, &
        dbcsr_multiply, dbcsr_p_type, dbcsr_release, dbcsr_scale, dbcsr_set, dbcsr_type, &
        dbcsr_type_antisymmetric, dbcsr_type_no_symmetry
   USE cp_dbcsr_contrib,                ONLY: dbcsr_reserve_all_blocks,&
                                              dbcsr_scale_by_vector
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              cp_dbcsr_sm_fm_multiply,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_scale_and_add
   USE cp_fm_diag,                      ONLY: cp_fm_syevd
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_maxabsval,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_to_fm,&
                                              cp_fm_to_fm_submat,&
                                              cp_fm_type
   USE gw_gamma_q0_corr_types,          ONLY: gamma_corr_type
   USE gw_ri_rs_Gamma_q0_corr_kernels,  ONLY: gamma_corr_active_dirs,&
                                              gamma_corr_cell_geometry,&
                                              gamma_corr_image_stencil,&
                                              gamma_corr_madelung_3d,&
                                              gamma_corr_n_tab_rem,&
                                              gamma_corr_n_tab_slab,&
                                              gamma_corr_slab_axes,&
                                              gamma_corr_z_moments
   USE gw_utils_dbcsr,                  ONLY: dbcsr_weighted_sum_to_fm
   USE input_constants,                 ONLY: ri_rs_Gamma_static_cohsex,&
                                              tensor_Gamma_static_cohsex
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE kpoint_coulomb_2c,               ONLY: add_ewald_reciprocal,&
                                              build_2c_coulomb_matrix_kp
   USE kpoint_types,                    ONLY: kpoint_create,&
                                              kpoint_release,&
                                              kpoint_type
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: fourpi,&
                                              pi,&
                                              twopi
   USE message_passing,                 ONLY: mp_comm_type
   USE mp2_ri_2c,                       ONLY: RI_2c_integral_mat
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: evolt
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type,&
                                              stabilize_exp
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_moments,                      ONLY: build_berry_moment_matrix
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_operators_ao,                 ONLY: build_lin_mom_matrix
   USE ri_rs_api,                       ONLY: charges_of_ri_functions
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_Gamma_q0_corr'

   ! Relative eigenvalue cut for V_b^(±1/2), V_b = Π V(0) Π: removes the charge null direction
   ! and the linear dependence of the RI basis.
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_null_V_b = 1.0E-10_dp

   PUBLIC :: gamma_corr_init, &
             gamma_corr_commutator_matrices, &
             gamma_corr_build_coulomb_maps, &
             gamma_corr_response, &
             gamma_corr_add_folded_to_W, &
             gamma_corr_sigma_shifts, &
             gamma_corr_tail_operator, &
             gamma_corr_transition_dipoles, &
             gamma_corr_mo_exponentials, &
             gamma_corr_vir_dipole_product, &
             gamma_corr_eh_weights, &
             gamma_corr_minv_c_rep, &
             gamma_corr_add_mo_diag_to_ao

CONTAINS

! **************************************************************************************************
!> \brief Sphere-tail operator of the 3D Γ-point correction in the RI basis,
!>
!>          K_PQ = V^tr_PQ − V^E_PQ − ξ c_P c_Q ,
!>
!>        V^tr = (P|θ(R_c − r)/r|Q) the truncated Coulomb operator of Σ^x, V^E = gc%fm_V_zero, ξ the
!>        Madelung constant and c_P = ∫φ_P the auxiliary charges.
!> \param qs_env QS environment, for the cell and the RI 2c integrals
!> \param bs_env band-structure environment; needs gc%fm_V_zero and the charges
!> \param fm_K K_PQ, created here in the RI x RI structure
! **************************************************************************************************
   SUBROUTINE gamma_corr_tail_operator(qs_env, bs_env, fm_K)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_K

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_tail_operator'

      INTEGER                                            :: handle, i_col, i_row, ncol_local, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: t_start, xi_madelung
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: c
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_Vtr
      TYPE(gamma_corr_type), POINTER                     :: gc

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      gc => bs_env%gamma_corr
      CPASSERT(gc%bulk)
      CPASSERT(gc%V_zero_cached)
      CPASSERT(.NOT. bs_env%auto_ri%enabled)

      CALL get_qs_env(qs_env, cell=cell)
      xi_madelung = gamma_corr_madelung_3d(cell%hmat)

      ! V^tr_PQ = (P|v_tr|Q) at the Γ-point, the raw integrals (no M⁻¹) of the Σ^x operator
      CALL RI_2c_integral_mat(qs_env, fm_Vtr, bs_env%fm_struct_RI_RI, bs_env%n_RI, &
                              bs_env%trunc_coulomb)

      ! K = V^tr − V^E − ξ c cᵀ with the unnormalized charges c = |c| ĉ
      CALL cp_fm_create(fm_K, bs_env%fm_struct_RI_RI)
      ALLOCATE (c(bs_env%n_RI))
      c(:) = gc%charge_norm*gc%charge
      CALL cp_fm_get_info(fm_K, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         DO i_row = 1, nrow_local
            fm_K%local_data(i_row, i_col) = fm_Vtr(1, 1)%local_data(i_row, i_col) - &
                                            gc%fm_V_zero%local_data(i_row, i_col) - &
                                            xi_madelung*c(row_indices(i_row))*c(col_indices(i_col))
         END DO
      END DO
      CALL cp_fm_release(fm_Vtr)
      DEALLOCATE (c)
      gc%wall_time = gc%wall_time + m_walltime() - t_start

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_tail_operator

! **************************************************************************************************
!> \brief Coulomb side of the correction: V(0) (gamma_corr_coulomb_at_zero), the charges
!>        ĉ_P = c_P/|c|, the neutral body V_b = Π V(0) Π and the two maps
!>
!>          F_density = M⁺_c Π V_b^(1/2) ,    G_extern = V(0) Π V_b^(−1/2) ,
!>
!>        with Π_PQ = δ_PQ − ĉ_P ĉ_Q (slab, wire) or Π = 1 (bulk) and V_b^(±1/2) restricted to the
!>        eigenvalues λ > eps_null_V_b λ_max.
!> \param qs_env QS environment, for the 2c Coulomb integrals and the RI_AUX basis
!> \param bs_env band-structure environment; fills bs_env%gamma_corr (charge, maps)
! **************************************************************************************************
   SUBROUTINE gamma_corr_build_coulomb_maps(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_build_coulomb_maps'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: charge_cplx
      INTEGER                                            :: col, handle, i_col, i_row, n_RI, &
                                                            ncol_local, nrow_local, row
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: cut, norm_c, t_start
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvalues, scaling
      TYPE(cp_fm_type)                                   :: fm_inv_sqrt, fm_Pi, fm_sqrt, fm_Vb, &
                                                            fm_vec, fm_work
      TYPE(gamma_corr_type), POINTER                     :: gc

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      gc => bs_env%gamma_corr
      n_RI = bs_env%n_RI

      ! gc%measure and gc%b_recip are set by gamma_corr_init
      CPASSERT(gc%enabled)

      ! 1. V_PQ(0), Ewald sum without G = 0, distributed in gc%fm_V_zero.
      CALL gamma_corr_coulomb_at_zero(qs_env, bs_env)

      ! 2. ĉ_P = c_P/|c|, c_P = ∫ dr φ_P(r), replicated.
      ALLOCATE (gc%charge(n_RI))
      ! charges_of_ri_functions returns c_P as complex numbers; they are real.
      ALLOCATE (charge_cplx(SIZE(gc%charge)))
      CALL charges_of_ri_functions(qs_env, charge_cplx)
      gc%charge(:) = REAL(charge_cplx, dp)
      DEALLOCATE (charge_cplx)
      norm_c = NORM2(gc%charge)
      IF (norm_c <= 0.0_dp) THEN
         CPABORT('Gamma-point correction: the RI_AUX basis carries no charge at all')
      END IF
      gc%charge(:) = gc%charge/norm_c
      gc%charge_norm = norm_c

      ! Π_PQ = δ_PQ − ĉ_P ĉ_Q (slab, wire), Π_PQ = δ_PQ (bulk), on the local block.
      CALL cp_fm_create(fm_Pi, bs_env%fm_struct_RI_RI)
      CALL cp_fm_get_info(fm_Pi, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         col = col_indices(i_col)
         DO i_row = 1, nrow_local
            row = row_indices(i_row)
            fm_Pi%local_data(i_row, i_col) = 0.0_dp
            IF (gc%slab .OR. gc%wire) fm_Pi%local_data(i_row, i_col) = -gc%charge(row)*gc%charge(col)
            IF (row == col) fm_Pi%local_data(i_row, i_col) = fm_Pi%local_data(i_row, i_col) + 1.0_dp
         END DO
      END DO

      ! 3. V_b = Π V(0) Π
      CALL cp_fm_create(fm_work, bs_env%fm_struct_RI_RI)
      CALL cp_fm_create(fm_Vb, bs_env%fm_struct_RI_RI)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, gc%fm_V_zero, fm_Pi, 0.0_dp, fm_work)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_Pi, fm_work, 0.0_dp, fm_Vb)

      ! V_b = U diag(λ) Uᵀ; eigenvalues λ ≤ cut = eps_null_V_b λ_max are dropped.
      CALL cp_fm_create(fm_vec, bs_env%fm_struct_RI_RI)
      ALLOCATE (eigenvalues(n_RI), scaling(n_RI))
      CALL cp_fm_syevd(fm_Vb, fm_vec, eigenvalues)
      cut = MAX(eps_null_V_b*MAXVAL(eigenvalues), 0.0_dp)
      ! V_b^(1/2) = (U diag(λ^(1/2))) Uᵀ
      CALL cp_fm_create(fm_sqrt, bs_env%fm_struct_RI_RI)
      scaling(:) = 0.0_dp
      WHERE (eigenvalues > cut) scaling = SQRT(eigenvalues)
      CALL cp_fm_to_fm(fm_vec, fm_work)
      CALL cp_fm_column_scale(fm_work, scaling)
      CALL parallel_gemm('N', 'T', n_RI, n_RI, n_RI, 1.0_dp, fm_work, fm_vec, 0.0_dp, fm_sqrt)
      ! V_b^(-1/2) = (U diag(λ^(-1/2))) Uᵀ on the same retained subspace
      CALL cp_fm_create(fm_inv_sqrt, bs_env%fm_struct_RI_RI)
      scaling(:) = 0.0_dp
      WHERE (eigenvalues > cut) scaling = 1.0_dp/SQRT(eigenvalues)
      CALL cp_fm_to_fm(fm_vec, fm_work)
      CALL cp_fm_column_scale(fm_work, scaling)
      CALL parallel_gemm('N', 'T', n_RI, n_RI, n_RI, 1.0_dp, fm_work, fm_vec, 0.0_dp, fm_inv_sqrt)
      CALL cp_fm_release(fm_vec)
      CALL cp_fm_release(fm_Vb)
      DEALLOCATE (eigenvalues, scaling)

      ! 4. F_density = M⁺_c Π V_b^(1/2), with the correction's inverse metric M⁺_c.
      CALL cp_fm_create(gc%fm_F_density, bs_env%fm_struct_RI_RI)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_Pi, fm_sqrt, 0.0_dp, fm_work)
      ! F_density = M⁺_c (Π V_b^(1/2))
      CALL gamma_corr_minv_c_fm(bs_env, fm_work, gc%fm_F_density)
      ! G_extern = V(0) Π V_b^(−1/2), the full V(0) on the left, no metric inverse.
      CALL cp_fm_create(gc%fm_G_extern, bs_env%fm_struct_RI_RI)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_Pi, fm_inv_sqrt, 0.0_dp, fm_work)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, gc%fm_V_zero, fm_work, &
                         0.0_dp, gc%fm_G_extern)

      CALL cp_fm_release(fm_Pi)
      CALL cp_fm_release(fm_work)
      CALL cp_fm_release(fm_sqrt)
      CALL cp_fm_release(fm_inv_sqrt)

      gc%wall_time = gc%wall_time + m_walltime() - t_start
      CALL timestop(handle)

   END SUBROUTINE gamma_corr_build_coulomb_maps

! **************************************************************************************************
!> \brief V_PQ(q = 0) of the RI basis, the Ewald sum with the singular G = 0 term omitted.
!>        For a wire of repeat L, the reciprocal sum keeps the finite part after subtracting
!>        -2 log(2 |sin(qL/2)|)/L times the RI charge product.
!>        2D slab:
!>
!>          V_PQ(0) = Σ_{L∈box} (P0|erfc(ω_s r)/r|QL)
!>                  + Re Σ_p [F_p ρ_P(p) ρ_Q(p)* + Σ_i w_i(p) R_PQ(p, k_i)] ,
!>
!>        p the in-plane reciprocal vectors, F_p = 2π erfc(p/2ω_s)/(A p), F_0 = −2√π/(A ω_s),
!>        Σ_i the Gauss-Legendre quadrature of the k_z integral, ρ_P(k) = ∫ dr φ_P(r) e^(−ik·r).
!>        3D bulk:
!>
!>          V_PQ(0) = Σ_{L∈box} (P0|erfc(ωr)/r|QL)
!>                  + (4π/Ω) Σ_{G≠0} exp(−G²/4ω²)/G² ρ_P(G) ρ_Q(G)* − π/(Ωω²) c_P c_Q .
!> \param qs_env QS environment, for cell, particles and the RI_AUX basis
!> \param bs_env band-structure environment (SIZE_LATTICE_SUM); V(0) is stored in gc%fm_V_zero
! **************************************************************************************************
   SUBROUTINE gamma_corr_coulomb_at_zero(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_coulomb_at_zero'
      REAL(KIND=dp), PARAMETER                           :: eps_imag_V0 = 1.0E-10_dp, &
                                                            omega_height = 5.0_dp, &
                                                            omega_rc_3d = 8.0_dp

      INTEGER                                            :: handle, ikind, ipgf, iset, n_images, &
                                                            ndim, re_im, size_box
      REAL(KIND=dp)                                      :: alpha_min, ewald_omega, height_min, &
                                                            max_imag, max_real, mu_min, omega_eff, &
                                                            r_c
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_type)                                   :: fm_work
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mat_V
      TYPE(gamma_corr_type), POINTER                     :: gc
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(kpoint_type), POINTER                         :: kpoints_zero
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env=qs_env, particle_set=particle_set, cell=cell, &
                      qs_kind_set=qs_kind_set, atomic_kind_set=atomic_kind_set)

      ! Private one-point k-point set at q = 0, leaving kpoints_chi_eps_W untouched.
      NULLIFY (kpoints_zero)
      CALL kpoint_create(kpoints_zero)
      ALLOCATE (kpoints_zero%xkp(3, 1))
      kpoints_zero%xkp(:, 1) = 0.0_dp
      kpoints_zero%nkp = 1
      kpoints_zero%kp_scheme = "GENERAL"
      ! The box of the lattice sum comes from nkp_grid, so keep the production mesh here.
      kpoints_zero%nkp_grid = bs_env%nkp_grid_chi_eps_W_orig

      ! mat_V(1, 1) = Re V(0), mat_V(1, 2) = Im V(0), all blocks reserved and zeroed.
      NULLIFY (mat_V)
      ALLOCATE (mat_V(1:1, 2))
      DO re_im = 1, 2
         NULLIFY (mat_V(1, re_im)%matrix)
         ALLOCATE (mat_V(1, re_im)%matrix)
         CALL dbcsr_create(mat_V(1, re_im)%matrix, template=bs_env%mat_RI_RI%matrix)
         CALL dbcsr_reserve_all_blocks(mat_V(1, re_im)%matrix)
         CALL dbcsr_set(mat_V(1, re_im)%matrix, 0.0_dp)
      END DO

      gc => bs_env%gamma_corr
      ndim = COUNT(cell%perd /= 0)
      IF (ndim < 3) THEN
         ! Use the chain repeat or the shortest slab height to scale the Ewald parameter.
         IF (ndim == 1) THEN
            height_min = NORM2(cell%hmat(:, FINDLOC(cell%perd, 1, DIM=1)))
         ELSE
            height_min = twopi/MAXVAL(NORM2(gc%b_recip(:, 1:2), DIM=1))
         END IF
         ewald_omega = omega_height/height_min
         ! Most diffuse pair of RI_AUX primitives: μ_min = α_min/2 (a = b = α_min).
         alpha_min = HUGE(1.0_dp)
         DO ikind = 1, SIZE(qs_kind_set)
            NULLIFY (basis)
            CALL get_qs_kind(qs_kind_set(ikind), basis_set=basis, basis_type="RI_AUX")
            IF (.NOT. ASSOCIATED(basis)) CYCLE
            DO iset = 1, basis%nset
               DO ipgf = 1, basis%npgf(iset)
                  alpha_min = MIN(alpha_min, basis%zet(ipgf, iset))
               END DO
            END DO
         END DO
         mu_min = 0.5_dp*alpha_min
         ! Effective erfc decay rate of that pair, ω_eff² = μ ω_s²/(μ + ω_s²).
         omega_eff = SQRT(mu_min*ewald_omega**2/(mu_min + ewald_omega**2))
         ! Cover the requested erfc tail for diffuse functions and short chain repeats.
         IF (ndim == 1) THEN
            size_box = 1 + CEILING(LOG(1.0_dp + 2.0_dp*CEILING(8.0_dp/(omega_eff*height_min)))/LOG(3.0_dp))
         ELSE IF (omega_eff*height_min >= 4.0_dp) THEN
            size_box = 2
         ELSE
            size_box = 3
         END IF
         kpoints_zero%nkp_grid = [1, 1, 1]
      ELSE
         ! Ewald parameter ω = 8/r_c, r_c = ((N−1)/2) h_min the image-box radius, N = 3^(S−1) images
         ! per direction (S = size_lattice_sum_V), h_min = min_α 2π/|b_α|.
         n_images = 3**(bs_env%size_lattice_sum_V - 1)
         IF (n_images < 3) THEN
            CALL cp_abort(__LOCATION__, '3D Gamma-point correction: '// &
                          'SIZE_LATTICE_SUM must be at least 2')
         END IF
         height_min = twopi/MAXVAL(NORM2(gc%b_recip, DIM=1))
         r_c = 0.5_dp*REAL(n_images - 1, dp)*height_min
         ewald_omega = omega_rc_3d/r_c
         size_box = bs_env%size_lattice_sum_V
      END IF
      CALL build_2c_coulomb_matrix_kp(mat_V, kpoints_zero, basis_type="RI_AUX", cell=cell, &
                                      particle_set=particle_set, qs_kind_set=qs_kind_set, &
                                      atomic_kind_set=atomic_kind_set, size_lattice_sum=size_box, &
                                      operator_type=operator_verfc, ikp_start=1, ikp_end=1, omega=ewald_omega)

      ! Re V(0) is kept in gc%fm_V_zero, which the regular W path reuses.
      CALL cp_fm_create(gc%fm_V_zero, bs_env%fm_struct_RI_RI)
      CALL cp_fm_set_all(gc%fm_V_zero, 0.0_dp)
      CALL copy_dbcsr_to_fm(mat_V(1, 1)%matrix, gc%fm_V_zero)
      CALL add_ewald_reciprocal(gc%fm_V_zero, qs_env, "RI_AUX", ewald_omega)
      gc%V_zero_cached = .TRUE.
      CALL cp_fm_maxabsval(gc%fm_V_zero, max_real)

      ! Im V(0), checked on the distributed matrix.
      CALL cp_fm_create(fm_work, bs_env%fm_struct_RI_RI)
      CALL cp_fm_set_all(fm_work, 0.0_dp)
      CALL copy_dbcsr_to_fm(mat_V(1, 2)%matrix, fm_work)
      CALL cp_fm_maxabsval(fm_work, max_imag)
      CALL cp_fm_release(fm_work)
      CALL dbcsr_deallocate_matrix_set(mat_V)
      DEALLOCATE (kpoints_zero%xkp)
      CALL kpoint_release(kpoints_zero)

      ! Im V(0) = 0 for a centrosymmetric image box.
      IF (max_imag > eps_imag_V0*MAX(1.0_dp, max_real)) THEN
         CPABORT('Gamma-point correction: V(q=0) came back complex')
      END IF

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_coulomb_at_zero

! **************************************************************************************************
!> \brief Decide whether the Γ-point correction runs and set wire, slab or bulk, the 3D sphere-tail
!>        switch, the measure (wire repeat L, layer area A or cell volume Ω), the reciprocal
!>        vectors b_i and the frequency set of the correction:
!>
!>          dynamic (G0W0, evGW0):  ω_k = minimax ω_k (k = 1 .. n_t),  t2w = γ^cos,  w2t = γ̃^cos
!>          static (static COHSEX): ω = 0,  t2w(1, t) = w⁰_t,  w2t = 1
!>
!>        so f(iω_k) = Σ_t t2w(k, t) f(iτ_t) and the outputs (τ points, or ω = 0) are
!>        f_out(i) = Σ_k w2t(i, k) f(iω_k).
!> \param bs_env band-structure environment; sets gamma_corr%enabled, %slab, %wire, %bulk, %i_wire,
!>        %i_normal, %i_par, %tail_3d, %measure, %b_recip and %static, %n_w, %freq, %t2w, %w2t of bs_env%ri_rs
! **************************************************************************************************
   SUBROUTINE gamma_corr_init(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      REAL(KIND=dp), PARAMETER                           :: eps_wire_axis = 1.0E-8_dp

      INTEGER                                            :: n_t
      REAL(KIND=dp), DIMENSION(3)                        :: a_perp
      TYPE(gamma_corr_type), POINTER                     :: gc

      gc => bs_env%gamma_corr

      ! On for the periodic Γ-only drivers (PERIODIC X, Y, Z, XY, XZ, YZ or XYZ), RI-RS and
      ! tensor-based; off for molecules.
      gc%enabled = bs_env%gamma_point_W
      IF (.NOT. gc%enabled) RETURN

      ! Frequency set: the minimax grid (dynamic) or the single frequency ω = 0 (static COHSEX)
      n_t = bs_env%num_time_freq_points
      SELECT CASE (bs_env%gw_implementation)
      CASE (ri_rs_Gamma_static_cohsex, tensor_Gamma_static_cohsex)
         gc%static = .TRUE.
      CASE DEFAULT
         gc%static = .FALSE.
      END SELECT
      IF (ALLOCATED(gc%freq)) DEALLOCATE (gc%freq)
      IF (ALLOCATED(gc%t2w)) DEALLOCATE (gc%t2w)
      IF (ALLOCATED(gc%w2t)) DEALLOCATE (gc%w2t)
      IF (gc%static) THEN
         ! f(0) = Σ_t w⁰_t f(iτ_t); the output is ω = 0 itself
         gc%n_w = 1
         ALLOCATE (gc%freq(1), gc%t2w(1, n_t), gc%w2t(1, 1))
         gc%freq(1) = 0.0_dp
         gc%t2w(1, :) = bs_env%time_frequency_grid%time_weights_at_zero_frequency(1:n_t)
         gc%w2t(1, 1) = 1.0_dp
      ELSE
         ! f(iω_k) = Σ_t γ^cos_kt f(iτ_t),  f(iτ_t) = Σ_k γ̃^cos_tk f(iω_k)
         gc%n_w = n_t
         ALLOCATE (gc%freq(n_t), gc%t2w(n_t, n_t), gc%w2t(n_t, n_t))
         gc%freq(:) = bs_env%time_frequency_grid%frequency(1:n_t)
         gc%t2w(:, :) = bs_env%time_frequency_grid%cosine_time_to_frequency(1:n_t, 1:n_t)
         gc%w2t(:, :) = bs_env%time_frequency_grid%cosine_frequency_to_time(1:n_t, 1:n_t)
      END IF

      ! Wire (E_1 Coulomb over the repeat L), slab (2π/q head over the layer area) or bulk
      ! (4π/q² head over the cell volume).
      gc%slab = COUNT(bs_env%periodic /= 0) == 2
      gc%wire = COUNT(bs_env%periodic /= 0) == 1
      gc%bulk = .NOT. (gc%slab .OR. gc%wire)
      gc%i_wire = 0
      ! slab: layer normal i_normal and in-plane axes i_par (check_gw_input: a_{i_par} ⊥ ê_{i_normal})
      gc%i_normal = 0
      gc%i_par(:) = 0
      IF (gc%slab) CALL gamma_corr_slab_axes(bs_env%periodic, gc%i_par, gc%i_normal)
      IF (gc%wire) THEN
         gc%i_wire = FINDLOC(bs_env%periodic /= 0, .TRUE., DIM=1)
         ! a_{i_wire} ∥ ê_{i_wire}: the kernels use the Cartesian displacement along the axis;
         ! a_⊥ = a_{i_wire} without its component along ê_{i_wire}, |a_⊥| ≤ eps_wire_axis |a|
         a_perp(:) = bs_env%hmat(:, gc%i_wire)
         a_perp(gc%i_wire) = 0.0_dp
         IF (NORM2(a_perp) > eps_wire_axis*NORM2(bs_env%hmat(:, gc%i_wire))) THEN
            CALL cp_abort(__LOCATION__, 'Gamma-point correction: the periodic cell '// &
                          'vector of a wire must be parallel to its Cartesian axis '// &
                          '(e.g. PERIODIC X with A = L 0 0)')
         END IF
      END IF
      ! Sphere-tail term of the 3D head (gamma_corr_tail_operator): off for slabs, wires and
      ! AUTO_RI; an anisotropic head switches it off later (gamma_corr_direction_coefficients).
      gc%tail_3d = .NOT. (gc%slab .OR. gc%wire .OR. bs_env%auto_ri%enabled)
      ! L, A or Ω and the reciprocal vectors.
      CALL gamma_corr_cell_geometry(bs_env, gc%slab, gc%measure, gc%b_recip, gc%i_wire)

   END SUBROUTINE gamma_corr_init

! **************************************************************************************************
!> \brief AO matrices of the commutator [H, r^α] = −∂^α + [V_nl, r^α], α = x, y, z, built as in
!>        the COMMUTATOR_HR print path of qs_scf_post_gpw. Built once in
!>        create_and_init_bs_env_for_gw, before the SCF environment (sap_ppnl) is released.
!> \param qs_env QS environment, for the AO overlap template, neighbor lists and pseudopotential
!> \param moments the three antisymmetric AO matrices, allocated here (caller deallocates)
! **************************************************************************************************
   SUBROUTINE gamma_corr_commutator_matrices(qs_env, moments)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: moments

      INTEGER                                            :: i_dir
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb, sap_ppnl
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set

      NULLIFY (matrix_s, particle_set, qs_kind_set, sab_orb, sap_ppnl, cell, dft_control)
      CALL get_qs_env(qs_env, matrix_s=matrix_s, particle_set=particle_set, &
                      qs_kind_set=qs_kind_set, sab_orb=sab_orb, sap_ppnl=sap_ppnl, &
                      cell=cell, dft_control=dft_control)

      ! Antisymmetric (real, anti-Hermitian operator), sparsity of sab_orb, zero-initialized.
      CALL dbcsr_allocate_matrix_set(moments, 3)
      DO i_dir = 1, 3
         ALLOCATE (moments(i_dir)%matrix)
         CALL dbcsr_create(moments(i_dir)%matrix, template=matrix_s(1)%matrix, &
                           name='COMMUTATOR_HR', matrix_type=dbcsr_type_antisymmetric)
         CALL cp_dbcsr_alloc_block_from_nbl(moments(i_dir)%matrix, sab_orb)
         CALL dbcsr_set(moments(i_dir)%matrix, 0.0_dp)
      END DO
      ! Accumulate [r^α, V_nl] (build_com_mom_nl, matrix_rv) ...
      CALL build_com_mom_nl(qs_kind_set, sab_orb, sap_ppnl, dft_control%qs_control%eps_ppnl, &
                            particle_set, cell, matrix_rv=moments)
      ! ... plus ⟨µ|∂^α|ν⟩ (build_lin_mom_matrix), ...
      CALL build_lin_mom_matrix(qs_env, moments)
      ! ... and negate: −(∂^α + [r^α, V_nl]) = −∂^α + [V_nl, r^α] = [H, r^α].
      DO i_dir = 1, 3
         CALL dbcsr_scale(moments(i_dir)%matrix, alpha_scalar=-1.0_dp)
      END DO

   END SUBROUTINE gamma_corr_commutator_matrices

! **************************************************************************************************
!> \brief Optical transition dipoles between occupied i and empty a at the Γ-point, in the velocity gauge,
!>
!>          µ^α_ia = ⟨a|[H, r^α]|i⟩/(ε_a − ε_i),   [H, r^α] = −∂^α + [V_nl, r^α] ,
!>
!>        built as distributed n_occ x n_vir matrices (gamma_corr_ov_block). The AO matrices of
!>        [H, r^α] are built once in create_and_init_bs_env_for_gw, before the SCF environment is
!>        released (gamma_corr%mat_commutator).
!> \param bs_env band-structure environment, for the Γ-point MO coefficients and eigenvalues
!> \param n_dir number of Cartesian directions α = 1 .. n_dir (the last active one of
!>        gamma_corr_active_dirs)
!> \param fm_mu fm_mu(α, spin) = µ^α_ia, n_occ x n_vir (row i, column a − n_occ), created here;
!>        n_vir = n_mo − n_occ, n_mo = bs_env%n_mo_retained (n_ao if ≤ 0)
! **************************************************************************************************
   SUBROUTINE gamma_corr_transition_dipoles(bs_env, n_dir, fm_mu)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: n_dir
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: fm_mu

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_transition_dipoles'

      INTEGER                                            :: handle, i_col, i_dir, i_row, i_spin, &
                                                            n_occ, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: delta
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: moments

      CALL timeset(routineN, handle)

      ! ⟨a|r^α|i⟩ = ⟨a|[H, r^α]|i⟩/(ε_a − ε_i): the position operator itself is not used under PBC.

      ! moments(α) = AO matrix of [H, r^α], α = x, y, z (gamma_corr_commutator_matrices).
      moments => bs_env%gamma_corr%mat_commutator
      CPASSERT(ASSOCIATED(moments))

      ALLOCATE (fm_mu(n_dir, bs_env%n_spin))
      DO i_spin = 1, bs_env%n_spin
         n_occ = bs_env%n_occ(i_spin)
         DO i_dir = 1, n_dir
            ! ⟨a|[H, r^α]|i⟩ for occupied i (rows) and empty a (columns)
            CALL gamma_corr_ov_block(bs_env, i_spin, moments(i_dir)%matrix, fm_mu(i_dir, i_spin))
            ! µ^α_ia = ⟨a|[H, r^α]|i⟩ / Δ_ia on the local elements, Δ_ia = ε_a − ε_i > 0
            CALL cp_fm_get_info(fm_mu(i_dir, i_spin), nrow_local=nrow_local, &
                                ncol_local=ncol_local, row_indices=row_indices, &
                                col_indices=col_indices)
            DO i_col = 1, ncol_local
               DO i_row = 1, nrow_local
                  delta = bs_env%eigenval_scf_Gamma(n_occ + col_indices(i_col), i_spin) - &
                          bs_env%eigenval_scf_Gamma(row_indices(i_row), i_spin)
                  CPASSERT(delta > 0.0_dp)
                  fm_mu(i_dir, i_spin)%local_data(i_row, i_col) = &
                     fm_mu(i_dir, i_spin)%local_data(i_row, i_col)/delta
               END DO
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_transition_dipoles

! **************************************************************************************************
!> \brief Occupied-empty block of an AO matrix X (any DBCSR symmetry) at the Γ-point,
!>
!>          O_ia = ⟨a|X|i⟩ = Σ_µν C_µa X_µν C_νi ,
!>          i ≤ n_occ (rows),  a = n_occ + 1 .. n_mo (columns),
!>
!>        computed as G = X C_occ and O = Gᵀ C_vir.
!> \param bs_env band-structure environment, for the Γ-point MO coefficients
!> \param i_spin spin channel
!> \param mat_ao the AO matrix X (DBCSR, any symmetry)
!> \param fm_ov O, n_occ x n_vir, distributed; created here
! **************************************************************************************************
   SUBROUTINE gamma_corr_ov_block(bs_env, i_spin, mat_ao, fm_ov)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      TYPE(dbcsr_type), INTENT(IN)                       :: mat_ao
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_ov

      INTEGER                                            :: n_ao, n_mo, n_occ, n_vir
      TYPE(cp_fm_struct_type), POINTER                   :: struct_ao_occ, struct_ov
      TYPE(cp_fm_type)                                   :: fm_C_occ, fm_G
      TYPE(dbcsr_type)                                   :: mat_full

      n_ao = bs_env%n_ao
      n_mo = bs_env%n_mo_retained
      IF (n_mo <= 0) n_mo = n_ao
      n_occ = bs_env%n_occ(i_spin)
      n_vir = n_mo - n_occ
      CPASSERT(n_occ > 0 .AND. n_vir > 0)

      NULLIFY (struct_ao_occ, struct_ov)
      CALL cp_fm_struct_create(struct_ao_occ, &
                               template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                               ncol_global=n_occ)
      CALL cp_fm_struct_create(struct_ov, &
                               template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                               nrow_global=n_occ, ncol_global=n_vir)
      CALL cp_fm_create(fm_G, struct_ao_occ)
      CALL cp_fm_create(fm_C_occ, struct_ao_occ)
      CALL cp_fm_create(fm_ov, struct_ov)
      CALL cp_fm_struct_release(struct_ao_occ)
      CALL cp_fm_struct_release(struct_ov)

      ! X with full (non-symmetric) storage
      CALL dbcsr_create(mat_full, template=mat_ao, matrix_type=dbcsr_type_no_symmetry)
      CALL dbcsr_desymmetrize(mat_ao, mat_full)
      ! G = X C_occ, C_occ the first n_occ MO columns (copied to its own matrix)
      CALL cp_fm_to_fm_submat(bs_env%fm_mo_coeff_Gamma(i_spin), fm_C_occ, n_ao, n_occ, 1, 1, 1, 1)
      CALL cp_dbcsr_sm_fm_multiply(mat_full, fm_C_occ, fm_G, ncol=n_occ)
      CALL dbcsr_release(mat_full)
      CALL cp_fm_release(fm_C_occ)
      ! O = Gᵀ C_vir, C_vir the MO columns n_occ+1 .. n_mo: O_ia = Σ_µ (X C)_µi C_µa = ⟨a|X|i⟩
      CALL parallel_gemm('T', 'N', n_occ, n_vir, n_ao, 1.0_dp, fm_G, &
                         bs_env%fm_mo_coeff_Gamma(i_spin), 0.0_dp, fm_ov, b_first_col=n_occ + 1)
      CALL cp_fm_release(fm_G)

   END SUBROUTINE gamma_corr_ov_block

! **************************************************************************************************
!> \brief FINITE_Q head (3D bulk): replace the velocity-gauge head S(iω) by one extrapolated from
!>        the exact head without local fields at q = g_d, 2g_d along six directions g_d,
!>
!>          Y(g, iω)    = (2/n_s/Ω) Σ_σ Σ_ia |⟨a|e^(i g·r)|i⟩|²/|g|² · 2Δ_ia/(Δ_ia² + ω²) ,
!>          a(q̂, q, iω) = q̂ᵀ S(iω) q̂ / (1 + γ(iω) q²) ,
!>
!>        with Δ_ia = ε_a − ε_i, a fit 1/Y(q) = A + B q² per direction and the local-field ratio
!>        r_d = ĝ_dᵀ S_vel ĝ_d / ĝ_dᵀ Y_vel ĝ_d of the velocity-gauge heads.
!> \param qs_env QS environment, for the Berry-phase AO matrices
!> \param bs_env band-structure environment; gc%S_head is overwritten, gc%head_gamma is set
!> \param Y_vel velocity-gauge head WITHOUT local fields, Y(iω), 3 x 3 x n_freq
! **************************************************************************************************
   SUBROUTINE gamma_corr_finite_q_head(qs_env, bs_env, Y_vel)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: Y_vel

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_finite_q_head'
      INTEGER, PARAMETER                                 :: n_fit_dir = 6

      CHARACTER(LEN=512)                                 :: message
      INTEGER                                            :: handle, i_d, i_w, info, n_bad, n_good, &
                                                            n_w
      INTEGER, DIMENSION(n_fit_dir)                      :: ipiv
      LOGICAL, DIMENSION(n_fit_dir)                      :: good_d
      REAL(KIND=dp)                                      :: coef_A, coef_B, g_norm2, r_lf
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: y_q
      REAL(KIND=dp), DIMENSION(2*n_fit_dir)              :: g_vec_norm2
      REAL(KIND=dp), DIMENSION(3)                        :: g_hat
      REAL(KIND=dp), DIMENSION(3, 2*n_fit_dir)           :: g_vec
      REAL(KIND=dp), DIMENSION(3, n_fit_dir)             :: g_dir
      REAL(KIND=dp), DIMENSION(n_fit_dir)                :: gamma_d, s_d, y0_d
      REAL(KIND=dp), DIMENSION(n_fit_dir, 1)             :: rhs
      REAL(KIND=dp), DIMENSION(n_fit_dir, n_fit_dir)     :: dyad, dyad_work
      TYPE(gamma_corr_type), POINTER                     :: gc

      CALL timeset(routineN, handle)

      gc => bs_env%gamma_corr
      CPASSERT(gc%bulk)
      n_w = gc%n_w

      ! The six fit directions g_d (supercell reciprocal vectors of gamma_corr_init, 1/bohr).
      g_dir(:, 1:3) = gc%b_recip(:, 1:3)
      g_dir(:, 4) = gc%b_recip(:, 1) + gc%b_recip(:, 2)
      g_dir(:, 5) = gc%b_recip(:, 2) + gc%b_recip(:, 3)
      g_dir(:, 6) = gc%b_recip(:, 3) + gc%b_recip(:, 1)

      ! 1. y_q(i_d + (m − 1) n_fit_dir, i_w) = Y(m g_d, iω_j), m = 1, 2
      !      = (2/n_s/Ω) Σ_ia [(Cᵀ Cos C)_ai² + (Cᵀ Sin C)_ai²]/|m g_d|² · 2Δ_ia/(Δ_ia² + ω_j²)
      DO i_d = 1, n_fit_dir
         g_vec(:, i_d) = g_dir(:, i_d)
         g_vec(:, n_fit_dir + i_d) = 2.0_dp*g_dir(:, i_d)
      END DO
      DO i_d = 1, 2*n_fit_dir
         g_vec_norm2(i_d) = SUM(g_vec(:, i_d)**2)
      END DO
      ALLOCATE (y_q(2*n_fit_dir, n_w))
      CALL gamma_corr_finite_q_pair_weights(qs_env, bs_env, g_vec, g_vec_norm2, gc%measure, y_q)

      ! 2. 6 x 6 system ĝ_dᵀ S ĝ_d = s_d for the unknowns (S_xx, S_yy, S_zz, S_xy, S_yz, S_xz).
      DO i_d = 1, n_fit_dir
         g_hat(:) = g_dir(:, i_d)/NORM2(g_dir(:, i_d))
         dyad(i_d, :) = [g_hat(1)**2, g_hat(2)**2, g_hat(3)**2, 2.0_dp*g_hat(1)*g_hat(2), &
                         2.0_dp*g_hat(2)*g_hat(3), 2.0_dp*g_hat(1)*g_hat(3)]
      END DO

      IF (ALLOCATED(gc%head_gamma)) DEALLOCATE (gc%head_gamma)
      ALLOCATE (gc%head_gamma(n_w))
      n_bad = 0
      DO i_w = 1, n_w
         DO i_d = 1, n_fit_dir
            g_norm2 = SUM(g_dir(:, i_d)**2)
            g_hat(:) = g_dir(:, i_d)/SQRT(g_norm2)
            ! 3. 1/Y(q) = A + B q² through (g, Y_1) and (2g, Y_2):
            !      B = (1/Y_2 − 1/Y_1)/(3|g|²),  A = 1/Y_1 − B|g|²,  Y_0 = 1/A,  γ_d = B/A
            coef_B = (1.0_dp/y_q(n_fit_dir + i_d, i_w) - 1.0_dp/y_q(i_d, i_w))/(3.0_dp*g_norm2)
            coef_A = 1.0_dp/y_q(i_d, i_w) - coef_B*g_norm2
            good_d(i_d) = coef_A > 0.0_dp .AND. coef_B >= 0.0_dp
            IF (good_d(i_d)) THEN
               y0_d(i_d) = 1.0_dp/coef_A
               gamma_d(i_d) = coef_B/coef_A
            ELSE
               ! Not of screening form (A ≤ 0 or B < 0): keep the q = g value, no dispersion.
               n_bad = n_bad + 1
               y0_d(i_d) = y_q(i_d, i_w)
               gamma_d(i_d) = 0.0_dp
            END IF
            ! 4. s_d = r_d Y_0,d with the local-field ratio of the velocity-gauge head along ĝ_d,
            !      r_d = ĝ_dᵀ S_vel ĝ_d / ĝ_dᵀ Y_vel ĝ_d
            r_lf = DOT_PRODUCT(g_hat, MATMUL(gc%S_head(:, :, i_w), g_hat))/ &
                   DOT_PRODUCT(g_hat, MATMUL(Y_vel(:, :, i_w), g_hat))
            s_d(i_d) = r_lf*y0_d(i_d)
         END DO
         ! 5. S(iω) from the six directional values s_d, γ(iω) the average of the γ_d;
         !      a(q̂, q, iω) = q̂ᵀ S q̂/(1 + γ q²)
         rhs(:, 1) = s_d(:)
         ! dgesv overwrites its matrix with the LU factors; dyad is reused at every frequency.
         dyad_work(:, :) = dyad(:, :)
         CALL dgesv(n_fit_dir, 1, dyad_work, n_fit_dir, ipiv, rhs, n_fit_dir, info)
         IF (info /= 0) THEN
            CPABORT('Gamma-point correction: finite-q head tensor fit failed')
         END IF
         gc%S_head(:, :, i_w) = RESHAPE([rhs(1, 1), rhs(4, 1), rhs(6, 1), &
                                         rhs(4, 1), rhs(2, 1), rhs(5, 1), &
                                         rhs(6, 1), rhs(5, 1), rhs(3, 1)], [3, 3])
         ! γ: average over the directions of screening form only.
         n_good = COUNT(good_d)
         IF (n_good > 0) THEN
            gc%head_gamma(i_w) = SUM(gamma_d, MASK=good_d)/REAL(n_good, dp)
         ELSE
            gc%head_gamma(i_w) = 0.0_dp
         END IF
      END DO

      IF (n_bad > 0) THEN
         WRITE (message, '(A,I0,A,I0,A)') 'Gamma-point correction, finite-q head: ', n_bad, ' of ', &
            n_fit_dir*n_w, ' direction/frequency fits are not of screening form; the q = g value '// &
            'is kept there without dispersion.'
         CPWARN(TRIM(message))
      END IF

      DEALLOCATE (y_q)
      CALL timestop(handle)

   END SUBROUTINE gamma_corr_finite_q_head

! **************************************************************************************************
!> \brief Optical response of the Γ-only supercell: head tensor Y_αβ and Cartesian wing grid vectors
!>        X_ℓα in imaginary time (Δ_ia = ε_a − ε_i; A = layer area (slab) or cell volume Ω (bulk)),
!>
!>          Y_αβ(iτ) = (2/n_spin/A)  Σ_σ Σ_ia µ^α_ai µ^β_ai e^(−Δ_ia τ)
!>          X_ℓα(iτ) = (2/n_spin/√A) Σ_σ Σ_ia ψ_i(r_ℓ) ψ_a(r_ℓ) µ^α_ai e^(−Δ_ia τ)
!>
!>        transformed to the correction frequencies (f(iω_k) = Σ_t gc%t2w(k, t) f(iτ_t): the
!>        minimax ω_k, or ω = 0 for static COHSEX) and reduced to the head S (gc%S_head) and wing
!>        map T (gc%T_RI),
!>
!>          S_αβ(iω) = Y_αβ − [Eᵀ B⁻¹ E]_αβ ,   T_Pα(iω) = [G_extern B⁻¹ E]_Pα ,
!>          B = 1 + F_densityᵀ χ_PQ(Γ,iω) F_density ,   E = F_densityᵀ (Zᵀ X) ,
!>
!>        followed by the finite-q head: ρ(q, iω) in 1D and 2D, γ(iω) in 3D (where S_head is
!>        replaced). Wire (A = L, only α = i_wire): in addition the profile p = M⁺_c z/(cᵀ M⁺_c z)
!>        of the static electron-hole density on the grid (gamma_corr_eh_density_grid),
!>
!>          ρ_eh(r_ℓ) = Σ_σ Σ_n y_nσ ψ_nσ(r_ℓ)² ,   z_P = Σ_ℓ Z_ℓP ρ_eh(r_ℓ) ,
!>
!>        and, per frequency, π̂ and C_eff (gamma_corr_response_fm).
!>        Without the RI-RS grid (tensor route), the caller passes Zᵀ X and z directly from the
!>        3-center integrals,
!>
!>          (Zᵀ X)_Pα(iτ) = (2/n_spin/√A) Σ_σ Σ_ia (P|ia)_m µ^α_ia e^(−Δ_ia τ) ,   z_P = (P|ρ_eh)_m .
!> \param bs_env band-structure environment; S_head and T_RI (wire: also profile, pi_hat, C_eff)
!>        are stored in its gamma_corr
!> \param qs_env QS environment, for the Berry-phase matrices of the finite-q head
!> \param mat_chi_Gamma_tau χ_PQ(Γ,iτ), the regular polarizability the driver already built
!> \param ZX_time (Zᵀ X)_Pα(iτ_t), n_RI x 3 x n_t, complete on every rank; replaces the grid route.
!>        ZX_time(:, α, :) must be zero for the directions α that gamma_corr_active_dirs leaves out
!>        (α = i_normal of a slab, α ≠ i_wire of a wire)
!> \param Zrho z_P = (P|ρ_eh)_m, ρ_eh = Σ_σ Σ_ia (µ_ia)² (2/Δ_ia) [|ψ_i|² + |ψ_a|²], n_RI, complete
!>        on every rank; with ZX_time only, required there for a wire
!> \param fm_dipoles µ^α_ia of gamma_corr_transition_dipoles for α = 1 .. n_dir (n_dir the last
!>        direction of gamma_corr_active_dirs), if the caller has them already; taken over and
!>        released here. Built here if absent.
! **************************************************************************************************
   SUBROUTINE gamma_corr_response(bs_env, qs_env, mat_chi_Gamma_tau, ZX_time, Zrho, fm_dipoles)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_chi_Gamma_tau
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN), &
         OPTIONAL                                        :: ZX_time
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: Zrho
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(INOUT), OPTIONAL                         :: fm_dipoles

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_response'

      INTEGER                                            :: handle, i_dir, i_spin, n_dir, n_grid, &
                                                            n_RI, n_t, n_w
      LOGICAL, DIMENSION(3)                              :: dir_active
      REAL(KIND=dp)                                      :: c_dot_p, leak_cc, spin_factor, t_start
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: leak_v0, minv_z, rho_eh, z_eh
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: X_freq, X_time, Y_head_vel, Y_time, &
                                                            ZX_freq
      TYPE(cp_fm_type)                                   :: fm_chi
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_mu
      TYPE(gamma_corr_type), POINTER                     :: gc

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      gc => bs_env%gamma_corr
      n_RI = bs_env%n_RI
      n_t = bs_env%num_time_freq_points
      ! correction frequencies ω_k, k = 1 .. n_w (gamma_corr_init)
      n_w = gc%n_w
      n_grid = 0
      IF (PRESENT(ZX_time)) THEN
         CPASSERT(SIZE(ZX_time, 1) == n_RI)
         CPASSERT(SIZE(ZX_time, 2) == 3)
         CPASSERT(SIZE(ZX_time, 3) == n_t)
      ELSE
         n_grid = bs_env%ri_rs%n_grid_points
      END IF
      ! Zrho (z of a wire) only on the tensor route; the grid route builds z on the grid
      CPASSERT(PRESENT(ZX_time) .OR. .NOT. PRESENT(Zrho))
      IF (gc%wire .AND. PRESENT(ZX_time)) THEN
         ! 1D on the tensor route: wings and electron-hole density from the 3-center integrals
         IF (.NOT. PRESENT(Zrho)) THEN
            CALL cp_abort(__LOCATION__, 'Gamma-point correction: wires on the '// &
                          'tensor route (ZX_time) need Zrho')
         END IF
         CPASSERT(SIZE(Zrho) == n_RI)
      END IF

      ! Spin factor 2/n_spin per channel (2 for a closed shell).
      spin_factor = 2.0_dp/REAL(bs_env%n_spin, dp)

      ! Cartesian directions: a slab needs only its in-plane axes i_par (in-plane q̂), the normal
      ! component stays zero; a wire needs only α = i_wire. The directions 1 .. n_dir are built,
      ! n_dir the last active one.
      dir_active(:) = gamma_corr_active_dirs(gc)
      n_dir = FINDLOC(dir_active, .TRUE., DIM=1, BACK=.TRUE.)

      ! µ^α_ia for all spins, distributed n_occ x n_vir per direction and spin.
      IF (PRESENT(fm_dipoles)) THEN
         CPASSERT(SIZE(fm_dipoles, 1) == n_dir)
         CALL MOVE_ALLOC(fm_dipoles, fm_mu)
      ELSE
         CALL gamma_corr_transition_dipoles(bs_env, n_dir, fm_mu)
      END IF
      ! µ^α = 0 for the inactive α ≤ n_dir (α ≠ i_wire of a wire, α = i_normal of a slab), so Y, E,
      ! S and T have no such components
      DO i_spin = 1, bs_env%n_spin
         DO i_dir = 1, n_dir
            IF (.NOT. dir_active(i_dir)) CALL cp_fm_set_all(fm_mu(i_dir, i_spin), 0.0_dp)
         END DO
      END DO

      ! Y_time(α, β, i_t): head, replicated; X_time(ℓ, α, i_t): wings, partial per rank.
      ALLOCATE (Y_time(3, 3, n_t))
      Y_time(:, :, :) = 0.0_dp
      IF (.NOT. PRESENT(ZX_time)) THEN
         ALLOCATE (X_time(n_grid, 3, n_t))
         X_time(:, :, :) = 0.0_dp
      END IF

      ! Sum over the spin channels (only the head Y if the wings come in as ZX_time).
      DO i_spin = 1, bs_env%n_spin
         IF (PRESENT(ZX_time)) THEN
            CALL gamma_corr_accumulate_response(bs_env, i_spin, n_dir, dir_active, fm_mu, &
                                                spin_factor, Y_time)
         ELSE
            CALL gamma_corr_accumulate_response(bs_env, i_spin, n_dir, dir_active, fm_mu, &
                                                spin_factor, Y_time, X_time)
         END IF
      END DO
      IF (gc%wire .AND. PRESENT(ZX_time)) THEN
         ! tensor route: z_P = (P|ρ_eh)_m from the caller
         ALLOCATE (z_eh(n_RI, 1))
         z_eh(:, 1) = Zrho(:)
      ELSE IF (gc%wire) THEN
         ! static electron-hole density on the grid, ρ_eh(r_ℓ) = Σ_σ Σ_n y_nσ ψ_nσ(r_ℓ)²,
         ! partial over the grid rows of each rank, then z_P = Σ_ℓ Z_ℓP ρ_eh(r_ℓ) (n_RI, replicated)
         ALLOCATE (rho_eh(n_grid, 1), z_eh(n_RI, 1))
         rho_eh(:, :) = 0.0_dp
         DO i_spin = 1, bs_env%n_spin
            CALL gamma_corr_eh_density_grid(bs_env, i_spin, fm_mu(gc%i_wire, i_spin), rho_eh(:, 1))
         END DO
         CALL bs_env%para_env%sum(rho_eh)
         CALL gamma_corr_project_grid_to_RI(bs_env, rho_eh, z_eh)
         DEALLOCATE (rho_eh)
      END IF
      DO i_spin = 1, bs_env%n_spin
         DO i_dir = 1, n_dir
            CALL cp_fm_release(fm_mu(i_dir, i_spin))
         END DO
      END DO
      DEALLOCATE (fm_mu)

      ! Complete X over the grid rows held by the other ranks (Y is complete already).
      IF (.NOT. PRESENT(ZX_time)) CALL bs_env%para_env%sum(X_time)

      ! Transform iτ → iω to the correction frequencies: F(iω_j) = Σ_k t2w_jk F(iτ_k), t2w = γ^cos
      ! (dynamic) or w⁰ (static, ω = 0). S_head holds Y(iω) here; −Eᵀ B⁻¹ E is subtracted below.
      ALLOCATE (gc%S_head(3, 3, n_w))
      CALL dgemm('N', 'T', 9, n_w, n_t, 1.0_dp, Y_time, 9, gc%t2w, n_w, 0.0_dp, gc%S_head, 9)
      IF (PRESENT(ZX_time)) THEN
         ! (Zᵀ X)_Pα(iω_j) = Σ_k t2w_jk (Zᵀ X)_Pα(iτ_k)
         ALLOCATE (ZX_freq(n_RI, 3, n_w))
         CALL dgemm('N', 'T', 3*n_RI, n_w, n_t, 1.0_dp, ZX_time, 3*n_RI, &
                    gc%t2w, n_w, 0.0_dp, ZX_freq, 3*n_RI)
         ! (Zᵀ X)_Pα = 0 for the inactive α (α ≠ i_wire of a wire, α = i_normal of a slab)
         DO i_dir = 1, 3
            IF (.NOT. dir_active(i_dir)) ZX_freq(:, i_dir, :) = 0.0_dp
         END DO
      ELSE
         ALLOCATE (X_freq(n_grid, 3, n_w))
         CALL dgemm('N', 'T', 3*n_grid, n_w, n_t, 1.0_dp, X_time, 3*n_grid, &
                    gc%t2w, n_w, 0.0_dp, X_freq, 3*n_grid)
         DEALLOCATE (X_time)
      END IF
      DEALLOCATE (Y_time)

      ! Velocity-gauge Y(iω) without local fields, kept for the finite-q head.
      ALLOCATE (Y_head_vel(3, 3, n_w))
      Y_head_vel(:, :, :) = gc%S_head(:, :, :)

      ALLOCATE (gc%T_RI(n_RI, 3, n_w))
      gc%T_RI(:, :, :) = 0.0_dp
      CALL cp_fm_create(fm_chi, bs_env%fm_struct_RI_RI)

      ! Charge-leak diagnostic: v0 = M⁺_c(Γ) ĉ (χ_cc = v0ᵀ χ_PQ(iω_1) v0 in gamma_corr_response_fm,
      ! ω_1 the first correction frequency).
      ALLOCATE (leak_v0(n_RI, 1))
      CALL gamma_corr_minv_c_rep(bs_env, RESHAPE(gc%charge, [n_RI, 1]), leak_v0)
      leak_cc = 0.0_dp

      IF (gc%wire) THEN
         ! profile p = M⁺_c z/(cᵀ M⁺_c z), c = |c| ĉ, so that cᵀ p = 1
         ALLOCATE (minv_z(n_RI, 1))
         CALL gamma_corr_minv_c_rep(bs_env, z_eh, minv_z)
         DEALLOCATE (z_eh)
         c_dot_p = gc%charge_norm*DOT_PRODUCT(gc%charge, minv_z(:, 1))
         IF (c_dot_p <= 0.0_dp) THEN
            CALL cp_abort(__LOCATION__, 'Gamma-point correction: the electron-hole '// &
                          'density of the wire has no positive RI charge (c^T M^+ z <= 0)')
         END IF
         IF (ALLOCATED(gc%profile)) DEALLOCATE (gc%profile)
         ALLOCATE (gc%profile(n_RI))
         gc%profile(:) = minv_z(:, 1)/c_dot_p
         DEALLOCATE (minv_z)
      END IF

      ! Per frequency: body B, wings E, Schur complement S and wing vector T (wire: π̂, C_eff).
      IF (PRESENT(ZX_time)) THEN
         CALL gamma_corr_response_fm(bs_env, fm_chi, mat_chi_Gamma_tau, leak_v0, leak_cc, &
                                     ZX_freq=ZX_freq)
         DEALLOCATE (ZX_freq)
      ELSE
         CALL gamma_corr_response_fm(bs_env, fm_chi, mat_chi_Gamma_tau, leak_v0, leak_cc, &
                                     X_freq=X_freq)
         DEALLOCATE (X_freq)
      END IF
      CALL cp_fm_release(fm_chi)
      ! The two maps are consumed; free them before W and Σ are built.
      CALL cp_fm_release(gc%fm_F_density)
      CALL cp_fm_release(gc%fm_G_extern)
      IF (gc%slab .OR. gc%wire) THEN
         ! 1D, 2D: ρ(q, iω) fitted to the exact pair weights; S_head is kept.
         CALL gamma_corr_finite_q_head_2d(qs_env, bs_env, Y_head_vel)
      ELSE
         ! 3D: S(iω) and γ(iω) from the exact finite-q head (replaces S_head).
         CALL gamma_corr_finite_q_head(qs_env, bs_env, Y_head_vel)
      END IF
      DEALLOCATE (Y_head_vel)
      ! The leak estimate has a 2D and a 3D form only.
      IF (.NOT. gc%wire) CALL gamma_corr_leak_diagnostic(bs_env, leak_cc)
      DEALLOCATE (leak_v0)

      gc%wall_time = gc%wall_time + m_walltime() - t_start
      CALL timestop(handle)

   END SUBROUTINE gamma_corr_response

! **************************************************************************************************
!> \brief Finite-q head of slabs (2D) and wires (1D): per frequency, a 1/q²-weighted least-squares
!>        fit of ρ(q) = c/(1 + γ q²) to ρ_k = y(g_k, iω)/ĝ_kᵀ Y_vel(iω) ĝ_k at the shells g_k = b₁,
!>        the longer of b₁ ± b₂ and 2b₁ (slab), or g_k = b, 2b along the wire (the exact two-point
!>        fit), with the exact no-local-field head (A = layer area, or L for a wire)
!>
!>          y(g, iω) = (2/n_s/A) Σ_σ Σ_ia |⟨a|e^(i g·r)|i⟩|²/|g|² · 2Δ_ia/(Δ_ia² + ω²) .
!>
!>        The head is then a(q, q̂, iω) = q̂ᵀ S(iω) q̂ ρ(q, iω); ρ = 1 where the fit is not of
!>        screening form.
!> \param qs_env QS environment, for the Berry-phase AO matrices
!> \param bs_env band-structure environment; sets gc%q_par
!> \param Y_vel velocity-gauge head without local fields, Y(iω), 3 x 3 x n_freq
! **************************************************************************************************
   SUBROUTINE gamma_corr_finite_q_head_2d(qs_env, bs_env, Y_vel)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN)      :: Y_vel

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_finite_q_head_2d'
      INTEGER, PARAMETER                                 :: n_shell_max = 3

      CHARACTER(LEN=512)                                 :: message
      INTEGER                                            :: handle, i_k, i_w, n_bad, n_shell, n_w
      LOGICAL                                            :: good
      REAL(KIND=dp)                                      :: det, p1, p2, wk
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: rho_q, y_q
      REAL(KIND=dp), DIMENSION(2)                        :: rhs
      REAL(KIND=dp), DIMENSION(2, 2)                     :: normal
      REAL(KIND=dp), DIMENSION(3)                        :: g_hat
      REAL(KIND=dp), DIMENSION(3, n_shell_max)           :: g_shell
      REAL(KIND=dp), DIMENSION(n_shell_max)              :: f1, f2, q_shell, t_k
      TYPE(gamma_corr_type), POINTER                     :: gc

      CALL timeset(routineN, handle)

      gc => bs_env%gamma_corr
      n_w = gc%n_w

      ! repeat L or layer area A and the reciprocal vectors of gamma_corr_init
      IF (gc%wire) THEN
         ! b = 2π ê/L along the wire; the two shells g₁ = b, g₂ = 2b
         n_shell = 2
         g_shell(:, 1) = gc%b_recip(:, 1)
         g_shell(:, 2) = 2.0_dp*gc%b_recip(:, 1)
      ELSE
         ! in-plane b₁, b₂ (third column zero); the three shells: g₁ = b₁, the √3 shell (longer of
         ! b₁ ± b₂), 2g₁
         n_shell = 3
         g_shell(:, 1) = gc%b_recip(:, 1)
         IF (SUM((gc%b_recip(:, 1) + gc%b_recip(:, 2))**2) > &
             SUM((gc%b_recip(:, 1) - gc%b_recip(:, 2))**2)) THEN
            g_shell(:, 2) = gc%b_recip(:, 1) + gc%b_recip(:, 2)
         ELSE
            g_shell(:, 2) = gc%b_recip(:, 1) - gc%b_recip(:, 2)
         END IF
         g_shell(:, 3) = 2.0_dp*gc%b_recip(:, 1)
      END IF
      DO i_k = 1, n_shell
         q_shell(i_k) = NORM2(g_shell(:, i_k))
      END DO

      ! 1. y_q(i_k, i_w) = y(g_k, iω_j)
      ALLOCATE (y_q(n_shell, n_w), rho_q(n_shell, n_w))
      CALL gamma_corr_finite_q_pair_weights(qs_env, bs_env, g_shell(:, 1:n_shell), &
                                            q_shell(1:n_shell)**2, gc%measure, y_q)

      ! 2. Per frequency: ρ_k = y_k / ĝ_kᵀ Y_vel ĝ_k and weighted least squares t_k = 1/ρ_k ≈
      !    p1 + p2 q_k² with weights w_k = (ρ_k/q_k)² (1/q²-weighted relative residuals of ρ).
      IF (ALLOCATED(gc%q_par)) DEALLOCATE (gc%q_par)
      ALLOCATE (gc%q_par(2, n_w))
      n_bad = 0
      DO i_w = 1, n_w
         DO i_k = 1, n_shell
            g_hat(:) = g_shell(:, i_k)/q_shell(i_k)
            rho_q(i_k, i_w) = y_q(i_k, i_w)/DOT_PRODUCT(g_hat, MATMUL(Y_vel(:, :, i_w), g_hat))
            t_k(i_k) = 1.0_dp/rho_q(i_k, i_w)
            f1(i_k) = 1.0_dp
            f2(i_k) = q_shell(i_k)**2
         END DO
         normal(:, :) = 0.0_dp
         rhs(:) = 0.0_dp
         DO i_k = 1, n_shell
            wk = (rho_q(i_k, i_w)/q_shell(i_k))**2
            normal(1, 1) = normal(1, 1) + wk*f1(i_k)*f1(i_k)
            normal(1, 2) = normal(1, 2) + wk*f1(i_k)*f2(i_k)
            normal(2, 2) = normal(2, 2) + wk*f2(i_k)*f2(i_k)
            rhs(1) = rhs(1) + wk*f1(i_k)*t_k(i_k)
            rhs(2) = rhs(2) + wk*f2(i_k)*t_k(i_k)
         END DO
         normal(2, 1) = normal(1, 2)
         det = normal(1, 1)*normal(2, 2) - normal(1, 2)**2
         p1 = (normal(2, 2)*rhs(1) - normal(1, 2)*rhs(2))/det
         p2 = (normal(1, 1)*rhs(2) - normal(1, 2)*rhs(1))/det
         ! ρ = c/(1 + γq²) with c = 1/p1, γ = p2/p1; screening form needs p1 > 0, p2 ≥ 0
         good = p1 > 0.0_dp .AND. p2 >= 0.0_dp
         IF (good) THEN
            gc%q_par(:, i_w) = [1.0_dp/p1, p2/p1]
         ELSE
            gc%q_par(:, i_w) = [1.0_dp, 0.0_dp]
         END IF
         IF (.NOT. good) n_bad = n_bad + 1
      END DO

      IF (n_bad > 0) THEN
         WRITE (message, '(A,A,I0,A,I0,A)') 'Gamma-point correction, ', &
            MERGE('1D', '2D', gc%wire)//' finite-q head: the fit at ', &
            n_bad, ' of ', n_w, ' frequencies is not of screening form; rho = 1 is used there.'
         CPWARN(TRIM(message))
      END IF
      DEALLOCATE (y_q, rho_q)
      CALL timestop(handle)

   END SUBROUTINE gamma_corr_finite_q_head_2d

! **************************************************************************************************
!> \brief Exact head without local fields at finite wave vectors g_k, the input of the FINITE_Q heads
!>        (gamma_corr_finite_q_head, gamma_corr_finite_q_head_2d), at the correction frequencies ω_j:
!>
!>          y(g_k, iω_j) = (2/n_s/A) Σ_σ Σ_ia |⟨a|e^(i g_k·r)|i⟩|²/|g_k|² · 2Δ_ia/(Δ_ia² + ω_j²) ,
!>
!>        Δ_ia = ε_a − ε_i, |⟨a|e^(i g·r)|i⟩|² = (Cᵀ Cos C)_ai² + (Cᵀ Sin C)_ai² with the Berry-phase
!>        AO matrices ⟨µ|cos(g·r)|ν⟩, ⟨µ|sin(g·r)|ν⟩ on the overlap pattern.
!> \param qs_env QS environment, for the Berry-phase AO matrices
!> \param bs_env band-structure environment
!> \param g_vec wave vectors g_k (Cartesian, 1/bohr), 3 x n_g
!> \param g_norm2 |g_k|², n_g
!> \param measure A: wire repeat L, layer area or cell volume Ω
!> \param y_q y(g_k, iω_j), n_g x n_w, complete on every rank
! **************************************************************************************************
   SUBROUTINE gamma_corr_finite_q_pair_weights(qs_env, bs_env, g_vec, g_norm2, measure, y_q)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: g_vec
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: g_norm2
      REAL(KIND=dp), INTENT(IN)                          :: measure
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: y_q

      INTEGER                                            :: i_a, i_col, i_g, i_i, i_row, i_spin, &
                                                            n_occ, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: delta, pair_w, spin_factor
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: lorentz
      TYPE(cp_fm_type)                                   :: fm_mo_cos, fm_mo_sin
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dbcsr_type), POINTER                          :: cosmat, sinmat
      TYPE(gamma_corr_type), POINTER                     :: gc
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb

      gc => bs_env%gamma_corr
      spin_factor = 2.0_dp/REAL(bs_env%n_spin, dp)

      ! Berry-phase AO matrices ⟨µ|cos(g·r)|ν⟩, ⟨µ|sin(g·r)|ν⟩ on the overlap pattern.
      NULLIFY (matrix_s, sab_orb)
      CALL get_qs_env(qs_env, matrix_s=matrix_s, sab_orb=sab_orb)
      ALLOCATE (cosmat, sinmat)
      CALL dbcsr_create(cosmat, template=matrix_s(1)%matrix, name='FINITE_Q COS')
      CALL dbcsr_create(sinmat, template=matrix_s(1)%matrix, name='FINITE_Q SIN')
      CALL cp_dbcsr_alloc_block_from_nbl(cosmat, sab_orb)
      CALL cp_dbcsr_alloc_block_from_nbl(sinmat, sab_orb)
      ! ⟨a|Cos|i⟩ and ⟨a|Sin|i⟩ share one distributed layout; each rank sums y(g, iω) over its
      ! local (i, a), then y_q is summed over ranks.
      ALLOCATE (lorentz(gc%n_w))
      y_q(:, :) = 0.0_dp
      DO i_g = 1, SIZE(g_norm2)
         CALL dbcsr_set(cosmat, 0.0_dp)
         CALL dbcsr_set(sinmat, 0.0_dp)
         CALL build_berry_moment_matrix(qs_env, cosmat, sinmat, g_vec(:, i_g))
         DO i_spin = 1, bs_env%n_spin
            n_occ = bs_env%n_occ(i_spin)
            ! occupied-empty blocks ⟨a|Cos|i⟩, ⟨a|Sin|i⟩ (gamma_corr_ov_block)
            CALL gamma_corr_ov_block(bs_env, i_spin, cosmat, fm_mo_cos)
            CALL gamma_corr_ov_block(bs_env, i_spin, sinmat, fm_mo_sin)
            CALL cp_fm_get_info(fm_mo_cos, nrow_local=nrow_local, ncol_local=ncol_local, &
                                row_indices=row_indices, col_indices=col_indices)
            ! local elements (row i occupied, column a empty)
            DO i_col = 1, ncol_local
               i_a = n_occ + col_indices(i_col)
               DO i_row = 1, nrow_local
                  i_i = row_indices(i_row)
                  ! Δ_ia = ε_a − ε_i (Hartree)
                  delta = bs_env%eigenval_scf_Gamma(i_a, i_spin) - bs_env%eigenval_scf_Gamma(i_i, i_spin)
                  ! (2/n_s/A) |M_ai(g)|²/|g|², y(g, iω) without its frequency factor
                  pair_w = spin_factor*(fm_mo_cos%local_data(i_row, i_col)**2 + &
                                        fm_mo_sin%local_data(i_row, i_col)**2)/g_norm2(i_g)/measure
                  ! 2Δ/(Δ² + ω²) at all frequencies ω = gc%freq (2/Δ at ω = 0)
                  lorentz(:) = 2.0_dp*delta/(delta**2 + gc%freq(:)**2)
                  y_q(i_g, :) = y_q(i_g, :) + pair_w*lorentz(:)
               END DO
            END DO
            CALL cp_fm_release(fm_mo_cos)
            CALL cp_fm_release(fm_mo_sin)
         END DO
      END DO
      CALL dbcsr_release(cosmat)
      CALL dbcsr_release(sinmat)
      DEALLOCATE (cosmat, sinmat, lorentz)
      ! Complete y(g, iω) over the (a, i) elements held by the other ranks.
      CALL bs_env%fm_mo_coeff_Gamma(1)%matrix_struct%para_env%sum(y_q)

   END SUBROUTINE gamma_corr_finite_q_pair_weights

! **************************************************************************************************
!> \brief Diagnostic only (no result changes): the RI-fitted occupied-virtual pair densities carry a
!>        spurious charge that adds 2πλ/q (2D) or 4πλ/q² (3D) to the head of ε, with
!>
!>          λ = |c|² χ_cc / A (2D)  or  |c|² χ_cc / Ω (3D),
!>          χ_cc = v0ᵀ χ_PQ(iω_1) v0,   v0 = M⁺_c(Γ) ĉ,   ĉ = c/|c| .
!>
!>        Warns if the estimated static gap reduction Δ from |q| > q_min (a lower bound) exceeds 5 meV,
!>        and if the head (slab: α, bulk: ε_∞ − 1) is not positive.
!> \param bs_env band-structure environment; uses gc%charge_norm, measure, b_recip, slab, S_head
!> \param chi_cc χ_cc = v0ᵀ χ_PQ(iω_1) v0
! **************************************************************************************************
   SUBROUTINE gamma_corr_leak_diagnostic(bs_env, chi_cc)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: chi_cc

      REAL(KIND=dp), PARAMETER                           :: warn_ev = 0.005_dp

      CHARACTER(LEN=512)                                 :: message
      INTEGER                                            :: n1, n2, n3, n3_max
      REAL(KIND=dp)                                      :: alpha, delta, eps_inf, head, lambda, &
                                                            q_min, q_s, x
      REAL(KIND=dp), DIMENSION(3)                        :: g_vec
      TYPE(gamma_corr_type), POINTER                     :: gc

      gc => bs_env%gamma_corr
      CPASSERT(.NOT. gc%wire)

      ! λ from the leaked charge; χ_cc ≥ 0 up to round-off.
      lambda = gc%charge_norm**2*MAX(chi_cc, 0.0_dp)/gc%measure

      ! q_min: shortest nonzero supercell reciprocal vector, from the combinations n_i ∈ {−1,0,1}
      ! (in-plane only for a slab).
      n3_max = 1
      IF (gc%slab) n3_max = 0
      q_min = HUGE(1.0_dp)
      DO n1 = -1, 1
         DO n2 = -1, 1
            DO n3 = -n3_max, n3_max
               IF (n1 == 0 .AND. n2 == 0 .AND. n3 == 0) CYCLE
               g_vec = MATMUL(gc%b_recip, REAL([n1, n2, n3], dp))
               q_min = MIN(q_min, NORM2(g_vec))
            END DO
         END DO
      END DO

      delta = 0.0_dp
      IF (gc%slab) THEN
         ! 2D: Δ = 2π λ [ln((1+x)/x) − 1/(1+x)], x = 2π α q_min, α the in-plane average of S
         alpha = 0.5_dp*(gc%S_head(gc%i_par(1), gc%i_par(1), 1) + gc%S_head(gc%i_par(2), gc%i_par(2), 1))
         head = alpha
         IF (alpha > 0.0_dp) THEN
            x = twopi*alpha*q_min
            delta = twopi*lambda*(LOG((1.0_dp + x)/x) - 1.0_dp/(1.0_dp + x))
         END IF
      ELSE
         ! 3D: Δ = (8 λ/ε_∞²)(1/q_s)[π/2 − arctan(q_min/q_s)], q_s² = 4π λ/ε_∞
         eps_inf = 1.0_dp + fourpi*(gc%S_head(1, 1, 1) + gc%S_head(2, 2, 1) + gc%S_head(3, 3, 1))/3.0_dp
         head = eps_inf - 1.0_dp
         IF (lambda > 0.0_dp .AND. eps_inf > 0.0_dp) THEN
            q_s = SQRT(fourpi*lambda/eps_inf)
            delta = 8.0_dp*lambda/eps_inf**2/q_s*(0.5_dp*pi - ATAN(q_min/q_s))
         END IF
      END IF

      ! A non-positive head (slab: α ≤ 0, bulk: ε_∞ − 1 ≤ 0) is unphysical; Δ is then not estimated.
      IF (head <= 0.0_dp) THEN
         WRITE (message, '(A,ES10.3,A)') 'Gamma-point correction of W: the long-wavelength '// &
            'dielectric response (head) is not positive (value ', head, '). The cell is too small '// &
            'for the RI basis and RI metric; the GW result is not reliable.'
         CALL cp_warn(__LOCATION__, TRIM(message))
      END IF

      IF (delta*evolt > warn_ev) THEN
         WRITE (message, '(A,F7.3,A)') 'RI charge leak of the occupied-virtual pair densities: '// &
            'the estimated long-wavelength part of the static gap error at this cell size is ', &
            -delta*evolt, ' eV. The total error can be several times larger and grows with the '// &
            'cell size. Use a larger RI basis or a longer-range RI metric.'
         CALL cp_warn(__LOCATION__, TRIM(message))
      END IF

   END SUBROUTINE gamma_corr_leak_diagnostic

! **************************************************************************************************
!> \brief Per-frequency body, wings, Schur complement and wing vector of gamma_corr_response:
!>        E = F_dᵀ Zᵀ X (n_RI x 3), x = B⁻¹ E with the body B = 1 + F_dᵀ χ(iω) F_d (by conjugate
!>        gradients, B is not formed), S −= Eᵀ x and T = G_extern x. Wire, with the profile p and
!>        y = G_externᵀ p solved as a fourth right-hand side of the same B,
!>
!>          π̃(iω) = L [V(0) p − G_extern (y − B⁻¹ y)],  C_eff = pᵀ π̃,  π̂ = π̃ − C_eff c .
!> \param bs_env band-structure environment; uses gc%fm_F_density, gc%fm_G_extern (wire: also
!>        gc%fm_V_zero, gc%profile), adds to gc%S_head and fills gc%T_RI (wire: gc%pi_hat, gc%C_eff)
!> \param fm_chi work matrix in the RI x RI layout
!> \param mat_chi_Gamma_tau χ_PQ(Γ, iτ)
!> \param leak_v0 v0 = M⁺_c(Γ) ĉ, replicated (charge-leak diagnostic)
!> \param leak_cc χ_cc = v0ᵀ χ_PQ(iω_1) v0 (charge-leak diagnostic)
!> \param X_freq X_ℓα(iω), replicated over grid rows (RI-RS grid route)
!> \param ZX_freq (Zᵀ X)_Pα(iω), n_RI x 3 x gc%n_w, replicated (route without grid); one of the two
! **************************************************************************************************
   SUBROUTINE gamma_corr_response_fm(bs_env, fm_chi, mat_chi_Gamma_tau, leak_v0, leak_cc, &
                                     X_freq, ZX_freq)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_chi
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_chi_Gamma_tau
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: leak_v0
      REAL(KIND=dp), INTENT(OUT)                         :: leak_cc
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(IN), &
         OPTIONAL                                        :: X_freq, ZX_freq

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_response_fm'

      INTEGER                                            :: handle, i_dir, i_w, j_dir, n_rhs, n_RI
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: chi_v0, E_rep, G_r, p_rep, r_rep, V0_p, &
                                                            x_rep, y_rep, ZX_rep
      TYPE(gamma_corr_type), POINTER                     :: gc

      CALL timeset(routineN, handle)

      gc => bs_env%gamma_corr
      n_RI = bs_env%n_RI
      CPASSERT(PRESENT(X_freq) .NEQV. PRESENT(ZX_freq))

      ! right-hand sides of B: the three wing columns, plus y = G_externᵀ p for a wire
      n_rhs = 3
      IF (gc%wire) n_rhs = 4
      ALLOCATE (E_rep(n_RI, n_rhs), x_rep(n_RI, n_rhs), ZX_rep(n_RI, 3))

      IF (gc%wire) THEN
         CPASSERT(ALLOCATED(gc%profile) .AND. gc%V_zero_cached)
         ALLOCATE (p_rep(n_RI, 1), y_rep(n_RI, 1), V0_p(n_RI, 1), r_rep(n_RI, 1), G_r(n_RI, 1))
         p_rep(:, 1) = gc%profile(:)
         ! y = G_externᵀ p and V(0) p, both frequency independent
         CALL gamma_corr_fm_times_rep('T', gc%fm_G_extern, p_rep, y_rep)
         CALL gamma_corr_fm_times_rep('N', gc%fm_V_zero, p_rep, V0_p)
         IF (ALLOCATED(gc%pi_hat)) DEALLOCATE (gc%pi_hat)
         IF (ALLOCATED(gc%C_eff)) DEALLOCATE (gc%C_eff)
         ALLOCATE (gc%pi_hat(n_RI, gc%n_w), gc%C_eff(gc%n_w))
      END IF

      DO i_w = 1, gc%n_w
         ! χ_PQ(Γ, iω) distributed in fm_chi.
         CALL dbcsr_weighted_sum_to_fm(bs_env%mat_RI_RI%matrix, mat_chi_Gamma_tau, &
                                       gc%t2w(i_w, 1:bs_env%num_time_freq_points), fm_chi)
         ! Charge-leak diagnostic: χ_cc = v0ᵀ χ_PQ(iω_1) v0.
         IF (i_w == 1) THEN
            ALLOCATE (chi_v0(n_RI, 1))
            CALL gamma_corr_fm_times_rep('N', fm_chi, leak_v0, chi_v0)
            leak_cc = DOT_PRODUCT(leak_v0(:, 1), chi_v0(:, 1))
            DEALLOCATE (chi_v0)
         END IF

         ! E = F_dᵀ (Zᵀ X), with Zᵀ X (n_RI x 3) replicated: projected from the grid or given.
         IF (PRESENT(X_freq)) THEN
            CALL gamma_corr_project_grid_to_RI(bs_env, X_freq(:, :, i_w), ZX_rep)
         ELSE
            ZX_rep(:, :) = ZX_freq(:, :, i_w)
         END IF
         CALL gamma_corr_fm_times_rep('T', gc%fm_F_density, ZX_rep, E_rep(:, 1:3))
         ! wire: fourth right-hand side y = G_externᵀ p
         IF (gc%wire) E_rep(:, 4) = y_rep(:, 1)

         ! x = B⁻¹ E, B = 1 + F_dᵀ χ F_d, by conjugate gradients
         CALL gamma_corr_body_cg(gc%fm_F_density, fm_chi, E_rep, x_rep)

         ! S_αβ = Y_αβ − Σ_P E_Pα x_Pβ
         DO j_dir = 1, 3
            DO i_dir = 1, 3
               gc%S_head(i_dir, j_dir, i_w) = gc%S_head(i_dir, j_dir, i_w) - &
                                              DOT_PRODUCT(E_rep(:, i_dir), x_rep(:, j_dir))
            END DO
         END DO

         ! T_Pα(iω) = [G_extern x]_Pα, the wing vector in the RI projection representation.
         CALL gamma_corr_fm_times_rep('N', gc%fm_G_extern, x_rep(:, 1:3), gc%T_RI(:, :, i_w))

         IF (gc%wire) THEN
            ! π̃ = L [V(0) p − G_extern (y − B⁻¹ y)] = L W_0 p
            r_rep(:, 1) = y_rep(:, 1) - x_rep(:, 4)
            CALL gamma_corr_fm_times_rep('N', gc%fm_G_extern, r_rep, G_r)
            gc%pi_hat(:, i_w) = gc%measure*(V0_p(:, 1) - G_r(:, 1))
            ! C_eff = pᵀ π̃,  π̂ = π̃ − C_eff c with the charges c = |c| ĉ (pᵀ π̂ = 0 as cᵀ p = 1)
            gc%C_eff(i_w) = DOT_PRODUCT(gc%profile, gc%pi_hat(:, i_w))
            gc%pi_hat(:, i_w) = gc%pi_hat(:, i_w) - gc%C_eff(i_w)*gc%charge_norm*gc%charge(:)
         END IF
      END DO

      DEALLOCATE (E_rep, x_rep, ZX_rep)
      IF (gc%wire) DEALLOCATE (p_rep, y_rep, V0_p, r_rep, G_r)

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_response_fm

! **************************************************************************************************
!> \brief x = B⁻¹ E for the dielectric body B = 1 + F_dᵀ χ F_d without forming B: conjugate
!>        gradients on the columns of E in lockstep with B p = p + F_dᵀ (χ (F_d p)), until
!>        |r_j| ≤ 1e-12 |E_j| for every column. Aborts after 300 iterations or if p·Bp ≤ 0.
!> \param fm_F F_d, n_RI x n_RI distributed
!> \param fm_chi χ(iω), n_RI x n_RI distributed
!> \param E right-hand sides, n_RI x n_k replicated
!> \param x solutions, n_RI x n_k replicated
! **************************************************************************************************
   SUBROUTINE gamma_corr_body_cg(fm_F, fm_chi, E, x)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_F, fm_chi
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: E
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: x

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_body_cg'
      INTEGER, PARAMETER                                 :: max_iter = 300
      REAL(KIND=dp), PARAMETER                           :: tol = 1.0E-12_dp

      CHARACTER(LEN=2*default_string_length)             :: msg
      INTEGER                                            :: handle, iter, j, n_k
      LOGICAL, ALLOCATABLE, DIMENSION(:)                 :: active
      REAL(KIND=dp)                                      :: alpha, beta, pq, rr_new
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: rr, rr0
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: p, q, r, y1, y2

      CALL timeset(routineN, handle)

      n_k = SIZE(E, 2)
      ALLOCATE (p(SIZE(E, 1), n_k), q(SIZE(E, 1), n_k), r(SIZE(E, 1), n_k), &
                y1(SIZE(E, 1), n_k), y2(SIZE(E, 1), n_k), rr(n_k), rr0(n_k), active(n_k))
      x(:, :) = 0.0_dp
      r(:, :) = E(:, :)
      p(:, :) = E(:, :)
      rr(:) = SUM(r**2, DIM=1)
      rr0(:) = rr(:)
      active(:) = rr0(:) > 0.0_dp

      iter = 0
      DO WHILE (ANY(active))
         iter = iter + 1
         IF (iter > max_iter) THEN
            WRITE (msg, '(A,I0,A,ES10.2)') 'Gamma-point correction: CG for the dielectric body did '// &
               'not converge in ', max_iter, ' iterations; largest relative residual ', &
               MAXVAL(SQRT(rr/MAX(rr0, TINY(1.0_dp))), MASK=active)
            CPABORT(TRIM(msg))
         END IF
         ! q = B p = p + F_dᵀ (χ (F_d p))
         CALL gamma_corr_fm_times_rep('N', fm_F, p, y1)
         CALL gamma_corr_fm_times_rep('N', fm_chi, y1, y2)
         CALL gamma_corr_fm_times_rep('T', fm_F, y2, q)
         q(:, :) = q(:, :) + p(:, :)
         DO j = 1, n_k
            IF (.NOT. active(j)) CYCLE
            pq = SUM(p(:, j)*q(:, j))
            IF (pq <= 0.0_dp) THEN
               CALL cp_abort(__LOCATION__, 'Gamma-point correction: '// &
                             'dielectric body not positive definite')
            END IF
            alpha = rr(j)/pq
            x(:, j) = x(:, j) + alpha*p(:, j)
            r(:, j) = r(:, j) - alpha*q(:, j)
            rr_new = SUM(r(:, j)**2)
            IF (rr_new <= tol*tol*rr0(j)) THEN
               active(j) = .FALSE.
            ELSE
               beta = rr_new/rr(j)
               p(:, j) = r(:, j) + beta*p(:, j)
            END IF
            rr(j) = rr_new
         END DO
      END DO

      DEALLOCATE (p, q, r, y1, y2, rr, rr0, active)
      CALL timestop(handle)

   END SUBROUTINE gamma_corr_body_cg

! **************************************************************************************************
!> \brief Y = op(A) X for a distributed cp_fm A and a replicated skinny X (n x k), with Y replicated
!>        on every rank of A: one DGEMM on the local block of A and one sum over the ranks.
!>        Replaces parallel_gemm, which can abort in COSMA for such skinny operands.
!> \param trans 'N' for Y = A X, 'T' for Y = Aᵀ X
!> \param fm_A distributed matrix
!> \param X replicated right-hand side, SIZE(X, 1) = columns of op(A)
!> \param Y replicated result, SIZE(Y, 1) = rows of op(A)
! **************************************************************************************************
   SUBROUTINE gamma_corr_fm_times_rep(trans, fm_A, X, Y)
      CHARACTER(LEN=1), INTENT(IN)                       :: trans
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_A
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: X
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: Y

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_fm_times_rep'

      INTEGER                                            :: handle, i_col, i_row, k, lda, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: X_loc, Y_loc

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(fm_A, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      k = SIZE(X, 2)
      CPASSERT(SIZE(Y, 2) == k)
      Y(:, :) = 0.0_dp

      IF (nrow_local > 0 .AND. ncol_local > 0) THEN
         lda = SIZE(fm_A%local_data, 1)
         IF (trans == 'N' .OR. trans == 'n') THEN
            ! Y_loc = A_loc X(cols of A_loc, :), then Y(rows of A_loc, :) += Y_loc
            ALLOCATE (X_loc(ncol_local, k), Y_loc(nrow_local, k))
            DO i_col = 1, ncol_local
               X_loc(i_col, :) = X(col_indices(i_col), :)
            END DO
            CALL dgemm('N', 'N', nrow_local, k, ncol_local, 1.0_dp, fm_A%local_data, lda, &
                       X_loc, ncol_local, 0.0_dp, Y_loc, nrow_local)
            DO i_row = 1, nrow_local
               Y(row_indices(i_row), :) = Y(row_indices(i_row), :) + Y_loc(i_row, :)
            END DO
         ELSE
            ! Y_loc = A_locᵀ X(rows of A_loc, :), then Y(cols of A_loc, :) += Y_loc
            ALLOCATE (X_loc(nrow_local, k), Y_loc(ncol_local, k))
            DO i_row = 1, nrow_local
               X_loc(i_row, :) = X(row_indices(i_row), :)
            END DO
            CALL dgemm('T', 'N', ncol_local, k, nrow_local, 1.0_dp, fm_A%local_data, lda, &
                       X_loc, nrow_local, 0.0_dp, Y_loc, ncol_local)
            DO i_col = 1, ncol_local
               Y(col_indices(i_col), :) = Y(col_indices(i_col), :) + Y_loc(i_col, :)
            END DO
         END IF
         DEALLOCATE (X_loc, Y_loc)
      END IF

      ! Each element of A contributed on exactly one rank: the sum over A's ranks completes Y.
      CALL fm_A%matrix_struct%para_env%sum(Y)

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_fm_times_rep

! **************************************************************************************************
!> \brief The inverse metric M⁺_c of the correction: gc%fm_Minv_corr if it exists, otherwise
!>        M⁺ = bs_env%fm_Minv_Gamma (compute_Minv_Gamma).
!> \param bs_env band-structure environment
!> \return pointer to M⁺_c
! **************************************************************************************************
   FUNCTION gamma_corr_minv_c(bs_env) RESULT(fm_Minv_c)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), POINTER                          :: fm_Minv_c

      fm_Minv_c => bs_env%fm_Minv_Gamma
      IF (ASSOCIATED(bs_env%gamma_corr%fm_Minv_corr%matrix_struct)) THEN
         fm_Minv_c => bs_env%gamma_corr%fm_Minv_corr
      END IF

   END FUNCTION gamma_corr_minv_c

! **************************************************************************************************
!> \brief Y = M⁺_c X for a replicated X (n_RI x k), with the inverse metric of the correction
!>        (gamma_corr_minv_c).
!> \param bs_env band-structure environment
!> \param X replicated right-hand side, n_RI x k
!> \param Y replicated result, n_RI x k
! **************************************************************************************************
   SUBROUTINE gamma_corr_minv_c_rep(bs_env, X, Y)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: X
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: Y

      CALL gamma_corr_fm_times_rep('N', gamma_corr_minv_c(bs_env), X, Y)

   END SUBROUTINE gamma_corr_minv_c_rep

! **************************************************************************************************
!> \brief fm_Y = M⁺_c fm_X for a distributed n_RI x n_RI matrix X (gamma_corr_minv_c).
!> \param bs_env band-structure environment
!> \param fm_X distributed right-hand side (RI x RI structure)
!> \param fm_Y distributed result, created by the caller
! **************************************************************************************************
   SUBROUTINE gamma_corr_minv_c_fm(bs_env, fm_X, fm_Y)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_X, fm_Y

      INTEGER                                            :: n_RI

      n_RI = bs_env%n_RI
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, gamma_corr_minv_c(bs_env), fm_X, 0.0_dp, fm_Y)

   END SUBROUTINE gamma_corr_minv_c_fm

! **************************************************************************************************
!> \brief Factorized exponentials of the response at the time τ,
!>
!>          e_i = e^(−|ε_i − ε_F| τ) ,   e_a = e^(−|ε_a − ε_F| τ) ,   e_i e_a = e^(−Δ_ia τ) ,
!>
!>        since ε_i < ε_F < ε_a.
!> \param bs_env band-structure environment, for the Γ-point eigenvalues and ε_F
!> \param i_spin spin channel
!> \param tau imaginary time τ (Hartree⁻¹)
!> \param exp_occ e_i, i = 1 .. n_occ
!> \param exp_vir e_a, a = n_occ + 1 .. n_occ + n_vir (index a − n_occ)
! **************************************************************************************************
   SUBROUTINE gamma_corr_mo_exponentials(bs_env, i_spin, tau, exp_occ, exp_vir)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      REAL(KIND=dp), INTENT(IN)                          :: tau
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: exp_occ, exp_vir

      INTEGER                                            :: i_a, i_i, n_occ
      REAL(KIND=dp)                                      :: e_fermi

      n_occ = SIZE(exp_occ)
      e_fermi = bs_env%e_fermi(i_spin)
      DO i_i = 1, n_occ
         exp_occ(i_i) = EXP(-ABS(bs_env%eigenval_scf_Gamma(i_i, i_spin) - e_fermi)*tau)
      END DO
      DO i_a = 1, SIZE(exp_vir)
         exp_vir(i_a) = EXP(-ABS(bs_env%eigenval_scf_Gamma(n_occ + i_a, i_spin) - e_fermi)*tau)
      END DO

   END SUBROUTINE gamma_corr_mo_exponentials

! **************************************************************************************************
!> \brief Empty-state factor of the wing response at one time and direction,
!>
!>          D_ia = e_i µ_ia e_a ,   Q = C_vir Dᵀ   (n_AO x n_occ) ,
!>
!>        C_vir the MO columns n_occ + 1 .. n_occ + n_vir, e_i, e_a of gamma_corr_mo_exponentials.
!> \param bs_env band-structure environment, for the Γ-point MO coefficients
!> \param i_spin spin channel
!> \param fm_mu_dir µ_ia of one direction, n_occ x n_vir (gamma_corr_transition_dipoles)
!> \param exp_occ e_i, n_occ
!> \param exp_vir e_a, n_vir
!> \param fm_D work matrix D, layout of fm_mu_dir; overwritten
!> \param fm_Q Q, n_AO x n_occ; overwritten
! **************************************************************************************************
   SUBROUTINE gamma_corr_vir_dipole_product(bs_env, i_spin, fm_mu_dir, exp_occ, exp_vir, fm_D, fm_Q)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mu_dir
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: exp_occ, exp_vir
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_D, fm_Q

      INTEGER                                            :: i_col, i_row, n_occ, ncol_local, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices

      n_occ = SIZE(exp_occ)
      CALL cp_fm_get_info(fm_D, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      ! D_ia = e_i µ_ia e_a on the local elements
      DO i_col = 1, ncol_local
         DO i_row = 1, nrow_local
            fm_D%local_data(i_row, i_col) = exp_occ(row_indices(i_row))* &
                                            fm_mu_dir%local_data(i_row, i_col)* &
                                            exp_vir(col_indices(i_col))
         END DO
      END DO
      ! Q = C_vir Dᵀ
      CALL parallel_gemm('N', 'T', bs_env%n_ao, n_occ, SIZE(exp_vir), 1.0_dp, &
                         bs_env%fm_mo_coeff_Gamma(i_spin), fm_D, 0.0_dp, fm_Q, &
                         a_first_col=n_occ + 1)

   END SUBROUTINE gamma_corr_vir_dipole_product

! **************************************************************************************************
!> \brief Wire: per-state weights of the static electron-hole density of the response,
!>
!>          y_ia = 2 (µ_ia)²/(ε_a − ε_i) ,   y_i = Σ_a y_ia ,   y_a = Σ_i y_ia ,
!>
!>        from the local (i, a) elements of µ and one sum over its ranks.
!> \param bs_env band-structure environment, for the Γ-point eigenvalues
!> \param i_spin spin channel
!> \param fm_mu_wire µ_ia along the wire axis, n_occ x n_vir (gamma_corr_transition_dipoles)
!> \param y_mo y_n at the MO index n (y_a at n_occ + a), complete; entries beyond n_mo are zero
! **************************************************************************************************
   SUBROUTINE gamma_corr_eh_weights(bs_env, i_spin, fm_mu_wire, y_mo)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mu_wire
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: y_mo

      INTEGER                                            :: i_a, i_col, i_i, i_row, n_occ, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: y_ia

      n_occ = bs_env%n_occ(i_spin)
      y_mo(:) = 0.0_dp
      CALL cp_fm_get_info(fm_mu_wire, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         i_a = n_occ + col_indices(i_col)
         DO i_row = 1, nrow_local
            i_i = row_indices(i_row)
            y_ia = 2.0_dp*fm_mu_wire%local_data(i_row, i_col)**2/ &
                   (bs_env%eigenval_scf_Gamma(i_a, i_spin) - bs_env%eigenval_scf_Gamma(i_i, i_spin))
            y_mo(i_i) = y_mo(i_i) + y_ia
            y_mo(i_a) = y_mo(i_a) + y_ia
         END DO
      END DO
      CALL fm_mu_wire%matrix_struct%para_env%sum(y_mo)

   END SUBROUTINE gamma_corr_eh_weights

! **************************************************************************************************
!> \brief Adds one spin channel to the head tensor Y_αβ(iτ) and the wing grid vectors X_ℓα(iτ)
!>        (A = gc%measure, e_i = e^(−|ε_i−ε_F|τ), e_a = e^(−|ε_a−ε_F|τ), so e^(−Δ_ia τ) = e_i e_a):
!>
!>          Y_αβ(iτ) = (2/n_spin/A) Σ_ia µ^α_ia µ^β_ia e_i e_a
!>          X_ℓα(iτ) = (2/n_spin/√A) Σ_ia ψ_i(r_ℓ) ψ_a(r_ℓ) µ^α_ia e_i e_a
!>                   = (2/n_spin/√A) Σ_i A_ℓi B^α_ℓi ,
!>          A = Φ C_occ ,   B^α = Φ (C_vir D^αᵀ) ,   D^α = diag(e_i) µ^α diag(e_a) .
!>
!>        X is partial over the grid rows of this rank; the caller sums it over the ranks. Without
!>        X_time only Y is accumulated and the grid is not used.
!> \param bs_env band-structure environment, for eigenvalues, ε_F, MO coefficients, τ grid,
!>        Φ = mat_phi_mu_l and the measure A
!> \param i_spin spin channel
!> \param n_dir number of Cartesian directions in fm_mu
!> \param dir_active directions α of X (gamma_corr_active_dirs); X_ℓα stays zero for the others
!> \param fm_mu µ^α_ia, fm_mu(α, spin) distributed n_occ x n_vir (gamma_corr_transition_dipoles)
!> \param spin_factor 2/n_spin
!> \param Y_time accumulated head tensor, Y(α,β,iτ)
!> \param X_time accumulated wing grid vectors, X(ℓ,α,iτ), partial over grid rows (optional)
! **************************************************************************************************
   SUBROUTINE gamma_corr_accumulate_response(bs_env, i_spin, n_dir, dir_active, fm_mu, &
                                             spin_factor, Y_time, X_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin, n_dir
      LOGICAL, DIMENSION(3), INTENT(IN)                  :: dir_active
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: fm_mu
      REAL(KIND=dp), INTENT(IN)                          :: spin_factor
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT)   :: Y_time
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: X_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_accumulate_response'

      INTEGER                                            :: handle, i_a, i_col, i_dir, i_i, i_row, &
                                                            i_t, j_dir, n_ao, n_grid, n_mo, n_occ, &
                                                            n_vir, ncol_ab, ncol_local, nrow_ab, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, col_indices_ab, &
                                                            row_indices, row_indices_ab
      REAL(KIND=dp)                                      :: prefactor, tau, weight
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: exp_occ, exp_vir, x_partial
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: Y_loc
      TYPE(cp_fm_struct_type), POINTER                   :: struct_ao_occ, struct_grid_occ
      TYPE(cp_fm_type)                                   :: fm_A, fm_B, fm_D, fm_Q

      CALL timeset(routineN, handle)

      ! MO range: occupied 1..n_occ, empty n_occ+1..n_mo (retained MOs, all n_ao if no window).
      n_ao = bs_env%n_ao
      n_occ = bs_env%n_occ(i_spin)
      n_mo = bs_env%n_mo_retained
      IF (n_mo <= 0) n_mo = n_ao
      n_vir = n_mo - n_occ
      CPASSERT(n_occ > 0 .AND. n_vir > 0)

      ! Local (i, a) elements of µ^α (layout of fm_mu).
      CALL cp_fm_get_info(fm_mu(1, i_spin), nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)

      IF (PRESENT(X_time)) THEN
         n_grid = bs_env%ri_rs%n_grid_points
         ! Work: A, B (n_grid x n_occ), Q (n_AO x n_occ), D (n_occ x n_vir, layout of fm_mu).
         NULLIFY (struct_grid_occ, struct_ao_occ)
         CALL cp_fm_struct_create(struct_grid_occ, &
                                  template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                                  nrow_global=n_grid, ncol_global=n_occ)
         CALL cp_fm_struct_create(struct_ao_occ, &
                                  template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                                  ncol_global=n_occ)
         CALL cp_fm_create(fm_A, struct_grid_occ)
         CALL cp_fm_create(fm_B, struct_grid_occ)
         CALL cp_fm_create(fm_Q, struct_ao_occ)
         CALL cp_fm_create(fm_D, fm_mu(1, i_spin)%matrix_struct)
         CALL cp_fm_struct_release(struct_grid_occ)
         CALL cp_fm_struct_release(struct_ao_occ)
         CALL cp_fm_get_info(fm_A, nrow_local=nrow_ab, ncol_local=ncol_ab, &
                             row_indices=row_indices_ab, col_indices=col_indices_ab)

         ! A = Φ C_occ, the occupied orbitals on the grid (C_occ copied into fm_Q)
         CALL cp_fm_to_fm_submat(bs_env%fm_mo_coeff_Gamma(i_spin), fm_Q, n_ao, n_occ, 1, 1, 1, 1)
         CALL cp_dbcsr_sm_fm_multiply(bs_env%ri_rs%mat_phi_mu_l, fm_Q, fm_A, ncol=n_occ)
         ALLOCATE (x_partial(n_grid))
      END IF

      ! prefactor = (2/n_spin)/√A of X
      ALLOCATE (exp_occ(n_occ), exp_vir(n_vir), Y_loc(3, 3, SIZE(Y_time, 3)))
      Y_loc(:, :, :) = 0.0_dp
      prefactor = spin_factor/SQRT(bs_env%gamma_corr%measure)

      DO i_t = 1, bs_env%num_time_freq_points
         ! τ_k of the minimax grid (Hartree⁻¹).
         tau = bs_env%time_frequency_grid%imaginary_time(i_t)
         ! e_i e_a = e^(−Δ_ia τ)
         CALL gamma_corr_mo_exponentials(bs_env, i_spin, tau, exp_occ, exp_vir)

         ! Y_αβ(iτ) += (2/n_spin/A) Σ_ia µ^α_ia µ^β_ia e^(−Δ_ia τ) on the local elements
         DO i_col = 1, ncol_local
            i_a = col_indices(i_col)
            DO i_row = 1, nrow_local
               i_i = row_indices(i_row)
               weight = spin_factor*exp_occ(i_i)*exp_vir(i_a)/bs_env%gamma_corr%measure
               DO j_dir = 1, n_dir
                  DO i_dir = 1, n_dir
                     Y_loc(i_dir, j_dir, i_t) = Y_loc(i_dir, j_dir, i_t) + &
                                                weight*fm_mu(i_dir, i_spin)%local_data(i_row, i_col)* &
                                                fm_mu(j_dir, i_spin)%local_data(i_row, i_col)
                  END DO
               END DO
            END DO
         END DO

         IF (.NOT. PRESENT(X_time)) CYCLE
         DO i_dir = 1, n_dir
            ! µ^α = 0 for an inactive α: X_ℓα stays zero
            IF (.NOT. dir_active(i_dir)) CYCLE
            ! Q = C_vir D^αᵀ (n_AO x n_occ), D^α_ia = e_i µ^α_ia e_a
            CALL gamma_corr_vir_dipole_product(bs_env, i_spin, fm_mu(i_dir, i_spin), exp_occ, &
                                               exp_vir, fm_D, fm_Q)
            ! B = Φ Q
            CALL cp_dbcsr_sm_fm_multiply(bs_env%ri_rs%mat_phi_mu_l, fm_Q, fm_B, ncol=n_occ)
            ! X_ℓα += (2/n_spin/√A) Σ_i A_ℓi B^α_ℓi on this rank's elements
            x_partial(:) = 0.0_dp
            DO i_row = 1, nrow_ab
               x_partial(row_indices_ab(i_row)) = DOT_PRODUCT(fm_A%local_data(i_row, 1:ncol_ab), &
                                                              fm_B%local_data(i_row, 1:ncol_ab))
            END DO
            X_time(:, i_dir, i_t) = X_time(:, i_dir, i_t) + prefactor*x_partial
         END DO
      END DO

      ! Complete Y over the (i, a) elements held by the other ranks.
      CALL fm_mu(1, i_spin)%matrix_struct%para_env%sum(Y_loc)
      Y_time(:, :, :) = Y_time + Y_loc

      DEALLOCATE (exp_occ, exp_vir, Y_loc)
      IF (PRESENT(X_time)) THEN
         DEALLOCATE (x_partial)
         CALL cp_fm_release(fm_A)
         CALL cp_fm_release(fm_B)
         CALL cp_fm_release(fm_Q)
         CALL cp_fm_release(fm_D)
      END IF

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_accumulate_response

! **************************************************************************************************
!> \brief Wire: adds one spin channel of the static electron-hole density of the response on the
!>        RI-RS grid (the grid twin of (P|ρ_eh)_m),
!>
!>          y_ia = 2 (µ_ia)²/(ε_a − ε_i) ,   y_n = Σ_a y_na (n occupied) or Σ_i y_in (n empty) ,
!>          ρ_eh(r_ℓ) += Σ_n y_n ψ_n(r_ℓ)² ,   ψ_n(r_ℓ) = Σ_µ Φ_ℓµ C_µn ,   n = 1 .. n_mo .
!>
!>        The MO columns are swept in batches of at most n_occ, A = Φ C_batch diag(√y_batch), so no
!>        n_grid x n_mo matrix is formed. ρ_eh is partial over the grid rows of this rank; the caller
!>        sums it over the ranks.
!> \param bs_env band-structure environment, for eigenvalues, MO coefficients and Φ = mat_phi_mu_l
!> \param i_spin spin channel
!> \param fm_mu_wire µ_ia along the wire axis, n_occ x n_vir (layout of gamma_corr_transition_dipoles)
!> \param rho_eh ρ_eh(r_ℓ), n_grid, accumulated, partial over grid rows
! **************************************************************************************************
   SUBROUTINE gamma_corr_eh_density_grid(bs_env, i_spin, fm_mu_wire, rho_eh)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_mu_wire
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: rho_eh

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_eh_density_grid'

      INTEGER                                            :: handle, i_col, i_row, n_ao, n_batch, &
                                                            n_first, n_grid, n_mo, n_occ, ncol_ab, &
                                                            nrow_ab
      INTEGER, DIMENSION(:), POINTER                     :: col_indices_ab, row_indices_ab
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: sqrt_y, y_mo
      TYPE(cp_fm_struct_type), POINTER                   :: struct_ao_occ, struct_grid_occ
      TYPE(cp_fm_type)                                   :: fm_A, fm_Q

      CALL timeset(routineN, handle)

      ! MO range as in gamma_corr_accumulate_response: occupied 1..n_occ, empty n_occ+1..n_mo.
      n_ao = bs_env%n_ao
      n_occ = bs_env%n_occ(i_spin)
      n_mo = bs_env%n_mo_retained
      IF (n_mo <= 0) n_mo = n_ao
      n_grid = bs_env%ri_rs%n_grid_points
      CPASSERT(SIZE(rho_eh) == n_grid)
      CPASSERT(n_occ > 0 .AND. n_mo > n_occ)

      ! y_i = Σ_a y_ia, y_a = Σ_i y_ia (y_mo(n_occ + a))
      ALLOCATE (y_mo(n_mo))
      CALL gamma_corr_eh_weights(bs_env, i_spin, fm_mu_wire, y_mo)

      ! Work: Q (n_AO x n_occ) and A (n_grid x n_occ), the layouts of gamma_corr_accumulate_response
      NULLIFY (struct_grid_occ, struct_ao_occ)
      CALL cp_fm_struct_create(struct_grid_occ, &
                               template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                               nrow_global=n_grid, ncol_global=n_occ)
      CALL cp_fm_struct_create(struct_ao_occ, &
                               template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                               ncol_global=n_occ)
      CALL cp_fm_create(fm_A, struct_grid_occ)
      CALL cp_fm_create(fm_Q, struct_ao_occ)
      CALL cp_fm_struct_release(struct_grid_occ)
      CALL cp_fm_struct_release(struct_ao_occ)
      CALL cp_fm_get_info(fm_A, nrow_local=nrow_ab, ncol_local=ncol_ab, &
                          row_indices=row_indices_ab, col_indices=col_indices_ab)

      ALLOCATE (sqrt_y(n_occ))
      DO n_first = 1, n_mo, n_occ
         n_batch = MIN(n_occ, n_mo - n_first + 1)
         ! Q = C(:, n_first : n_first + n_batch − 1) diag(√y), zero beyond the batch width
         CALL cp_fm_to_fm_submat(bs_env%fm_mo_coeff_Gamma(i_spin), fm_Q, n_ao, n_batch, &
                                 1, n_first, 1, 1)
         sqrt_y(:) = 0.0_dp
         sqrt_y(1:n_batch) = SQRT(y_mo(n_first:n_first + n_batch - 1))
         CALL cp_fm_column_scale(fm_Q, sqrt_y)
         ! A = Φ Q, A_ℓn = √y_n ψ_n(r_ℓ)
         CALL cp_dbcsr_sm_fm_multiply(bs_env%ri_rs%mat_phi_mu_l, fm_Q, fm_A, ncol=n_batch)
         ! ρ_eh(r_ℓ) += Σ_n A_ℓn² on this rank's elements of the batch columns
         DO i_col = 1, ncol_ab
            IF (col_indices_ab(i_col) > n_batch) CYCLE
            DO i_row = 1, nrow_ab
               rho_eh(row_indices_ab(i_row)) = rho_eh(row_indices_ab(i_row)) + &
                                               fm_A%local_data(i_row, i_col)**2
            END DO
         END DO
      END DO

      DEALLOCATE (sqrt_y, y_mo)
      CALL cp_fm_release(fm_A)
      CALL cp_fm_release(fm_Q)

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_eh_density_grid

! **************************************************************************************************
!> \brief (Zᵀ X)_Qα = Σ_ℓ Z_ℓQ X_ℓα for a three-column grid quantity X, from the local blocks of
!>        the sparse Z and one sum over the ranks.
!> \param bs_env band-structure environment, for mat_Z_lP and the communicator
!> \param X_grid X_ℓα, replicated over grid rows
!> \param X_RI result, n_RI x 3, replicated
! **************************************************************************************************
   SUBROUTINE gamma_corr_project_grid_to_RI(bs_env, X_grid, X_RI)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: X_grid
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: X_RI

      INTEGER                                            :: col, col_end, col_start, row, row_end, &
                                                            row_start
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      X_RI(:, :) = 0.0_dp

      ! X_RI(Q, α) += Σ_{ℓ∈block} Z_ℓQ X_ℓα for each local block of Z
      CALL dbcsr_iterator_start(iter, bs_env%ri_rs%mat_Z_lP)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block, &
                                        row_offset=row_start, col_offset=col_start)
         row_end = row_start + SIZE(block, 1) - 1
         col_end = col_start + SIZE(block, 2) - 1
         X_RI(col_start:col_end, :) = X_RI(col_start:col_end, :) + &
                                      MATMUL(TRANSPOSE(block), X_grid(row_start:row_end, :))
      END DO
      CALL dbcsr_iterator_stop(iter)

      ! Each rank summed only its blocks of Z; complete the ℓ sum across ranks.
      CALL bs_env%para_env%sum(X_RI)

   END SUBROUTINE gamma_corr_project_grid_to_RI

! **************************************************************************************************
!> \brief Adds the Γ-point correction to the folded W, fm_W_folded_time(i) = M⁺ W_i M⁺, at the
!>        outputs i of the frequency set: W_i = W(iτ_i) (dynamic) or W(iω = 0) (static COHSEX),
!>        ΔW_i = Σ_k w2t_ik ΔW(iω_k) with w2t = γ̃^cos (dynamic) or 1 (static, ω_k = 0).
!>        3D: W_f,i += [Σ_k w2t_ik (1/ε_0(iω_k) − 1)] M⁺ K M⁺ (K: gamma_corr_tail_operator).
!>        2D: with ∫dr φ_P e^{−q|z−z_s|} ≈ c_P − q m_P + (q²/2) s_P (gamma_corr_z_moments) and all
!>        kernels at the in-plane minimum-image displacement R_PQ of the atoms of P, Q (classes A, B):
!>
!>          ΔW_PQ(iω) = (1/A) [ c_P c_Q (K_h + K^rem_h,AB) − (m_P c_Q + c_P m_Q) K_h1
!>                              + (m_P m_Q + (s_P c_Q + c_P s_Q)/2) K_h2 ]
!>                    + (1/√A) Σ_α [ T_Pα (c_Q (K_w,α + K^rem_w,α,B) − m_Q K_w1,α)
!>                                   − (c_P (K_w,α + K^rem_w,α,A) − m_P K_w1,α) T_Qα ] ,
!>
!>        written as ΔW = E K Eᵀ with per-atom coefficient columns E = [E_a | E_T(iω)] and folded as
!>        M⁺_c ΔW M⁺_c = F K Fᵀ, F = M⁺_c E, M⁺_c the smooth inverse with ε_c.
!>        1D: gamma_corr_add_folded_to_W_wire.
!> \param bs_env band-structure environment; uses and releases the correction data of gc
!> \param qs_env QS environment, for the atom positions and the z moments of the RI_AUX basis
!> \param fm_W_folded_time M⁺ W_i M⁺ per output i (SIZE(gc%w2t, 1) of them: the time points, or
!>        the single ω = 0); the folded correction is added
! **************************************************************************************************
   SUBROUTINE gamma_corr_add_folded_to_W(bs_env, qs_env, fm_W_folded_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: fm_W_folded_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_add_folded_to_W'

      INTEGER :: A_at, B_at, handle, i_atom, i_col, i_row, i_t, I_glob, J_glob, k, l, n_atom, n_ea, &
                 n_out, n_RI, n_w, ncol_local, nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_RI
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: inv_A, inv_sqrt_A, start_time, w_t
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: c, m_z, s_z, v_ab, v_ba
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: coef, frac_atom
      TYPE(cp_fm_struct_type), POINTER                   :: struct_aa, struct_F, struct_Ta
      TYPE(cp_fm_type)                                   :: fm_F_a, fm_F_T, fm_KT, fm_tmp
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_H, fm_K_aa, fm_K_Ta
      TYPE(gamma_corr_type), POINTER                     :: gc
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)
      start_time = m_walltime()

      gc => bs_env%gamma_corr
      CPASSERT(gc%ready)
      n_RI = bs_env%n_RI
      ! n_w correction frequencies ω_k, n_out outputs i (τ points, or ω = 0)
      n_w = gc%n_w
      n_out = SIZE(gc%w2t, 1)
      CPASSERT(SIZE(fm_W_folded_time) == n_out)

      ! ------------------------------------------------------------------------------------------
      ! 3D: W_f,i += w_i M⁺ K M⁺,  w_i = Σ_k w2t_ik (1/ε_0(iω_k) − 1)
      ! ------------------------------------------------------------------------------------------
      IF (gc%bulk) THEN
         IF (gc%tail_3d) THEN
            CPASSERT(ALLOCATED(gc%tail_factor))
            CALL cp_fm_create(fm_tmp, bs_env%fm_struct_RI_RI)
            CALL cp_fm_create(fm_KT, bs_env%fm_struct_RI_RI)
            CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, gc%fm_K_tail, bs_env%fm_Minv_Gamma, &
                               0.0_dp, fm_tmp)
            CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, bs_env%fm_Minv_Gamma, fm_tmp, &
                               0.0_dp, fm_KT)
            CALL cp_fm_release(fm_tmp)
            CALL cp_fm_release(gc%fm_K_tail)
            DO i_t = 1, n_out
               w_t = SUM(gc%w2t(i_t, :)*gc%tail_factor)
               CALL cp_fm_scale_and_add(1.0_dp, fm_W_folded_time(i_t), w_t, fm_KT)
            END DO
            CALL cp_fm_release(fm_KT)
         END IF
         gc%wall_time = gc%wall_time + m_walltime() - start_time
         CALL timestop(handle)
         RETURN
      END IF

      ! ------------------------------------------------------------------------------------------
      ! 1D: per-frequency fold of the five wire kernels (timing line printed there)
      ! ------------------------------------------------------------------------------------------
      IF (gc%wire) THEN
         gc%wall_time = gc%wall_time + m_walltime() - start_time
         CALL gamma_corr_add_folded_to_W_wire(bs_env, qs_env, fm_W_folded_time)
         CALL timestop(handle)
         RETURN
      END IF

      ! ------------------------------------------------------------------------------------------
      ! 2D: 1. charges c_P = |c| ĉ_P, fractional atom positions along a_{i_par(1)}, a_{i_par(2)},
      !        atom of every RI function and the out-of-plane moments m_P, s_P
      ! ------------------------------------------------------------------------------------------
      inv_A = 1.0_dp/gc%measure
      inv_sqrt_A = 1.0_dp/SQRT(gc%measure)
      ALLOCATE (c(n_RI))
      c(:) = gc%charge_norm*gc%charge
      NULLIFY (particle_set)
      CALL get_qs_env(qs_env, particle_set=particle_set)
      n_atom = SIZE(particle_set)
      ALLOCATE (frac_atom(2, n_atom), atom_of_RI(n_RI))
      DO i_atom = 1, n_atom
         frac_atom(1, i_atom) = DOT_PRODUCT(bs_env%ri_rs%cell%h_inv(gc%i_par(1), :), particle_set(i_atom)%r)
         frac_atom(2, i_atom) = DOT_PRODUCT(bs_env%ri_rs%cell%h_inv(gc%i_par(2), :), particle_set(i_atom)%r)
         atom_of_RI(bs_env%i_RI_start_from_atom(i_atom):bs_env%i_RI_end_from_atom(i_atom)) = i_atom
      END DO
      ALLOCATE (m_z(n_RI), s_z(n_RI))
      CALL gamma_corr_z_moments(qs_env, m_z, s_z)
      n_ea = 3*n_atom

      ! layouts: F (n_RI x n_ea, rows as M⁺), K_aa (n_ea x n_ea), K_Ta (n_ea x n_ea, rows (A,α))
      NULLIFY (struct_F, struct_aa, struct_Ta)
      CALL cp_fm_struct_create(struct_F, template_fmstruct=bs_env%fm_struct_RI_RI, ncol_global=n_ea)
      CALL cp_fm_struct_create(struct_aa, template_fmstruct=bs_env%fm_struct_RI_RI, &
                               nrow_global=n_ea, ncol_global=n_ea)
      struct_Ta => struct_aa

      ! 2. F_a = M⁺_c E_a, E_a(P, (A,k)) = {c_P, m_P, s_P}_k on the atom of P
      ALLOCATE (coef(n_RI, 3))
      coef(:, 1) = c(:)
      coef(:, 2) = m_z(:)
      coef(:, 3) = s_z(:)
      CALL cp_fm_create(fm_F_a, struct_F)
      CALL gamma_corr_minv_c_atom_columns(bs_env, coef, atom_of_RI, n_atom, fm_F_a)

      ! 3. K_aa,i = Σ_j c_ij K_aa(iω_j) (c_ij = w2t_ij) per output i and K_Ta(iω_j) per frequency
      !    j on their local elements
      CPASSERT(n_out <= n_w)
      ALLOCATE (fm_K_aa(n_out), fm_K_Ta(n_w), v_ab(n_w), v_ba(n_w))
      DO i_t = 1, n_w
         IF (i_t <= n_out) CALL cp_fm_create(fm_K_aa(i_t), struct_aa)
         CALL cp_fm_create(fm_K_Ta(i_t), struct_Ta)
      END DO
      CALL cp_fm_get_info(fm_K_aa(1), nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(dynamic, 4) &
!$OMP          SHARED(ncol_local, nrow_local, row_indices, col_indices, fm_K_aa, fm_K_Ta, bs_env, gc, &
!$OMP                 frac_atom, n_out, n_w, inv_A, inv_sqrt_A) &
!$OMP          PRIVATE(i_col, i_row, I_glob, J_glob, A_at, B_at, k, l, v_ab, v_ba, i_t)
      DO i_col = 1, ncol_local
         J_glob = col_indices(i_col)
         B_at = (J_glob - 1)/3 + 1
         l = MOD(J_glob - 1, 3) + 1
         DO i_row = 1, nrow_local
            I_glob = row_indices(i_row)
            A_at = (I_glob - 1)/3 + 1
            k = MOD(I_glob - 1, 3) + 1
            ! head block, symmetrized over the two orderings of the atom pair
            CALL head_element(A_at, B_at, k, l, v_ab)
            CALL head_element(B_at, A_at, l, k, v_ba)
            DO i_t = 1, n_out
               fm_K_aa(i_t)%local_data(i_row, i_col) = 0.5_dp*inv_A*SUM(gc%w2t(i_t, :)*(v_ab + v_ba))
            END DO
            ! wing block: row (A,α = k), column (B,l); average of the Ta and the transposed aT form
            CALL wing_element(A_at, B_at, k, l, v_ab, v_ba)
            DO i_t = 1, n_w
               fm_K_Ta(i_t)%local_data(i_row, i_col) = 0.5_dp*inv_sqrt_A*(v_ab(i_t) + v_ba(i_t))
            END DO
         END DO
      END DO
!$OMP END PARALLEL DO

      ! 4. H_i = Σ_j c_ij F_T(iω_j) K_Ta(iω_j)
      ALLOCATE (fm_H(n_out))
      DO i_t = 1, n_out
         CALL cp_fm_create(fm_H(i_t), struct_F, set_zero=.TRUE.)
      END DO
      CALL cp_fm_create(fm_F_T, struct_F)
      CALL cp_fm_create(fm_tmp, struct_F)
      DO k = 1, n_w
         ! F_T(iω_k) = M⁺_c E_T(iω_k), E_T(P, (A,α)) = T_Pα(iω_k) on the atom of P
         coef(:, 1:3) = gc%T_RI(:, 1:3, k)
         CALL gamma_corr_minv_c_atom_columns(bs_env, coef, atom_of_RI, n_atom, fm_F_T)
         CALL parallel_gemm('N', 'N', n_RI, n_ea, n_ea, 1.0_dp, fm_F_T, fm_K_Ta(k), 0.0_dp, fm_tmp)
         DO i_t = 1, n_out
            CALL cp_fm_scale_and_add(1.0_dp, fm_H(i_t), gc%w2t(i_t, k), fm_tmp)
         END DO
      END DO
      CALL cp_fm_release(fm_F_T)
      CALL cp_fm_release(fm_tmp)
      DO i_t = 1, n_w
         CALL cp_fm_release(fm_K_Ta(i_t))
      END DO

      ! 5. Y_i = ½ F_a K_aa,i + H_i,  W_f,i += Y_i F_aᵀ + F_a Y_iᵀ
      DO i_t = 1, n_out
         CALL parallel_gemm('N', 'N', n_RI, n_ea, n_ea, 0.5_dp, fm_F_a, fm_K_aa(i_t), 1.0_dp, fm_H(i_t))
         CALL cp_fm_release(fm_K_aa(i_t))
         CALL parallel_gemm('N', 'T', n_RI, n_RI, n_ea, 1.0_dp, fm_H(i_t), fm_F_a, 1.0_dp, &
                            fm_W_folded_time(i_t))
         CALL parallel_gemm('N', 'T', n_RI, n_RI, n_ea, 1.0_dp, fm_F_a, fm_H(i_t), 1.0_dp, &
                            fm_W_folded_time(i_t))
         CALL cp_fm_release(fm_H(i_t))
      END DO
      DEALLOCATE (fm_H, fm_K_aa, fm_K_Ta)
      CALL cp_fm_release(fm_F_a)
      CALL cp_fm_struct_release(struct_F)
      CALL cp_fm_struct_release(struct_aa)

      ! The correction is now inside W; its ingredients are dead.
      DEALLOCATE (gc%K_head, gc%K_wing, gc%T_RI)
      DEALLOCATE (gc%K_head1, gc%K_head2, gc%K_wing1)
      DEALLOCATE (gc%K_rem_head, gc%K_rem_wing)
      DEALLOCATE (c, frac_atom, atom_of_RI, m_z, s_z, coef, v_ab, v_ba)

      gc%wall_time = gc%wall_time + m_walltime() - start_time
      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T59,A,F7.1,A)') &
         'Computed Γ-point correction of W (2D slab),', 'Execution time', gc%wall_time, ' s'

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Table points and weights of the kernel at the minimum-image fractional displacement of
!>        atoms X − Y (layout of gamma_corr_tabulate: i_R = 1 + i_u + n i_v over [−1/2, 1/2]²):
!>        K(R_XY) = Σ_p wt_p K(idx_p), the product of the 1D stencils of gamma_corr_image_stencil
!>        (bilinear, or the average of the images ±1/2 per direction at a tie).
!> \param X first atom
!> \param Y second atom
!> \param n table points per direction
!> \param idx table indices
!> \param wt weights
! **************************************************************************************************
      SUBROUTINE pair_stencil(X, Y, n, idx, wt)
         INTEGER, INTENT(IN)                                :: X, Y, n
         INTEGER, DIMENSION(4), INTENT(OUT)                 :: idx
         REAL(KIND=dp), DIMENSION(4), INTENT(OUT)           :: wt

         INTEGER                                            :: a, b
         INTEGER, DIMENSION(2)                              :: i_u, i_v
         REAL(KIND=dp), DIMENSION(2)                        :: w_u, w_v

         CALL gamma_corr_image_stencil(frac_atom(1, X) - frac_atom(1, Y), n, i_u, w_u)
         CALL gamma_corr_image_stencil(frac_atom(2, X) - frac_atom(2, Y), n, i_v, w_v)
         DO b = 1, 2
            DO a = 1, 2
               idx(a + 2*(b - 1)) = 1 + i_u(a) + n*i_v(b)
               wt(a + 2*(b - 1)) = w_u(a)*w_v(b)
            END DO
         END DO
      END SUBROUTINE pair_stencil

! **************************************************************************************************
!> \brief Head kernel of coefficient types (k, l) for the atom pair (X, Y), at R_XY, per frequency
!>        (without the 1/A): c c: K_h + K^rem_h, c m / m c: −K_h1, m m: K_h2, c s / s c: K_h2/2.
!> \param X atom of the first function
!> \param Y atom of the second function
!> \param k coefficient type of the first (1 c, 2 m, 3 s)
!> \param l coefficient type of the second
!> \param v kernel per frequency
! **************************************************************************************************
      SUBROUTINE head_element(X, Y, k, l, v)
         INTEGER, INTENT(IN)                                :: X, Y, k, l
         REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: v

         INTEGER                                            :: cls_hi, cls_lo, i_pair, kl, p
         INTEGER, DIMENSION(4)                              :: idx
         REAL(KIND=dp), DIMENSION(4)                        :: wt

         v(:) = 0.0_dp
         kl = 10*MIN(k, l) + MAX(k, l)
         IF (kl == 23 .OR. kl == 33) RETURN
         ! K(R_XY) = Σ_p wt_p K(idx_p)
         CALL pair_stencil(X, Y, gamma_corr_n_tab_slab, idx, wt)
         DO p = 1, 4
            SELECT CASE (kl)
            CASE (11)
               v(:) = v(:) + wt(p)*gc%K_head(idx(p), :)
            CASE (12)
               v(:) = v(:) + wt(p)*gc%K_head1(idx(p), :)
            CASE (22, 13)
               v(:) = v(:) + wt(p)*gc%K_head2(idx(p), :)
            END SELECT
         END DO
         ! c m / m c: −K_h1
         IF (kl == 12) v(:) = -v(:)
         ! (s_P c_Q + c_P s_Q)/2: half of K_h2 in each of the c s and s c entries
         IF (kl == 13) v(:) = 0.5_dp*v(:)
         ! remainder outside the cell, charge-charge only, per pair of form-factor classes
         IF (kl == 11) THEN
            CALL pair_stencil(X, Y, gamma_corr_n_tab_rem, idx, wt)
            cls_lo = MIN(gc%atom_class(X), gc%atom_class(Y))
            cls_hi = MAX(gc%atom_class(X), gc%atom_class(Y))
            i_pair = cls_lo + cls_hi*(cls_hi - 1)/2
            DO p = 1, 4
               v(:) = v(:) + wt(p)*gc%K_rem_head(idx(p), :, i_pair)
            END DO
         END IF
      END SUBROUTINE head_element

! **************************************************************************************************
!> \brief Wing kernels (without 1/√A) of the element (T_X α, coefficient type l of atom Y), with the
!>        class of Y, in the Ta form and in the aT form of the transposed element (s: 0):
!>          Ta at R_XY: c: K_w,α + K^rem_w,α,     m: −K_w1,α
!>          aT at R_YX: c: −(K_w,α + K^rem_w,α),  m: +K_w1,α     (K^rem only for in-plane α)
!> \param X atom of T
!> \param Y atom of the coefficient
!> \param alpha Cartesian component of T
!> \param l coefficient type
!> \param v_ta Ta form per frequency
!> \param v_at aT form per frequency
! **************************************************************************************************
      SUBROUTINE wing_element(X, Y, alpha, l, v_ta, v_at)
         INTEGER, INTENT(IN)                                :: X, Y, alpha, l
         REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: v_ta, v_at

         v_ta(:) = 0.0_dp
         v_at(:) = 0.0_dp
         IF (l == 3) RETURN
         CALL wing_kernel(X, Y, Y, alpha, l, v_ta)
         CALL wing_kernel(Y, X, Y, alpha, l, v_at)
         v_at(:) = -v_at(:)
      END SUBROUTINE wing_element

! **************************************************************************************************
!> \brief Wing kernel at R_XY with the class of atom Z: c: K_w,α + K^rem_w,α, m: −K_w1,α.
!> \param X first atom of the displacement
!> \param Y second atom of the displacement
!> \param Z atom whose height / class selects the form factor
!> \param alpha Cartesian component
!> \param l coefficient type (1 c, 2 m)
!> \param v kernel per frequency
! **************************************************************************************************
      SUBROUTINE wing_kernel(X, Y, Z, alpha, l, v)
         INTEGER, INTENT(IN)                                :: X, Y, Z, alpha, l
         REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: v

         INTEGER                                            :: j_par, p
         INTEGER, DIMENSION(4)                              :: idx
         REAL(KIND=dp), DIMENSION(4)                        :: wt

         ! K(R_XY) = Σ_p wt_p K(idx_p)
         CALL pair_stencil(X, Y, gamma_corr_n_tab_slab, idx, wt)
         v(:) = 0.0_dp
         DO p = 1, 4
            IF (l == 1) THEN
               v(:) = v(:) + wt(p)*gc%K_wing(idx(p), alpha, :)
            ELSE
               v(:) = v(:) + wt(p)*gc%K_wing1(idx(p), alpha, :)
            END IF
         END DO
         ! m: −K_w1,α
         IF (l /= 1) v(:) = -v(:)
         ! remainder of the in-plane α = i_par(j_par), stored as component j_par
         j_par = FINDLOC(gc%i_par, alpha, DIM=1)
         IF (l == 1 .AND. j_par > 0) THEN
            CALL pair_stencil(X, Y, gamma_corr_n_tab_rem, idx, wt)
            DO p = 1, 4
               v(:) = v(:) + wt(p)*gc%K_rem_wing(idx(p), j_par, :, gc%atom_class(Z))
            END DO
         END IF
      END SUBROUTINE wing_kernel

   END SUBROUTINE gamma_corr_add_folded_to_W

! **************************************************************************************************
!> \brief Wire: adds the Γ-point correction to the folded W, fm_W_folded_time(i_t) = M⁺ W(iτ_t) M⁺,
!>
!>          ΔW_PQ(iω) = (1/L)  [ c_P c_Q K_1 + (π̂_P c_Q + c_P π̂_Q) K_2 + π̂_P π̂_Q K_3 ]
!>                    + (1/√L) [ (T_P c_Q − c_P T_Q) K_4 + (T_P π̂_Q − π̂_P T_Q) K_5 ] ,
!>
!>        K_i = K_i(R_PQ, iω) (gamma_corr_tabulate_wire) at the minimum-image displacement R_PQ
!>        along the wire of the atoms of P and Q, T_P = T_RI(P, i_wire, iω). Per frequency, written as
!>        ΔW = E K Eᵀ with the per-atom coefficient columns E = [c | π̂(iω) | T(iω)], folded as
!>        M⁺_c ΔW M⁺_c = F K Fᵀ (F = M⁺_c E) and transformed to the outputs i of the frequency set
!>        (τ points with w2t = γ̃^cos, or ω = 0 with w2t = 1),
!>
!>          W_f,i += Σ_k w2t_ik F(iω_k) K(iω_k) F(iω_k)ᵀ .
!> \param bs_env band-structure environment; uses and releases the wire data of gc
!> \param qs_env QS environment, for the atom positions
!> \param fm_W_folded_time M⁺ W_i M⁺ per output i (SIZE(gc%w2t, 1)); the folded correction is added
! **************************************************************************************************
   SUBROUTINE gamma_corr_add_folded_to_W_wire(bs_env, qs_env, fm_W_folded_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: fm_W_folded_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_add_folded_to_W_wire'

      INTEGER :: A_at, B_at, handle, i_atom, i_col, i_row, i_t, i_w, I_glob, J_glob, k, l, n_atom, &
                 n_ea, n_out, n_RI, n_tab, ncol_local, nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_RI
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: inv_L, inv_sqrt_L, start_time
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: s_atom
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: coef
      TYPE(cp_fm_struct_type), POINTER                   :: struct_aa, struct_F
      TYPE(cp_fm_type)                                   :: fm_dW, fm_F, fm_K, fm_tmp
      TYPE(gamma_corr_type), POINTER                     :: gc
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)
      start_time = m_walltime()

      gc => bs_env%gamma_corr
      CPASSERT(gc%wire)
      CPASSERT(ALLOCATED(gc%K_wire) .AND. ALLOCATED(gc%pi_hat))
      CPASSERT(ALLOCATED(gc%T_RI))
      n_RI = bs_env%n_RI
      ! outputs i of the frequency set (τ points, or ω = 0)
      n_out = SIZE(gc%w2t, 1)
      n_tab = SIZE(gc%K_wire, 1)
      inv_L = 1.0_dp/gc%measure
      inv_sqrt_L = 1.0_dp/SQRT(gc%measure)

      ! fractional position s = x_A/L along the wire (a_{i_wire} ∥ ê_{i_wire}) and the atom of every
      ! RI function
      NULLIFY (particle_set)
      CALL get_qs_env(qs_env, particle_set=particle_set)
      n_atom = SIZE(particle_set)
      ALLOCATE (s_atom(n_atom), atom_of_RI(n_RI))
      DO i_atom = 1, n_atom
         s_atom(i_atom) = particle_set(i_atom)%r(gc%i_wire)*inv_L
         atom_of_RI(bs_env%i_RI_start_from_atom(i_atom):bs_env%i_RI_end_from_atom(i_atom)) = i_atom
      END DO
      n_ea = 3*n_atom

      ! layouts: F (n_RI x n_ea, rows as M⁺), K (n_ea x n_ea), ΔW_f (n_RI x n_RI)
      NULLIFY (struct_F, struct_aa)
      CALL cp_fm_struct_create(struct_F, template_fmstruct=bs_env%fm_struct_RI_RI, ncol_global=n_ea)
      CALL cp_fm_struct_create(struct_aa, template_fmstruct=bs_env%fm_struct_RI_RI, &
                               nrow_global=n_ea, ncol_global=n_ea)
      CALL cp_fm_create(fm_F, struct_F)
      CALL cp_fm_create(fm_tmp, struct_F)
      CALL cp_fm_create(fm_K, struct_aa)
      CALL cp_fm_create(fm_dW, bs_env%fm_struct_RI_RI)
      CALL cp_fm_get_info(fm_K, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)

      ! coefficient types k = 1 c (charges c = |c| ĉ), 2 π̂(iω), 3 T(iω) = T_RI(:, i_wire, iω)
      ALLOCATE (coef(n_RI, 3))
      coef(:, 1) = gc%charge_norm*gc%charge(:)

      DO i_w = 1, gc%n_w
         ! F(iω) = M⁺_c E(iω), E(P, (A,k)) = {c_P, π̂_P(iω), T_P(iω)}_k on the atom A of P
         coef(:, 2) = gc%pi_hat(:, i_w)
         coef(:, 3) = gc%T_RI(:, gc%i_wire, i_w)
         CALL gamma_corr_minv_c_atom_columns(bs_env, coef, atom_of_RI, n_atom, fm_F)

         ! K(iω), row (A,k), column (B,l), symmetrized over the two orderings of the atom pair
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(static) &
!$OMP          SHARED(ncol_local, nrow_local, row_indices, col_indices, fm_K, i_w) &
!$OMP          PRIVATE(i_col, i_row, I_glob, J_glob, A_at, B_at, k, l)
         DO i_col = 1, ncol_local
            J_glob = col_indices(i_col)
            B_at = (J_glob - 1)/3 + 1
            l = MOD(J_glob - 1, 3) + 1
            DO i_row = 1, nrow_local
               I_glob = row_indices(i_row)
               A_at = (I_glob - 1)/3 + 1
               k = MOD(I_glob - 1, 3) + 1
               fm_K%local_data(i_row, i_col) = 0.5_dp*(kernel_element(A_at, B_at, k, l, i_w) + &
                                                       kernel_element(B_at, A_at, l, k, i_w))
            END DO
         END DO
!$OMP END PARALLEL DO

         ! ΔW_f(iω) = F K Fᵀ = M⁺_c ΔW(iω) M⁺_c
         CALL parallel_gemm('N', 'N', n_RI, n_ea, n_ea, 1.0_dp, fm_F, fm_K, 0.0_dp, fm_tmp)
         CALL parallel_gemm('N', 'T', n_RI, n_RI, n_ea, 1.0_dp, fm_tmp, fm_F, 0.0_dp, fm_dW)

         ! W_f,i += w2t_ik ΔW_f(iω_k)
         DO i_t = 1, n_out
            CALL cp_fm_scale_and_add(1.0_dp, fm_W_folded_time(i_t), gc%w2t(i_t, i_w), fm_dW)
         END DO
      END DO

      CALL cp_fm_release(fm_F)
      CALL cp_fm_release(fm_tmp)
      CALL cp_fm_release(fm_K)
      CALL cp_fm_release(fm_dW)
      CALL cp_fm_struct_release(struct_F)
      CALL cp_fm_struct_release(struct_aa)

      ! The correction is now inside W; its ingredients are dead.
      DEALLOCATE (gc%K_wire, gc%pi_hat, gc%C_eff, gc%profile, gc%T_RI)
      DEALLOCATE (s_atom, atom_of_RI, coef)

      gc%wall_time = gc%wall_time + m_walltime() - start_time
      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T59,A,F7.1,A)') &
         'Computed Γ-point correction of W (1D wire),', 'Execution time', gc%wall_time, ' s'

      CALL timestop(handle)

   CONTAINS

! **************************************************************************************************
!> \brief Kernel entry of row (X, k), column (Y, l) of K(iω) (types 1 c, 2 π̂, 3 T), at
!>        R_XY = x_X − x_Y, linearly interpolated in the minimum-image fractional displacement:
!>          c c: K_1/L,   c π̂, π̂ c: K_2/L,   π̂ π̂: K_3/L,   T c: +K_4/√L,   c T: −K_4/√L,
!>          T π̂: +K_5/√L,   π̂ T: −K_5/√L,   T T: 0 .
!> \param X atom of the row
!> \param Y atom of the column
!> \param k coefficient type of the row
!> \param l coefficient type of the column
!> \param iw frequency index
!> \return the entry
! **************************************************************************************************
      FUNCTION kernel_element(X, Y, k, l, iw) RESULT(v)
         INTEGER, INTENT(IN)                                :: X, Y, k, l, iw
         REAL(KIND=dp)                                      :: v

         INTEGER                                            :: i_kern
         INTEGER, DIMENSION(2)                              :: i_u
         REAL(KIND=dp), DIMENSION(2)                        :: w_u

         ! table column of the pair type
         SELECT CASE (10*k + l)
         CASE (11)
            i_kern = 1
         CASE (12, 21)
            i_kern = 2
         CASE (22)
            i_kern = 3
         CASE (13, 31)
            i_kern = 4
         CASE (23, 32)
            i_kern = 5
         CASE DEFAULT
            v = 0.0_dp
            RETURN
         END SELECT
         ! K(R_XY) = Σ_p w_p K(1 + i_p) at du = s_X − s_Y (minimum image, ties averaged)
         CALL gamma_corr_image_stencil(s_atom(X) - s_atom(Y), n_tab, i_u, w_u)
         v = w_u(1)*gc%K_wire(i_u(1) + 1, i_kern, iw) + w_u(2)*gc%K_wire(i_u(2) + 1, i_kern, iw)
         ! 1/L for the even kernels, ±1/√L for the odd ones (+ with T in the row)
         SELECT CASE (10*k + l)
         CASE (11, 12, 21, 22)
            v = v*inv_L
         CASE (31, 32)
            v = v*inv_sqrt_L
         CASE DEFAULT
            v = -v*inv_sqrt_L
         END SELECT
      END FUNCTION kernel_element

   END SUBROUTINE gamma_corr_add_folded_to_W_wire

! **************************************************************************************************
!> \brief F = M⁺_c E for a block-sparse E whose column (A, k) (index n_k(A−1) + k) holds coef(P, k)
!>        on the rows P of atom A only; F must have the row layout of M⁺_c:
!>          F(:, (A,k)) = Σ_{P∈A} M⁺_c(:, P) coef(P, k)
!> \param bs_env band-structure environment, for M⁺_c (gamma_corr_minv_c)
!> \param coef per-function coefficients, (n_RI, n_k), replicated
!> \param atom_of_RI atom of every RI function
!> \param n_atom number of atoms
!> \param fm_F result, n_RI x n_k n_atom
! **************************************************************************************************
   SUBROUTINE gamma_corr_minv_c_atom_columns(bs_env, coef, atom_of_RI, n_atom, fm_F)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: coef
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_RI
      INTEGER, INTENT(IN)                                :: n_atom
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_F

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_minv_c_atom_columns'
      INTEGER, PARAMETER                                 :: chunk = 2048, row_blk = 256

      INTEGER :: c0, c1, handle, i_blk, i_col, j_col, jc, k, n_blk, n_e, n_k, ncol_F, ncol_local, &
                 nrow_F, nrow_local, P, r0, r1
      INTEGER, DIMENSION(:), POINTER                     :: col_F, col_indices, row_F, row_indices
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: buf
      TYPE(cp_fm_type), POINTER                          :: fm_Minv_c
      TYPE(mp_comm_type)                                 :: comm_row

      CALL timeset(routineN, handle)
      fm_Minv_c => gamma_corr_minv_c(bs_env)
      n_k = SIZE(coef, 2)
      n_e = n_k*n_atom

      CALL cp_fm_get_info(fm_Minv_c, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      CALL cp_fm_get_info(fm_F, nrow_local=nrow_F, ncol_local=ncol_F, row_indices=row_F, &
                          col_indices=col_F)
      CPASSERT(nrow_F == nrow_local)
      CPASSERT(ALL(row_F(1:nrow_local) == row_indices(1:nrow_local)))

      ! ranks sharing a process row hold the same rows of M⁺ and of F
      CALL comm_row%from_split(fm_Minv_c%matrix_struct%para_env, &
                               fm_Minv_c%matrix_struct%context%mepos(1), &
                               fm_Minv_c%matrix_struct%context%mepos(2))

      ! (M⁺ E) by column chunks of F
      DO c0 = 1, n_e, chunk
         c1 = MIN(c0 + chunk - 1, n_e)
         ALLOCATE (buf(nrow_local, c0:c1))
         buf(:, :) = 0.0_dp
         ! buf(:, (A,k)) = Σ_{P∈A} coef(P, k) M⁺(:, P) on the local rows; the threads split the rows
         ! (several P add into the same column)
         n_blk = (nrow_local + row_blk - 1)/row_blk
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(static) PRIVATE(i_blk, r0, r1, i_col, P, k, jc) &
!$OMP          SHARED(n_blk, nrow_local, ncol_local, col_indices, n_k, atom_of_RI, c0, c1, coef, &
!$OMP                 buf, fm_Minv_c)
         DO i_blk = 1, n_blk
            r0 = (i_blk - 1)*row_blk + 1
            r1 = MIN(i_blk*row_blk, nrow_local)
            DO i_col = 1, ncol_local
               P = col_indices(i_col)
               DO k = 1, n_k
                  jc = n_k*(atom_of_RI(P) - 1) + k
                  IF (jc < c0 .OR. jc > c1) CYCLE
                  IF (coef(P, k) == 0.0_dp) CYCLE
                  buf(r0:r1, jc) = buf(r0:r1, jc) + &
                                   coef(P, k)*fm_Minv_c%local_data(r0:r1, i_col)
               END DO
            END DO
         END DO
!$OMP END PARALLEL DO
         CALL comm_row%sum(buf)
         DO j_col = 1, ncol_F
            jc = col_F(j_col)
            IF (jc < c0 .OR. jc > c1) CYCLE
            fm_F%local_data(1:nrow_local, j_col) = buf(:, jc)
         END DO
         DEALLOCATE (buf)
      END DO
      CALL comm_row%free()

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_minv_c_atom_columns

! **************************************************************************************************
!> \brief Bulk cell: head, head-dipole and wing corrections of the Γ-point as orbital-diagonal
!>        shifts ΔΣ^c_n(±i|τ|) (dynamic) or ΔΣ^c_n(iω = 0) (static COHSEX, gc%static), from the
!>        orbital-pair kernel at the correction frequencies ω_k of gamma_corr_init
!>
!>          Ŵ_nm(iω) = w(iω) δ_nm + Σ_αβ B_αβ(iω) d_nm,α d_nm,β − 2√Ω Σ_αβ A_αβ(iω) V_nm,α(iω) d_nm,β
!>                   + Ω Σ_αβ A_αβ(iω) V_nm,α(iω) V_nm,β(iω),
!>
!>        with w, A and B of gamma_corr_direction_coefficients (the B term only without TAIL_3D),
!>        the dipoles d_nm = ⟨n|[H,r]|m⟩/(ε_n − ε_m) (zero in degenerate manifolds, clipped to
!>        |d_nm| ≤ 1/q_max) and the wing potential V_nm,α = Σ_ℓ ψ_n(r_ℓ) ψ_m(r_ℓ) w̃_ℓα, w̃ = Z M⁺_c T.
!>        Dynamic, with Ŵ(iτ_t) = Σ_k w2t_tk Ŵ(iω_k) (cosine transform of the minimax grid),
!>
!>          ΔΣ^c_n(−i|τ|) = −Σ_{m occ} e^{−|τ|(ε_F − ε_m)} Ŵ_nm(iτ),
!>          ΔΣ^c_n(+i|τ|) = +Σ_{m vir} e^{−|τ|(ε_m − ε_F)} Ŵ_nm(iτ).
!>
!>        Without the RI-RS grid, V_nm,α = [Cᵀ Ω^α C]_nm with the AO matrix of the caller,
!>
!>          Ω^α_µν(iω) = Σ_Q (µν|Q)_m [M⁺_c T(iω)]_Qα .
!>
!>        Static COHSEX (single frequency ω = 0; τ → 0 limit of both branches):
!>
!>          ΔΣ^c_n(iω = 0) = ½ Σ_m sgn(ε_m − ε_F) Ŵ_nm(iω = 0) .
!> \param bs_env band-structure environment: head potential w, tensors A and B, T_RI, q_max,
!>        MOs, levels and (without mat_wing_ao) the grid maps Φ = mat_phi_mu_l, Z = mat_Z_lP
!> \param dSigma ΔΣ^c_n(±i|τ_j|), (n_mo, n_t, sector 1 = + / 2 = −, n_spin); allocated here;
!>        dynamic mode only
!> \param mat_wing_ao Ω^α_µν(iω_k), (3, gc%n_w), AO x AO, any DBCSR symmetry; replaces the grid
!>        route
!> \param dSigma_static ΔΣ^c_n(iω = 0), (n_mo, n_spin); allocated here; static mode only
! **************************************************************************************************
   SUBROUTINE gamma_corr_sigma_shifts(bs_env, dSigma, mat_wing_ao, dSigma_static)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :), INTENT(OUT), OPTIONAL    :: dSigma
      TYPE(dbcsr_p_type), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: mat_wing_ao
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT), OPTIONAL                           :: dSigma_static

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_sigma_shifts'
      REAL(KIND=dp), PARAMETER                           :: eps_degenerate = 1.0E-5_dp

      INTEGER                                            :: handle, i_col, i_dir, i_row, i_sector, &
                                                            i_spin, i_t, i_w, j_dir, m, n, n_ao, &
                                                            n_grid, n_mo, n_occ, n_out, n_RI, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: d_max, d_norm, delta, sign_m, sqrt_V, &
                                                            start_time, tau, tau_E, w_hat
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: g_branch, y_loc
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: u_RI, w_grid
      REAL(KIND=dp), DIMENSION(3)                        :: d_nm, v_nm
      TYPE(cp_fm_struct_type), POINTER                   :: struct_mo_mo
      TYPE(cp_fm_type)                                   :: fm_ao_ao, fm_ao_mo, fm_What
      TYPE(cp_fm_type), DIMENSION(3)                     :: fm_d, fm_V
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: moments
      TYPE(dbcsr_type)                                   :: mat_Omega, mat_phi_scaled
      TYPE(gamma_corr_type), POINTER                     :: gc

      CALL timeset(routineN, handle)
      start_time = m_walltime()

      gc => bs_env%gamma_corr
      CPASSERT(gc%ready .AND. gc%bulk)
      CPASSERT(ALLOCATED(gc%head_pot_freq))
      CPASSERT(ALLOCATED(gc%T_RI) .AND. ALLOCATED(gc%A_wing))
      ! dynamic: ΔΣ^c(±i|τ|) only; static: ΔΣ^c(iω = 0) only
      CPASSERT(PRESENT(dSigma) .NEQV. gc%static)
      CPASSERT(PRESENT(dSigma_static) .EQV. gc%static)
      n_ao = bs_env%n_ao
      n_RI = bs_env%n_RI
      ! outputs of the frequency set: the τ points (dynamic) or ω = 0 (static)
      n_out = SIZE(gc%w2t, 1)
      n_mo = bs_env%n_mo_retained
      IF (n_mo <= 0) n_mo = n_ao
      n_grid = 0
      IF (PRESENT(mat_wing_ao)) THEN
         CPASSERT(SIZE(mat_wing_ao, 1) == 3)
         CPASSERT(SIZE(mat_wing_ao, 2) == gc%n_w)
      ELSE
         n_grid = bs_env%ri_rs%n_grid_points
      END IF
      ! √Ω of the prefactor 2√Ω of the wing-dipole term (Ω = gc%measure)
      sqrt_V = SQRT(gc%measure)

      ! Work matrices: n_MO x n_MO for d, V and Ŵ; n_AO x n_AO and n_AO x n_MO intermediates
      NULLIFY (struct_mo_mo)
      CALL cp_fm_struct_create(struct_mo_mo, &
                               context=bs_env%fm_mo_coeff_Gamma(1)%matrix_struct%context, &
                               para_env=bs_env%fm_mo_coeff_Gamma(1)%matrix_struct%para_env, &
                               nrow_global=n_mo, ncol_global=n_mo)
      DO i_dir = 1, 3
         CALL cp_fm_create(fm_d(i_dir), struct_mo_mo)
         CALL cp_fm_create(fm_V(i_dir), struct_mo_mo)
      END DO
      CALL cp_fm_create(fm_What, struct_mo_mo)
      CALL cp_fm_create(fm_ao_ao, bs_env%fm_s_Gamma%matrix_struct)
      CALL cp_fm_create(fm_ao_mo, bs_env%fm_mo_coeff_Gamma(1)%matrix_struct)
      CALL cp_fm_get_info(fm_What, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      ALLOCATE (g_branch(n_mo), y_loc(n_mo))
      IF (PRESENT(dSigma)) ALLOCATE (dSigma(n_mo, n_out, 2, bs_env%n_spin))
      IF (PRESENT(dSigma_static)) THEN
         ALLOCATE (dSigma_static(n_mo, bs_env%n_spin))
         dSigma_static(:, :) = 0.0_dp
      END IF

      IF (.NOT. PRESENT(mat_wing_ao)) THEN
         ALLOCATE (u_RI(n_RI, 3), w_grid(n_grid, 3))
         ! Scratch and result matrices of Φᵀ diag(w̃_α) Φ
         CALL dbcsr_create(mat_phi_scaled, template=bs_env%ri_rs%mat_phi_mu_l)
         CALL dbcsr_create(mat_Omega, template=bs_env%mat_ao_ao%matrix)
      END IF

      ! [H, r^α] in the AO basis, shared by the spins (built once in create_and_init_bs_env_for_gw,
      ! before the SCF environment is released).
      moments => bs_env%gamma_corr%mat_commutator
      CPASSERT(ASSOCIATED(moments))

      ! d_nm needs the Kohn-Sham eigenvalues of the H in the commutator: copy them on the first call,
      ! before evGW0 replaces eigenval_scf_Gamma by QP energies (g_m(τ) uses the current ones)
      IF (.NOT. ALLOCATED(gc%eigenval_dipole)) THEN
         ALLOCATE (gc%eigenval_dipole, SOURCE=bs_env%eigenval_scf_Gamma)
      END IF

      DO i_spin = 1, bs_env%n_spin
         n_occ = bs_env%n_occ(i_spin)

         ! ---------------------------------------------------------------------------------
         ! 1. Dipoles d_nm = ⟨n|[H,r^α]|m⟩/(ε_n − ε_m) of the retained MOs, clipped to |d_nm| ≤ 1/q_max
         ! ---------------------------------------------------------------------------------
         DO i_dir = 1, 3
            CALL cp_fm_set_all(fm_ao_ao, 0.0_dp)
            CALL copy_dbcsr_to_fm(moments(i_dir)%matrix, fm_ao_ao)
            CALL parallel_gemm('N', 'N', n_ao, n_mo, n_ao, 1.0_dp, fm_ao_ao, &
                               bs_env%fm_mo_coeff_Gamma(i_spin), 0.0_dp, fm_ao_mo)
            CALL parallel_gemm('T', 'N', n_mo, n_mo, n_ao, 1.0_dp, &
                               bs_env%fm_mo_coeff_Gamma(i_spin), fm_ao_mo, 0.0_dp, fm_d(i_dir))
            DO i_col = 1, ncol_local
               m = col_indices(i_col)
               DO i_row = 1, nrow_local
                  n = row_indices(i_row)
                  ! Kohn-Sham ε_n − ε_m (frozen at the first call); d_nm = 0 for degenerate pairs
                  delta = gc%eigenval_dipole(n, i_spin) - gc%eigenval_dipole(m, i_spin)
                  IF (ABS(delta) > eps_degenerate) THEN
                     fm_d(i_dir)%local_data(i_row, i_col) = fm_d(i_dir)%local_data(i_row, i_col)/delta
                  ELSE
                     fm_d(i_dir)%local_data(i_row, i_col) = 0.0_dp
                  END IF
               END DO
            END DO
         END DO
         ! Clip |d_nm| at d_max = 1/q_max along the direction of d_nm.
         d_max = 1.0_dp/gc%q_max
         DO i_col = 1, ncol_local
            DO i_row = 1, nrow_local
               d_norm = SQRT(fm_d(1)%local_data(i_row, i_col)**2 + fm_d(2)%local_data(i_row, i_col)**2 + &
                             fm_d(3)%local_data(i_row, i_col)**2)
               IF (d_norm > d_max) THEN
                  DO i_dir = 1, 3
                     fm_d(i_dir)%local_data(i_row, i_col) = fm_d(i_dir)%local_data(i_row, i_col)*d_max/d_norm
                  END DO
               END IF
            END DO
         END DO

         IF (PRESENT(dSigma)) dSigma(:, :, :, i_spin) = 0.0_dp
         DO i_w = 1, gc%n_w
            ! ------------------------------------------------------------------------------
            ! 2. Wing potential on the grid, w̃_ℓα = Σ_Q Z_ℓQ [M⁺_c T(iω)]_Qα, and its orbital
            !    matrix V_nm,α = Σ_ℓ ψ_n(r_ℓ) ψ_m(r_ℓ) w̃_ℓα = [Cᵀ (Φᵀ diag(w̃_α) Φ) C]_nm.
            ! ------------------------------------------------------------------------------
            ! u = M⁺_c T(iω), replicated n_RI x 3
            IF (.NOT. PRESENT(mat_wing_ao)) THEN
               CALL gamma_corr_minv_c_rep(bs_env, gc%T_RI(:, :, i_w), u_RI)
               CALL gamma_corr_project_RI_to_grid(bs_env, u_RI, w_grid)
            END IF
            DO i_dir = 1, 3
               CALL cp_fm_set_all(fm_ao_ao, 0.0_dp)
               IF (PRESENT(mat_wing_ao)) THEN
                  ! Ω^α_µν = Σ_Q (µν|Q)_m u_Qα from the caller
                  CALL copy_dbcsr_to_fm(mat_wing_ao(i_dir, i_w)%matrix, fm_ao_ao)
               ELSE
                  CALL dbcsr_copy(mat_phi_scaled, bs_env%ri_rs%mat_phi_mu_l)
                  CALL dbcsr_scale_by_vector(mat_phi_scaled, w_grid(:, i_dir), side='left')
                  CALL dbcsr_multiply('T', 'N', 1.0_dp, mat_phi_scaled, bs_env%ri_rs%mat_phi_mu_l, &
                                      0.0_dp, mat_Omega, filter_eps=bs_env%eps_filter)
                  CALL copy_dbcsr_to_fm(mat_Omega, fm_ao_ao)
               END IF
               CALL parallel_gemm('N', 'N', n_ao, n_mo, n_ao, 1.0_dp, fm_ao_ao, &
                                  bs_env%fm_mo_coeff_Gamma(i_spin), 0.0_dp, fm_ao_mo)
               CALL parallel_gemm('T', 'N', n_mo, n_mo, n_ao, 1.0_dp, &
                                  bs_env%fm_mo_coeff_Gamma(i_spin), fm_ao_mo, 0.0_dp, fm_V(i_dir))
            END DO

            ! ------------------------------------------------------------------------------
            ! 3. Ŵ_nm(iω) on the local elements.
            ! ------------------------------------------------------------------------------
            DO i_col = 1, ncol_local
               m = col_indices(i_col)
               DO i_row = 1, nrow_local
                  n = row_indices(i_row)
                  DO i_dir = 1, 3
                     d_nm(i_dir) = fm_d(i_dir)%local_data(i_row, i_col)
                     v_nm(i_dir) = fm_V(i_dir)%local_data(i_row, i_col)
                  END DO
                  w_hat = 0.0_dp
                  DO j_dir = 1, 3
                     DO i_dir = 1, 3
                        ! B:dd − 2√Ω A:Vd + Ω A:VV (the body screens the pair dipole, d → d − √Ω V);
                        ! with TAIL_3D, B:dd is part of the sphere-tail term in W
                        IF (.NOT. gc%tail_3d) THEN
                           w_hat = w_hat + gc%B_hd(i_dir, j_dir, i_w)*d_nm(i_dir)*d_nm(j_dir)
                        END IF
                        w_hat = w_hat - &
                                2.0_dp*sqrt_V*gc%A_wing(i_dir, j_dir, i_w)*v_nm(i_dir)*d_nm(j_dir) + &
                                gc%measure*gc%A_wing(i_dir, j_dir, i_w)*v_nm(i_dir)*v_nm(j_dir)
                     END DO
                  END DO
                  IF (n == m) w_hat = w_hat + gc%head_pot_freq(i_w)
                  fm_What%local_data(i_row, i_col) = w_hat
               END DO
            END DO

            ! ------------------------------------------------------------------------------
            ! 4. Static COHSEX (single frequency ω = 0), g_m = 1 in both branches:
            !      ΔΣ_n(iω=0) = ½ Σ_m sgn(ε_m − ε_F) Ŵ_nm(iω=0)
            ! ------------------------------------------------------------------------------
            IF (gc%static) THEN
               y_loc(:) = 0.0_dp
               DO i_col = 1, ncol_local
                  m = col_indices(i_col)
                  sign_m = MERGE(1.0_dp, -1.0_dp, m > n_occ)
                  DO i_row = 1, nrow_local
                     n = row_indices(i_row)
                     y_loc(n) = y_loc(n) + sign_m*fm_What%local_data(i_row, i_col)
                  END DO
               END DO
               CALL bs_env%para_env%sum(y_loc)
               dSigma_static(:, i_spin) = dSigma_static(:, i_spin) + 0.5_dp*y_loc(:)
               CYCLE
            END IF

            ! ------------------------------------------------------------------------------
            ! 5. Dynamic: branch sums per time point, with g_m(τ) = e^{−|τ(ε_m − ε_F)|}:
            !      ΔΣ_n(+i|τ_t|) += w2t_tw Σ_{m vir} g_m Ŵ_nm(iω_w)   (sector 1)
            !      ΔΣ_n(−i|τ_t|) −= w2t_tw Σ_{m occ} g_m Ŵ_nm(iω_w)   (sector 2)
            ! ------------------------------------------------------------------------------
            DO i_t = 1, n_out
               tau = bs_env%time_frequency_grid%imaginary_time(i_t)
               DO i_sector = 1, 2
                  DO m = 1, n_mo
                     g_branch(m) = 0.0_dp
                     IF ((i_sector == 1 .AND. m > n_occ) .OR. (i_sector == 2 .AND. m <= n_occ)) THEN
                        tau_E = ABS(tau*(bs_env%eigenval_scf_Gamma(m, i_spin) - bs_env%e_fermi(i_spin)))
                        IF (tau_E < stabilize_exp) g_branch(m) = EXP(-tau_E)
                     END IF
                  END DO
                  y_loc(:) = 0.0_dp
                  DO i_col = 1, ncol_local
                     m = col_indices(i_col)
                     IF (g_branch(m) == 0.0_dp) CYCLE
                     DO i_row = 1, nrow_local
                        n = row_indices(i_row)
                        y_loc(n) = y_loc(n) + fm_What%local_data(i_row, i_col)*g_branch(m)
                     END DO
                  END DO
                  CALL bs_env%para_env%sum(y_loc)
                  dSigma(:, i_t, i_sector, i_spin) = dSigma(:, i_t, i_sector, i_spin) + &
                                                     MERGE(1.0_dp, -1.0_dp, i_sector == 1)* &
                                                     gc%w2t(i_t, i_w)*y_loc(:)
               END DO
            END DO
         END DO ! i_w
      END DO ! i_spin

      IF (.NOT. PRESENT(mat_wing_ao)) THEN
         CALL dbcsr_release(mat_phi_scaled)
         CALL dbcsr_release(mat_Omega)
         DEALLOCATE (u_RI, w_grid)
      END IF
      DO i_dir = 1, 3
         CALL cp_fm_release(fm_d(i_dir))
         CALL cp_fm_release(fm_V(i_dir))
      END DO
      CALL cp_fm_release(fm_What)
      CALL cp_fm_release(fm_ao_ao)
      CALL cp_fm_release(fm_ao_mo)
      CALL cp_fm_struct_release(struct_mo_mo)
      DEALLOCATE (g_branch, y_loc)
      ! head_pot_*, A_wing, B_hd, T_RI and eigenval_dipole stay allocated for the next evGW0 iteration

      ! One timing line for the whole 3D correction (maps, response, tensors, tail, ΔΣ^c)
      gc%wall_time = gc%wall_time + m_walltime() - start_time
      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T59,A,F7.1,A)') &
         'Computed Γ-point correction of W (3D bulk),', 'Execution time', gc%wall_time, ' s'

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_sigma_shifts

! **************************************************************************************************
!> \brief w_ℓα = Σ_Q Z_ℓQ u_Qα for a three-column RI quantity (the transpose of
!>        gamma_corr_project_grid_to_RI), by walking the local blocks of Z.
!> \param bs_env band-structure environment, for mat_Z_lP and the communicator
!> \param u_RI u_Qα, replicated, n_RI x 3
!> \param w_grid result, replicated over grid rows, n_grid x 3
! **************************************************************************************************
   SUBROUTINE gamma_corr_project_RI_to_grid(bs_env, u_RI, w_grid)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: u_RI
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: w_grid

      INTEGER                                            :: col, col_start, n_col, n_row, row, &
                                                            row_start
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      w_grid(:, :) = 0.0_dp
      CALL dbcsr_iterator_start(iter, bs_env%ri_rs%mat_Z_lP)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block, &
                                        row_offset=row_start, col_offset=col_start)
         n_row = SIZE(block, 1)
         n_col = SIZE(block, 2)
         w_grid(row_start:row_start + n_row - 1, :) = w_grid(row_start:row_start + n_row - 1, :) + &
                                                      MATMUL(block, u_RI(col_start:col_start + n_col - 1, :))
      END DO
      CALL dbcsr_iterator_stop(iter)
      CALL bs_env%para_env%sum(w_grid)

   END SUBROUTINE gamma_corr_project_RI_to_grid

! **************************************************************************************************
!> \brief Adds an orbital-diagonal shift to an AO matrix (Cᵀ S C = 1, so ⟨n|ΔΣ|n⟩ = shift_n),
!>
!>          fm_ao_µν += Σ_{n ≤ n_mo} (S C)_µn shift_n (S C)_νn .
!> \param bs_env band-structure environment, for S = fm_s_Gamma and C = fm_mo_coeff_Gamma
!> \param i_spin spin channel of C
!> \param shift shift_n, n = 1 .. n_mo (n_mo = n_mo_retained, n_ao if ≤ 0)
!> \param fm_ao n_ao x n_ao matrix in the layout of fm_s_Gamma, updated in place
!> \param fm_SC S C of spin i_spin, if already built by the caller; built here otherwise
! **************************************************************************************************
   SUBROUTINE gamma_corr_add_mo_diag_to_ao(bs_env, i_spin, shift, fm_ao, fm_SC)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: shift
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_ao
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: fm_SC

      CHARACTER(LEN=*), PARAMETER :: routineN = 'gamma_corr_add_mo_diag_to_ao'

      INTEGER                                            :: handle, n_ao, n_mo
      TYPE(cp_fm_type)                                   :: fm_SC_own

      CALL timeset(routineN, handle)

      n_ao = bs_env%n_ao
      n_mo = bs_env%n_mo_retained
      IF (n_mo <= 0) n_mo = n_ao
      CPASSERT(SIZE(shift) >= n_mo)

      IF (PRESENT(fm_SC)) THEN
         CALL add_SC_diag_SCt(n_ao, n_mo, shift, fm_SC, fm_ao)
      ELSE
         ! S C
         CALL cp_fm_create(fm_SC_own, bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct)
         CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, bs_env%fm_s_Gamma, &
                            bs_env%fm_mo_coeff_Gamma(i_spin), 0.0_dp, fm_SC_own)
         CALL add_SC_diag_SCt(n_ao, n_mo, shift, fm_SC_own, fm_ao)
         CALL cp_fm_release(fm_SC_own)
      END IF

      CALL timestop(handle)

   END SUBROUTINE gamma_corr_add_mo_diag_to_ao

! **************************************************************************************************
!> \brief fm_ao_µν += Σ_{n ≤ n_mo} (S C)_µn shift_n (S C)_νn for a given S C.
!> \param n_ao number of AO functions
!> \param n_mo number of shifted orbitals
!> \param shift shift_n, n = 1 .. n_mo
!> \param fm_SC S C (n_ao x n_ao)
!> \param fm_ao n_ao x n_ao matrix, updated in place
! **************************************************************************************************
   SUBROUTINE add_SC_diag_SCt(n_ao, n_mo, shift, fm_SC, fm_ao)
      INTEGER, INTENT(IN)                                :: n_ao, n_mo
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: shift
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_SC, fm_ao

      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: scaling
      TYPE(cp_fm_type)                                   :: fm_C_scaled

      ! (S C) diag(shift), zero beyond n_mo
      ALLOCATE (scaling(n_ao))
      scaling(:) = 0.0_dp
      scaling(1:n_mo) = shift(1:n_mo)
      CALL cp_fm_create(fm_C_scaled, fm_SC%matrix_struct)
      CALL cp_fm_to_fm(fm_SC, fm_C_scaled)
      CALL cp_fm_column_scale(fm_C_scaled, scaling)
      ! fm_ao += [(S C) diag(shift)] (S C)ᵀ
      CALL parallel_gemm('N', 'T', n_ao, n_ao, n_mo, 1.0_dp, fm_C_scaled, fm_SC, 1.0_dp, fm_ao)

      DEALLOCATE (scaling)
      CALL cp_fm_release(fm_C_scaled)

   END SUBROUTINE add_SC_diag_SCt
END MODULE gw_ri_rs_Gamma_q0_corr
