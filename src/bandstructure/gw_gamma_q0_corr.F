!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief The part of the Γ-point (q → 0) head-and-wing correction of W that the RI-RS and the
!>        tensor-based Γ-only GW share: set-up and frequency set of the correction, the maps of
!>        the auxiliary charge c_P (V(0), F_density, G_extern) and the 3D sphere-tail operator,
!>        AO commutators [H, r^α] and transition dipoles, MO exponentials and dipole products of
!>        the head and wings, products with the inverse M⁺_c of the RI metric, the fold of
!>        ΔW into W_f = M⁺ W M⁺ (1D, 2D without the AO head) or of the sphere-tail term (3D), the
!>        2D head applied to Σ^c in the AO basis (GPW slabs: AO form factors on the SCF grid and
!>        q0_corr_ao_head_sigma) and the transform of MO-diagonal Σ^c shifts to the AO basis.
!>        Physics and notation: gw_ri_rs_Gamma_q0_corr.
! **************************************************************************************************
MODULE gw_gamma_q0_corr
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE auto_ri_types,                   ONLY: auto_ri_contract_ri_matrix,&
                                              auto_ri_contract_ri_vector
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE commutator_rpnl,                 ONLY: build_com_mom_nl
   USE constants_operator,              ONLY: operator_verfc
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_create, dbcsr_deallocate_matrix, dbcsr_desymmetrize, &
        dbcsr_distribution_type, dbcsr_get_info, dbcsr_get_matrix_type, dbcsr_p_type, &
        dbcsr_release, dbcsr_scale, dbcsr_set, dbcsr_type, dbcsr_type_antisymmetric, &
        dbcsr_type_no_symmetry
   USE cp_dbcsr_contrib,                ONLY: dbcsr_maxabs,&
                                              dbcsr_reserve_all_blocks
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
   USE cp_fm_types,                     ONLY: &
        cp_fm_create, cp_fm_get_diag, cp_fm_get_info, cp_fm_maxabsval, cp_fm_release, &
        cp_fm_set_all, cp_fm_to_fm, cp_fm_to_fm_submat, cp_fm_type
   USE gw_gamma_q0_corr_types,          ONLY: q0_corr_bulk,&
                                              q0_corr_slab,&
                                              q0_corr_type,&
                                              q0_corr_wire
   USE gw_ri_rs_Gamma_q0_corr_kernels,  ONLY: &
        q0_corr_cell_geometry, q0_corr_head_element, q0_corr_head_node_element, &
        q0_corr_image_stencil, q0_corr_n_tab_rem, q0_corr_n_tab_slab, q0_corr_pair_stencil, &
        q0_corr_slab_axes, q0_corr_z_moments, slab_atom_heights
   USE input_constants,                 ONLY: ri_rs_Gamma_static_cohsex,&
                                              tensor_Gamma_static_cohsex
   USE kinds,                           ONLY: dp
   USE kpoint_coulomb_2c,               ONLY: add_ewald_reciprocal,&
                                              build_2c_coulomb_matrix_kp
   USE kpoint_types,                    ONLY: kpoint_create,&
                                              kpoint_release,&
                                              kpoint_type
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: pi,&
                                              twopi
   USE message_passing,                 ONLY: mp_comm_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE post_scf_bandstructure_utils,    ONLY: G_occ_vir_column_factors
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_r3d_rs_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_integrate_potential,          ONLY: integrate_v_rspace
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_operators_ao,                 ONLY: build_lin_mom_matrix
   USE ri_rs_api,                       ONLY: charges_of_ri_functions,&
                                              madelung_constant_3d,&
                                              ri_2c_matrix_gamma
   USE rpa_gw_im_time_util,             ONLY: build_ao_propagator
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_gamma_q0_corr'

   ! Relative eigenvalue cut for V_b^(±1/2), V_b = Π V(0) Π: removes the charge null direction
   ! and the linear dependence of the RI basis.
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_null_V_b = 1.0E-10_dp

   ! Largest deviation of the overlap integrated on the real-space grid (v = 1) from S
   ! (q0_corr_ao_form_factors): an error δ of the pair charges and form factors changes the head
   ! of Σ^c by about δ times the head kernel (≲ eV), so 1.0E-3 only catches a broken integration
   ! (H2O, DZVP-GTH, CUTOFF 100 Ry: 3E-4; h-BN, DZVP-GTH, 100 Ry: 3E-5; H2, SZV-GTH, 250 Ry: 1E-10).
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_ao_overlap = 1.0E-3_dp

   ! Relative tolerance of the node κ of the AO form factors against sqrt(π/A) of the correction
   ! (q0_corr_ao_head_sigma).
   REAL(KIND=dp), PARAMETER, PRIVATE :: eps_q_node = 1.0E-10_dp

   PUBLIC :: q0_corr_init, &
             q0_corr_commutator_matrices, &
             q0_corr_coulomb_at_zero, &
             q0_corr_build_coulomb_maps, &
             q0_corr_add_folded_to_W, &
             q0_corr_tail_operator, &
             q0_corr_transition_dipoles, &
             q0_corr_ov_block, &
             q0_corr_mo_exponentials, &
             q0_corr_vir_dipole_product, &
             q0_corr_eh_weights, &
             q0_corr_fm_times_rep, &
             q0_corr_minv_c_rep, &
             q0_corr_add_mo_diag_to_ao, &
             q0_corr_ao_head_wanted, &
             q0_corr_ao_form_factors, &
             q0_corr_ao_head_sigma

CONTAINS

! **************************************************************************************************
!> \brief Sphere-tail operator of the 3D Γ-point correction in the RI basis,
!>
!>          K_PQ = V^tr_PQ − V^E_PQ − ξ c_P c_Q ,
!>
!>        V^tr = (P|θ(R_c − r)/r|Q) the truncated Coulomb operator of Σ^x, V^E = qc%fm_V_zero, ξ the
!>        Madelung constant and c_P = ∫φ_P the auxiliary charges. With AUTO_RI all three terms are
!>        those of the AUTO_RI functions φ_p = Σ_P U_Pp φ_P, V^tr_pq = Σ_PQ U_Pp V^tr_PQ U_Qq.
!> \param qs_env QS environment, for the cell and the RI 2c integrals
!> \param bs_env band-structure environment; needs qc%fm_V_zero and the charges
!> \param fm_K K_PQ, created here in the RI x RI structure
! **************************************************************************************************
   SUBROUTINE q0_corr_tail_operator(qs_env, bs_env, fm_K)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_K

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_tail_operator'

      INTEGER                                            :: handle, i_col, i_row, ncol_local, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: t_start, xi_madelung
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: c
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_Vtr
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      qc => bs_env%q0_corr
      CPASSERT(qc%geometry == q0_corr_bulk)
      CPASSERT(qc%V_zero_cached)

      CALL get_qs_env(qs_env, cell=cell)
      xi_madelung = madelung_constant_3d(cell%hmat)

      ! V^tr_PQ = (P|v_tr|Q) at the Γ-point, the raw integrals (no M⁻¹) of the Σ^x operator
      CALL ri_2c_matrix_gamma(qs_env, fm_Vtr, bs_env%fm_struct_RI_RI, bs_env%trunc_coulomb, &
                              bs_env%auto_ri)

      ! K = V^tr − V^E − ξ c cᵀ with the unnormalized charges c = |c| ĉ
      CALL cp_fm_create(fm_K, bs_env%fm_struct_RI_RI)
      ALLOCATE (c(bs_env%n_RI))
      c(:) = qc%charge_norm*qc%charge
      CALL cp_fm_get_info(fm_K, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         DO i_row = 1, nrow_local
            fm_K%local_data(i_row, i_col) = fm_Vtr(1, 1)%local_data(i_row, i_col) - &
                                            qc%fm_V_zero%local_data(i_row, i_col) - &
                                            xi_madelung*c(row_indices(i_row))*c(col_indices(i_col))
         END DO
      END DO
      CALL cp_fm_release(fm_Vtr)
      DEALLOCATE (c)
      qc%wall_time = qc%wall_time + m_walltime() - t_start

      CALL timestop(handle)

   END SUBROUTINE q0_corr_tail_operator

! **************************************************************************************************
!> \brief Coulomb side of the correction: V(0) (q0_corr_coulomb_at_zero), the charges
!>        ĉ_P = c_P/|c|, the neutral body V_b = Π V(0) Π and the two maps
!>
!>          F_density = M⁺_c Π V_b^(1/2) ,    G_extern = V(0) Π V_b^(−1/2) ,
!>
!>        with Π_PQ = δ_PQ − ĉ_P ĉ_Q (slab, wire) or Π = 1 (bulk) and V_b^(±1/2) restricted to the
!>        eigenvalues λ > eps_null_V_b λ_max.
!> \param qs_env QS environment, for the 2c Coulomb integrals and the RI_AUX basis
!> \param bs_env band-structure environment; fills bs_env%q0_corr (charge, maps)
! **************************************************************************************************
   SUBROUTINE q0_corr_build_coulomb_maps(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_build_coulomb_maps'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: charge_cplx
      INTEGER                                            :: col, handle, i_col, i_row, n_RI, &
                                                            ncol_local, nrow_local, row
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: cut, norm_c, t_start
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvalues, scaling
      TYPE(cp_fm_type)                                   :: fm_inv_sqrt, fm_Pi, fm_sqrt, fm_Vb, &
                                                            fm_vec, fm_work
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      qc => bs_env%q0_corr
      n_RI = bs_env%n_RI

      ! qc%measure and qc%b_recip are set by q0_corr_init
      CPASSERT(qc%enabled)

      ! 1. V_PQ(0), Ewald sum without G = 0, distributed in qc%fm_V_zero.
      CALL q0_corr_coulomb_at_zero(qs_env, bs_env)

      ! 2. ĉ_P = c_P/|c|, c_P = ∫ dr φ_P(r), replicated; with AUTO_RI c_p = Σ_P U_Pp c_P.
      ALLOCATE (qc%charge(n_RI))
      ! charges_of_ri_functions returns c_P as complex numbers; they are real.
      ALLOCATE (charge_cplx(n_ri_aux(bs_env)))
      CALL charges_of_ri_functions(qs_env, charge_cplx)
      CALL ri_aux_vector_to_fit_basis(bs_env, REAL(charge_cplx, dp), qc%charge)
      DEALLOCATE (charge_cplx)
      norm_c = NORM2(qc%charge)
      IF (norm_c <= 0.0_dp) THEN
         CPABORT('Gamma-point correction: the RI_AUX basis carries no charge at all')
      END IF
      qc%charge(:) = qc%charge/norm_c
      qc%charge_norm = norm_c

      ! Π_PQ = δ_PQ − ĉ_P ĉ_Q (slab, wire), Π_PQ = δ_PQ (bulk), on the local block.
      CALL cp_fm_create(fm_Pi, bs_env%fm_struct_RI_RI)
      CALL cp_fm_get_info(fm_Pi, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      DO i_col = 1, ncol_local
         col = col_indices(i_col)
         DO i_row = 1, nrow_local
            row = row_indices(i_row)
            fm_Pi%local_data(i_row, i_col) = 0.0_dp
            IF (qc%geometry == q0_corr_slab .OR. qc%geometry == q0_corr_wire) THEN
               fm_Pi%local_data(i_row, i_col) = -qc%charge(row)*qc%charge(col)
            END IF
            IF (row == col) fm_Pi%local_data(i_row, i_col) = fm_Pi%local_data(i_row, i_col) + 1.0_dp
         END DO
      END DO

      ! 3. V_b = Π V(0) Π
      CALL cp_fm_create(fm_work, bs_env%fm_struct_RI_RI)
      CALL cp_fm_create(fm_Vb, bs_env%fm_struct_RI_RI)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, qc%fm_V_zero, fm_Pi, 0.0_dp, fm_work)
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
      CALL cp_fm_create(qc%fm_F_density, bs_env%fm_struct_RI_RI)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_Pi, fm_sqrt, 0.0_dp, fm_work)
      ! F_density = M⁺_c (Π V_b^(1/2))
      CALL q0_corr_minv_c_fm(bs_env, fm_work, qc%fm_F_density)
      ! G_extern = V(0) Π V_b^(−1/2), the full V(0) on the left, no metric inverse.
      CALL cp_fm_create(qc%fm_G_extern, bs_env%fm_struct_RI_RI)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, fm_Pi, fm_inv_sqrt, 0.0_dp, fm_work)
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, qc%fm_V_zero, fm_work, &
                         0.0_dp, qc%fm_G_extern)

      CALL cp_fm_release(fm_Pi)
      CALL cp_fm_release(fm_work)
      CALL cp_fm_release(fm_sqrt)
      CALL cp_fm_release(fm_inv_sqrt)

      qc%wall_time = qc%wall_time + m_walltime() - t_start
      CALL timestop(handle)

   END SUBROUTINE q0_corr_build_coulomb_maps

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
!>
!>        With AUTO_RI (Γ-only RI-RS GW and RPA) V(0) of the reference functions φ_P of RI_AUX is
!>        contracted to the AUTO_RI functions, V_pq(0) = Σ_PQ U_Pp V_PQ(0) U_Qq.
!> \param qs_env QS environment, for cell, particles and the RI_AUX basis
!> \param bs_env band-structure environment (SIZE_LATTICE_SUM); V(0) is stored in qc%fm_V_zero
! **************************************************************************************************
   SUBROUTINE q0_corr_coulomb_at_zero(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_coulomb_at_zero'
      REAL(KIND=dp), PARAMETER                           :: eps_imag_V0 = 1.0E-10_dp, &
                                                            omega_height = 5.0_dp, &
                                                            omega_rc_3d = 8.0_dp

      INTEGER                                            :: handle, ikind, ipgf, iset, n_images, &
                                                            n_V, ndim, re_im, size_box
      INTEGER, CONTIGUOUS, DIMENSION(:), POINTER         :: sizes_V
      REAL(KIND=dp)                                      :: alpha_min, ewald_omega, height_min, &
                                                            max_imag, max_real, mu_min, omega_eff, &
                                                            r_c
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_struct_type), POINTER                   :: struct_V
      TYPE(cp_fm_type)                                   :: fm_V, fm_work
      TYPE(dbcsr_distribution_type)                      :: dist_RI
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mat_V
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(kpoint_type), POINTER                         :: kpoints_zero
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(q0_corr_type), POINTER                        :: qc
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

      ! mat_V(1, 1) = Re V(0), mat_V(1, 2) = Im V(0), all blocks reserved and zeroed; with AUTO_RI
      ! of the reference functions (blocks of the atoms as mat_RI_RI)
      NULLIFY (mat_V, struct_V)
      ALLOCATE (mat_V(1:1, 2))
      IF (bs_env%auto_ri%enabled) THEN
         n_V = SUM(bs_env%auto_ri%sizes_ref_RI)
         CALL dbcsr_get_info(bs_env%mat_RI_RI%matrix, distribution=dist_RI)
         ALLOCATE (sizes_V(SIZE(bs_env%auto_ri%sizes_ref_RI)))
         sizes_V(:) = bs_env%auto_ri%sizes_ref_RI
      ELSE
         n_V = bs_env%n_RI
      END IF
      DO re_im = 1, 2
         NULLIFY (mat_V(1, re_im)%matrix)
         ALLOCATE (mat_V(1, re_im)%matrix)
         IF (bs_env%auto_ri%enabled) THEN
            CALL dbcsr_create(mat_V(1, re_im)%matrix, "V_zero_reference_RI", dist_RI, &
                              dbcsr_get_matrix_type(bs_env%mat_RI_RI%matrix), sizes_V, sizes_V)
         ELSE
            CALL dbcsr_create(mat_V(1, re_im)%matrix, template=bs_env%mat_RI_RI%matrix)
         END IF
         CALL dbcsr_reserve_all_blocks(mat_V(1, re_im)%matrix)
         CALL dbcsr_set(mat_V(1, re_im)%matrix, 0.0_dp)
      END DO
      IF (bs_env%auto_ri%enabled) DEALLOCATE (sizes_V)
      CALL cp_fm_struct_create(struct_V, template_fmstruct=bs_env%fm_struct_RI_RI, &
                               nrow_global=n_V, ncol_global=n_V)

      qc => bs_env%q0_corr
      ndim = COUNT(cell%perd /= 0)
      IF (ndim < 3) THEN
         ! Use the chain repeat or the shortest slab height to scale the Ewald parameter.
         IF (ndim == 1) THEN
            height_min = NORM2(cell%hmat(:, FINDLOC(cell%perd, 1, DIM=1)))
         ELSE
            height_min = twopi/MAXVAL(NORM2(qc%b_recip(:, 1:2), DIM=1))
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
         height_min = twopi/MAXVAL(NORM2(qc%b_recip, DIM=1))
         r_c = 0.5_dp*REAL(n_images - 1, dp)*height_min
         ewald_omega = omega_rc_3d/r_c
         size_box = bs_env%size_lattice_sum_V
      END IF
      CALL build_2c_coulomb_matrix_kp(mat_V, kpoints_zero, basis_type="RI_AUX", cell=cell, &
                                      particle_set=particle_set, qs_kind_set=qs_kind_set, &
                                      atomic_kind_set=atomic_kind_set, size_lattice_sum=size_box, &
                                      operator_type=operator_verfc, ikp_start=1, ikp_end=1, omega=ewald_omega)

      ! Re V(0) is kept in qc%fm_V_zero, which the regular W path reuses.
      CALL cp_fm_create(qc%fm_V_zero, bs_env%fm_struct_RI_RI)
      IF (bs_env%auto_ri%enabled) THEN
         ! V_pq(0) = Σ_PQ U_Pp V_PQ(0) U_Qq
         CALL cp_fm_create(fm_V, struct_V)
         CALL cp_fm_set_all(fm_V, 0.0_dp)
         CALL copy_dbcsr_to_fm(mat_V(1, 1)%matrix, fm_V)
         CALL add_ewald_reciprocal(fm_V, qs_env, "RI_AUX", ewald_omega)
         CALL cp_fm_maxabsval(fm_V, max_real)
         CALL auto_ri_contract_ri_matrix(bs_env%auto_ri, fm_V, qc%fm_V_zero)
         CALL cp_fm_release(fm_V)
      ELSE
         CALL cp_fm_set_all(qc%fm_V_zero, 0.0_dp)
         CALL copy_dbcsr_to_fm(mat_V(1, 1)%matrix, qc%fm_V_zero)
         CALL add_ewald_reciprocal(qc%fm_V_zero, qs_env, "RI_AUX", ewald_omega)
         CALL cp_fm_maxabsval(qc%fm_V_zero, max_real)
      END IF
      qc%V_zero_cached = .TRUE.

      ! Im V(0), checked on the distributed matrix.
      CALL cp_fm_create(fm_work, struct_V)
      CALL cp_fm_set_all(fm_work, 0.0_dp)
      CALL copy_dbcsr_to_fm(mat_V(1, 2)%matrix, fm_work)
      CALL cp_fm_maxabsval(fm_work, max_imag)
      CALL cp_fm_release(fm_work)
      CALL cp_fm_struct_release(struct_V)
      CALL dbcsr_deallocate_matrix_set(mat_V)
      DEALLOCATE (kpoints_zero%xkp)
      CALL kpoint_release(kpoints_zero)

      ! Im V(0) = 0 for a centrosymmetric image box.
      IF (max_imag > eps_imag_V0*MAX(1.0_dp, max_real)) THEN
         CPABORT('Gamma-point correction: V(q=0) came back complex')
      END IF

      CALL timestop(handle)

   END SUBROUTINE q0_corr_coulomb_at_zero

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
!> \param bs_env band-structure environment; sets q0_corr%enabled, %geometry, %i_wire,
!>        %i_normal, %i_par, %tail_3d, %measure, %b_recip and %static, %n_w, %freq, %t2w, %w2t of bs_env%ri_rs
! **************************************************************************************************
   SUBROUTINE q0_corr_init(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      REAL(KIND=dp), PARAMETER                           :: eps_wire_axis = 1.0E-8_dp

      INTEGER                                            :: n_t
      REAL(KIND=dp), DIMENSION(3)                        :: a_perp
      TYPE(q0_corr_type), POINTER                        :: qc

      qc => bs_env%q0_corr

      ! On for the periodic Γ-only drivers (PERIODIC X, Y, Z, XY, XZ, YZ or XYZ), RI-RS and
      ! tensor-based; off for molecules.
      qc%enabled = bs_env%gamma_point_W
      IF (.NOT. qc%enabled) RETURN

      ! Frequency set: the minimax grid (dynamic) or the single frequency ω = 0 (static COHSEX)
      n_t = bs_env%num_time_freq_points
      SELECT CASE (bs_env%gw_implementation)
      CASE (ri_rs_Gamma_static_cohsex, tensor_Gamma_static_cohsex)
         qc%static = .TRUE.
      CASE DEFAULT
         qc%static = .FALSE.
      END SELECT
      IF (ALLOCATED(qc%freq)) DEALLOCATE (qc%freq)
      IF (ALLOCATED(qc%t2w)) DEALLOCATE (qc%t2w)
      IF (ALLOCATED(qc%w2t)) DEALLOCATE (qc%w2t)
      IF (qc%static) THEN
         ! f(0) = Σ_t w⁰_t f(iτ_t); the output is ω = 0 itself
         qc%n_w = 1
         ALLOCATE (qc%freq(1), qc%t2w(1, n_t), qc%w2t(1, 1))
         qc%freq(1) = 0.0_dp
         qc%t2w(1, :) = bs_env%time_frequency_grid%time_weights_at_zero_frequency(1:n_t)
         qc%w2t(1, 1) = 1.0_dp
      ELSE
         ! f(iω_k) = Σ_t γ^cos_kt f(iτ_t),  f(iτ_t) = Σ_k γ̃^cos_tk f(iω_k)
         qc%n_w = n_t
         ALLOCATE (qc%freq(n_t), qc%t2w(n_t, n_t), qc%w2t(n_t, n_t))
         qc%freq(:) = bs_env%time_frequency_grid%frequency(1:n_t)
         qc%t2w(:, :) = bs_env%time_frequency_grid%cosine_time_to_frequency(1:n_t, 1:n_t)
         qc%w2t(:, :) = bs_env%time_frequency_grid%cosine_frequency_to_time(1:n_t, 1:n_t)
      END IF

      ! Wire (E_1 Coulomb over the repeat L), slab (2π/q head over the layer area) or bulk
      ! (4π/q² head over the cell volume).
      SELECT CASE (COUNT(bs_env%periodic /= 0))
      CASE (1)
         qc%geometry = q0_corr_wire
      CASE (2)
         qc%geometry = q0_corr_slab
      CASE DEFAULT
         qc%geometry = q0_corr_bulk
      END SELECT
      qc%i_wire = 0
      ! slab: layer normal i_normal and in-plane axes i_par (check_gw_input: a_{i_par} ⊥ ê_{i_normal})
      qc%i_normal = 0
      qc%i_par(:) = 0
      IF (qc%geometry == q0_corr_slab) CALL q0_corr_slab_axes(bs_env%periodic, qc%i_par, qc%i_normal)
      IF (qc%geometry == q0_corr_wire) THEN
         qc%i_wire = FINDLOC(bs_env%periodic /= 0, .TRUE., DIM=1)
         ! a_{i_wire} ∥ ê_{i_wire}: the kernels use the Cartesian displacement along the axis;
         ! a_⊥ = a_{i_wire} without its component along ê_{i_wire}, |a_⊥| ≤ eps_wire_axis |a|
         a_perp(:) = bs_env%hmat(:, qc%i_wire)
         a_perp(qc%i_wire) = 0.0_dp
         IF (NORM2(a_perp) > eps_wire_axis*NORM2(bs_env%hmat(:, qc%i_wire))) THEN
            CALL cp_abort(__LOCATION__, 'Gamma-point correction: the periodic cell '// &
                          'vector of a wire must be parallel to its Cartesian axis '// &
                          '(e.g. PERIODIC X with A = L 0 0)')
         END IF
      END IF
      ! Sphere-tail term of the 3D head (q0_corr_tail_operator): off for slabs and wires; an
      ! anisotropic head switches it off later (q0_corr_direction_coefficients).
      qc%tail_3d = qc%geometry == q0_corr_bulk
      ! L, A or Ω and the reciprocal vectors.
      CALL q0_corr_cell_geometry(bs_env, qc%geometry == q0_corr_slab, qc%measure, qc%b_recip, qc%i_wire)

   END SUBROUTINE q0_corr_init

! **************************************************************************************************
!> \brief AO matrices of the commutator [H, r^α] = −∂^α + [V_nl, r^α], α = x, y, z, built as in
!>        the COMMUTATOR_HR print path of qs_scf_post_gpw. Built once in
!>        create_and_init_bs_env_for_gw, before the SCF environment (sap_ppnl) is released.
!> \param qs_env QS environment, for the AO overlap template, neighbor lists and pseudopotential
!> \param moments the three antisymmetric AO matrices, allocated here (caller deallocates)
! **************************************************************************************************
   SUBROUTINE q0_corr_commutator_matrices(qs_env, moments)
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

   END SUBROUTINE q0_corr_commutator_matrices

! **************************************************************************************************
!> \brief Optical transition dipoles between occupied i and empty a at the Γ-point, in the velocity gauge,
!>
!>          µ^α_ia = ⟨a|[H, r^α]|i⟩/(ε_a − ε_i),   [H, r^α] = −∂^α + [V_nl, r^α] ,
!>
!>        built as distributed n_occ x n_vir matrices (q0_corr_ov_block). The AO matrices of
!>        [H, r^α] are built once in create_and_init_bs_env_for_gw, before the SCF environment is
!>        released (q0_corr%mat_commutator).
!> \param bs_env band-structure environment, for the Γ-point MO coefficients and eigenvalues
!> \param n_dir number of Cartesian directions α = 1 .. n_dir (the last active one of
!>        q0_corr_active_dirs)
!> \param fm_mu fm_mu(α, spin) = µ^α_ia, n_occ x n_vir (row i, column a − n_occ), created here;
!>        n_vir = n_mo − n_occ, n_mo = bs_env%n_mo_retained (n_ao if ≤ 0)
! **************************************************************************************************
   SUBROUTINE q0_corr_transition_dipoles(bs_env, n_dir, fm_mu)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: n_dir
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT)                                     :: fm_mu

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_transition_dipoles'

      INTEGER                                            :: handle, i_col, i_dir, i_row, i_spin, &
                                                            n_occ, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: delta
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: moments

      CALL timeset(routineN, handle)

      ! ⟨a|r^α|i⟩ = ⟨a|[H, r^α]|i⟩/(ε_a − ε_i): the position operator itself is not used under PBC.

      ! moments(α) = AO matrix of [H, r^α], α = x, y, z (q0_corr_commutator_matrices).
      moments => bs_env%q0_corr%mat_commutator
      CPASSERT(ASSOCIATED(moments))

      ALLOCATE (fm_mu(n_dir, bs_env%n_spin))
      DO i_spin = 1, bs_env%n_spin
         n_occ = bs_env%n_occ(i_spin)
         DO i_dir = 1, n_dir
            ! ⟨a|[H, r^α]|i⟩ for occupied i (rows) and empty a (columns)
            CALL q0_corr_ov_block(bs_env, i_spin, moments(i_dir)%matrix, fm_mu(i_dir, i_spin))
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

   END SUBROUTINE q0_corr_transition_dipoles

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
   SUBROUTINE q0_corr_ov_block(bs_env, i_spin, mat_ao, fm_ov)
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

   END SUBROUTINE q0_corr_ov_block

! **************************************************************************************************
!> \brief Y = op(A) X for a distributed cp_fm A and a replicated skinny X (n x k), with Y replicated
!>        on every rank of A: one DGEMM on the local block of A and one sum over the ranks.
!>        Replaces parallel_gemm, which can abort in COSMA for such skinny operands.
!> \param trans 'N' for Y = A X, 'T' for Y = Aᵀ X
!> \param fm_A distributed matrix
!> \param X replicated right-hand side, SIZE(X, 1) = columns of op(A)
!> \param Y replicated result, SIZE(Y, 1) = rows of op(A)
! **************************************************************************************************
   SUBROUTINE q0_corr_fm_times_rep(trans, fm_A, X, Y)
      CHARACTER(LEN=1), INTENT(IN)                       :: trans
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_A
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: X
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: Y

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_fm_times_rep'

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

   END SUBROUTINE q0_corr_fm_times_rep

! **************************************************************************************************
!> \brief The inverse metric M⁺_c of the correction: qc%fm_Minv_corr if it exists, otherwise
!>        M⁺ = bs_env%fm_Minv_Gamma (compute_Minv_Gamma).
!> \param bs_env band-structure environment
!> \return pointer to M⁺_c
! **************************************************************************************************
   FUNCTION q0_corr_minv_c(bs_env) RESULT(fm_Minv_c)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), POINTER                          :: fm_Minv_c

      fm_Minv_c => bs_env%fm_Minv_Gamma
      IF (ASSOCIATED(bs_env%q0_corr%fm_Minv_corr%matrix_struct)) THEN
         fm_Minv_c => bs_env%q0_corr%fm_Minv_corr
      END IF

   END FUNCTION q0_corr_minv_c

! **************************************************************************************************
!> \brief Y = M⁺_c X for a replicated X (n_RI x k), with the inverse metric of the correction
!>        (q0_corr_minv_c).
!> \param bs_env band-structure environment
!> \param X replicated right-hand side, n_RI x k
!> \param Y replicated result, n_RI x k
! **************************************************************************************************
   SUBROUTINE q0_corr_minv_c_rep(bs_env, X, Y)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: X
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: Y

      CALL q0_corr_fm_times_rep('N', q0_corr_minv_c(bs_env), X, Y)

   END SUBROUTINE q0_corr_minv_c_rep

! **************************************************************************************************
!> \brief fm_Y = M⁺_c fm_X for a distributed n_RI x n_RI matrix X (q0_corr_minv_c).
!> \param bs_env band-structure environment
!> \param fm_X distributed right-hand side (RI x RI structure)
!> \param fm_Y distributed result, created by the caller
! **************************************************************************************************
   SUBROUTINE q0_corr_minv_c_fm(bs_env, fm_X, fm_Y)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_X, fm_Y

      INTEGER                                            :: n_RI

      n_RI = bs_env%n_RI
      CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, q0_corr_minv_c(bs_env), fm_X, 0.0_dp, fm_Y)

   END SUBROUTINE q0_corr_minv_c_fm

! **************************************************************************************************
!> \brief Number of functions φ_P of the RI_AUX basis of the kinds: the RI functions of the fit,
!>        or with AUTO_RI its reference functions.
!> \param bs_env band-structure environment
!> \return number of functions of RI_AUX
! **************************************************************************************************
   FUNCTION n_ri_aux(bs_env) RESULT(n_aux)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER                                            :: n_aux

      n_aux = bs_env%n_RI
      IF (bs_env%auto_ri%enabled) n_aux = SUM(bs_env%auto_ri%sizes_ref_RI)

   END FUNCTION n_ri_aux

! **************************************************************************************************
!> \brief A quantity linear in the functions φ_P of RI_AUX (charge, moment) for the RI functions
!>        of the fit: v_p = Σ_P U_Pp v_P with AUTO_RI (atom-local U), v = v_aux otherwise.
!> \param bs_env band-structure environment
!> \param v_aux v_P of the functions of RI_AUX (n_ri_aux)
!> \param v v of the RI functions of the fit (n_RI)
! **************************************************************************************************
   SUBROUTINE ri_aux_vector_to_fit_basis(bs_env, v_aux, v)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: v_aux
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: v

      IF (bs_env%auto_ri%enabled) THEN
         CALL auto_ri_contract_ri_vector(bs_env%auto_ri, v_aux, v)
      ELSE
         v(:) = v_aux(:)
      END IF

   END SUBROUTINE ri_aux_vector_to_fit_basis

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
   SUBROUTINE q0_corr_mo_exponentials(bs_env, i_spin, tau, exp_occ, exp_vir)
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

   END SUBROUTINE q0_corr_mo_exponentials

! **************************************************************************************************
!> \brief Empty-state factor of the wing response at one time and direction,
!>
!>          D_ia = e_i µ_ia e_a ,   Q = C_vir Dᵀ   (n_AO x n_occ) ,
!>
!>        C_vir the MO columns n_occ + 1 .. n_occ + n_vir, e_i, e_a of q0_corr_mo_exponentials.
!> \param bs_env band-structure environment, for the Γ-point MO coefficients
!> \param i_spin spin channel
!> \param fm_mu_dir µ_ia of one direction, n_occ x n_vir (q0_corr_transition_dipoles)
!> \param exp_occ e_i, n_occ
!> \param exp_vir e_a, n_vir
!> \param fm_D work matrix D, layout of fm_mu_dir; overwritten
!> \param fm_Q Q, n_AO x n_occ; overwritten
! **************************************************************************************************
   SUBROUTINE q0_corr_vir_dipole_product(bs_env, i_spin, fm_mu_dir, exp_occ, exp_vir, fm_D, fm_Q)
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

   END SUBROUTINE q0_corr_vir_dipole_product

! **************************************************************************************************
!> \brief Wire: per-state weights of the static electron-hole density of the response,
!>
!>          y_ia = 2 (µ_ia)²/(ε_a − ε_i) ,   y_i = Σ_a y_ia ,   y_a = Σ_i y_ia ,
!>
!>        from the local (i, a) elements of µ and one sum over its ranks.
!> \param bs_env band-structure environment, for the Γ-point eigenvalues
!> \param i_spin spin channel
!> \param fm_mu_wire µ_ia along the wire axis, n_occ x n_vir (q0_corr_transition_dipoles)
!> \param y_mo y_n at the MO index n (y_a at n_occ + a), complete; entries beyond n_mo are zero
! **************************************************************************************************
   SUBROUTINE q0_corr_eh_weights(bs_env, i_spin, fm_mu_wire, y_mo)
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

   END SUBROUTINE q0_corr_eh_weights

! **************************************************************************************************
!> \brief Adds the Γ-point correction to the folded W, fm_W_folded_time(i) = M⁺ W_i M⁺, at the
!>        outputs i of the frequency set: W_i = W(iτ_i) (dynamic) or W(iω = 0) (static COHSEX),
!>        ΔW_i = Σ_k w2t_ik ΔW(iω_k) with w2t = γ̃^cos (dynamic) or 1 (static, ω_k = 0).
!>        3D: W_f,i += [Σ_k w2t_ik (1/ε_0(iω_k) − 1)] M⁺ K M⁺ (K: q0_corr_tail_operator).
!>        2D: with ∫dr φ_P e^{−q|z−z_s|} ≈ c_P − q m_P + (q²/2) s_P (q0_corr_z_moments) and all
!>        kernels at the in-plane minimum-image displacement R_PQ of the atoms of P, Q (classes A, B):
!>
!>          ΔW_PQ(iω) = (1/A) [ c_P c_Q (K_h + K^rem_h,AB) − (m_P c_Q + c_P m_Q) K_h1
!>                              + (m_P m_Q + (s_P c_Q + c_P s_Q)/2) K_h2 ]
!>                    + (1/√A) Σ_α [ T_Pα (c_Q (K_w,α + K^rem_w,α,B) − m_Q K_w1,α)
!>                                   − (c_P (K_w,α + K^rem_w,α,A) − m_P K_w1,α) T_Qα ] ,
!>
!>        written as ΔW = E K Eᵀ with per-atom coefficient columns E = [E_a | E_T(iω)] and folded as
!>        M⁺_c ΔW M⁺_c = F K Fᵀ, F = M⁺_c E, M⁺_c the inverse of the RI metric of the correction
!>        (compute_Minv_Gamma). The kernels are the table look-ups of q0_corr_head_element, shared
!>        with the AO head. Not for a slab with the head applied to Σ^c in the AO basis
!>        (qc%ao_head, q0_corr_ao_head_sigma), whose W gets no 2D correction. With AUTO_RI, P and
!>        Q are the AUTO_RI functions φ_p = Σ_P U_Pp φ_P on the atom of their φ_P, and c_p, m_p, s_p
!>        are contracted from those of the functions of RI_AUX.
!>        1D: q0_corr_add_folded_to_W_wire.
!> \param bs_env band-structure environment; uses and releases the correction data of qc
!> \param qs_env QS environment, for the atom positions and the z moments of the RI_AUX basis
!> \param fm_W_folded_time M⁺ W_i M⁺ per output i (SIZE(qc%w2t, 1) of them: the time points, or
!>        the single ω = 0); the folded correction is added
! **************************************************************************************************
   SUBROUTINE q0_corr_add_folded_to_W(bs_env, qs_env, fm_W_folded_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: fm_W_folded_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_add_folded_to_W'

      INTEGER :: A_at, B_at, handle, i_atom, i_col, i_row, i_t, I_glob, J_glob, k, l, n_atom, n_ea, &
                 n_out, n_RI, n_w, ncol_local, nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_RI
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: inv_A, inv_sqrt_A, start_time, w_t
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: c, m_aux, m_z, s_aux, s_z, v_ab, v_ba
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: coef
      TYPE(cp_fm_struct_type), POINTER                   :: struct_aa, struct_F, struct_Ta
      TYPE(cp_fm_type)                                   :: fm_F_a, fm_F_T, fm_KT, fm_tmp
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_H, fm_K_aa, fm_K_Ta
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)
      start_time = m_walltime()

      qc => bs_env%q0_corr
      CPASSERT(qc%ready)
      n_RI = bs_env%n_RI
      ! n_w correction frequencies ω_k, n_out outputs i (τ points, or ω = 0)
      n_w = qc%n_w
      n_out = SIZE(qc%w2t, 1)
      CPASSERT(SIZE(fm_W_folded_time) == n_out)

      SELECT CASE (qc%geometry)
      CASE (q0_corr_bulk)
         ! ------------------------------------------------------------------------------------------
         ! 3D: W_f,i += w_i M⁺ K M⁺,  w_i = Σ_k w2t_ik (1/ε_0(iω_k) − 1)
         ! ------------------------------------------------------------------------------------------
         IF (qc%tail_3d) THEN
            CPASSERT(ALLOCATED(qc%tail_factor))
            CALL cp_fm_create(fm_tmp, bs_env%fm_struct_RI_RI)
            CALL cp_fm_create(fm_KT, bs_env%fm_struct_RI_RI)
            CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, qc%fm_K_tail, bs_env%fm_Minv_Gamma, &
                               0.0_dp, fm_tmp)
            CALL parallel_gemm('N', 'N', n_RI, n_RI, n_RI, 1.0_dp, bs_env%fm_Minv_Gamma, fm_tmp, &
                               0.0_dp, fm_KT)
            CALL cp_fm_release(fm_tmp)
            CALL cp_fm_release(qc%fm_K_tail)
            DO i_t = 1, n_out
               w_t = SUM(qc%w2t(i_t, :)*qc%tail_factor)
               CALL cp_fm_scale_and_add(1.0_dp, fm_W_folded_time(i_t), w_t, fm_KT)
            END DO
            CALL cp_fm_release(fm_KT)
         END IF
         qc%wall_time = qc%wall_time + m_walltime() - start_time
         CALL timestop(handle)
         RETURN
      CASE (q0_corr_wire)
         ! ------------------------------------------------------------------------------------------
         ! 1D: per-frequency fold of the five wire kernels (timing line printed there)
         ! ------------------------------------------------------------------------------------------
         qc%wall_time = qc%wall_time + m_walltime() - start_time
         CALL q0_corr_add_folded_to_W_wire(bs_env, qs_env, fm_W_folded_time)
         CALL timestop(handle)
         RETURN
      CASE (q0_corr_slab)
         ! 2D: below
      CASE DEFAULT
         CPABORT("Gamma-point correction: geometry not set")
      END SELECT

      ! ------------------------------------------------------------------------------------------
      ! 2D: 1. charges c_P = |c| ĉ_P, atom of every RI function and the out-of-plane moments
      !        m_P, s_P (the fractional atom positions of the look-ups are qc%frac_atom)
      ! ------------------------------------------------------------------------------------------
      ! with the head applied to Σ^c in the AO basis, W gets no 2D correction
      CPASSERT(.NOT. qc%ao_head)
      inv_A = 1.0_dp/qc%measure
      inv_sqrt_A = 1.0_dp/SQRT(qc%measure)
      ALLOCATE (c(n_RI))
      c(:) = qc%charge_norm*qc%charge
      n_atom = SIZE(qc%frac_atom, 2)
      ALLOCATE (atom_of_RI(n_RI))
      DO i_atom = 1, n_atom
         atom_of_RI(bs_env%i_RI_start_from_atom(i_atom):bs_env%i_RI_end_from_atom(i_atom)) = i_atom
      END DO
      ! m_P, s_P of the functions of RI_AUX; with AUTO_RI m_p = Σ_P U_Pp m_P, s_p = Σ_P U_Pp s_P
      ALLOCATE (m_aux(n_ri_aux(bs_env)), s_aux(n_ri_aux(bs_env)), m_z(n_RI), s_z(n_RI))
      CALL q0_corr_z_moments(qs_env, m_aux, s_aux)
      CALL ri_aux_vector_to_fit_basis(bs_env, m_aux, m_z)
      CALL ri_aux_vector_to_fit_basis(bs_env, s_aux, s_z)
      DEALLOCATE (m_aux, s_aux)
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
      CALL q0_corr_minv_c_atom_columns(bs_env, coef, atom_of_RI, n_atom, fm_F_a)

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
!$OMP          SHARED(ncol_local, nrow_local, row_indices, col_indices, fm_K_aa, fm_K_Ta, bs_env, qc, &
!$OMP                 n_out, n_w, inv_A, inv_sqrt_A) &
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
            CALL q0_corr_head_element(qc, A_at, B_at, k, l, 1, n_w, .FALSE., v_ab)
            CALL q0_corr_head_element(qc, B_at, A_at, l, k, 1, n_w, .FALSE., v_ba)
            DO i_t = 1, n_out
               fm_K_aa(i_t)%local_data(i_row, i_col) = 0.5_dp*inv_A*SUM(qc%w2t(i_t, :)*(v_ab + v_ba))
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
         coef(:, 1:3) = qc%T_RI(:, 1:3, k)
         CALL q0_corr_minv_c_atom_columns(bs_env, coef, atom_of_RI, n_atom, fm_F_T)
         CALL parallel_gemm('N', 'N', n_RI, n_ea, n_ea, 1.0_dp, fm_F_T, fm_K_Ta(k), 0.0_dp, fm_tmp)
         DO i_t = 1, n_out
            CALL cp_fm_scale_and_add(1.0_dp, fm_H(i_t), qc%w2t(i_t, k), fm_tmp)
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
      DEALLOCATE (qc%K_head, qc%K_wing, qc%T_RI)
      DEALLOCATE (qc%K_head1, qc%K_head2, qc%K_wing1)
      DEALLOCATE (qc%K_rem_head, qc%K_rem_wing, qc%frac_atom)
      DEALLOCATE (c, atom_of_RI, m_z, s_z, coef, v_ab, v_ba)

      qc%wall_time = qc%wall_time + m_walltime() - start_time
      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T59,A,F7.1,A)') &
         'Computed Γ-point correction of W (2D slab),', 'Execution time', qc%wall_time, ' s'

      CALL timestop(handle)

   CONTAINS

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
         CALL q0_corr_pair_stencil(qc, X, Y, q0_corr_n_tab_slab, idx, wt)
         v(:) = 0.0_dp
         DO p = 1, 4
            IF (l == 1) THEN
               v(:) = v(:) + wt(p)*qc%K_wing(idx(p), alpha, :)
            ELSE
               v(:) = v(:) + wt(p)*qc%K_wing1(idx(p), alpha, :)
            END IF
         END DO
         ! m: −K_w1,α
         IF (l /= 1) v(:) = -v(:)
         ! remainder of the in-plane α = i_par(j_par), stored as component j_par
         j_par = FINDLOC(qc%i_par, alpha, DIM=1)
         IF (l == 1 .AND. j_par > 0) THEN
            CALL q0_corr_pair_stencil(qc, X, Y, q0_corr_n_tab_rem, idx, wt)
            DO p = 1, 4
               v(:) = v(:) + wt(p)*qc%K_rem_wing(idx(p), j_par, :, qc%atom_class(Z))
            END DO
         END IF
      END SUBROUTINE wing_kernel

   END SUBROUTINE q0_corr_add_folded_to_W

! **************************************************************************************************
!> \brief Wire: adds the Γ-point correction to the folded W, fm_W_folded_time(i_t) = M⁺ W(iτ_t) M⁺,
!>
!>          ΔW_PQ(iω) = (1/L)  [ c_P c_Q K_1 + (π̂_P c_Q + c_P π̂_Q) K_2 + π̂_P π̂_Q K_3 ]
!>                    + (1/√L) [ (T_P c_Q − c_P T_Q) K_4 + (T_P π̂_Q − π̂_P T_Q) K_5 ] ,
!>
!>        K_i = K_i(R_PQ, iω) (q0_corr_tabulate_wire) at the minimum-image displacement R_PQ
!>        along the wire of the atoms of P and Q, T_P = T_RI(P, i_wire, iω). Per frequency, written as
!>        ΔW = E K Eᵀ with the per-atom coefficient columns E = [c | π̂(iω) | T(iω)], folded as
!>        M⁺_c ΔW M⁺_c = F K Fᵀ (F = M⁺_c E) and transformed to the outputs i of the frequency set
!>        (τ points with w2t = γ̃^cos, or ω = 0 with w2t = 1),
!>
!>          W_f,i += Σ_k w2t_ik F(iω_k) K(iω_k) F(iω_k)ᵀ .
!> \param bs_env band-structure environment; uses and releases the wire data of qc
!> \param qs_env QS environment, for the atom positions
!> \param fm_W_folded_time M⁺ W_i M⁺ per output i (SIZE(qc%w2t, 1)); the folded correction is added
! **************************************************************************************************
   SUBROUTINE q0_corr_add_folded_to_W_wire(bs_env, qs_env, fm_W_folded_time)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: fm_W_folded_time

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_add_folded_to_W_wire'

      INTEGER :: A_at, B_at, handle, i_atom, i_col, i_row, i_t, i_w, I_glob, J_glob, k, l, n_atom, &
                 n_ea, n_out, n_RI, n_tab, ncol_local, nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_RI
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: inv_L, inv_sqrt_L, start_time
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: s_atom
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: coef
      TYPE(cp_fm_struct_type), POINTER                   :: struct_aa, struct_F
      TYPE(cp_fm_type)                                   :: fm_dW, fm_F, fm_K, fm_tmp
      TYPE(q0_corr_type), POINTER                        :: qc
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL timeset(routineN, handle)
      start_time = m_walltime()

      qc => bs_env%q0_corr
      CPASSERT(qc%geometry == q0_corr_wire)
      CPASSERT(ALLOCATED(qc%K_wire) .AND. ALLOCATED(qc%pi_hat))
      CPASSERT(ALLOCATED(qc%T_RI))
      n_RI = bs_env%n_RI
      ! outputs i of the frequency set (τ points, or ω = 0)
      n_out = SIZE(qc%w2t, 1)
      n_tab = SIZE(qc%K_wire, 1)
      inv_L = 1.0_dp/qc%measure
      inv_sqrt_L = 1.0_dp/SQRT(qc%measure)

      ! fractional position s = x_A/L along the wire (a_{i_wire} ∥ ê_{i_wire}) and the atom of every
      ! RI function
      NULLIFY (particle_set)
      CALL get_qs_env(qs_env, particle_set=particle_set)
      n_atom = SIZE(particle_set)
      ALLOCATE (s_atom(n_atom), atom_of_RI(n_RI))
      DO i_atom = 1, n_atom
         s_atom(i_atom) = particle_set(i_atom)%r(qc%i_wire)*inv_L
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
      coef(:, 1) = qc%charge_norm*qc%charge(:)

      DO i_w = 1, qc%n_w
         ! F(iω) = M⁺_c E(iω), E(P, (A,k)) = {c_P, π̂_P(iω), T_P(iω)}_k on the atom A of P
         coef(:, 2) = qc%pi_hat(:, i_w)
         coef(:, 3) = qc%T_RI(:, qc%i_wire, i_w)
         CALL q0_corr_minv_c_atom_columns(bs_env, coef, atom_of_RI, n_atom, fm_F)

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
            CALL cp_fm_scale_and_add(1.0_dp, fm_W_folded_time(i_t), qc%w2t(i_t, i_w), fm_dW)
         END DO
      END DO

      CALL cp_fm_release(fm_F)
      CALL cp_fm_release(fm_tmp)
      CALL cp_fm_release(fm_K)
      CALL cp_fm_release(fm_dW)
      CALL cp_fm_struct_release(struct_F)
      CALL cp_fm_struct_release(struct_aa)

      ! The correction is now inside W; its ingredients are dead.
      DEALLOCATE (qc%K_wire, qc%pi_hat, qc%C_eff, qc%profile, qc%T_RI)
      DEALLOCATE (s_atom, atom_of_RI, coef)

      qc%wall_time = qc%wall_time + m_walltime() - start_time
      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T59,A,F7.1,A)') &
         'Computed Γ-point correction of W (1D wire),', 'Execution time', qc%wall_time, ' s'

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
         CALL q0_corr_image_stencil(s_atom(X) - s_atom(Y), n_tab, i_u, w_u)
         v = w_u(1)*qc%K_wire(i_u(1) + 1, i_kern, iw) + w_u(2)*qc%K_wire(i_u(2) + 1, i_kern, iw)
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

   END SUBROUTINE q0_corr_add_folded_to_W_wire

! **************************************************************************************************
!> \brief F = M⁺_c E for a block-sparse E whose column (A, k) (index n_k(A−1) + k) holds coef(P, k)
!>        on the rows P of atom A only; F must have the row layout of M⁺_c:
!>          F(:, (A,k)) = Σ_{P∈A} M⁺_c(:, P) coef(P, k)
!> \param bs_env band-structure environment, for M⁺_c (q0_corr_minv_c)
!> \param coef per-function coefficients, (n_RI, n_k), replicated
!> \param atom_of_RI atom of every RI function
!> \param n_atom number of atoms
!> \param fm_F result, n_RI x n_k n_atom
! **************************************************************************************************
   SUBROUTINE q0_corr_minv_c_atom_columns(bs_env, coef, atom_of_RI, n_atom, fm_F)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: coef
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_RI
      INTEGER, INTENT(IN)                                :: n_atom
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_F

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_minv_c_atom_columns'
      INTEGER, PARAMETER                                 :: chunk = 2048, row_blk = 256

      INTEGER :: c0, c1, handle, i_blk, i_col, j_col, jc, k, n_blk, n_e, n_k, ncol_F, ncol_local, &
                 nrow_F, nrow_local, P, r0, r1
      INTEGER, DIMENSION(:), POINTER                     :: col_F, col_indices, row_F, row_indices
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: buf
      TYPE(cp_fm_type), POINTER                          :: fm_Minv_c
      TYPE(mp_comm_type)                                 :: comm_row

      CALL timeset(routineN, handle)
      fm_Minv_c => q0_corr_minv_c(bs_env)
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

   END SUBROUTINE q0_corr_minv_c_atom_columns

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
   SUBROUTINE q0_corr_add_mo_diag_to_ao(bs_env, i_spin, shift, fm_ao, fm_SC)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_spin
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: shift
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_ao
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: fm_SC

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_add_mo_diag_to_ao'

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

   END SUBROUTINE q0_corr_add_mo_diag_to_ao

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

! **************************************************************************************************
!> \brief Whether the head and zone remainder of the 2D Γ-point correction enter Σ^c in the AO basis
!>        (q0_corr_ao_head_sigma) instead of W: Γ-point W of a slab (two periodic directions) with
!>        GPW, whose AO form factors are integrated on the real-space grid of the SCF
!>        (q0_corr_ao_form_factors). Other methods (GAPW, GAPW_XC, ...) keep the correction of W
!>        in the RI basis (q0_corr_add_folded_to_W).
!> \param qs_env QS environment, for the DFT method
!> \param bs_env band-structure environment
!> \return .TRUE. for the AO head
! **************************************************************************************************
   FUNCTION q0_corr_ao_head_wanted(qs_env, bs_env) RESULT(wanted)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      LOGICAL                                            :: wanted

      TYPE(dft_control_type), POINTER                    :: dft_control

      NULLIFY (dft_control)
      CALL get_qs_env(qs_env, dft_control=dft_control)
      wanted = bs_env%gamma_point_W .AND. COUNT(bs_env%periodic /= 0) == 2 .AND. &
               dft_control%qs_control%gpw

   END FUNCTION q0_corr_ao_head_wanted

! **************************************************************************************************
!> \brief AO form-factor matrices of the slab head in the AO basis (q0_corr_ao_head_sigma) at the
!>        Γ-point of the periodic cell, in the layout of fm_s_Gamma,
!>
!>          E^n_λσ = ⟨ϕ_λ| e^{−nκ|z − z_s|} |ϕ_σ⟩,   n = 1, 2   (E^0 = S),   κ = sqrt(π/A) ,
!>
!>        the factors of the interpolation nodes q_n = nκ of e^{−q|z−z_s|} (2κ: radius of the disc with
!>        the area of the zone cell, A the cell area). z = r_{i_normal}, z_s the sheet plane
!>        of slab_atom_heights and z − z_s taken by the minimum image along the normal (period
!>        l_z = (a_{i_normal})_{i_normal}), as for the moments of the RI functions (q0_corr_z_moments).
!>        Integrated on the real-space grid of the SCF with the potential pre-multiplied by the volume
!>        element,
!>
!>          E^v_λσ = Σ_r ϕ_λ(r) [v(r) ΔV] ϕ_σ(r)   (integrate_v_rspace),
!>
!>        so they are built before GW releases the SCF grids and task lists. Checks: v = 1 must give
!>        S within eps_ao_overlap (largest absolute deviation), and 0 ≤ E^2_λλ ≤ E^1_λλ ≤ S_λλ on the
!>        diagonal (within eps_ao_overlap S_λλ). Sets qc%ao_head and qc%q_node = κ.
!> \param qs_env QS environment (pw_env, task list, overlap, neighbor list, particles, cell)
!> \param bs_env band-structure environment; fills bs_env%q0_corr%fm_ao_form
! **************************************************************************************************
   SUBROUTINE q0_corr_ao_form_factors(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_ao_form_factors'

      CHARACTER(LEN=256)                                 :: message
      INTEGER                                            :: handle, i, i_normal, i_v, j, k
      INTEGER, DIMENSION(2)                              :: i_par
      INTEGER, DIMENSION(2, 3)                           :: bo
      INTEGER, DIMENSION(3)                              :: lb
      REAL(KIND=dp)                                      :: area, dvol, dz, l_z, max_dev, &
                                                            start_time, z_sheet
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: diag_1, diag_2, diag_s, z_atom
      REAL(KIND=dp), DIMENSION(3)                        :: a_1, a_2
      REAL(KIND=dp), DIMENSION(3, 3)                     :: dh
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type)                                 :: mat_v
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type)                               :: v_rspace
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)
      start_time = m_walltime()
      qc => bs_env%q0_corr

      NULLIFY (pw_env, matrix_s, sab_orb, particle_set, cell, dft_control, auxbas_pw_pool)
      CALL get_qs_env(qs_env, pw_env=pw_env, matrix_s=matrix_s, sab_orb=sab_orb, &
                      particle_set=particle_set, cell=cell, dft_control=dft_control)
      CPASSERT(dft_control%qs_control%gpw)
      CPASSERT(dft_control%nimages == 1)

      ! node κ = sqrt(π/A): 2κ is the radius of the disc with the area (2π)²/A of the zone cell;
      ! A = |a_{i_par(1)} × a_{i_par(2)}| (qc%measure, set later by q0_corr_init)
      CALL q0_corr_slab_axes(cell%perd, i_par, i_normal)
      a_1(:) = cell%hmat(:, i_par(1))
      a_2(:) = cell%hmat(:, i_par(2))
      area = NORM2([a_1(2)*a_2(3) - a_1(3)*a_2(2), a_1(3)*a_2(1) - a_1(1)*a_2(3), &
                    a_1(1)*a_2(2) - a_1(2)*a_2(1)])
      qc%q_node = SQRT(pi/area)

      ! sheet plane z_s and period l_z along the normal, as for the RI moments (q0_corr_z_moments)
      ALLOCATE (z_atom(SIZE(particle_set)))
      CALL slab_atom_heights(particle_set, cell, z_atom, z_sheet)
      DEALLOCATE (z_atom)
      l_z = cell%hmat(i_normal, i_normal)

      ! grid function on the auxiliary basis grid, point (n_1, n_2, n_3) at Σ_d dh(:, d) (n_d − lb_d)
      CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool)
      CALL auxbas_pw_pool%create_pw(v_rspace)
      dvol = v_rspace%pw_grid%dvol
      dh(:, :) = v_rspace%pw_grid%dh
      lb(:) = v_rspace%pw_grid%bounds(1, :)
      bo(:, :) = v_rspace%pw_grid%bounds_local

      ! AO matrix with the sparsity of the overlap
      ALLOCATE (mat_v%matrix)
      CALL dbcsr_create(mat_v%matrix, template=matrix_s(1)%matrix, name='AO form factor')
      CALL cp_dbcsr_alloc_block_from_nbl(mat_v%matrix, sab_orb)

      IF (ALLOCATED(qc%fm_ao_form)) CALL cp_fm_release(qc%fm_ao_form)
      ALLOCATE (qc%fm_ao_form(2))

      ! i_v = 0: v = 1 (check against S), i_v = n = 1, 2: v = e^{−nκ|z − z_s|}
      DO i_v = 0, 2
         ! v(r) ΔV at the local grid points, z − z_s by the minimum image along the normal
         DO k = bo(1, 3), bo(2, 3)
            DO j = bo(1, 2), bo(2, 2)
               DO i = bo(1, 1), bo(2, 1)
                  dz = dh(i_normal, 1)*REAL(i - lb(1), dp) + dh(i_normal, 2)*REAL(j - lb(2), dp) + &
                       dh(i_normal, 3)*REAL(k - lb(3), dp) - z_sheet
                  dz = dz - l_z*ANINT(dz/l_z)
                  v_rspace%array(i, j, k) = EXP(-REAL(i_v, dp)*qc%q_node*ABS(dz))*dvol
               END DO
            END DO
         END DO
         ! E^v_λσ = Σ_r ϕ_λ(r) [v(r) ΔV] ϕ_σ(r)
         CALL dbcsr_set(mat_v%matrix, 0.0_dp)
         CALL integrate_v_rspace(v_rspace=v_rspace, hmat=mat_v, qs_env=qs_env, calculate_forces=.FALSE.)
         IF (i_v == 0) THEN
            ! max |E^(v=1) − S| on the blocks of the overlap
            CALL dbcsr_add(mat_v%matrix, matrix_s(1)%matrix, 1.0_dp, -1.0_dp)
            max_dev = dbcsr_maxabs(mat_v%matrix)
            IF (max_dev > eps_ao_overlap) THEN
               WRITE (message, '(A,ES9.2,A,ES9.2,A)') "Gamma-point correction: the overlap "// &
                  "integrated on the real-space grid deviates from S by ", max_dev, " (limit ", &
                  eps_ao_overlap, "); increase MGRID%CUTOFF or REL_CUTOFF"
               CPABORT(TRIM(message))
            END IF
         ELSE
            CALL cp_fm_create(qc%fm_ao_form(i_v), bs_env%fm_s_Gamma%matrix_struct)
            CALL copy_dbcsr_to_fm(mat_v%matrix, qc%fm_ao_form(i_v))
         END IF
      END DO
      CALL auxbas_pw_pool%give_back_pw(v_rspace)
      CALL dbcsr_deallocate_matrix(mat_v%matrix)

      ! 0 ≤ E^2_λλ ≤ E^1_λλ ≤ S_λλ (each within eps_ao_overlap S_λλ): e^{−nκ|z−z_s|} ∈ (0, 1]
      ALLOCATE (diag_s(bs_env%n_ao), diag_1(bs_env%n_ao), diag_2(bs_env%n_ao))
      CALL cp_fm_get_diag(bs_env%fm_s_Gamma, diag_s)
      CALL cp_fm_get_diag(qc%fm_ao_form(1), diag_1)
      CALL cp_fm_get_diag(qc%fm_ao_form(2), diag_2)
      IF (ANY(diag_2 < -eps_ao_overlap*diag_s) .OR. ANY(diag_2 > diag_1 + eps_ao_overlap*diag_s) .OR. &
          ANY(diag_1 > (1.0_dp + eps_ao_overlap)*diag_s)) THEN
         CALL cp_abort(__LOCATION__, "Gamma-point correction: the AO form factors integrated "// &
                       "on the real-space grid violate 0 <= E^2 <= E^1 <= S on the diagonal; "// &
                       "increase MGRID%CUTOFF or REL_CUTOFF")
      END IF
      DEALLOCATE (diag_s, diag_1, diag_2)

      qc%ao_head = .TRUE.
      qc%wall_time = qc%wall_time + m_walltime() - start_time

      CALL timestop(handle)

   END SUBROUTINE q0_corr_ao_form_factors

! **************************************************************************************************
!> \brief Slab: adds the head and zone remainder of the Γ-point correction to Σ^c at one output i
!>        (time point τ_i, or ω = 0) and spin, for both sectors,
!>
!>          Σ^c(−i|τ|) −= factor ΔS[G^occ(i|τ|)],   Σ^c(+i|τ|) += factor ΔS[G^vir(i|τ|)] ,
!>          ΔS_λσ[G] = Σ_{n=0}^{2} K_i^(n)(A(λ), A(σ)) [E^n G E^n]_λσ ,
!>          K_i^(n)(A,B) = (1/A) ½ [k_i^(n)(A,B) + k_i^(n)(B,A)] ,
!>
!>        with the exact pair charges and out-of-plane form factors of the orbital pair densities at
!>        the interpolation nodes q_n = nκ of e^{−q(u+u')} ≈ Σ_n L_n(q) e^{−nκu} e^{−nκu'},
!>        u = |z − z_s|: E^n = ⟨ϕ_λ| e^{−nκ|z − z_s|} |ϕ_σ⟩, E^0 = S (q0_corr_ao_form_factors),
!>        A(λ) the atom of ϕ_λ, A the cell area and k_i^(n) the node kernel of
!>        q0_corr_head_node_element at the output i (∘ element-wise with the atoms of the row and the
!>        column). With G^occ/vir = Σ_m C_µm f_m² C_νm over the sector (G_occ_vir_column_factors),
!>
!>          E^n G E^n = (E^n C f) (E^n C f)ᵀ ,
!>
!>        one product per node and sector with the n_AO x n_mo matrices E^n C (built at the first call
!>        per spin; E^1, E^2 are then released). G0W0, evGW0: factor = 1, outputs at the τ points;
!>        static COHSEX: τ = 0, i_out = 1, fm_Sigma_neg = fm_Sigma_pos = Σ^c(0) and factor = ½, i.e.
!>        Σ^c(0) += ½ (ΔS[G^vir] − ΔS[G^occ]).
!> \param bs_env band-structure environment (MOs, energies, AO form factors, kernel tables)
!> \param i_out output i of the frequency set (time point τ_i, or 1 for ω = 0)
!> \param tau |τ_i| (0 for static COHSEX)
!> \param ispin spin channel
!> \param fm_Sigma_neg Σ^c(−i|τ|), layout of fm_s_Gamma, updated in place
!> \param fm_Sigma_pos Σ^c(+i|τ|), layout of fm_s_Gamma, updated in place
!> \param factor factor of ΔS
! **************************************************************************************************
   SUBROUTINE q0_corr_ao_head_sigma(bs_env, i_out, tau, ispin, fm_Sigma_neg, fm_Sigma_pos, factor)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      INTEGER, INTENT(IN)                                :: i_out
      REAL(KIND=dp), INTENT(IN)                          :: tau
      INTEGER, INTENT(IN)                                :: ispin
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_Sigma_neg, fm_Sigma_pos
      REAL(KIND=dp), INTENT(IN)                          :: factor

      CHARACTER(LEN=*), PARAMETER :: routineN = 'q0_corr_ao_head_sigma'

      INTEGER                                            :: first_mo, handle, i_atom, i_sector, n, &
                                                            n_ao, ncol_local, nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_ao, cseg, rseg
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: start_time
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: column_factors
      TYPE(cp_fm_type)                                   :: fm_dS, fm_work, fm_X
      TYPE(q0_corr_type), POINTER                        :: qc

      CALL timeset(routineN, handle)
      start_time = m_walltime()

      qc => bs_env%q0_corr
      CPASSERT(qc%ao_head .AND. qc%tables_at_outputs)
      CPASSERT(i_out >= 1 .AND. i_out <= SIZE(qc%K_head, 2))
      ! the node of the AO form factors belongs to this cell area
      CPASSERT(ABS(qc%q_node - SQRT(pi/qc%measure)) <= eps_q_node*qc%q_node)
      n_ao = bs_env%n_ao

      ! E^n C, n = 0, 1, 2, per spin (C fixed during GW; evGW0 changes only the energies)
      IF (.NOT. ALLOCATED(qc%fm_ao_form_mo)) CALL ao_form_factors_times_mos(bs_env)

      ! atom A(µ) of every AO and the runs of local rows (columns) on one atom
      ALLOCATE (atom_of_ao(n_ao))
      DO i_atom = 1, SIZE(bs_env%i_ao_start_from_atom)
         atom_of_ao(bs_env%i_ao_start_from_atom(i_atom):bs_env%i_ao_end_from_atom(i_atom)) = i_atom
      END DO
      CALL cp_fm_get_info(fm_Sigma_neg, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)
      CALL atom_runs(row_indices(1:nrow_local), atom_of_ao, rseg)
      CALL atom_runs(col_indices(1:ncol_local), atom_of_ao, cseg)

      CALL cp_fm_create(fm_work, qc%fm_ao_form_mo(1, ispin)%matrix_struct)
      CALL cp_fm_create(fm_X, fm_Sigma_neg%matrix_struct)
      CALL cp_fm_create(fm_dS, fm_Sigma_neg%matrix_struct)

      ! i_sector 1: G^occ into Σ^c(−i|τ|), 2: G^vir into Σ^c(+i|τ|)
      DO i_sector = 1, 2
         ! f_m of G_occ_vir over the sector
         CALL G_occ_vir_column_factors(bs_env, tau, ispin, i_sector == 1, first_mo, column_factors)
         IF (SIZE(column_factors) > 0) THEN
            ! ΔS = Σ_n K^(n) ∘ (E^n C f)(E^n C f)ᵀ
            DO n = 0, 2
               CALL build_ao_propagator(qc%fm_ao_form_mo(n + 1, ispin), column_factors, first_mo, fm_work, fm_X)
               CALL kernel_times_product(qc, i_out, n, atom_of_ao, rseg, cseg, fm_X, n > 0, fm_dS)
            END DO
            IF (i_sector == 1) THEN
               CALL cp_fm_scale_and_add(1.0_dp, fm_Sigma_neg, -factor, fm_dS)
            ELSE
               CALL cp_fm_scale_and_add(1.0_dp, fm_Sigma_pos, factor, fm_dS)
            END IF
         END IF
         DEALLOCATE (column_factors)
      END DO

      CALL cp_fm_release(fm_work)
      CALL cp_fm_release(fm_X)
      CALL cp_fm_release(fm_dS)
      DEALLOCATE (atom_of_ao, rseg, cseg)

      qc%wall_time = qc%wall_time + m_walltime() - start_time

      CALL timestop(handle)

   END SUBROUTINE q0_corr_ao_head_sigma

! **************************************************************************************************
!> \brief E^n C, n = 0, 1, 2 (E^0 = S), for every spin (qc%fm_ao_form_mo(n + 1, spin)), in the layout
!>        of fm_mo_coeff_Gamma, for q0_corr_ao_head_sigma; releases E^1, E^2.
!> \param bs_env band-structure environment (S, MOs, AO form factors)
! **************************************************************************************************
   SUBROUTINE ao_form_factors_times_mos(bs_env)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      INTEGER                                            :: ispin, n, n_ao
      TYPE(q0_corr_type), POINTER                        :: qc

      qc => bs_env%q0_corr
      CPASSERT(ALLOCATED(qc%fm_ao_form))
      n_ao = bs_env%n_ao
      ALLOCATE (qc%fm_ao_form_mo(3, bs_env%n_spin))
      DO ispin = 1, bs_env%n_spin
         DO n = 0, 2
            CALL cp_fm_create(qc%fm_ao_form_mo(n + 1, ispin), bs_env%fm_mo_coeff_Gamma(ispin)%matrix_struct)
            IF (n == 0) THEN
               CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, bs_env%fm_s_Gamma, &
                                  bs_env%fm_mo_coeff_Gamma(ispin), 0.0_dp, qc%fm_ao_form_mo(n + 1, ispin))
            ELSE
               CALL parallel_gemm('N', 'N', n_ao, n_ao, n_ao, 1.0_dp, qc%fm_ao_form(n), &
                                  bs_env%fm_mo_coeff_Gamma(ispin), 0.0_dp, qc%fm_ao_form_mo(n + 1, ispin))
            END IF
         END DO
      END DO
      CALL cp_fm_release(qc%fm_ao_form)

   END SUBROUTINE ao_form_factors_times_mos

! **************************************************************************************************
!> \brief Runs of consecutive local indices on one atom: run r covers the local indices
!>        seg(r) .. seg(r + 1) − 1 (SIZE(seg) = number of runs + 1).
!> \param indices global AO index of every local row (column)
!> \param atom_of_ao atom of every AO
!> \param seg run boundaries, allocated here
! **************************************************************************************************
   SUBROUTINE atom_runs(indices, atom_of_ao, seg)
      INTEGER, DIMENSION(:), INTENT(IN)                  :: indices, atom_of_ao
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: seg

      INTEGER                                            :: i, n_seg
      INTEGER, DIMENSION(SIZE(indices)+1)                :: start

      n_seg = 0
      DO i = 1, SIZE(indices)
         IF (i > 1) THEN
            IF (atom_of_ao(indices(i)) == atom_of_ao(indices(i - 1))) CYCLE
         END IF
         n_seg = n_seg + 1
         start(n_seg) = i
      END DO
      start(n_seg + 1) = SIZE(indices) + 1
      ALLOCATE (seg(n_seg + 1))
      seg(:) = start(1:n_seg + 1)

   END SUBROUTINE atom_runs

! **************************************************************************************************
!> \brief fm_acc = K_i^(n) ∘ X (or fm_acc += K_i^(n) ∘ X) on the local elements, with the node kernel
!>        K_i^(n)(A,B) = (1/A) ½ [k_i^(n)(A,B) + k_i^(n)(B,A)] of q0_corr_ao_head_sigma evaluated once
!>        per pair of runs of local rows and columns on one atom each.
!> \param qc Γ-point correction data (tables at the outputs, cell area, node κ)
!> \param i_out output i
!> \param n interpolation node, 0, 1 or 2
!> \param atom_of_ao atom of every AO
!> \param rseg runs of local rows (atom_runs)
!> \param cseg runs of local columns
!> \param fm_X X
!> \param accumulate add to fm_acc instead of overwriting it
!> \param fm_acc result, layout of fm_X
! **************************************************************************************************
   SUBROUTINE kernel_times_product(qc, i_out, n, atom_of_ao, rseg, cseg, fm_X, accumulate, fm_acc)
      TYPE(q0_corr_type), INTENT(IN)                     :: qc
      INTEGER, INTENT(IN)                                :: i_out, n
      INTEGER, DIMENSION(:), INTENT(IN)                  :: atom_of_ao, rseg, cseg
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_X
      LOGICAL, INTENT(IN)                                :: accumulate
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_acc

      INTEGER                                            :: A_at, B_at, c0, c1, i_pair, i_seg, &
                                                            j_seg, n_cseg, n_rseg, r0, r1
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: inv_A, kern
      REAL(KIND=dp), DIMENSION(1)                        :: v_ab, v_ba

      CALL cp_fm_get_info(fm_X, row_indices=row_indices, col_indices=col_indices)
      inv_A = 1.0_dp/qc%measure
      n_rseg = SIZE(rseg) - 1
      n_cseg = SIZE(cseg) - 1

!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(dynamic, 16) &
!$OMP          SHARED(n_rseg, n_cseg, rseg, cseg, row_indices, col_indices, atom_of_ao, qc, i_out, &
!$OMP                 n, inv_A, fm_X, fm_acc, accumulate) &
!$OMP          PRIVATE(i_pair, i_seg, j_seg, r0, r1, c0, c1, A_at, B_at, v_ab, v_ba, kern)
      DO i_pair = 1, n_rseg*n_cseg
         i_seg = MOD(i_pair - 1, n_rseg) + 1
         j_seg = (i_pair - 1)/n_rseg + 1
         r0 = rseg(i_seg)
         r1 = rseg(i_seg + 1) - 1
         c0 = cseg(j_seg)
         c1 = cseg(j_seg + 1) - 1
         A_at = atom_of_ao(row_indices(r0))
         B_at = atom_of_ao(col_indices(c0))
         ! K_i^(n)(A,B), symmetrized over the two orderings of the atom pair
         CALL q0_corr_head_node_element(qc, A_at, B_at, n, i_out, i_out, v_ab)
         CALL q0_corr_head_node_element(qc, B_at, A_at, n, i_out, i_out, v_ba)
         kern = 0.5_dp*inv_A*(v_ab(1) + v_ba(1))
         IF (accumulate) THEN
            fm_acc%local_data(r0:r1, c0:c1) = fm_acc%local_data(r0:r1, c0:c1) + &
                                              kern*fm_X%local_data(r0:r1, c0:c1)
         ELSE
            fm_acc%local_data(r0:r1, c0:c1) = kern*fm_X%local_data(r0:r1, c0:c1)
         END IF
      END DO
!$OMP END PARALLEL DO

   END SUBROUTINE kernel_times_product

END MODULE gw_gamma_q0_corr
