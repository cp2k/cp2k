!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Γ-point head-and-wing correction of W for the tensor-based large-cell Γ GW and static
!>        COHSEX of periodic cells, see gw_ri_rs_Gamma_q0_corr. The two quantities
!>        the correction needs from the orbital-pair space are contracted with the 3-center
!>        integrals (µν|P)_m of the RI metric of the tensor code (get_3c_integrals) instead of
!>        the RI-RS grid:
!>
!>          (Zᵀ X)_Pα(iτ) = (2/n_spin/√A) Σ_σ Σ_µν (P|µν)_m Q^α_µν(iτ) ,
!>          Q^α_µν(iτ)    = Σ_ia C_µi e_i µ^α_ia e_a C_νa ,   e_n = e^(−|ε_n − ε_F| τ) ,
!>          Ω^α_µν(iω)    = Σ_Q (µν|Q)_m [M⁺_c T(iω)]_Qα ,
!>
!>        the wing projection of the response and the wing potential of the 3D Σ^c shifts.
!>        For a wire (1D) only α along the wire is used, and the same contraction gives the profile
!>        vector Zρ_P = Σ_µν (P|µν)_m D^eh_µν of the static electron-hole density.
!>        µ, ν: AOs as Γ-point Bloch sums; P, Q: RI_AUX functions; i (a): occupied (empty)
!>        states; α: x, y, z; A: repeat length (1D), layer area (2D) or cell volume Ω (3D).
!> \author Ritaj Tyagi
! **************************************************************************************************
MODULE gw_tensor_Gamma_q0_corr
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_copy, dbcsr_create, dbcsr_desymmetrize, dbcsr_distribution_get, &
        dbcsr_distribution_type, dbcsr_finalize, dbcsr_get_block_p, dbcsr_get_info, &
        dbcsr_get_stored_coordinates, dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, &
        dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, dbcsr_p_type, &
        dbcsr_release, dbcsr_reserve_blocks, dbcsr_set, dbcsr_type, dbcsr_type_no_symmetry
   USE cp_dbcsr_operations,             ONLY: cp_dbcsr_plus_fm_fm_t,&
                                              dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_dbcsr_redistribution,         ONLY: cp_dbcsr_from_subgroups,&
                                              cp_dbcsr_to_subgroups
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_to_fm_submat,&
                                              cp_fm_type
   USE dbt_api,                         ONLY: &
        dbt_clear, dbt_contract, dbt_create, dbt_destroy, dbt_distribution_destroy, &
        dbt_distribution_new, dbt_distribution_type, dbt_get_block, dbt_get_num_blocks, &
        dbt_get_stored_coordinates, dbt_iterator_blocks_left, dbt_iterator_next_block, &
        dbt_iterator_start, dbt_iterator_stop, dbt_iterator_type, dbt_nd_mp_comm, &
        dbt_pgrid_create, dbt_pgrid_destroy, dbt_pgrid_type, dbt_put_block, dbt_reserve_blocks, &
        dbt_type
   USE gw_ri_rs_Gamma_q0_corr,          ONLY: gamma_corr_build_coulomb_maps,&
                                              gamma_corr_init,&
                                              gamma_corr_minv_c_rep,&
                                              gamma_corr_response,&
                                              gamma_corr_sigma_shifts,&
                                              gamma_corr_tail_operator,&
                                              gamma_corr_transition_dipoles
   USE gw_ri_rs_Gamma_q0_corr_kernels,  ONLY: gamma_corr_active_dirs,&
                                              gamma_corr_n_tab_slab,&
                                              gamma_corr_tabulate
   USE gw_tensor_Gamma_3c,              ONLY: check_dist,&
                                              get_3c_integrals
   USE kinds,                           ONLY: dp
   USE machine,                         ONLY: m_walltime
   USE message_passing,                 ONLY: mp_comm_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_tensors_types,                ONLY: create_2c_tensor
   USE ri_rs_api,                       ONLY: gamma_corr_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_tensor_Gamma_q0_corr'

   PUBLIC :: tensor_gamma_corr_prepare, &
             tensor_gamma_corr_sigma_shifts

CONTAINS

! **************************************************************************************************
!> \brief Γ-point correction before W: charge maps, response with the wing projection Zᵀ X (and,
!>        1D, the profile vector Zρ) from the 3-center integrals, kernel tables (1D, 2D) or
!>        coefficients (3D) and, if W is computed, the 3D sphere-tail operator
!>        K = V^tr − V^E − ξ c cᵀ, all on the frequency set of gamma_corr_init: the minimax ω_k
!>        (G0W0) or ω = 0 for static COHSEX, where (Zᵀ X)(0) = Σ_t w⁰_t (Zᵀ X)(iτ_t). A dynamic
!>        1D or 2D run that reads all W(iτ) needs nothing: the W restart files contain ΔW. Static
!>        COHSEX never reads W files (check_for_restart_files).
!> \param qs_env QS environment
!> \param bs_env band-structure environment; fills bs_env%ri_rs%gamma_corr
!> \param mat_chi_Gamma_tau χ_PQ(Γ, iτ) of the tensor driver
! **************************************************************************************************
   SUBROUTINE tensor_gamma_corr_prepare(qs_env, bs_env, mat_chi_Gamma_tau)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mat_chi_Gamma_tau

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tensor_gamma_corr_prepare'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: t_start
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: Zrho
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: ZX_time
      TYPE(gamma_corr_type), POINTER                     :: gc

      CALL timeset(routineN, handle)

      gc => bs_env%ri_rs%gamma_corr

      ! enabled, wire/slab/bulk, sphere-tail switch, measure L (A, Ω) and reciprocal vectors
      CALL gamma_corr_init(bs_env)
      CPASSERT(gc%enabled)

      ! 1D, 2D: ΔW is part of the W(iτ) restart files and no other step uses the correction
      ! (dynamic only: static COHSEX builds W(iω = 0) here and has no W files)
      IF ((gc%slab .OR. gc%wire) .AND. bs_env%all_W_exist .AND. .NOT. gc%static) THEN
         CALL timestop(handle)
         RETURN
      END IF

      ! V(0), ĉ, F_density = M⁺_c Π V_b^(1/2), G_extern = V(0) Π V_b^(−1/2)
      CALL gamma_corr_build_coulomb_maps(qs_env, bs_env)

      ! (Zᵀ X)_Pα(iτ) = (2/n_spin/√A) Σ_σ Σ_µν (P|µν)_m Q^α_µν(iτ)
      ! 1D: Zρ_P = Σ_µν (P|µν)_m D^eh_µν
      t_start = m_walltime()
      ALLOCATE (ZX_time(bs_env%n_RI, 3, bs_env%num_time_freq_points))
      IF (gc%wire) THEN
         ALLOCATE (Zrho(bs_env%n_RI))
         CALL tensor_gamma_corr_wing_projection(qs_env, bs_env, ZX_time, Zrho)
      ELSE
         CALL tensor_gamma_corr_wing_projection(qs_env, bs_env, ZX_time)
      END IF
      gc%wall_time = gc%wall_time + m_walltime() - t_start

      ! S_αβ(iω) = Y_αβ − [Eᵀ B⁻¹ E]_αβ,  T_Pα(iω) = [G_extern B⁻¹ E]_Pα,  E = F_densityᵀ Zᵀ X,
      ! with (Zᵀ X)(iω_k) = Σ_t gc%t2w(k, t) (Zᵀ X)(iτ_t) at the correction frequencies ω_k
      IF (gc%wire) THEN
         CALL gamma_corr_response(bs_env, qs_env, mat_chi_Gamma_tau, ZX_time=ZX_time, Zrho=Zrho)
         DEALLOCATE (Zrho)
      ELSE
         CALL gamma_corr_response(bs_env, qs_env, mat_chi_Gamma_tau, ZX_time=ZX_time)
      END IF
      DEALLOCATE (ZX_time)

      ! 1D, 2D: kernel tables over R; 3D: head constant and the A, B tensors
      CALL gamma_corr_tabulate(bs_env, n_tab=gamma_corr_n_tab_slab, qs_env=qs_env)
      gc%ready = .TRUE.

      IF (gc%bulk) THEN
         IF (bs_env%all_W_exist .AND. .NOT. gc%static) THEN
            ! W(iτ) is read with its sphere-tail term: the cached V(0) has no consumer
            IF (gc%V_zero_cached) THEN
               CALL cp_fm_release(gc%fm_V_zero)
               gc%V_zero_cached = .FALSE.
            END IF
         ELSE IF (gc%tail_3d) THEN
            ! K = V^tr − V^E − ξ c cᵀ, added to W by get_W_MIC (static: compute_W_MIC_freq_zero_Gamma);
            ! needs the cached V(0)
            CALL gamma_corr_tail_operator(qs_env, bs_env, gc%fm_K_tail)
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE tensor_gamma_corr_prepare

! **************************************************************************************************
!> \brief 3D Γ-point shifts ΔΣ^c_n of gamma_corr_sigma_shifts with the wing potential from the
!>        3-center integrals, per correction frequency ω_w (minimax grid, or ω = 0 for static
!>        COHSEX):
!>
!>          u_Qα(iω_w)  = [M⁺_c T(iω_w)]_Qα ,
!>          Ω^α_µν(iω_w) = Σ_Q (µν|Q)_m u_Qα(iω_w) .
!> \param qs_env QS environment
!> \param bs_env band-structure environment, after tensor_gamma_corr_prepare
!> \param dSigma ΔΣ^c_n(±i|τ_t|), (n_mo, n_t, sector 1 = + / 2 = −, n_spin); allocated here;
!>        G0W0 only
!> \param dSigma_static ΔΣ^c_n(iω = 0), (n_mo, n_spin); allocated here; static COHSEX only
! **************************************************************************************************
   SUBROUTINE tensor_gamma_corr_sigma_shifts(qs_env, bs_env, dSigma, dSigma_static)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :), INTENT(OUT), OPTIONAL    :: dSigma
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :), &
         INTENT(OUT), OPTIONAL                           :: dSigma_static

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tensor_gamma_corr_sigma_shifts'

      INTEGER                                            :: handle, i_dir, i_w, n_RI, n_w
      REAL(KIND=dp)                                      :: t_start
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: u_RI
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mat_wing_ao
      TYPE(gamma_corr_type), POINTER                     :: gc

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      gc => bs_env%ri_rs%gamma_corr
      CPASSERT(gc%ready .AND. gc%bulk)
      CPASSERT(ALLOCATED(gc%T_RI))
      n_RI = bs_env%n_RI
      n_w = gc%n_w

      ! u(iω_w) = M⁺_c T(iω_w), replicated n_RI x 3 per frequency
      ALLOCATE (u_RI(n_RI, 3, n_w))
      DO i_w = 1, n_w
         CALL gamma_corr_minv_c_rep(bs_env, gc%T_RI(:, :, i_w), u_RI(:, :, i_w))
      END DO

      ! Ω^α_µν(iω_w) = Σ_Q (µν|Q)_m u_Qα(iω_w), non-symmetric AO matrices
      NULLIFY (mat_wing_ao)
      CALL dbcsr_allocate_matrix_set(mat_wing_ao, 3, n_w)
      DO i_w = 1, n_w
         DO i_dir = 1, 3
            ALLOCATE (mat_wing_ao(i_dir, i_w)%matrix)
            CALL dbcsr_create(mat_wing_ao(i_dir, i_w)%matrix, template=bs_env%mat_ao_ao%matrix)
         END DO
      END DO
      CALL tensor_gamma_corr_3c_contract(qs_env, bs_env, mat_wing_ao, n_RI, 3*n_w, u_RI, project=.FALSE.)
      DEALLOCATE (u_RI)
      gc%wall_time = gc%wall_time + m_walltime() - t_start

      ! ΔΣ^c_n(±i|τ|) (G0W0) or ΔΣ^c_n(iω = 0) (static COHSEX) from the orbital-pair kernel Ŵ_nm
      CALL gamma_corr_sigma_shifts(bs_env, dSigma, mat_wing_ao=mat_wing_ao, &
                                   dSigma_static=dSigma_static)

      CALL dbcsr_deallocate_matrix_set(mat_wing_ao)

      CALL timestop(handle)

   END SUBROUTINE tensor_gamma_corr_sigma_shifts

! **************************************************************************************************
!> \brief Wing projection of the response from the 3-center integrals,
!>
!>          (Zᵀ X)_Pα(iτ) = (2/n_spin/√A) Σ_σ Σ_µν (P|µν)_m Q^α_µν(iτ) ,
!>          Q^α(iτ) = C_occ Gᵀ ,   G = C_vir Dᵀ ,   D_ia = e_i µ^α_ia e_a ,
!>
!>        and, for a wire, in the same contraction the profile vector of the electron-hole density,
!>
!>          Zρ_P = Σ_µν (P|µν)_m D^eh_µν ,   D^eh = Σ_σ Σ_n C_µn y_n C_νn ,
!>          y_i = Σ_a (µ_ia)² 2/Δ_ia ,   y_a = Σ_i (µ_ia)² 2/Δ_ia ,   Δ_ia = ε_a − ε_i ,
!>
!>        with µ_ia along the wire. (P|µν)_m is symmetric in µν, so only ½ (C_occ Gᵀ + G C_occᵀ)
!>        is built, on the sparsity pattern of the overlap matrix.
!> \param qs_env QS environment, for the overlap pattern of S
!> \param bs_env band-structure environment, for MOs, levels, τ grid and the measure A
!> \param ZX_time (Zᵀ X)_Pα(iτ_t), n_RI x 3 x n_t, complete on every rank; zero for the directions
!>        that gamma_corr_active_dirs leaves out (α = i_normal of a slab, α ≠ i_wire of a wire)
!> \param Zrho Zρ_P, n_RI, complete on every rank; wire only (unnormalised)
! **************************************************************************************************
   SUBROUTINE tensor_gamma_corr_wing_projection(qs_env, bs_env, ZX_time, Zrho)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(OUT)     :: ZX_time
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT), OPTIONAL :: Zrho

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tensor_gamma_corr_wing_projection'

      INTEGER :: handle, i_a, i_col, i_dir, i_i, i_mat, i_row, i_spin, i_t, n_ao, n_dir, n_mat, &
         n_mo, n_occ, n_RI, n_t, n_t_eh, n_vir, ncol_local, nrow_local
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: dirs
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: e_fermi, tau, y_ia
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: exp_occ, exp_vir, y_mo
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: b_RI
      TYPE(cp_fm_struct_type), POINTER                   :: struct_ao_occ
      TYPE(cp_fm_type)                                   :: fm_C_occ, fm_D, fm_G, fm_V
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: fm_mu
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mat_Q
      TYPE(gamma_corr_type), POINTER                     :: gc

      CALL timeset(routineN, handle)

      gc => bs_env%ri_rs%gamma_corr
      n_ao = bs_env%n_ao
      n_RI = bs_env%n_RI
      n_t = bs_env%num_time_freq_points
      n_mo = bs_env%n_mo_retained
      IF (n_mo <= 0) n_mo = n_ao
      CPASSERT(SIZE(ZX_time, 1) == n_RI)
      CPASSERT(SIZE(ZX_time, 2) == 3)
      CPASSERT(SIZE(ZX_time, 3) == n_t)
      CPASSERT(gc%wire .EQV. PRESENT(Zrho))

      ! Cartesian directions α = dirs(1 .. n_mat) as in gamma_corr_response: the in-plane axes i_par
      ! of a slab, only α = i_wire for a wire; dipoles are built for α = 1 .. n_dir = dirs(n_mat)
      n_mat = COUNT(gamma_corr_active_dirs(gc))
      ALLOCATE (dirs(n_mat))
      dirs(:) = PACK([1, 2, 3], gamma_corr_active_dirs(gc))
      n_dir = dirs(n_mat)
      ! mat_Q(:, n_t + 1) holds D^eh of a wire (first index 1)
      n_t_eh = n_t
      IF (gc%wire) n_t_eh = n_t + 1

      ! µ^α_ia, distributed n_occ x n_vir per direction and spin
      CALL gamma_corr_transition_dipoles(bs_env, n_dir, fm_mu)

      ! Q^α(iτ_t), summed over the spins, as symmetric AO matrices with the pattern of S
      NULLIFY (mat_Q)
      CALL tensor_gamma_corr_create_matrices(qs_env, mat_Q, n_mat, n_t_eh)

      DO i_spin = 1, bs_env%n_spin
         n_occ = bs_env%n_occ(i_spin)
         n_vir = n_mo - n_occ
         e_fermi = bs_env%e_fermi(i_spin)

         ! C_occ, G (n_AO x n_occ) and D (layout of fm_mu)
         NULLIFY (struct_ao_occ)
         CALL cp_fm_struct_create(struct_ao_occ, &
                                  template_fmstruct=bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct, &
                                  ncol_global=n_occ)
         CALL cp_fm_create(fm_C_occ, struct_ao_occ)
         CALL cp_fm_create(fm_G, struct_ao_occ)
         CALL cp_fm_struct_release(struct_ao_occ)
         CALL cp_fm_create(fm_D, fm_mu(n_dir, i_spin)%matrix_struct)
         CALL cp_fm_to_fm_submat(bs_env%fm_mo_coeff_Gamma(i_spin), fm_C_occ, n_ao, n_occ, &
                                 1, 1, 1, 1)
         CALL cp_fm_get_info(fm_D, nrow_local=nrow_local, ncol_local=ncol_local, &
                             row_indices=row_indices, col_indices=col_indices)
         ALLOCATE (exp_occ(n_occ), exp_vir(n_vir))

         DO i_t = 1, n_t
            ! e_i = e^(−|ε_i − ε_F| τ), e_a = e^(−|ε_a − ε_F| τ); e_i e_a = e^(−Δ_ia τ)
            tau = bs_env%time_frequency_grid%imaginary_time(i_t)
            DO i_i = 1, n_occ
               exp_occ(i_i) = EXP(-ABS(bs_env%eigenval_scf_Gamma(i_i, i_spin) - e_fermi)*tau)
            END DO
            DO i_a = 1, n_vir
               exp_vir(i_a) = EXP(-ABS(bs_env%eigenval_scf_Gamma(n_occ + i_a, i_spin) - &
                                       e_fermi)*tau)
            END DO

            DO i_mat = 1, n_mat
               i_dir = dirs(i_mat)
               ! D_ia = e_i µ^α_ia e_a on the local elements
               DO i_col = 1, ncol_local
                  DO i_row = 1, nrow_local
                     fm_D%local_data(i_row, i_col) = exp_occ(row_indices(i_row))* &
                                                     fm_mu(i_dir, i_spin)%local_data(i_row, i_col)* &
                                                     exp_vir(col_indices(i_col))
                  END DO
               END DO
               ! G = C_vir Dᵀ (n_AO x n_occ), C_vir the MO columns n_occ+1 .. n_mo
               CALL parallel_gemm('N', 'T', n_ao, n_occ, n_vir, 1.0_dp, &
                                  bs_env%fm_mo_coeff_Gamma(i_spin), fm_D, 0.0_dp, fm_G, &
                                  a_first_col=n_occ + 1)
               ! Q^α += ½ (C_occ Gᵀ + G C_occᵀ) on the pattern (symmetry_mode 1 halves alpha)
               CALL cp_dbcsr_plus_fm_fm_t(mat_Q(i_mat, i_t)%matrix, &
                                          matrix_v=fm_C_occ, matrix_g=fm_G, ncol=n_occ, &
                                          alpha=1.0_dp, keep_sparsity=.TRUE., symmetry_mode=1)
            END DO
         END DO

         IF (gc%wire) THEN
            ! y_i = Σ_a (µ_ia)² 2/Δ_ia, y_a = Σ_i (µ_ia)² 2/Δ_ia (y_mo(n_occ + a)) from the local
            ! elements; columns n_mo+1 .. n_AO of C get weight 0
            ALLOCATE (y_mo(n_ao))
            y_mo(:) = 0.0_dp
            DO i_col = 1, ncol_local
               i_a = n_occ + col_indices(i_col)
               DO i_row = 1, nrow_local
                  i_i = row_indices(i_row)
                  y_ia = 2.0_dp*fm_mu(n_dir, i_spin)%local_data(i_row, i_col)**2/ &
                         (bs_env%eigenval_scf_Gamma(i_a, i_spin) - &
                          bs_env%eigenval_scf_Gamma(i_i, i_spin))
                  y_mo(i_i) = y_mo(i_i) + y_ia
                  y_mo(i_a) = y_mo(i_a) + y_ia
               END DO
            END DO
            CALL fm_mu(n_dir, i_spin)%matrix_struct%para_env%sum(y_mo)
            ! D^eh += V Vᵀ on the pattern, V = C diag(√y) (n_AO x n_mo)
            CALL cp_fm_create(fm_V, bs_env%fm_mo_coeff_Gamma(i_spin)%matrix_struct)
            CALL cp_fm_column_scale(fm_V, SQRT(y_mo), source=bs_env%fm_mo_coeff_Gamma(i_spin))
            CALL cp_dbcsr_plus_fm_fm_t(mat_Q(1, n_t_eh)%matrix, matrix_v=fm_V, ncol=n_mo, &
                                       alpha=1.0_dp, keep_sparsity=.TRUE.)
            CALL cp_fm_release(fm_V)
            DEALLOCATE (y_mo)
         END IF

         DEALLOCATE (exp_occ, exp_vir)
         CALL cp_fm_release(fm_C_occ)
         CALL cp_fm_release(fm_G)
         CALL cp_fm_release(fm_D)
      END DO
      CALL cp_fm_release(fm_mu)

      ! b_P,(α,t) = Σ_µν (P|µν)_m Q^α_µν(iτ_t) and, for a wire, b_P,(1,n_t+1) = Zρ_P,
      ! complete on every rank
      ALLOCATE (b_RI(n_RI, n_mat, n_t_eh))
      CALL tensor_gamma_corr_3c_contract(qs_env, bs_env, mat_Q, n_RI, n_mat*n_t_eh, b_RI, project=.TRUE.)
      CALL bs_env%para_env%sum(b_RI)
      CALL dbcsr_deallocate_matrix_set(mat_Q)

      ! (Zᵀ X)_Pα(iτ_t) = (2/n_spin/√A) b_P,(α,t)
      ZX_time(:, :, :) = 0.0_dp
      ZX_time(:, dirs, :) = 2.0_dp/REAL(bs_env%n_spin, dp)/SQRT(gc%measure)*b_RI(:, :, 1:n_t)
      IF (gc%wire) Zrho(:) = b_RI(:, 1, n_t_eh)
      DEALLOCATE (b_RI, dirs)

      CALL timestop(handle)

   END SUBROUTINE tensor_gamma_corr_wing_projection

! **************************************************************************************************
!> \brief Zero symmetric AO matrices with the sparsity pattern of the overlap matrix S: the
!>        image-summed (µν|P)_m vanishes unless µ and ν overlap.
!> \param qs_env QS environment, for S
!> \param mats mats(i1, i2), n1 x n2 matrices, allocated here
!> \param n1 first dimension of mats
!> \param n2 second dimension of mats
! **************************************************************************************************
   SUBROUTINE tensor_gamma_corr_create_matrices(qs_env, mats, n1, n2)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: mats
      INTEGER, INTENT(IN)                                :: n1, n2

      INTEGER                                            :: i1, i2
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s

      NULLIFY (matrix_s)
      CALL get_qs_env(qs_env, matrix_s=matrix_s)

      CALL dbcsr_allocate_matrix_set(mats, n1, n2)
      DO i2 = 1, n2
         DO i1 = 1, n1
            ALLOCATE (mats(i1, i2)%matrix)
            CALL dbcsr_create(mats(i1, i2)%matrix, template=matrix_s(1)%matrix)
            CALL dbcsr_copy(mats(i1, i2)%matrix, matrix_s(1)%matrix)
            CALL dbcsr_set(mats(i1, i2)%matrix, 0.0_dp)
         END DO
      END DO

   END SUBROUTINE tensor_gamma_corr_create_matrices

! **************************************************************************************************
!> \brief Contraction of n_k AO matrices or RI vectors with the 3-center integrals (µν|P) of the
!>        tensor code (get_3c_integrals, with the store of χ or W if it is in use), using a dummy
!>        tensor index K = 1 .. n_k (one block):
!>
!>          project:        b_PK   = Σ_µν (P|µν) t_X(K, µ, ν) ,  t_X(K, µ, ν) = X^K_µν (from mats)
!>          .NOT. project:  Ω^K_µν = Σ_Q (µν|Q) t_u(Q, K) ,   t_u(Q, K) = u_QK (from vec)
!>
!>        Tiles as in χ (project: µ in i atoms, ν in inner-loop atoms) and in W (not project:
!>        µ in i atoms, P in inner-loop atoms). The tensor groups with the same i atoms (one row
!>        of the group mesh) share out the inner-loop intervals, so that every tile is taken once.
!>        The (K, µ, ν) tensor has the AO distribution of the group-local AO matrices and K not
!>        distributed: block (1, a, b) belongs to the owner of block (a, b) of those matrices.
!> \param qs_env QS environment
!> \param bs_env band-structure environment
!> \param mats X^K (project; symmetric) or Ω^K (not project; non-symmetric, filled here), with
!>        K = i1 + (i2 − 1) SIZE(mats, 1)
!> \param n_RI number of RI functions
!> \param n_k number of matrices, SIZE(mats)
!> \param vec b (project; complete after a sum over bs_env%para_env) or u (not project; replicated)
!> \param project .TRUE.: b from mats; .FALSE.: mats from u
! **************************************************************************************************
   SUBROUTINE tensor_gamma_corr_3c_contract(qs_env, bs_env, mats, n_RI, n_k, vec, project)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), INTENT(IN)    :: mats
      INTEGER, INTENT(IN)                                :: n_RI, n_k
      REAL(KIND=dp), DIMENSION(n_RI, n_k), INTENT(INOUT) :: vec
      LOGICAL, INTENT(IN)                                :: project

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tensor_gamma_corr_3c_contract'

      INTEGER :: atom_a, atom_b, atom_c, comm_handle, handle, i1, i2, i_blk, i_group, i_ivl, &
         IL_ivl, k, my_col, my_group, n_blk, n_col, proc_m, proc_t, r0
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: dist_1, dist_2
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: blk_ind
      INTEGER, DIMENSION(2)                              :: bounds_RI, i_atoms, IL_atoms, ind_2, &
                                                            pdims_2d
      INTEGER, DIMENSION(2, 2)                           :: bounds_ao
      INTEGER, DIMENSION(3)                              :: ind_3
      INTEGER, DIMENSION(:), POINTER                     :: col_dist, row_dist
      LOGICAL                                            :: dist_too_long, found
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: blk_2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: blk_3
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_distribution_type)                      :: dist_m
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(dbcsr_type)                                   :: mat_nosym
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:)        :: mat_local
      TYPE(dbt_distribution_type)                        :: dist_t
      TYPE(dbt_iterator_type)                            :: iter_t
      TYPE(dbt_pgrid_type)                               :: pgrid
      TYPE(dbt_type)                                     :: t_ao, t_ri
      TYPE(dbt_type), POINTER                            :: t_3c_use
      TYPE(dbt_type), TARGET                             :: t_3c
      TYPE(mp_comm_type)                                 :: comm_2d

      CALL timeset(routineN, handle)

      CPASSERT(SIZE(mats) == n_k)

      ! my column (0 .. n_col − 1) among the tensor groups with my i atoms
      my_group = bs_env%para_env%mepos/bs_env%group_size_tensor
      n_col = 0
      my_col = 0
      DO i_group = 1, bs_env%num_tensor_groups
         IF (ALL(bs_env%atoms_i_t_group(:, i_group) == bs_env%atoms_i)) THEN
            IF (i_group <= my_group) my_col = my_col + 1
            n_col = n_col + 1
         END IF
      END DO

      ! t_ao(K, µ, ν) on the process grid of mat_ao_ao_tensor, as dbt_create from a matrix
      NULLIFY (row_dist, col_dist)
      CALL dbcsr_get_info(bs_env%mat_ao_ao_tensor%matrix, distribution=dist_m)
      CALL dbcsr_distribution_get(dist_m, group=comm_handle, row_dist=row_dist, col_dist=col_dist, &
                                  nprows=pdims_2d(1), npcols=pdims_2d(2))
      CALL comm_2d%set_handle(comm_handle)
      pgrid = dbt_nd_mp_comm(comm_2d, [1, 2], [3], dims_nd=[1, pdims_2d(1), pdims_2d(2)], &
                             pdims_2d=pdims_2d, nsplit=1, dimsplit=1)
      CALL dbt_distribution_new(dist_t, pgrid, [0], row_dist, col_dist)
      CALL dbt_create(t_ao, "(K AO | AO)", dist_t, [1, 2], [3], [n_k], bs_env%sizes_AO, &
                      bs_env%sizes_AO)
      CALL dbt_distribution_destroy(dist_t)
      CALL dbt_pgrid_destroy(pgrid)

      ! t_ri(P, K) on the default 2D grid of the group
      pdims_2d = 0
      CALL dbt_pgrid_create(bs_env%para_env_tensor, pdims_2d, pgrid)
      CALL create_2c_tensor(t_ri, dist_1, dist_2, pgrid, bs_env%sizes_RI, [n_k], name="(RI | K)")
      DEALLOCATE (dist_1, dist_2)
      CALL dbt_pgrid_destroy(pgrid)

      ALLOCATE (mat_local(n_k))
      DO k = 1, n_k
         CALL dbcsr_create(mat_local(k), template=bs_env%mat_ao_ao_tensor%matrix)
      END DO

      IF (project) THEN
         ! X^K, desymmetrized, to the groups (block rows of the group's i atoms)
         CALL dbcsr_create(mat_nosym, template=mats(1, 1)%matrix, matrix_type=dbcsr_type_no_symmetry)
         DO k = 1, n_k
            i1 = 1 + MOD(k - 1, SIZE(mats, 1))
            i2 = 1 + (k - 1)/SIZE(mats, 1)
            CALL dbcsr_desymmetrize(mats(i1, i2)%matrix, mat_nosym)
            CALL cp_dbcsr_to_subgroups(mat_nosym, mat_local(k), bs_env%para_env, &
                                       bs_env%group_size_tensor, bs_env%atoms_i_t_group)
         END DO
         CALL dbcsr_release(mat_nosym)

         ! t_X(K, a, b) = [X^1_ab, .., X^n_k_ab] for the local blocks (a, b), the same for all K
         n_blk = 0
         CALL dbcsr_iterator_start(iter, mat_local(1))
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, atom_a, atom_b)
            n_blk = n_blk + 1
         END DO
         CALL dbcsr_iterator_stop(iter)
         ALLOCATE (blk_ind(n_blk, 3))
         n_blk = 0
         CALL dbcsr_iterator_start(iter, mat_local(1))
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, atom_a, atom_b)
            n_blk = n_blk + 1
            blk_ind(n_blk, :) = [1, atom_a, atom_b]
            CALL dbt_get_stored_coordinates(t_ao, blk_ind(n_blk, :), proc_t)
            CALL dbcsr_get_stored_coordinates(mat_local(1), atom_a, atom_b, proc_m)
            CPASSERT(proc_t == proc_m)
         END DO
         CALL dbcsr_iterator_stop(iter)
         CALL dbt_reserve_blocks(t_ao, blk_ind)
         DO i_blk = 1, n_blk
            atom_a = blk_ind(i_blk, 2)
            atom_b = blk_ind(i_blk, 3)
            ALLOCATE (blk_3(n_k, bs_env%sizes_AO(atom_a), bs_env%sizes_AO(atom_b)))
            DO k = 1, n_k
               CALL dbcsr_get_block_p(mat_local(k), atom_a, atom_b, block, found)
               CPASSERT(found)
               blk_3(k, :, :) = block(:, :)
            END DO
            CALL dbt_put_block(t_ao, [1, atom_a, atom_b], SHAPE(blk_3), blk_3)
            DEALLOCATE (blk_3)
         END DO
         DEALLOCATE (blk_ind)

         ! b_PK += Σ_µν (P|µν) t_X(K, µ, ν) over the tiles (µ ∈ i atoms, ν ∈ inner-loop atoms)
         CALL dbt_create(bs_env%t_RI_AO__AO, t_3c)
         DO i_ivl = 1, bs_env%n_intervals_i
            i_atoms = bs_env%i_atom_intervals(1:2, i_ivl)
            DO IL_ivl = 1, bs_env%n_intervals_inner_loop_atoms
               IF (MODULO(IL_ivl - 1, n_col) /= my_col) CYCLE
               IL_atoms = bs_env%inner_loop_atom_intervals(1:2, IL_ivl)
               CALL check_dist(i_atoms, IL_atoms, qs_env, bs_env, dist_too_long)
               IF (dist_too_long) CYCLE
               CALL get_3c_integrals(qs_env, bs_env, bs_env%store_3c_chi, t_3c, t_3c_use, &
                                     atoms_AO_1=i_atoms, atoms_AO_2=IL_atoms)
               bounds_ao(1:2, 1) = [bs_env%i_ao_start_from_atom(i_atoms(1)), &
                                    bs_env%i_ao_end_from_atom(i_atoms(2))]
               bounds_ao(1:2, 2) = [bs_env%i_ao_start_from_atom(IL_atoms(1)), &
                                    bs_env%i_ao_end_from_atom(IL_atoms(2))]
               CALL dbt_contract(alpha=1.0_dp, tensor_1=t_3c_use, tensor_2=t_ao, &
                                 beta=1.0_dp, tensor_3=t_ri, &
                                 contract_1=[2, 3], notcontract_1=[1], map_1=[1], &
                                 contract_2=[2, 3], notcontract_2=[1], map_2=[2], &
                                 bounds_1=bounds_ao)
               CALL dbt_clear(t_3c)
            END DO
         END DO
         CALL dbt_destroy(t_3c)

         ! b from the local blocks of t_ri
         ! (one block per RI atom: the threads write disjoint rows)
         vec(:, :) = 0.0_dp
!$OMP PARALLEL DEFAULT(NONE) SHARED(t_ri, vec, bs_env) PRIVATE(iter_t, ind_2, blk_2, found, r0)
         CALL dbt_iterator_start(iter_t, t_ri)
         DO WHILE (dbt_iterator_blocks_left(iter_t))
            CALL dbt_iterator_next_block(iter_t, ind_2)
            CALL dbt_get_block(t_ri, ind_2, blk_2, found)
            CPASSERT(found)
            r0 = bs_env%i_RI_start_from_atom(ind_2(1))
            vec(r0:r0 + SIZE(blk_2, 1) - 1, :) = blk_2(:, :)
            DEALLOCATE (blk_2)
         END DO
         CALL dbt_iterator_stop(iter_t)
!$OMP END PARALLEL

      ELSE

         ! t_u(Q, K) = u_QK: every rank puts the blocks it owns
         ALLOCATE (blk_ind(bs_env%n_atom, 2))
         n_blk = 0
         DO atom_c = 1, bs_env%n_atom
            CALL dbt_get_stored_coordinates(t_ri, [atom_c, 1], proc_t)
            IF (proc_t /= bs_env%para_env_tensor%mepos) CYCLE
            n_blk = n_blk + 1
            blk_ind(n_blk, :) = [atom_c, 1]
         END DO
         CALL dbt_reserve_blocks(t_ri, blk_ind(1:n_blk, :))
         DO i_blk = 1, n_blk
            atom_c = blk_ind(i_blk, 1)
            r0 = bs_env%i_RI_start_from_atom(atom_c)
            ALLOCATE (blk_2(bs_env%sizes_RI(atom_c), n_k))
            blk_2(:, :) = vec(r0:r0 + bs_env%sizes_RI(atom_c) - 1, :)
            CALL dbt_put_block(t_ri, [atom_c, 1], SHAPE(blk_2), blk_2)
            DEALLOCATE (blk_2)
         END DO
         DEALLOCATE (blk_ind)

         ! t_Ω(K, µ, ν) += Σ_Q (µν|Q) t_u(Q, K) over the tiles (µ ∈ i atoms, Q ∈ inner-loop atoms)
         CALL dbt_create(bs_env%t_RI__AO_AO, t_3c)
         DO i_ivl = 1, bs_env%n_intervals_i
            i_atoms = bs_env%i_atom_intervals(1:2, i_ivl)
            DO IL_ivl = 1, bs_env%n_intervals_inner_loop_atoms
               IF (MODULO(IL_ivl - 1, n_col) /= my_col) CYCLE
               IL_atoms = bs_env%inner_loop_atom_intervals(1:2, IL_ivl)
               CALL get_3c_integrals(qs_env, bs_env, bs_env%store_3c_W, t_3c, t_3c_use, &
                                     atoms_AO_1=i_atoms, atoms_RI=IL_atoms)
               bounds_RI(1:2) = [bs_env%i_RI_start_from_atom(IL_atoms(1)), &
                                 bs_env%i_RI_end_from_atom(IL_atoms(2))]
               bounds_ao(1:2, 1) = [bs_env%i_ao_start_from_atom(i_atoms(1)), &
                                    bs_env%i_ao_end_from_atom(i_atoms(2))]
               bounds_ao(1:2, 2) = [1, bs_env%n_ao]
               CALL dbt_contract(alpha=1.0_dp, tensor_1=t_ri, tensor_2=t_3c_use, &
                                 beta=1.0_dp, tensor_3=t_ao, &
                                 contract_1=[1], notcontract_1=[2], map_1=[1], &
                                 contract_2=[1], notcontract_2=[2, 3], map_2=[2, 3], &
                                 bounds_1=bounds_RI, bounds_3=bounds_ao)
               CALL dbt_clear(t_3c)
            END DO
         END DO
         CALL dbt_destroy(t_3c)

         ! Ω^K_ab = t_Ω(K, a, b) into the group-local matrices, summed over the groups into mats:
         ! reserve the local blocks (a, b) of t_Ω in every matrix, then fill them
         n_blk = dbt_get_num_blocks(t_ao)
         ALLOCATE (blk_ind(n_blk, 3))
         n_blk = 0
!$OMP PARALLEL DEFAULT(NONE) SHARED(t_ao, mat_local, blk_ind, n_blk) PRIVATE(iter_t, ind_3, i_blk, proc_m, proc_t)
         CALL dbt_iterator_start(iter_t, t_ao)
         DO WHILE (dbt_iterator_blocks_left(iter_t))
            CALL dbt_iterator_next_block(iter_t, ind_3)
            CALL dbcsr_get_stored_coordinates(mat_local(1), ind_3(2), ind_3(3), proc_m)
            CALL dbt_get_stored_coordinates(t_ao, ind_3, proc_t)
            CPASSERT(proc_t == proc_m)
!$OMP ATOMIC CAPTURE
            n_blk = n_blk + 1
            i_blk = n_blk
!$OMP END ATOMIC
            blk_ind(i_blk, :) = ind_3
         END DO
         CALL dbt_iterator_stop(iter_t)
!$OMP END PARALLEL
         DO k = 1, n_k
            CALL dbcsr_reserve_blocks(mat_local(k), rows=blk_ind(1:n_blk, 2), cols=blk_ind(1:n_blk, 3))
            CALL dbcsr_finalize(mat_local(k))
         END DO
         DEALLOCATE (blk_ind)
!$OMP PARALLEL DEFAULT(NONE) SHARED(t_ao, mat_local, n_k) PRIVATE(iter_t, ind_3, blk_3, block, found, k)
         CALL dbt_iterator_start(iter_t, t_ao)
         DO WHILE (dbt_iterator_blocks_left(iter_t))
            CALL dbt_iterator_next_block(iter_t, ind_3)
            CALL dbt_get_block(t_ao, ind_3, blk_3, found)
            CPASSERT(found)
            DO k = 1, n_k
               CALL dbcsr_get_block_p(mat_local(k), ind_3(2), ind_3(3), block, found)
               CPASSERT(found)
               block(:, :) = blk_3(k, :, :)
            END DO
            DEALLOCATE (blk_3)
         END DO
         CALL dbt_iterator_stop(iter_t)
!$OMP END PARALLEL
         DO k = 1, n_k
            i1 = 1 + MOD(k - 1, SIZE(mats, 1))
            i2 = 1 + (k - 1)/SIZE(mats, 1)
            CALL cp_dbcsr_from_subgroups(mat_local(k), mats(i1, i2)%matrix, bs_env%para_env)
         END DO

      END IF

      DO k = 1, n_k
         CALL dbcsr_release(mat_local(k))
      END DO
      DEALLOCATE (mat_local)
      CALL dbt_destroy(t_ao)
      CALL dbt_destroy(t_ri)

      CALL timestop(handle)

   END SUBROUTINE tensor_gamma_corr_3c_contract

END MODULE gw_tensor_Gamma_q0_corr
