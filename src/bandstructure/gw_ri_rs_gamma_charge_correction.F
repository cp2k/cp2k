!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Charge correction of the RI-RS fit for GW without k-points. The fit of Z_lP does not reproduce the charge
!>        ∫ ϕ_µ(r) ϕ_ν(r) dr of the products of two atomic orbitals ϕ_µ, ϕ_ν. With the RI functions φ_P and the regularized
!>        inverse M⁺ of the RI metric, the fitted function Σ_PQ Z_lP M⁺_PQ φ_Q(r) of a grid point r_l has the charge
!>
!>          q_l = Σ_PQ Z_lP M⁺_PQ c_Q ,     c_Q = ∫ φ_Q(r) dr .
!>
!>        It is set to the charge weight n_l, for which Σ_l ϕ_µ(r_l) ϕ_ν(r_l) n_l is the charge of ϕ_µ ϕ_ν, by
!>
!>          Z_lP -> Z_lP + m_l c_P ,     m_l = (n_l - q_l)/A ,     A = Σ_PQ c_P M⁺_PQ c_Q .
!>
!>        The charge weights are fitted with the equations of Z_lP,
!>
!>          Σ_l' D_ll' n_l' = Q_l = ∫ f_l(r)² dr ,   f_l(r) = Σ_µ ϕ_µ(r_l) ϕ_µ(r) ,   D_ll' = f_l(r_l')² ,
!>
!>        which are solved for n_l - q_l and not for n_l (fit_missing_charge): a vector x_l with
!>        Σ_l ϕ_µ(r_l) ϕ_ν(r_l) x_l = 0 for all µ, ν changes the charge of no orbital product. Because Z_lP may come from
!>        separate fits around each atom, q_l can contain such a vector. The equations do not determine it, only the
!>        regularization does, and n_l - q_l should not contain it. With k-points, Z_lP(q) and n_l(q) are solutions of
!>        the same equations, and n_l(q) is fitted directly.
!>
!>        To keep Z_lP sparse, m_l √A is stored as an additional column of Z_lP and s_P = c_P/√A as a vector
!>        (ri_rs%scaled_charge_ri). With Z_ext = [Z, m √A], E = [I, s] and I_PQ = δ_PQ, the corrected coefficients are Z_ext Eᵀ, and
!>
!>          χ = E χ_ext Eᵀ ,     W_ext = Eᵀ W E ,     V_ext = Eᵀ V E
!>
!>        connect the matrices of the additional column with those of the RI basis (copy_chi_of_Z_columns_to_ri,
!>        copy_ri_matrix_to_Z_columns).
! **************************************************************************************************
MODULE gw_ri_rs_gamma_charge_correction
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              cp_dbcsr_sm_fm_multiply,&
                                              dbcsr_multiply_local
   USE cp_fm_basic_linalg,              ONLY: cp_fm_add_on_diag,&
                                              cp_fm_column_scale,&
                                              cp_fm_contract_AB_diag,&
                                              cp_fm_matvec,&
                                              cp_fm_row_scale,&
                                              cp_fm_schur_product,&
                                              cp_fm_transpose
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose,&
                                              cp_fm_cholesky_solve
   USE cp_fm_struct,                    ONLY: cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_diag,&
                                              cp_fm_get_info,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_type
   USE gw_gamma_q0_corr,                ONLY: q0_corr_ri_charge_vector
   USE kinds,                           ONLY: dp
   USE machine,                         ONLY: m_walltime
   USE message_passing,                 ONLY: mp_mem_avail_per_rank_GB
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE post_scf_bandstructure_types,    ONLY: post_scf_bandstructure_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE ri_rs_gamma_dbcsr_matrices,      ONLY: append_column_to_Z_lP
   USE ri_rs_grid_optimization,         ONLY: create_ri_rs_fit_rhs,&
                                              jacobi_floor
   USE ri_rs_memory_budget,             ONLY: bytes_per_GB,&
                                              real_bytes
   USE ri_rs_types,                     ONLY: ri_rs_env
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_ri_rs_gamma_charge_correction'

   PUBLIC :: conserve_charge_of_fit_gamma

CONTAINS

! **************************************************************************************************
!> \brief Z_lP + m_l c_P, the fit that conserves the charge of the orbital products. It is stored as the additional
!>        column m_l √A of Z_lP and the vector s_P = c_P/√A. With the factor √A, Σ_PQ s_P M⁺_PQ s_Q = 1, and eps_filter
!>        is applied to numbers of the size of Z_lP.
!> \param qs_env AO overlap matrix, RI basis and atoms
!> \param bs_env ϕ_µ(r_l), Z_lP and M⁺; ri_rs%scaled_charge_ri is allocated here
! **************************************************************************************************
   SUBROUTINE conserve_charge_of_fit_gamma(qs_env, bs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'conserve_charge_of_fit_gamma'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: A, c_norm, t_start
      REAL(KIND=dp), ALLOCATABLE                         :: c(:), fitted_charge(:, :), &
                                                            missing_charge(:, :)

      CALL timeset(routineN, handle)
      t_start = m_walltime()

      ! c_P = ∫ φ_P(r) dr
      ALLOCATE (c(bs_env%n_RI))
      CALL q0_corr_ri_charge_vector(qs_env, bs_env, c, c_norm)
      c(:) = c_norm*c

      ! q_l = Σ_PQ Z_lP M⁺_PQ c_Q ,   A = Σ_PQ c_P M⁺_PQ c_Q
      CALL charge_of_fitted_functions(bs_env, c, fitted_charge, A)

      ! Σ_l' D_ll' (n_l' - q_l') = Q_l - Σ_l' D_ll' q_l' ,   Q_l = Σ_µν ϕ_µ(r_l) S_µν ϕ_ν(r_l)
      CALL fit_missing_charge(qs_env, bs_env%ri_rs, bs_env%fm_struct_RI_RI, fitted_charge(:, 1), missing_charge)

      ! additional column m_l √A = (n_l - q_l)/√A of Z_lP
      CALL append_column_to_Z_lP(bs_env%ri_rs%mat_Z_lP, missing_charge/SQRT(A))
      ALLOCATE (bs_env%ri_rs%scaled_charge_ri, SOURCE=c/SQRT(A))

      IF (bs_env%unit_nr > 0) WRITE (bs_env%unit_nr, '(T2,A,T58,A,F7.1,A)') &
         'Corrected the charge of the RI-RS fit,', 'Execution time', m_walltime() - t_start, ' s'

      CALL timestop(handle)

   END SUBROUTINE conserve_charge_of_fit_gamma

! **************************************************************************************************
!> \brief Charges q_l = Σ_PQ Z_lP M⁺_PQ c_Q of the fitted functions of the grid points and A = Σ_PQ c_P M⁺_PQ c_Q.
!> \param bs_env Z_lP and M⁺
!> \param c c_P, replicated
!> \param fitted_charge q_l, indexed (l, 1), replicated
!> \param A Σ_PQ c_P M⁺_PQ c_Q
! **************************************************************************************************
   SUBROUTINE charge_of_fitted_functions(bs_env, c, fitted_charge, A)
      TYPE(post_scf_bandstructure_type), POINTER         :: bs_env
      REAL(KIND=dp), INTENT(IN)                          :: c(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: fitted_charge(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: A

      REAL(KIND=dp), ALLOCATABLE                         :: Minv_c(:, :)

      ALLOCATE (Minv_c(bs_env%n_RI, 1), fitted_charge(bs_env%ri_rs%n_grid_points, 1), SOURCE=0.0_dp)
      CALL cp_fm_matvec(bs_env%fm_Minv_Gamma, c, Minv_c(:, 1))
      A = DOT_PRODUCT(c, Minv_c(:, 1))
      IF (A <= 0.0_dp) CPABORT("RI-RS charge correction: SUM_PQ c_P M_PQ^-1 c_Q must be positive")
      CALL dbcsr_multiply_local(bs_env%ri_rs%mat_Z_lP, Minv_c, fitted_charge)
      CALL bs_env%para_env%sum(fitted_charge)

   END SUBROUTINE charge_of_fitted_functions

! **************************************************************************************************
!> \brief Fits the missing charges n_l - q_l of the grid points with the matrix and the regularization of Z_lP,
!>          Σ_l' D_ll' (n_l' - q_l') = Q_l - Σ_l' D_ll' q_l' ,   D_ll' = (Σ_µ ϕ_µ(r_l) ϕ_µ(r_l'))² ,
!>        solved with the scaling d_l = 1/MAX(Σ_µ ϕ_µ(r_l)², √jacobi_floor) and the regularization parameter λ,
!>          Σ_l' (d_l D_ll' d_l' + λ δ_ll') (n_l' - q_l')/d_l' = d_l (Q_l - Σ_l' D_ll' q_l') .
!> \param qs_env AO overlap matrix
!> \param ri_rs ϕ_µ(r_l) and λ
!> \param fm_struct layout that defines the process grid and the block size
!> \param fitted_charge q_l, replicated
!> \param missing_charge n_l - q_l, indexed (l, 1), replicated
! **************************************************************************************************
   SUBROUTINE fit_missing_charge(qs_env, ri_rs, fm_struct, fitted_charge, missing_charge)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(ri_rs_env), INTENT(IN)                        :: ri_rs
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      REAL(KIND=dp), INTENT(IN)                          :: fitted_charge(:)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: missing_charge(:, :)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fit_missing_charge'

      INTEGER                                            :: handle, info, n_ao, n_grid
      REAL(KIND=dp)                                      :: fit_bytes, mem_avail_GB
      REAL(KIND=dp), ALLOCATABLE                         :: scaling(:)
      TYPE(cp_fm_type)                                   :: fm_D, fm_phi, fm_phi_T, fm_rhs

      CALL timeset(routineN, handle)
      n_grid = SIZE(fitted_charge)
      n_ao = SUM(ri_rs%sizes_AO)

      ! memory per rank of ϕ_µ(r_l) with D_ll' or S ϕ
      fit_bytes = real_bytes*REAL(n_grid, dp)*REAL(n_ao + MAX(n_grid, n_ao), dp)/REAL(ri_rs%para_env%num_pe, dp)
      CALL mp_mem_avail_per_rank_GB(ri_rs%para_env, mem_avail_GB)
      IF (mem_avail_GB > 0.0_dp .AND. fit_bytes > mem_avail_GB*bytes_per_GB) THEN
         CPWARN("The charge correction of the RI-RS fit may need more memory than available. Use more nodes.")
      END IF

      ! ϕ_µ(r_l), indexed (l, µ) in fm_phi and (µ, l) in fm_phi_T
      CALL cp_fm_create(fm_phi, fm_struct, nrow=n_grid, ncol=n_ao)
      CALL copy_dbcsr_to_fm(ri_rs%mat_phi_mu_l, fm_phi)
      CALL cp_fm_create(fm_phi_T, fm_struct, nrow=n_ao, ncol=n_grid)
      CALL cp_fm_transpose(fm_phi, fm_phi_T)
      CALL cp_fm_release(fm_phi)

      ! Q_l = Σ_µν ϕ_µ(r_l) S_µν ϕ_ν(r_l)
      ALLOCATE (missing_charge(n_grid, 1))
      CALL integrals_of_squared_grid_functions(qs_env, fm_phi_T, missing_charge(:, 1))

      ! d_l D_ll' d_l'
      CALL build_scaled_fit_matrix(fm_phi_T, fm_D, scaling)
      CALL cp_fm_release(fm_phi_T)

      ! d_l (Q_l - Σ_l' D_ll' q_l')
      missing_charge(:, 1) = scaling*missing_charge(:, 1)
      CALL cp_fm_matvec(fm_D, fitted_charge/scaling, missing_charge(:, 1), alpha=-1.0_dp, beta=1.0_dp)
      CALL create_ri_rs_fit_rhs(fm_D, 1, fm_rhs)
      CALL cp_fm_set_submatrix(fm_rhs, missing_charge)

      ! (n_l - q_l)/d_l
      CALL cp_fm_add_on_diag(fm_D, ri_rs%tikhonov)
      CALL cp_fm_cholesky_decompose(fm_D, info_out=info)
      IF (info /= 0) CPABORT("Charge correction of the RI-RS fit: Cholesky decomposition failed. Increase RI_RS%TIKHONOV.")
      CALL cp_fm_cholesky_solve(fm_D, fm_rhs)
      CALL cp_fm_get_submatrix(fm_rhs, missing_charge)
      missing_charge(:, 1) = scaling*missing_charge(:, 1)
      CALL cp_fm_release(fm_D)
      CALL cp_fm_release(fm_rhs)

      CALL timestop(handle)

   END SUBROUTINE fit_missing_charge

! **************************************************************************************************
!> \brief Q_l = ∫ f_l(r)² dr = Σ_µν ϕ_µ(r_l) S_µν ϕ_ν(r_l) with f_l(r) = Σ_µ ϕ_µ(r_l) ϕ_µ(r) and the sparse overlap
!>        matrix S_µν = ∫ ϕ_µ(r) ϕ_ν(r) dr.
!> \param qs_env overlap matrix
!> \param fm_phi_T ϕ_µ(r_l), indexed (µ, l)
!> \param charge_rhs Q_l, replicated
! **************************************************************************************************
   SUBROUTINE integrals_of_squared_grid_functions(qs_env, fm_phi_T, charge_rhs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_phi_T
      REAL(KIND=dp), CONTIGUOUS, INTENT(OUT)             :: charge_rhs(:)

      TYPE(cp_fm_type)                                   :: fm_S_phi
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s

      CALL cp_fm_create(fm_S_phi, fm_phi_T%matrix_struct)
      CALL get_qs_env(qs_env, matrix_s=matrix_s)
      CALL cp_dbcsr_sm_fm_multiply(matrix_s(1)%matrix, fm_phi_T, fm_S_phi, SIZE(charge_rhs))
      CALL cp_fm_contract_AB_diag(fm_phi_T, fm_S_phi, charge_rhs)
      CALL cp_fm_release(fm_S_phi)

   END SUBROUTINE integrals_of_squared_grid_functions

! **************************************************************************************************
!> \brief d_l D_ll' d_l' with D_ll' = (Σ_µ ϕ_µ(r_l) ϕ_µ(r_l'))². build_ri_rs_fit_matrix is not used: it needs
!>        ϕ_µ(r_l) of all grid points on every rank and builds only the upper triangle, but Σ_l' D_ll' q_l' needs
!>        the full matrix.
!> \param fm_phi_T ϕ_µ(r_l), indexed (µ, l)
!> \param fm_D d_l D_ll' d_l', created here
!> \param scaling d_l, replicated
! **************************************************************************************************
   SUBROUTINE build_scaled_fit_matrix(fm_phi_T, fm_D, scaling)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_phi_T
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm_D
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: scaling(:)

      INTEGER                                            :: n_ao, n_grid

      CALL cp_fm_get_info(fm_phi_T, nrow_global=n_ao, ncol_global=n_grid)
      CALL cp_fm_create(fm_D, fm_phi_T%matrix_struct, nrow=n_grid, ncol=n_grid)
      CALL parallel_gemm('T', 'N', n_grid, n_grid, n_ao, 1.0_dp, fm_phi_T, fm_phi_T, 0.0_dp, fm_D)
      ALLOCATE (scaling(n_grid))
      CALL cp_fm_get_diag(fm_D, scaling)
      scaling(:) = 1.0_dp/MAX(scaling, SQRT(jacobi_floor))
      CALL cp_fm_schur_product(fm_D, fm_D, fm_D)
      CALL cp_fm_column_scale(fm_D, scaling)
      CALL cp_fm_row_scale(fm_D, scaling)

   END SUBROUTINE build_scaled_fit_matrix

END MODULE gw_ri_rs_gamma_charge_correction
