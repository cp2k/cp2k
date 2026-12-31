!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Exact exchange of TDDFPT with RI-RS, calculated with the occupied orbitals C_µi. For a trial
!>        vector X_µi with the transition density matrix D_µν = Σ_i X_µi C_νi:
!>
!>        Σ_ν K_µν[D]  C_νi = -α Σ_l ϕ_µ(r_l) Σ_l' W_ll' C_l'i + α m Σ_j (S X)_µj (Cᵀ S C)_ji
!>        Σ_ν K_µν[Dᵀ] C_νi = -α Σ_l ϕ_µ(r_l) Σ_l' W_l'l C_l'i + α m Σ_j (S C)_µj (Xᵀ S C)_ji
!>
!>        with the grid points r_l of RI-RS, W_ll' = D_ll' V_ll' (product of the matrix elements, no sum),
!>        the density matrix D_ll' = Σ_i X_li C_l'i at the grid points, the orbitals
!>        X_li = Σ_µ ϕ_µ(r_l) X_µi and C_li = Σ_µ ϕ_µ(r_l) C_µi, the Coulomb matrix
!>        V_ll' = Σ_PQ Z_lP Ṽ_PQ Z_l'Q, the fraction α of the exchange, the overlap matrix S and the
!>        prefactor m of the term at zero momentum (madelung_scale of the RI-RS exchange of the SCF,
!>        m = 0 for molecules).
!>        For N_l grid points and N_occ occupied orbitals, D_ll' and the sums over l' need 4 N_l² N_occ
!>        operations for Σ_ν K_µν[D] C_νi and 6 N_l² N_occ for both; the other products are cheaper.
! **************************************************************************************************
MODULE qs_tddfpt2_ri_rs_exchange
   USE admm_types,                      ONLY: admm_type,&
                                              get_admm_env
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_control_types,                ONLY: tddfpt2_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_get_info,&
                                              dbcsr_p_type,&
                                              dbcsr_type
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_fm_basic_linalg,              ONLY: cp_fm_scale_and_add,&
                                              cp_fm_schur_product
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_type
   USE hfx_ri_rs_gamma,                 ONLY: hfx_ri_rs_gamma_release_kept_panels
   USE hfx_ri_rs_types,                 ONLY: hfx_ri_rs_gamma_type
   USE hfx_types,                       ONLY: hfx_type
   USE input_constants,                 ONLY: tddfpt_ri_rs_exchange
   USE kinds,                           ONLY: dp
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_tddfpt2_types,                ONLY: tddfpt_ground_state_mos,&
                                              tddfpt_ri_rs_exchange_type
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_tddfpt2_ri_rs_exchange'

   PUBLIC :: create_ri_rs_exchange, ri_rs_exchange_tamm_dancoff, ri_rs_exchange_ABBA

CONTAINS

! **************************************************************************************************
!> \brief Calculates all matrices that do not depend on the trial vectors: ϕ_µ(r_l), V_ll', S_µν,
!>        C_li, S C and Cᵀ S C. Without RI-RS nothing is done.
!>        ADMM replaces ϕ_µ(r_l) by Σ_κ ϕ_κ(r_l) A_κµ and S_µν by Σ_κλ A_κµ S_κλ A_λν, with the auxiliary
!>        basis functions κ, λ and the projection matrix A of ADMM.
!> \param ri_rs_exchange the matrices, one element for every HF section
!> \param gs_mos molecular orbitals of the ground state
!> \param tddfpt_control TDDFPT control parameters
!> \param qs_env Quickstep environment
! **************************************************************************************************
   SUBROUTINE create_ri_rs_exchange(ri_rs_exchange, gs_mos, tddfpt_control, qs_env)
      TYPE(tddfpt_ri_rs_exchange_type), ALLOCATABLE, &
         DIMENSION(:), INTENT(OUT)                       :: ri_rs_exchange
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'create_ri_rs_exchange'

      INTEGER                                            :: handle, i_hf
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data

      IF (tddfpt_control%exact_exchange /= tddfpt_ri_rs_exchange) RETURN

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, blacs_env=blacs_env, x_data=x_data)
      ! the SCF keeps parts of V_ll' in memory; TDDFPT calculates the complete V_ll' below
      CALL hfx_ri_rs_gamma_release_kept_panels(qs_env)

      ALLOCATE (ri_rs_exchange(SIZE(x_data, 1)))
      DO i_hf = 1, SIZE(x_data, 1)
         ASSOCIATE (exchange => ri_rs_exchange(i_hf), scf_exchange => x_data(i_hf, 1)%ri_rs_hfx_gamma)
            exchange%hf_fraction = x_data(i_hf, 1)%general_parameter%fraction
            exchange%zero_momentum_prefactor = scf_exchange%madelung_scale

            ! V_ll' = Σ_PQ Z_lP Ṽ_PQ Z_l'Q
            CALL coulomb_matrix_of_grid_points(scf_exchange, blacs_env, exchange%V_ll)

            ! ϕ_µ(r_l) and S_µν, with ADMM Σ_κ ϕ_κ(r_l) A_κµ and Σ_κλ A_κµ S_κλ A_λν
            CALL basis_functions_and_overlap(qs_env, tddfpt_control%do_admm, scf_exchange, blacs_env, &
                                             exchange%phi_l_mu, exchange%S_mu_nu)

            ! C_li = Σ_µ ϕ_µ(r_l) C_µi, S C and Cᵀ S C
            CALL multiply_with_occupied_orbitals(gs_mos, exchange)
         END ASSOCIATE
      END DO

      CALL timestop(handle)

   END SUBROUTINE create_ri_rs_exchange

! **************************************************************************************************
!> \brief Coulomb matrix V_ll' = Σ_PQ Z_lP Ṽ_PQ Z_l'Q of all pairs of grid points.
!> \param scf_exchange Z_lP and Ṽ_PQ of the RI-RS exchange of the SCF
!> \param blacs_env process grid
!> \param V_ll V_ll', created here
! **************************************************************************************************
   SUBROUTINE coulomb_matrix_of_grid_points(scf_exchange, blacs_env, V_ll)
      TYPE(hfx_ri_rs_gamma_type), INTENT(IN)             :: scf_exchange
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: V_ll

      CHARACTER(LEN=*), PARAMETER :: routineN = 'coulomb_matrix_of_grid_points'

      INTEGER                                            :: handle
      TYPE(cp_fm_type)                                   :: V_PQ, Z_l_P, Z_V

      CALL timeset(routineN, handle)

      CALL full_matrix_of_dbcsr(scf_exchange%ri_rs%mat_Z_lP, blacs_env, Z_l_P)
      CALL full_matrix_of_dbcsr(scf_exchange%matrix_V_aux, blacs_env, V_PQ)
      CALL create_matrix_product('N', 'N', Z_l_P, V_PQ, Z_V)
      CALL cp_fm_release(V_PQ)
      CALL create_matrix_product('N', 'T', Z_V, Z_l_P, V_ll)
      CALL cp_fm_release(Z_V)
      CALL cp_fm_release(Z_l_P)

      CALL timestop(handle)

   END SUBROUTINE coulomb_matrix_of_grid_points

! **************************************************************************************************
!> \brief Basis functions at the grid points and overlap matrix. With ADMM, those of the auxiliary basis
!>        functions κ are projected to the primary basis with the matrix A.
!> \param qs_env Quickstep environment
!> \param do_admm exchange in the auxiliary basis of ADMM
!> \param scf_exchange contains the basis functions of the exchange at the grid points
!> \param blacs_env process grid
!> \param phi_l_mu ϕ_µ(r_l) or Σ_κ ϕ_κ(r_l) A_κµ, created here
!> \param S_mu_nu S_µν or Σ_κλ A_κµ S_κλ A_λν, created here
! **************************************************************************************************
   SUBROUTINE basis_functions_and_overlap(qs_env, do_admm, scf_exchange, blacs_env, phi_l_mu, S_mu_nu)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: do_admm
      TYPE(hfx_ri_rs_gamma_type), INTENT(IN)             :: scf_exchange
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: phi_l_mu, S_mu_nu

      TYPE(admm_type), POINTER                           :: admm_env
      TYPE(cp_fm_type)                                   :: phi_l_kappa, S_A, S_kappa
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s

      IF (do_admm) THEN
         CALL get_qs_env(qs_env, admm_env=admm_env)
         CALL get_admm_env(admm_env, matrix_s_aux_fit=matrix_s)

         ! Σ_κ ϕ_κ(r_l) A_κµ
         CALL full_matrix_of_dbcsr(scf_exchange%ri_rs%mat_phi_mu_l, blacs_env, phi_l_kappa)
         CALL create_matrix_product('N', 'N', phi_l_kappa, admm_env%A, phi_l_mu)
         CALL cp_fm_release(phi_l_kappa)

         ! Σ_κλ A_κµ S_κλ A_λν
         CALL full_matrix_of_dbcsr(matrix_s(1)%matrix, blacs_env, S_kappa)
         CALL create_matrix_product('N', 'N', S_kappa, admm_env%A, S_A)
         CALL create_matrix_product('T', 'N', admm_env%A, S_A, S_mu_nu)
         CALL cp_fm_release(S_kappa)
         CALL cp_fm_release(S_A)
      ELSE
         CALL get_qs_env(qs_env, matrix_s=matrix_s)
         CALL full_matrix_of_dbcsr(scf_exchange%ri_rs%mat_phi_mu_l, blacs_env, phi_l_mu)
         CALL full_matrix_of_dbcsr(matrix_s(1)%matrix, blacs_env, S_mu_nu)
      END IF

   END SUBROUTINE basis_functions_and_overlap

! **************************************************************************************************
!> \brief C_li = Σ_µ ϕ_µ(r_l) C_µi, (S C)_µi = Σ_ν S_µν C_νi and (Cᵀ S C)_ij of every spin.
!> \param gs_mos molecular orbitals of the ground state, contain the active occupied orbitals C_µi
!> \param exchange contains ϕ_µ(r_l) and S_µν; C_li, S C and Cᵀ S C are created here
! **************************************************************************************************
   SUBROUTINE multiply_with_occupied_orbitals(gs_mos, exchange)
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         INTENT(IN)                                      :: gs_mos
      TYPE(tddfpt_ri_rs_exchange_type), INTENT(INOUT)    :: exchange

      INTEGER                                            :: ispin, nspins

      nspins = SIZE(gs_mos)
      ALLOCATE (exchange%C_l_i(nspins), exchange%S_C(nspins), exchange%C_S_C(nspins))
      DO ispin = 1, nspins
         ASSOCIATE (C => gs_mos(ispin)%mos_active)
            CALL create_matrix_product('N', 'N', exchange%phi_l_mu, C, exchange%C_l_i(ispin))
            CALL create_matrix_product('N', 'N', exchange%S_mu_nu, C, exchange%S_C(ispin))
            CALL create_matrix_product('T', 'N', C, exchange%S_C(ispin), exchange%C_S_C(ispin))
         END ASSOCIATE
      END DO

   END SUBROUTINE multiply_with_occupied_orbitals

! **************************************************************************************************
!> \brief Exact exchange of the Tamm-Dancoff approximation: (A X)_µi += Σ_ν K_µν[D] C_νi.
!> \param ri_rs_exchange matrices of create_ri_rs_exchange
!> \param X_evects trial vectors X, indexed (spin, vector)
!> \param A_X A X, indexed (spin, vector) (modified on exit)
! **************************************************************************************************
   SUBROUTINE ri_rs_exchange_tamm_dancoff(ri_rs_exchange, X_evects, A_X)
      TYPE(tddfpt_ri_rs_exchange_type), DIMENSION(:), &
         INTENT(IN)                                      :: ri_rs_exchange
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: X_evects
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: A_X

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ri_rs_exchange_tamm_dancoff'

      INTEGER                                            :: handle, i_hf, ispin, ivect
      TYPE(cp_fm_type)                                   :: K_D_C, W_ll

      CALL timeset(routineN, handle)

      DO i_hf = 1, SIZE(ri_rs_exchange)
         DO ispin = 1, SIZE(X_evects, 1)
            DO ivect = 1, SIZE(X_evects, 2)
               ! W_ll' = D_ll' V_ll'
               CALL elementwise_product_of_D_and_V(ri_rs_exchange(i_hf), ispin, X_evects(ispin, ivect), W_ll)
               ! Σ_ν K_µν[D] C_νi
               CALL exchange_matrix_times_orbitals(ri_rs_exchange(i_hf), ispin, 'N', X_evects(ispin, ivect), &
                                                   W_ll, K_D_C)
               CALL cp_fm_scale_and_add(1.0_dp, A_X(ispin, ivect), 1.0_dp, K_D_C)
               CALL cp_fm_release(W_ll)
               CALL cp_fm_release(K_D_C)
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE ri_rs_exchange_tamm_dancoff

! **************************************************************************************************
!> \brief Exact exchange without the Tamm-Dancoff approximation, for D^± = (D ± Dᵀ)/2:
!>
!>        K_plus_µi += Σ_ν K_µν[D^+] C_νi,   K_minus_µi += Σ_ν K_µν[D^-] C_νi
!>
!> \param ri_rs_exchange matrices of create_ri_rs_exchange
!> \param X_evects trial vectors X, indexed (spin, vector)
!> \param K_plus indexed (spin, vector) (modified on exit)
!> \param K_minus indexed (spin, vector) (modified on exit)
! **************************************************************************************************
   SUBROUTINE ri_rs_exchange_ABBA(ri_rs_exchange, X_evects, K_plus, K_minus)
      TYPE(tddfpt_ri_rs_exchange_type), DIMENSION(:), &
         INTENT(IN)                                      :: ri_rs_exchange
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(IN)      :: X_evects
      TYPE(cp_fm_type), DIMENSION(:, :), INTENT(INOUT)   :: K_plus, K_minus

      CHARACTER(LEN=*), PARAMETER :: routineN = 'ri_rs_exchange_ABBA'

      INTEGER                                            :: handle, i_hf, ispin, ivect
      TYPE(cp_fm_type)                                   :: K_D_C, K_Dt_C, W_ll

      CALL timeset(routineN, handle)

      DO i_hf = 1, SIZE(ri_rs_exchange)
         DO ispin = 1, SIZE(X_evects, 1)
            DO ivect = 1, SIZE(X_evects, 2)
               ! W_ll' = D_ll' V_ll'
               CALL elementwise_product_of_D_and_V(ri_rs_exchange(i_hf), ispin, X_evects(ispin, ivect), W_ll)
               ! Σ_ν K_µν[D] C_νi
               CALL exchange_matrix_times_orbitals(ri_rs_exchange(i_hf), ispin, 'N', X_evects(ispin, ivect), &
                                                   W_ll, K_D_C)
               ! Σ_ν K_µν[Dᵀ] C_νi
               CALL exchange_matrix_times_orbitals(ri_rs_exchange(i_hf), ispin, 'T', X_evects(ispin, ivect), &
                                                   W_ll, K_Dt_C)
               ! K[D^±] = (K[D] ± K[Dᵀ])/2
               CALL cp_fm_scale_and_add(1.0_dp, K_plus(ispin, ivect), 0.5_dp, K_D_C)
               CALL cp_fm_scale_and_add(1.0_dp, K_plus(ispin, ivect), 0.5_dp, K_Dt_C)
               CALL cp_fm_scale_and_add(1.0_dp, K_minus(ispin, ivect), 0.5_dp, K_D_C)
               CALL cp_fm_scale_and_add(1.0_dp, K_minus(ispin, ivect), -0.5_dp, K_Dt_C)
               CALL cp_fm_release(W_ll)
               CALL cp_fm_release(K_D_C)
               CALL cp_fm_release(K_Dt_C)
            END DO
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE ri_rs_exchange_ABBA

! **************************************************************************************************
!> \brief W_ll' = D_ll' V_ll', the product of the matrix elements (no sum), with the density matrix
!>        D_ll' = Σ_i X_li C_l'i and X_li = Σ_µ ϕ_µ(r_l) X_µi.
!> \param exchange ϕ_µ(r_l), V_ll' and C_li
!> \param ispin spin of the trial vector
!> \param X_mu_i trial vector X_µi
!> \param W_ll W_ll', created here
! **************************************************************************************************
   SUBROUTINE elementwise_product_of_D_and_V(exchange, ispin, X_mu_i, W_ll)
      TYPE(tddfpt_ri_rs_exchange_type), INTENT(IN)       :: exchange
      INTEGER, INTENT(IN)                                :: ispin
      TYPE(cp_fm_type), INTENT(IN)                       :: X_mu_i
      TYPE(cp_fm_type), INTENT(OUT)                      :: W_ll

      TYPE(cp_fm_type)                                   :: X_l_i

      CALL create_matrix_product('N', 'N', exchange%phi_l_mu, X_mu_i, X_l_i)
      CALL create_matrix_product('N', 'T', X_l_i, exchange%C_l_i(ispin), W_ll)
      CALL cp_fm_schur_product(W_ll, exchange%V_ll, W_ll)
      CALL cp_fm_release(X_l_i)

   END SUBROUTINE elementwise_product_of_D_and_V

! **************************************************************************************************
!> \brief Σ_ν K_µν[D] C_νi or Σ_ν K_µν[Dᵀ] C_νi, see the formulas at the top of this file.
!> \param exchange matrices of create_ri_rs_exchange
!> \param ispin spin of the trial vector X
!> \param trans_D 'N' for K[D], 'T' for K[Dᵀ]
!> \param X_mu_i trial vector X_µi
!> \param W_ll W_ll' = D_ll' V_ll'
!> \param K_C Σ_ν K_µν C_νi, created here
! **************************************************************************************************
   SUBROUTINE exchange_matrix_times_orbitals(exchange, ispin, trans_D, X_mu_i, W_ll, K_C)
      TYPE(tddfpt_ri_rs_exchange_type), INTENT(IN)       :: exchange
      INTEGER, INTENT(IN)                                :: ispin
      CHARACTER(LEN=1), INTENT(IN)                       :: trans_D
      TYPE(cp_fm_type), INTENT(IN)                       :: X_mu_i, W_ll
      TYPE(cp_fm_type), INTENT(OUT)                      :: K_C

      INTEGER                                            :: n_grid, n_occ, nao
      REAL(KIND=dp)                                      :: alpha_m
      TYPE(cp_fm_type)                                   :: K_l_i, S_X, X_S_C

      CALL cp_fm_get_info(exchange%phi_l_mu, nrow_global=n_grid, ncol_global=nao)
      CALL cp_fm_get_info(X_mu_i, ncol_global=n_occ)

      ! -α Σ_l ϕ_µ(r_l) K_li with K_li = Σ_l' W_ll' C_l'i or Σ_l' W_l'l C_l'i
      CALL create_matrix_product(trans_D, 'N', W_ll, exchange%C_l_i(ispin), K_l_i)
      CALL cp_fm_create(K_C, X_mu_i%matrix_struct)
      CALL parallel_gemm('T', 'N', nao, n_occ, n_grid, -exchange%hf_fraction, exchange%phi_l_mu, &
                         K_l_i, 0.0_dp, K_C)
      CALL cp_fm_release(K_l_i)

      alpha_m = exchange%hf_fraction*exchange%zero_momentum_prefactor
      SELECT CASE (trans_D)
      CASE ('N')
         ! + α m Σ_j (S X)_µj (Cᵀ S C)_ji
         CALL create_matrix_product('N', 'N', exchange%S_mu_nu, X_mu_i, S_X)
         CALL parallel_gemm('N', 'N', nao, n_occ, n_occ, alpha_m, S_X, exchange%C_S_C(ispin), 1.0_dp, K_C)
         CALL cp_fm_release(S_X)
      CASE ('T')
         ! + α m Σ_j (S C)_µj (Xᵀ S C)_ji
         CALL create_matrix_product('T', 'N', X_mu_i, exchange%S_C(ispin), X_S_C)
         CALL parallel_gemm('N', 'N', nao, n_occ, n_occ, alpha_m, exchange%S_C(ispin), X_S_C, 1.0_dp, K_C)
         CALL cp_fm_release(X_S_C)
      END SELECT

   END SUBROUTINE exchange_matrix_times_orbitals

! **************************************************************************************************
!> \brief Creates the product of two full matrices.
!> \param trans_A 'T': Aᵀ is taken instead of A
!> \param trans_B 'T': Bᵀ is taken instead of B
!> \param A matrix A
!> \param B matrix B
!> \param product the product, created here
! **************************************************************************************************
   SUBROUTINE create_matrix_product(trans_A, trans_B, A, B, product)
      CHARACTER(LEN=1), INTENT(IN)                       :: trans_A, trans_B
      TYPE(cp_fm_type), INTENT(IN)                       :: A, B
      TYPE(cp_fm_type), INTENT(OUT)                      :: product

      INTEGER                                            :: ncol, ncol_A, ncol_B, nrow, nrow_A, &
                                                            nrow_B, nsum
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env

      CALL cp_fm_get_info(A, nrow_global=nrow_A, ncol_global=ncol_A, context=blacs_env)
      CALL cp_fm_get_info(B, nrow_global=nrow_B, ncol_global=ncol_B)
      nrow = MERGE(nrow_A, ncol_A, trans_A == 'N')
      nsum = MERGE(ncol_A, nrow_A, trans_A == 'N')
      ncol = MERGE(ncol_B, nrow_B, trans_B == 'N')
      CALL create_full_matrix(nrow, ncol, blacs_env, product)
      CALL parallel_gemm(trans_A, trans_B, nrow, ncol, nsum, 1.0_dp, A, B, 0.0_dp, product)

   END SUBROUTINE create_matrix_product

! **************************************************************************************************
!> \brief Creates a full matrix.
!> \param nrow number of rows
!> \param ncol number of columns
!> \param blacs_env process grid
!> \param fm the matrix, created here
! **************************************************************************************************
   SUBROUTINE create_full_matrix(nrow, ncol, blacs_env, fm)
      INTEGER, INTENT(IN)                                :: nrow, ncol
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm

      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct

      CALL cp_fm_struct_create(fm_struct, context=blacs_env, nrow_global=nrow, ncol_global=ncol)
      CALL cp_fm_create(fm, fm_struct)
      CALL cp_fm_struct_release(fm_struct)

   END SUBROUTINE create_full_matrix

! **************************************************************************************************
!> \brief Creates a full matrix with the elements of a sparse matrix.
!> \param matrix the sparse matrix
!> \param blacs_env process grid of the full matrix
!> \param fm the full matrix, created here
! **************************************************************************************************
   SUBROUTINE full_matrix_of_dbcsr(matrix, blacs_env, fm)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type), INTENT(OUT)                      :: fm

      INTEGER                                            :: ncol, nrow

      CALL dbcsr_get_info(matrix, nfullrows_total=nrow, nfullcols_total=ncol)
      CALL create_full_matrix(nrow, ncol, blacs_env, fm)
      CALL copy_dbcsr_to_fm(matrix, fm)

   END SUBROUTINE full_matrix_of_dbcsr

END MODULE qs_tddfpt2_ri_rs_exchange
