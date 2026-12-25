!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Full-matrix operations not provided by the CP2K FM packages.
!> \par History
!>      09.2026 created Jan Wilhelm
! **************************************************************************************************
MODULE gw_utils_fm
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_uplo_to_full
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose,&
                                              cp_fm_cholesky_invert
   USE cp_fm_diag,                      ONLY: choose_eigv_solver,&
                                              cp_fm_power
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE ri_rs_api,                       ONLY: regularized_inverse_eigenvalues
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_utils_fm'

   PUBLIC :: fm_invert, fm_regularized_metric_inverse, fm_sqrt, local_add_on_diag

CONTAINS

! **************************************************************************************************
!> \brief Add a scalar to the diagonal of a local complex matrix.
!> \param matrix input/output matrix
!> \param alpha scalar added to each diagonal element
! **************************************************************************************************
   SUBROUTINE local_add_on_diag(matrix, alpha)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: matrix
      COMPLEX(KIND=dp), INTENT(IN)                       :: alpha

      INTEGER                                            :: i, n

      n = SIZE(matrix, 1)
      CPASSERT(n == SIZE(matrix, 2))

      DO i = 1, n
         matrix(i, i) = matrix(i, i) + alpha
      END DO

   END SUBROUTINE local_add_on_diag

! **************************************************************************************************
!> \brief Inverts a symmetric matrix. First, Cholesky decomposition is tried.
!>        If it fails, the matrix is diagonalized and inverted by taking
!>        inverse eigenvalues.
!> \param matrix_A input A; output inverse or filtered pseudoinverse
!> \param eigenvalue_threshold optional relative eigenvalue threshold
!> \param unit_nr optional output unit for a failed Cholesky decomposition
! **************************************************************************************************
   SUBROUTINE fm_invert(matrix_A, eigenvalue_threshold, unit_nr)
      TYPE(cp_fm_type), INTENT(INOUT)                    :: matrix_A
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: eigenvalue_threshold
      INTEGER, INTENT(IN), OPTIONAL                      :: unit_nr

      INTEGER                                            :: info, n_dependent
      LOGICAL                                            :: cholesky_successful
      REAL(KIND=dp)                                      :: threshold
      TYPE(cp_fm_type)                                   :: work

      threshold = 0.0_dp
      IF (PRESENT(eigenvalue_threshold)) threshold = eigenvalue_threshold
      CALL cp_fm_create(work, matrix_A%matrix_struct)

      ! Preserve A because a failed Cholesky decomposition overwrites it.
      CALL cp_fm_to_fm(matrix_A, work)
      CALL cp_fm_cholesky_decompose(matrix_A, info_out=info)
      cholesky_successful = info == 0
      n_dependent = 0
      IF (cholesky_successful) THEN
         CALL cp_fm_cholesky_invert(matrix_A)
         CALL cp_fm_uplo_to_full(matrix_A, work)
      ELSE
         CALL cp_fm_to_fm(work, matrix_A)
         CALL cp_fm_power(matrix_A, work, -1.0_dp, threshold, n_dependent)
         IF (PRESENT(unit_nr)) THEN
            IF (unit_nr > 0) THEN
               WRITE (unit_nr, '(T2,A)') &
                  'Cholesky decomposition failed; matrix inverted by diagonalization.'
               WRITE (unit_nr, '(T2,A,T72,I9)') 'Discarded eigenmodes:', n_dependent
            END IF
         END IF
      END IF
      CALL cp_fm_release(work)

   END SUBROUTINE fm_invert

! **************************************************************************************************
!> \brief For input A, computes B such that B^T B=A.
!>        First, Cholesky decomposition is tried. If it fails, B is computed
!>        by diagonalizing A.
!> \param matrix_A symmetric input matrix A, retained unchanged
!> \param matrix_B output matrix B
!> \param eigenvalue_threshold optional relative eigenvalue threshold
!> \param unit_nr optional output unit for a failed Cholesky decomposition
! **************************************************************************************************
   SUBROUTINE fm_sqrt(matrix_A, matrix_B, eigenvalue_threshold, unit_nr)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix_A
      TYPE(cp_fm_type), INTENT(INOUT)                    :: matrix_B
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: eigenvalue_threshold
      INTEGER, INTENT(IN), OPTIONAL                      :: unit_nr

      INTEGER                                            :: i_row, info, j_col, n_dependent, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: cholesky_successful
      REAL(KIND=dp)                                      :: threshold
      TYPE(cp_fm_type)                                   :: work

      threshold = 0.0_dp
      IF (PRESENT(eigenvalue_threshold)) threshold = eigenvalue_threshold
      CALL cp_fm_create(work, matrix_A%matrix_struct)

      CALL cp_fm_to_fm(matrix_A, matrix_B)
      CALL cp_fm_cholesky_decompose(matrix_B, info_out=info)
      cholesky_successful = info == 0
      IF (cholesky_successful) THEN
         n_dependent = 0
         CALL cp_fm_get_info(matrix=matrix_B, nrow_local=nrow_local, ncol_local=ncol_local, &
                             row_indices=row_indices, col_indices=col_indices)
         DO j_col = 1, ncol_local
            DO i_row = 1, nrow_local
               IF (row_indices(i_row) > col_indices(j_col)) THEN
                  matrix_B%local_data(i_row, j_col) = 0.0_dp
               END IF
            END DO
         END DO
      ELSE
         CALL cp_fm_to_fm(matrix_A, matrix_B)
         CALL cp_fm_power(matrix_B, work, 0.5_dp, threshold, n_dependent)
         IF (PRESENT(unit_nr)) THEN
            IF (unit_nr > 0) THEN
               WRITE (unit_nr, '(T2,A)') &
                  'Cholesky decomposition failed, using diagonalization.'
               WRITE (unit_nr, '(T2,A,T72,I9)') 'Discarded eigenmodes:', n_dependent
            END IF
         END IF
      END IF
      CALL cp_fm_release(work)

   END SUBROUTINE fm_sqrt

! **************************************************************************************************
!> \brief Smoothly regularized inverse of the real symmetric RI metric M = U diag(λ_i) Uᵀ, in place:
!>          M⁺ = U diag(f(λ_i)) Uᵀ,   f(λ) = λ/(λ² + μ²),   μ = ε Tr(M)/n (regularized_inverse_eigenvalues);
!>        optionally M⁺_c = Σ_{λ_i ≥ x_c λ_max} u_i f(λ_i) u_iᵀ.
!> \param matrix symmetric matrix M on input, M⁺ on output
!> \param relative_eps ε
!> \param relative_cut_corr optional x_c of the second inverse
!> \param matrix_corr M⁺_c, created here only if n_removed_corr > 0 (otherwise M⁺_c = M⁺)
!> \param n_removed_corr number of eigenvectors with λ_i < x_c λ_max
!> \param eigenvectors U, created here
!> \param eigenvalues λ_i
! **************************************************************************************************
   SUBROUTINE fm_regularized_metric_inverse(matrix, relative_eps, relative_cut_corr, matrix_corr, &
                                            n_removed_corr, eigenvectors, eigenvalues)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix
      REAL(KIND=dp), INTENT(IN)                          :: relative_eps
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: relative_cut_corr
      TYPE(cp_fm_type), INTENT(INOUT), OPTIONAL          :: matrix_corr
      INTEGER, INTENT(OUT), OPTIONAL                     :: n_removed_corr
      TYPE(cp_fm_type), INTENT(INOUT), OPTIONAL          :: eigenvectors
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT), OPTIONAL                           :: eigenvalues

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fm_regularized_metric_inverse'

      INTEGER                                            :: handle, n
      REAL(KIND=dp)                                      :: eigval_cut
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigval, f
      TYPE(cp_fm_type)                                   :: fm_U, fm_U_scaled

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(matrix, nrow_global=n)
      ALLOCATE (eigval(n), f(n))
      CALL cp_fm_create(fm_U, matrix%matrix_struct)
      CALL cp_fm_create(fm_U_scaled, matrix%matrix_struct)

      ! M = U diag(λ_i) Uᵀ. The eigensolver may overwrite M.
      CALL choose_eigv_solver(matrix, fm_U, eigval, scalapack_fallback=.TRUE.)
      ! M⁺ = (U diag(f)) Uᵀ
      f(:) = regularized_inverse_eigenvalues(eigval, relative_eps)
      CALL cp_fm_to_fm(fm_U, fm_U_scaled)
      CALL cp_fm_column_scale(fm_U_scaled, f)
      CALL parallel_gemm("N", "T", n, n, n, 1.0_dp, fm_U_scaled, fm_U, 0.0_dp, matrix)

      IF (PRESENT(relative_cut_corr)) THEN
         CPASSERT(PRESENT(matrix_corr))
         CPASSERT(PRESENT(n_removed_corr))
         ! M⁺_c = (U diag(f_c)) Uᵀ, f_c(λ_i) = f(λ_i) for λ_i ≥ x_c λ_max, 0 otherwise
         eigval_cut = relative_cut_corr*MAXVAL(eigval)
         n_removed_corr = COUNT(eigval < eigval_cut)
         IF (n_removed_corr > 0) THEN
            WHERE (eigval < eigval_cut) f(:) = 0.0_dp
            CALL cp_fm_create(matrix_corr, matrix%matrix_struct)
            CALL cp_fm_to_fm(fm_U, fm_U_scaled)
            CALL cp_fm_column_scale(fm_U_scaled, f)
            CALL parallel_gemm("N", "T", n, n, n, 1.0_dp, fm_U_scaled, fm_U, 0.0_dp, matrix_corr)
         END IF
      END IF

      IF (PRESENT(eigenvectors)) THEN
         CALL cp_fm_create(eigenvectors, matrix%matrix_struct)
         CALL cp_fm_to_fm(fm_U, eigenvectors)
      END IF
      IF (PRESENT(eigenvalues)) CALL MOVE_ALLOC(eigval, eigenvalues)

      CALL cp_fm_release(fm_U)
      CALL cp_fm_release(fm_U_scaled)
      DEALLOCATE (f)

      CALL timestop(handle)

   END SUBROUTINE fm_regularized_metric_inverse

END MODULE gw_utils_fm
