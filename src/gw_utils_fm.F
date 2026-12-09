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
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_release,&
                                              cp_cfm_type
   USE cp_fm_basic_linalg,              ONLY: cp_fm_column_scale,&
                                              cp_fm_uplo_to_full
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose,&
                                              cp_fm_cholesky_invert
   USE cp_fm_diag,                      ONLY: cp_fm_power,&
                                              cp_fm_syevd
   USE cp_fm_struct,                    ONLY: cp_fm_struct_equivalent
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_to_fm,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE mathlib,                         ONLY: diag_complex,&
                                              gemm_square
   USE parallel_gemm_api,               ONLY: parallel_gemm
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_utils_fm'

   PUBLIC :: cfm_contract_ABA, fm_contract_ABA, fm_invert, fm_regularized_metric_inverse, &
             fm_sqrt, local_add_on_diag, local_complex_power, regularized_inverse_eigenvalues, &
             regularized_metric_inverse

   INTERFACE fm_contract_ABA
      MODULE PROCEDURE fm_contract_ABA, fm_contract_ABA_set
   END INTERFACE fm_contract_ABA

CONTAINS

! **************************************************************************************************
!> \brief Computes A^H B A for complex full matrices.
!> \param matrix_A left and right matrix A; H denotes its Hermitian transpose
!> \param matrix_B input matrix B; overwritten by A^H B A if matrix_C is absent
!> \param matrix_C optional output matrix C=A^H B A
!> \param workspace optional reusable scratch matrix with the same layout as A;
!>        its contents are overwritten and it must not alias the input or output matrices
! **************************************************************************************************
   SUBROUTINE cfm_contract_ABA(matrix_A, matrix_B, matrix_C, workspace)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_A
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix_B
      TYPE(cp_cfm_type), INTENT(INOUT), OPTIONAL         :: matrix_C, workspace

      INTEGER                                            :: ncol, nrow
      LOGICAL                                            :: compatible_workspace
      TYPE(cp_cfm_type)                                  :: work

      CPASSERT(ASSOCIATED(matrix_A%matrix_struct))
      CPASSERT(ASSOCIATED(matrix_B%matrix_struct))
      CALL cp_cfm_get_info(matrix_A, nrow_global=nrow, ncol_global=ncol)
      CPASSERT(nrow == ncol)
      IF (PRESENT(workspace)) THEN
         compatible_workspace = cp_fm_struct_equivalent(matrix_A%matrix_struct, workspace%matrix_struct)
         compatible_workspace = compatible_workspace .AND. &
                                ALL(matrix_A%matrix_struct%descriptor == workspace%matrix_struct%descriptor)
         CPASSERT(compatible_workspace)
         CPASSERT(ASSOCIATED(workspace%local_data))
         CPASSERT(.NOT. ASSOCIATED(workspace%local_data, matrix_A%local_data))
         CPASSERT(.NOT. ASSOCIATED(workspace%local_data, matrix_B%local_data))
         IF (PRESENT(matrix_C)) THEN
            CPASSERT(.NOT. ASSOCIATED(workspace%local_data, matrix_C%local_data))
         END IF
         work = workspace
      ELSE
         CALL cp_cfm_create(work, matrix_A%matrix_struct)
      END IF

      CALL parallel_gemm("N", "N", nrow, nrow, nrow, z_one, matrix_B, matrix_A, &
                         z_zero, work)
      IF (PRESENT(matrix_C)) THEN
         CPASSERT(ASSOCIATED(matrix_C%matrix_struct))
         CALL parallel_gemm("C", "N", nrow, nrow, nrow, z_one, matrix_A, work, &
                            z_zero, matrix_C)
      ELSE
         CALL parallel_gemm("C", "N", nrow, nrow, nrow, z_one, matrix_A, work, &
                            z_zero, matrix_B)
      END IF

      IF (.NOT. PRESENT(workspace)) CALL cp_cfm_release(work)

   END SUBROUTINE cfm_contract_ABA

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
!> \brief Compute a spectral power of a local complex Hermitian matrix.
!>        Eigenvalues not larger than eps (or relative_eps times the largest one) are discarded.
!> \param matrix input/output matrix
!> \param exponent matrix exponent
!> \param eps eigenvalue threshold
!> \param cond_nr optional condition number
!> \param min_ev optional minimum absolute eigenvalue
!> \param max_ev optional maximum absolute eigenvalue
!> \param relative_eps optional threshold relative to the largest eigenvalue
! **************************************************************************************************
   SUBROUTINE local_complex_power(matrix, exponent, eps, cond_nr, min_ev, max_ev, relative_eps)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: matrix
      REAL(KIND=dp), INTENT(IN)                          :: exponent, eps
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: cond_nr, min_ev, max_ev
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: relative_eps

      CHARACTER(LEN=*), PARAMETER :: routineN = 'local_complex_power'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: eigenvectors
      INTEGER                                            :: handle, i, n
      REAL(KIND=dp)                                      :: eigenvalue_cutoff, sqrt_power_eval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvalues

      CALL timeset(routineN, handle)

      n = SIZE(matrix, 1)
      CPASSERT(n == SIZE(matrix, 2))
      matrix(:, :) = 0.5_dp*(matrix(:, :) + CONJG(TRANSPOSE(matrix(:, :))))

      ALLOCATE (eigenvalues(n), eigenvectors(n, n))
      CALL diag_complex(matrix, eigenvectors, eigenvalues)

      IF (PRESENT(cond_nr)) cond_nr = MAXVAL(ABS(eigenvalues))/MINVAL(ABS(eigenvalues))
      IF (PRESENT(min_ev)) min_ev = MINVAL(ABS(eigenvalues))
      IF (PRESENT(max_ev)) max_ev = MAXVAL(ABS(eigenvalues))
      eigenvalue_cutoff = eps
      IF (PRESENT(relative_eps)) eigenvalue_cutoff = MAX(eps, relative_eps*MAXVAL(eigenvalues))

      ! Reconstruct matrix**exponent as X X^H, where
      ! X = U*diag(eigenvalues**(exponent/2)).
      DO i = 1, n
         IF (eigenvalue_cutoff < eigenvalues(i)) THEN
            sqrt_power_eval = eigenvalues(i)**(0.5_dp*exponent)
         ELSE
            sqrt_power_eval = 0.0_dp
         END IF
         eigenvectors(:, i) = eigenvectors(:, i)*sqrt_power_eval
      END DO

      ! X X^H = U*diag(eigenvalues**exponent)*U^H.
      CALL gemm_square(eigenvectors, 'N', eigenvectors, 'C', matrix)

      DEALLOCATE (eigenvalues, eigenvectors)

      CALL timestop(handle)

   END SUBROUTINE local_complex_power

! **************************************************************************************************
!> \brief Smoothly regularized inverse M^+ = Σ_i f(λ_i) u_i u_i^H of the Hermitian RI metric M = U λ U^H with
!>        f(λ) of regularized_inverse_eigenvalues.
!> \param matrix Hermitian M
!> \param relative_eps ε
!> \param inverse M^+
!> \param vectors eigenvectors U of M (optional)
!> \param eigenvalues eigenvalues λ of M (optional)
! **************************************************************************************************
   SUBROUTINE regularized_metric_inverse(matrix, relative_eps, inverse, vectors, eigenvalues)
      COMPLEX(KIND=dp), INTENT(IN)                       :: matrix(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: relative_eps
      COMPLEX(KIND=dp), INTENT(OUT)                      :: inverse(:, :)
      COMPLEX(KIND=dp), INTENT(OUT), OPTIONAL            :: vectors(:, :)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: eigenvalues(:)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: U(:, :), work(:, :)
      INTEGER                                            :: j, n
      REAL(KIND=dp), ALLOCATABLE                         :: f(:), lambda(:)

      n = SIZE(matrix, 1)
      ALLOCATE (work(n, n), U(n, n), lambda(n), f(n))
      work(:, :) = 0.5_dp*(matrix + CONJG(TRANSPOSE(matrix)))
      CALL diag_complex(work, U, lambda)
      f(:) = regularized_inverse_eigenvalues(lambda, relative_eps)
      DO j = 1, n
         work(:, j) = U(:, j)*f(j)
      END DO
      inverse(:, :) = MATMUL(work, CONJG(TRANSPOSE(U)))
      IF (PRESENT(vectors)) vectors(:, :) = U
      IF (PRESENT(eigenvalues)) eigenvalues(:) = lambda
      DEALLOCATE (work, U, lambda, f)

   END SUBROUTINE regularized_metric_inverse

! **************************************************************************************************
!> \brief Eigenvalues f(λ) = λ/(λ² + μ²), μ = ε Tr(M)/n, of the smoothly regularized inverse of the RI metric.
!>        f is 1/λ for λ >> μ and goes to 0 without a step for λ << μ, so E(geometry) has no jumps when
!>        an eigenvalue crosses a hard cutoff. μ follows Tr(M), which is smooth also where λ_max is degenerate.
!> \param eigenvalues λ of M
!> \param relative_eps ε
!> \return f(λ)
! **************************************************************************************************
   PURE FUNCTION regularized_inverse_eigenvalues(eigenvalues, relative_eps) RESULT(inverse_eigenvalues)
      REAL(KIND=dp), INTENT(IN)                          :: eigenvalues(:), relative_eps
      REAL(KIND=dp) :: inverse_eigenvalues(SIZE(eigenvalues))

      REAL(KIND=dp)                                      :: mu

      mu = relative_eps*SUM(eigenvalues)/REAL(SIZE(eigenvalues), dp)
      inverse_eigenvalues(:) = eigenvalues/(eigenvalues**2 + mu**2)

   END FUNCTION regularized_inverse_eigenvalues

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
!> \brief Computes A^T B A.
!> \param matrix_A left and right matrix A
!> \param matrix_B input matrix B; overwritten by A^T B A if matrix_C is absent
!> \param matrix_C optional output matrix C=A^T B A
! **************************************************************************************************
   SUBROUTINE fm_contract_ABA(matrix_A, matrix_B, matrix_C)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix_A
      TYPE(cp_fm_type), INTENT(INOUT)                    :: matrix_B
      TYPE(cp_fm_type), INTENT(INOUT), OPTIONAL          :: matrix_C

      INTEGER                                            :: ncol, nrow
      TYPE(cp_fm_type)                                   :: work

      CPASSERT(ASSOCIATED(matrix_A%matrix_struct))
      CPASSERT(ASSOCIATED(matrix_B%matrix_struct))
      CALL cp_fm_get_info(matrix_A, nrow_global=nrow, ncol_global=ncol)
      CPASSERT(nrow == ncol)
      CALL cp_fm_create(work, matrix_A%matrix_struct)

      CALL parallel_gemm("N", "N", nrow, nrow, nrow, 1.0_dp, matrix_B, matrix_A, &
                         0.0_dp, work)
      IF (PRESENT(matrix_C)) THEN
         CPASSERT(ASSOCIATED(matrix_C%matrix_struct))
         CALL parallel_gemm("T", "N", nrow, nrow, nrow, 1.0_dp, matrix_A, work, &
                            0.0_dp, matrix_C)
      ELSE
         CALL parallel_gemm("T", "N", nrow, nrow, nrow, 1.0_dp, matrix_A, work, &
                            0.0_dp, matrix_B)
      END IF

      CALL cp_fm_release(work)

   END SUBROUTINE fm_contract_ABA

! **************************************************************************************************
!> \brief Computes A^T B_i A for a set of matrices.
!> \param matrix_A left and right matrix A
!> \param matrix_B input matrices B_i; overwritten if matrix_C is absent
!> \param matrix_C optional output matrices C_i=A^T B_i A
! **************************************************************************************************
   SUBROUTINE fm_contract_ABA_set(matrix_A, matrix_B, matrix_C)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix_A
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT)      :: matrix_B
      TYPE(cp_fm_type), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL                                        :: matrix_C

      INTEGER                                            :: i, ncol, nrow
      TYPE(cp_fm_type)                                   :: work

      CPASSERT(ASSOCIATED(matrix_A%matrix_struct))
      CALL cp_fm_get_info(matrix_A, nrow_global=nrow, ncol_global=ncol)
      CPASSERT(nrow == ncol)
      IF (PRESENT(matrix_C)) THEN
         CPASSERT(SIZE(matrix_C) == SIZE(matrix_B))
      END IF
      CALL cp_fm_create(work, matrix_A%matrix_struct)

      DO i = 1, SIZE(matrix_B)
         CPASSERT(ASSOCIATED(matrix_B(i)%matrix_struct))
         CALL parallel_gemm("N", "N", nrow, nrow, nrow, 1.0_dp, matrix_B(i), matrix_A, &
                            0.0_dp, work)
         IF (PRESENT(matrix_C)) THEN
            CPASSERT(ASSOCIATED(matrix_C(i)%matrix_struct))
            CALL parallel_gemm("T", "N", nrow, nrow, nrow, 1.0_dp, matrix_A, work, &
                               0.0_dp, matrix_C(i))
         ELSE
            CALL parallel_gemm("T", "N", nrow, nrow, nrow, 1.0_dp, matrix_A, work, &
                               0.0_dp, matrix_B(i))
         END IF
      END DO

      CALL cp_fm_release(work)

   END SUBROUTINE fm_contract_ABA_set

! **************************************************************************************************
!> \brief Smoothly regularized inverse of the real symmetric RI metric M = U diag(λ_i) Uᵀ, in place:
!>          M⁺ = U diag(f(λ_i)) Uᵀ,   f(λ) = λ/(λ² + μ²),   μ = ε Tr(M)/n (regularized_inverse_eigenvalues).
!>        Optionally a second inverse M⁺_c with ε_c from the same eigenvectors.
!> \param matrix symmetric matrix M on input, M⁺ on output
!> \param relative_eps ε
!> \param relative_eps_corr optional ε_c of the second inverse
!> \param matrix_corr M⁺_c, created here if relative_eps_corr is present
! **************************************************************************************************
   SUBROUTINE fm_regularized_metric_inverse(matrix, relative_eps, relative_eps_corr, matrix_corr)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix
      REAL(KIND=dp), INTENT(IN)                          :: relative_eps
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: relative_eps_corr
      TYPE(cp_fm_type), INTENT(INOUT), OPTIONAL          :: matrix_corr

      CHARACTER(LEN=*), PARAMETER :: routineN = 'fm_regularized_metric_inverse'

      INTEGER                                            :: handle, n
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigval
      TYPE(cp_fm_type)                                   :: fm_U, fm_U_scaled

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(matrix, nrow_global=n)
      ALLOCATE (eigval(n))
      CALL cp_fm_create(fm_U, matrix%matrix_struct)
      CALL cp_fm_create(fm_U_scaled, matrix%matrix_struct)

      ! M = U diag(λ_i) Uᵀ (cp_fm_syevd destroys M)
      CALL cp_fm_syevd(matrix, fm_U, eigval)
      ! M⁺ = (U diag(f)) Uᵀ
      CALL cp_fm_to_fm(fm_U, fm_U_scaled)
      CALL cp_fm_column_scale(fm_U_scaled, regularized_inverse_eigenvalues(eigval, relative_eps))
      CALL parallel_gemm("N", "T", n, n, n, 1.0_dp, fm_U_scaled, fm_U, 0.0_dp, matrix)

      IF (PRESENT(relative_eps_corr)) THEN
         CALL cp_fm_create(matrix_corr, matrix%matrix_struct)
         CALL cp_fm_to_fm(fm_U, fm_U_scaled)
         CALL cp_fm_column_scale(fm_U_scaled, regularized_inverse_eigenvalues(eigval, relative_eps_corr))
         CALL parallel_gemm("N", "T", n, n, n, 1.0_dp, fm_U_scaled, fm_U, 0.0_dp, matrix_corr)
      END IF

      CALL cp_fm_release(fm_U)
      CALL cp_fm_release(fm_U_scaled)
      DEALLOCATE (eigval)

      CALL timestop(handle)

   END SUBROUTINE fm_regularized_metric_inverse

END MODULE gw_utils_fm
