!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Smoothly regularised inverse M⁺ = Σ_i f(λ_i) u_i u_i^H of the Hermitian RI metric M, its
!>        adjoint for derivatives, and powers of Hermitian matrices.
! **************************************************************************************************
MODULE ri_rs_regularized_metric_inverse
   USE cp_cfm_diag,                     ONLY: cp_cfm_heevd
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_release,&
                                              cp_cfm_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_type
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE mathlib,                         ONLY: diag_complex,&
                                              gemm_square
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_regularized_metric_inverse'

   PUBLIC :: local_complex_power, local_diag_layout, local_heevd, regularized_inverse_eigenvalues, &
             regularized_metric_inverse, regularized_metric_inverse_adjoint, similarity_transform

CONTAINS

! **************************************************************************************************
!> \brief Select the single-device solver before entering a loop over local k or q points.
!> \param layout Square matrix on a single-rank communicator
!> \return A borrowed layout for cuSOLVERDn, or a null pointer for threaded LAPACK loops
! **************************************************************************************************
   FUNCTION local_diag_layout(layout) RESULT(selected)
#if defined(__CUSOLVER) || defined(__CUSOLVERMP)
      USE ISO_C_BINDING, ONLY: C_INT
      USE cp_fm_cusolver_api, ONLY: uses_dense
      USE cp_fm_diag, ONLY: cusolver_selected
#endif
      TYPE(cp_fm_struct_type), TARGET, INTENT(IN)        :: layout
      TYPE(cp_fm_struct_type), POINTER                   :: selected

      NULLIFY (selected)
#if defined(__CUSOLVER) || defined(__CUSOLVERMP)
      IF (uses_dense(INT(layout%nrow_global, C_INT), INT(layout%context%num_pe(1), C_INT), &
                     INT(layout%context%num_pe(2), C_INT)) == 0) RETURN
      IF (cusolver_selected(layout)) selected => layout
#else
      MARK_USED(layout)
#endif
   END FUNCTION local_diag_layout

! **************************************************************************************************
!> \brief Solve a local Hermitian problem, keeping the input intact.
!> \param matrix Input matrix
!> \param vectors Eigenvectors
!> \param values Eigenvalues
!> \param layout Single-rank layout selected by local_diag_layout, absent for LAPACK
! **************************************************************************************************
   SUBROUTINE local_heevd(matrix, vectors, values, layout)
      COMPLEX(KIND=dp), INTENT(IN)                       :: matrix(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: vectors(:, :)
      REAL(KIND=dp), INTENT(OUT)                         :: values(:)
      TYPE(cp_fm_struct_type), INTENT(IN), OPTIONAL, &
         TARGET                                          :: layout

      TYPE(cp_cfm_type)                                  :: a, z

      IF (PRESENT(layout)) THEN
         CALL cp_cfm_create(a, layout, set_zero=.FALSE.)
         CALL cp_cfm_create(z, layout, set_zero=.FALSE.)
         a%local_data(:, :) = matrix
         CALL cp_cfm_heevd(a, z, values)
         vectors(:, :) = z%local_data
         CALL cp_cfm_release(z)
         CALL cp_cfm_release(a)
      ELSE
         CALL diag_complex(matrix, vectors, values)
      END IF
   END SUBROUTINE local_heevd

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
!> \param layout optional single-rank eigensolver layout
! **************************************************************************************************
   SUBROUTINE local_complex_power(matrix, exponent, eps, cond_nr, min_ev, max_ev, relative_eps, layout)
      COMPLEX(KIND=dp), DIMENSION(:, :), INTENT(INOUT)   :: matrix
      REAL(KIND=dp), INTENT(IN)                          :: exponent, eps
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: cond_nr, min_ev, max_ev
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: relative_eps
      TYPE(cp_fm_struct_type), INTENT(IN), OPTIONAL, &
         TARGET                                          :: layout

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
      CALL local_heevd(matrix, eigenvectors, eigenvalues, layout)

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
!> \param layout optional single-rank eigensolver layout
! **************************************************************************************************
   SUBROUTINE regularized_metric_inverse(matrix, relative_eps, inverse, vectors, eigenvalues, layout)
      COMPLEX(KIND=dp), INTENT(IN)                       :: matrix(:, :)
      REAL(KIND=dp), INTENT(IN)                          :: relative_eps
      COMPLEX(KIND=dp), INTENT(OUT)                      :: inverse(:, :)
      COMPLEX(KIND=dp), INTENT(OUT), OPTIONAL            :: vectors(:, :)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: eigenvalues(:)
      TYPE(cp_fm_struct_type), INTENT(IN), OPTIONAL, &
         TARGET                                          :: layout

      COMPLEX(KIND=dp), ALLOCATABLE                      :: U(:, :), work(:, :)
      INTEGER                                            :: j, n
      REAL(KIND=dp), ALLOCATABLE                         :: f(:), lambda(:)

      n = SIZE(matrix, 1)
      ALLOCATE (work(n, n), U(n, n), lambda(n), f(n))
      work(:, :) = 0.5_dp*(matrix + CONJG(TRANSPOSE(matrix)))
      CALL local_heevd(work, U, lambda, layout)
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
!> \brief Γ with Tr[G d(M^+)] = Tr[Γ dM] for the regularized inverse M^+ of
!>        regularized_metric_inverse, G and Γ in the eigenbasis of M
!>        (Daleckii-Krein plus dμ = ε Tr(dM)/n): Γ_ij = F_ij G_ij + δ_ij ε/n Σ_k G_kk ∂f(λ_k)/∂μ,
!>        F_ij = [f(λ_i) - f(λ_j)]/(λ_i - λ_j) = (μ² - λ_i λ_j)/[(λ_i² + μ²)(λ_j² + μ²)],
!>        ∂f/∂μ = -2μλ/(λ² + μ²)².
!> \param eigenvalues λ of M
!> \param relative_eps ε
!> \param adjoint_inverse G in the eigenbasis of M, only its Hermitian part enters
!> \param adjoint_matrix Γ in the eigenbasis of M
! **************************************************************************************************
   SUBROUTINE regularized_metric_inverse_adjoint(eigenvalues, relative_eps, adjoint_inverse, &
                                                 adjoint_matrix)
      REAL(KIND=dp), INTENT(IN)                          :: eigenvalues(:), relative_eps
      COMPLEX(KIND=dp), INTENT(IN)                       :: adjoint_inverse(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: adjoint_matrix(:, :)

      INTEGER                                            :: i, j, n
      REAL(KIND=dp)                                      :: mu, mu_term

      n = SIZE(eigenvalues)
      mu = relative_eps*SUM(eigenvalues)/REAL(n, dp)
      mu_term = 0.0_dp
      DO i = 1, n
         mu_term = mu_term - REAL(adjoint_inverse(i, i), dp)*2.0_dp*mu*eigenvalues(i)/ &
                   (eigenvalues(i)**2 + mu**2)**2
      END DO
      DO j = 1, n
         DO i = 1, n
            adjoint_matrix(i, j) = 0.5_dp*(adjoint_inverse(i, j) + CONJG(adjoint_inverse(j, i)))* &
                                   (mu**2 - eigenvalues(i)*eigenvalues(j))/ &
                                   ((eigenvalues(i)**2 + mu**2)*(eigenvalues(j)**2 + mu**2))
         END DO
      END DO
      DO i = 1, n
         adjoint_matrix(i, i) = adjoint_matrix(i, i) + relative_eps*mu_term/REAL(n, dp)
      END DO

   END SUBROUTINE regularized_metric_inverse_adjoint

! **************************************************************************************************
!> \brief transformed = vectors · matrix · vectorsᴴ or, with dagger_first,
!>        transformed = vectorsᴴ · matrix · vectors, with two ZGEMM
!> \param vectors indexed (row, vector)
!> \param dagger_first .TRUE.: vectorsᴴ · matrix · vectors
!> \param matrix square, of the number of vectors (of rows if dagger_first)
!> \param transformed square, of the number of rows (of vectors if dagger_first)
! **************************************************************************************************
   SUBROUTINE similarity_transform(vectors, dagger_first, matrix, transformed)
      COMPLEX(KIND=dp), INTENT(IN)                       :: vectors(:, :)
      LOGICAL, INTENT(IN)                                :: dagger_first
      COMPLEX(KIND=dp), INTENT(IN)                       :: matrix(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: transformed(:, :)

      COMPLEX(KIND=dp), ALLOCATABLE                      :: half(:, :)
      INTEGER                                            :: n_rows, n_vectors

      n_rows = SIZE(vectors, 1)
      n_vectors = SIZE(vectors, 2)
      ALLOCATE (half(n_rows, n_vectors))
      IF (dagger_first) THEN
         CALL ZGEMM("N", "N", n_rows, n_vectors, n_rows, z_one, matrix, n_rows, vectors, n_rows, &
                    z_zero, half, n_rows)
         CALL ZGEMM("C", "N", n_vectors, n_vectors, n_rows, z_one, vectors, n_rows, half, n_rows, &
                    z_zero, transformed, n_vectors)
      ELSE
         CALL ZGEMM("N", "N", n_rows, n_vectors, n_vectors, z_one, vectors, n_rows, matrix, &
                    n_vectors, z_zero, half, n_rows)
         CALL ZGEMM("N", "C", n_rows, n_rows, n_vectors, z_one, half, n_rows, vectors, n_rows, &
                    z_zero, transformed, n_rows)
      END IF
      DEALLOCATE (half)

   END SUBROUTINE similarity_transform

END MODULE ri_rs_regularized_metric_inverse
