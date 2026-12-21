!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Coupled inverse reconstruction on explicit physical lattice images.
!>        K_R=delta_R0 I+C_R. Values outside the caller's solution domain are zero, without
!>        wrapping image indices. The same convolution and boundary define the energy
!>        adjoint. A complete finite-support residual includes the exterior equations.
! **************************************************************************************************
MODULE upf_inverse_lattice
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE upf_inverse,                     ONLY: upf_inverse_init,&
                                              upf_inverse_project,&
                                              upf_inverse_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   TYPE upf_inverse_lattice_type
      TYPE(upf_inverse_type) :: diagonal
      INTEGER, ALLOCATABLE :: images(:, :), kernel_images(:, :), source_index(:, :)
      COMPLEX(dp), ALLOCATABLE :: coupling(:, :, :)
   END TYPE upf_inverse_lattice_type

   PUBLIC :: upf_inverse_lattice_type, upf_inverse_lattice_init, upf_inverse_lattice_project
   PUBLIC :: upf_inverse_lattice_adjoint, upf_inverse_lattice_error_bounds

CONTAINS

! **************************************************************************************************
!> \brief Prepare the sparse convolution and its identical-cell LU preconditioner.
!>        Storage scales with the kernel and retained images, without a dense image-pair matrix.
!> \param kernel_images Distinct physical integer triples Q, including only supplied C_Q.
!> \param coupling Original non-Hermitian projector matrices C_Q.
!> \param images Retained rectangular shell of images R, first coordinate varying fastest.
!> \param lattice New owned convolution with zero exterior coefficients.
!> \param info Original one-cell LU status. Failed preconditioners must not be used.
! **************************************************************************************************
   SUBROUTINE upf_inverse_lattice_init(kernel_images, coupling, images, lattice, info)
      INTEGER, INTENT(IN)                                :: kernel_images(:, :)
      COMPLEX(dp), INTENT(IN)                            :: coupling(:, :, :)
      INTEGER, INTENT(IN)                                :: images(:, :)
      TYPE(upf_inverse_lattice_type), INTENT(OUT)        :: lattice
      INTEGER, INTENT(OUT)                               :: info

      COMPLEX(dp), ALLOCATABLE                           :: diagonal(:, :)
      INTEGER                                            :: i, lower(3), np, q, upper(3), zero

      CPASSERT(SIZE(kernel_images, 1) == 3)
      CPASSERT(SIZE(images, 1) == 3 .AND. SIZE(images, 2) > 0)
      np = SIZE(coupling, 1)
      CPASSERT(ALL(SHAPE(coupling) == [np, np, SIZE(kernel_images, 2)]))
      info = 0
      IF (.NOT. ALL(ieee_is_finite(REAL(coupling, dp))) .OR. .NOT. ALL(ieee_is_finite(AIMAG(coupling)))) THEN
         info = np + 2
         RETURN
      END IF
      ALLOCATE (lattice%images, SOURCE=images)
      ALLOCATE (lattice%kernel_images, SOURCE=kernel_images)
      ALLOCATE (lattice%coupling, SOURCE=coupling)
      ALLOCATE (lattice%source_index(SIZE(kernel_images, 2), SIZE(images, 2)))
      lower = MINVAL(images, DIM=2)
      upper = MAXVAL(images, DIM=2)
      CPASSERT(PRODUCT(INT(upper - lower + 1, int_8)) == SIZE(images, 2))
      DO i = 1, SIZE(images, 2)
         CPASSERT(box_index(images(:, i), lower, upper) == i)
         DO q = 1, SIZE(kernel_images, 2)
            lattice%source_index(q, i) = box_index(images(:, i) - kernel_images(:, q), lower, upper)
         END DO
      END DO
      ALLOCATE (diagonal(np, np), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
      zero = FINDLOC(ALL(kernel_images == 0, DIM=1), .TRUE., DIM=1)
      IF (zero > 0) diagonal(:, :) = coupling(:, :, zero)
      CALL upf_inverse_init(diagonal, lattice%diagonal, info)
   END SUBROUTINE upf_inverse_lattice_init

! **************************************************************************************************
!> \brief Solve the coupled physical-image equations using restarted complex GMRES.
!>        Convergence uses the true unpreconditioned residual for each Gaussian column.
!>        A converged interior solve does not establish convergence of the image truncation.
!> \param lattice Physical images, convolution blocks and the home-cell factorization.
!> \param overlaps B_R in the retained image order.
!> \param coefficients W_R, with the same projector, Gaussian and image order.
!> \param tolerance Relative Euclidean residual tolerance per right-hand side.
!> \param info Zero on success, one on exhaustion, two on Krylov breakdown.
! **************************************************************************************************
   SUBROUTINE upf_inverse_lattice_project(lattice, overlaps, coefficients, tolerance, info)
      TYPE(upf_inverse_lattice_type), INTENT(IN)         :: lattice
      COMPLEX(dp), INTENT(IN)                            :: overlaps(:, :, :)
      COMPLEX(dp), INTENT(OUT)                           :: coefficients(:, :, :)
      REAL(dp), INTENT(IN)                               :: tolerance
      INTEGER, INTENT(OUT)                               :: info

      CALL solve(lattice, overlaps, coefficients, tolerance, info, .FALSE.)
   END SUBROUTINE upf_inverse_lattice_project

! **************************************************************************************************
!> \brief Real energy adjoint of the same coupled solve, with Re sum(conjg(G)*dW) pairing.
!>        Shared C_Q blocks receive the sum from every physical image pair. No Hermitian,
!>        one-center, mesh-weight or occupation assumption is made.
!> \param lattice Physical images, convolution blocks and the home-cell factorization.
!> \param coefficients Solution W on the retained images.
!> \param covector Energy gradient with respect to W.
!> \param overlaps_covector Solution of the adjoint system, giving the derivative with respect to B.
!> \param coupling_covector Derivative with respect to each projector coupling block C.
!> \param tolerance Relative tolerance on the unpreconditioned residual of each column.
!> \param info Zero on success, one at the iteration limit, two for Krylov breakdown.
! **************************************************************************************************
   SUBROUTINE upf_inverse_lattice_adjoint(lattice, coefficients, covector, overlaps_covector, &
                                          coupling_covector, tolerance, info)
      TYPE(upf_inverse_lattice_type), INTENT(IN)         :: lattice
      COMPLEX(dp), INTENT(IN)                            :: coefficients(:, :, :), covector(:, :, :)
      COMPLEX(dp), INTENT(OUT)                           :: overlaps_covector(:, :, :), &
                                                            coupling_covector(:, :, :)
      REAL(dp), INTENT(IN)                               :: tolerance
      INTEGER, INTENT(OUT)                               :: info

      INTEGER                                            :: i, q, source

      CPASSERT(ALL(SHAPE(coefficients) == SHAPE(covector)))
      CPASSERT(ALL(SHAPE(coupling_covector) == SHAPE(lattice%coupling)))
      CALL solve(lattice, covector, overlaps_covector, tolerance, info, .TRUE.)
      coupling_covector = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (info /= 0) RETURN
      DO i = 1, SIZE(lattice%images, 2)
         DO q = 1, SIZE(lattice%kernel_images, 2)
            source = lattice%source_index(q, i)
            IF (source == 0) CYCLE
            coupling_covector(:, :, q) = coupling_covector(:, :, q) - &
                                         MATMUL(overlaps_covector(:, :, i), CONJG(TRANSPOSE(coefficients(:, :, source))))
         END DO
      END DO
   END SUBROUTINE upf_inverse_lattice_adjoint

! **************************************************************************************************
!> \brief Compute K*W-B on the full support of the supplied finite sequences, including exterior.
!>        Gaussian B_R can have infinite range. Its omitted tail must be bounded separately.
!>        The residual is not an inverse error bound without a bound on the infinite inverse.
!> \param lattice Physical images, convolution blocks and the home-cell factorization.
!> \param coefficients Retained W_R, zero outside lattice%images.
!> \param overlap_images Independent complete support of the supplied finite B sequence.
!> \param overlaps Projector overlaps B in the original image order.
!> \param residual Unscaled residual including every contributing translation Q + R.
!> \param interior_norm Sum of residual block norms on the retained images alone.
! **************************************************************************************************
   SUBROUTINE upf_inverse_lattice_residual(lattice, coefficients, overlap_images, overlaps, residual, interior_norm)
      TYPE(upf_inverse_lattice_type), INTENT(IN)         :: lattice
      COMPLEX(dp), INTENT(IN)                            :: coefficients(:, :, :)
      INTEGER, INTENT(IN)                                :: overlap_images(:, :)
      COMPLEX(dp), INTENT(IN)                            :: overlaps(:, :, :)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: residual(:, :, :)
      REAL(dp), INTENT(OUT)                              :: interior_norm

      INTEGER                                            :: i, lower(3), nao, np, q, TARGET, upper(3)
      INTEGER(int_8)                                     :: nimages

      EXTERNAL zgemm

      ! Retain all exterior equations. A solution on the interior may still have a large omitted tail.
      lower = MIN(MINVAL(lattice%images, DIM=2), 0) + MIN(MINVAL(lattice%kernel_images, DIM=2), 0)
      upper = MAX(MAXVAL(lattice%images, DIM=2), 0) + MAX(MAXVAL(lattice%kernel_images, DIM=2), 0)
      lower = MIN(lower, MINVAL(overlap_images, DIM=2))
      upper = MAX(upper, MAXVAL(overlap_images, DIM=2))
      nimages = PRODUCT(INT(upper - lower + 1, int_8))
      CPASSERT(nimages <= HUGE(0))
      np = lattice%diagonal%nproj
      nao = SIZE(overlaps, 2)
      ALLOCATE (residual(np, nao, nimages), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
      DO i = 1, SIZE(lattice%images, 2)
         TARGET = box_index(lattice%images(:, i), lower, upper)
         residual(:, :, TARGET) = coefficients(:, :, i)
      END DO
      DO i = 1, SIZE(overlap_images, 2)
         TARGET = box_index(overlap_images(:, i), lower, upper)
         residual(:, :, TARGET) = residual(:, :, TARGET) - overlaps(:, :, i)
      END DO
      interior_norm = 0.0_dp
      IF (np == 0 .OR. nao == 0) RETURN
      DO q = 1, SIZE(lattice%kernel_images, 2)
         IF (ALL(lattice%coupling(:, :, q) == 0.0_dp)) CYCLE
         DO i = 1, SIZE(lattice%images, 2)
            TARGET = box_index(lattice%images(:, i) + lattice%kernel_images(:, q), lower, upper)
            CALL zgemm('N', 'N', np, nao, np, CMPLX(1.0_dp, 0.0_dp, dp), lattice%coupling(:, :, q), np, &
                       coefficients(:, :, i), np, CMPLX(1.0_dp, 0.0_dp, dp), residual(:, :, TARGET), np)
         END DO
      END DO
      DO i = 1, SIZE(lattice%images, 2)
         TARGET = box_index(lattice%images(:, i), lower, upper)
         interior_norm = interior_norm + matrix_norm(residual(:, :, TARGET))
      END DO
   END SUBROUTINE upf_inverse_lattice_residual

! **************************************************************************************************
!> \brief Sufficient lower bound on the smallest singular value of K(k) for every Bloch k.
!>        For the computed M=(I+C_0)^(-1), bound I-K(k)M by the sum of Frobenius norms.
!>        The measured zero-cell inverse residual and a floating-point margin are retained.
!>        Failure of this sufficient condition does not establish singularity of K(k).
!> \param lattice Original finite convolution, including every supplied nonzero image.
!> \param lower_bound Positive uniform bound on success, otherwise zero.
!> \param info Zero on success, one for an inconclusive bound, two for an unavailable inverse.
! **************************************************************************************************
   SUBROUTINE upf_inverse_lattice_bound(lattice, lower_bound, info)
      TYPE(upf_inverse_lattice_type), INTENT(IN)         :: lattice
      REAL(dp), INTENT(OUT)                              :: lower_bound
      INTEGER, INTENT(OUT)                               :: info

      COMPLEX(dp), ALLOCATABLE                           :: diagonal(:, :), identity(:, :), &
                                                            inverse(:, :), PRODUCT(:, :)
      INTEGER                                            :: i, np, q, zero
      REAL(dp)                                           :: defect, inverse_norm, kernel_norm, &
                                                            roundoff

      lower_bound = 0.0_dp
      info = 2
      IF (.NOT. lattice%diagonal%ready) RETURN
      np = lattice%diagonal%nproj
      IF (np == 0) THEN
         lower_bound = 1.0_dp
         info = 0
         RETURN
      END IF
      ALLOCATE (identity(np, np), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
      ALLOCATE (inverse(np, np), PRODUCT(np, np), diagonal(np, np))
      DO i = 1, np
         identity(i, i) = 1.0_dp
      END DO
      diagonal(:, :) = identity
      zero = FINDLOC(ALL(lattice%kernel_images == 0, DIM=1), .TRUE., DIM=1)
      IF (zero > 0) diagonal(:, :) = diagonal + lattice%coupling(:, :, zero)
      CALL upf_inverse_project(lattice%diagonal, identity, inverse)
      inverse_norm = matrix_norm(inverse)
      PRODUCT(:, :) = identity - MATMUL(diagonal, inverse)
      defect = matrix_norm(product)
      kernel_norm = matrix_norm(diagonal)
      DO q = 1, SIZE(lattice%kernel_images, 2)
         IF (q == zero) CYCLE
         PRODUCT(:, :) = MATMUL(lattice%coupling(:, :, q), inverse)
         defect = defect + matrix_norm(product)
         kernel_norm = kernel_norm + matrix_norm(lattice%coupling(:, :, q))
      END DO
      roundoff = 32.0_dp*EPSILON(0.0_dp)*REAL(np, dp)* &
                 REAL(MAX(1, nonzero_matrices(lattice%coupling)), dp)
      IF (roundoff >= 1.0_dp) RETURN
      roundoff = roundoff/(1.0_dp - roundoff)
      defect = defect + roundoff*(1.0_dp + kernel_norm*inverse_norm)
      info = 1
      IF (.NOT. ieee_is_finite(defect) .OR. .NOT. ieee_is_finite(inverse_norm)) RETURN
      IF (defect >= 1.0_dp .OR. inverse_norm <= 0.0_dp) RETURN
      lower_bound = (1.0_dp - defect)/inverse_norm
      info = 0
   END SUBROUTINE upf_inverse_lattice_bound

! **************************************************************************************************
!> \brief Bound omitted coefficients and their Bloch sums using the full exterior residual.
!>        The l2 sequence error uses the l2 residual. A uniform pointwise Bloch error instead
!>        uses its l1 norm.
!>        These bounds concern the supplied finite kernel. Omitted kernel data and quadrature
!>        errors require separate control. Margins account for ordinary arithmetic rounding,
!>        without providing interval-arithmetic certification.
!> \param lattice Physical images, convolution blocks and the home-cell factorization.
!> \param coefficients Finite W, zero outside the retained domain.
!> \param overlap_images Complete support of the supplied B sequence, independent of W.
!> \param overlaps Projector overlaps B in the original image order.
!> \param coefficient_error Absolute l2 Frobenius bound for the full coefficient sequence.
!> \param bloch_error Absolute Frobenius bound for W(k) at every Bloch k.
!> \param lower_bound Uniform smallest-singular-value bound of the supplied K(k).
!> \param solve_floor Contribution of the interior solve and rounding to the current Bloch bound.
!> \param info Zero on success. Otherwise errors remain HUGE and no bound is established.
! **************************************************************************************************
   SUBROUTINE upf_inverse_lattice_error_bounds(lattice, coefficients, overlap_images, overlaps, &
                                               coefficient_error, bloch_error, lower_bound, solve_floor, info)
      TYPE(upf_inverse_lattice_type), INTENT(IN)         :: lattice
      COMPLEX(dp), INTENT(IN)                            :: coefficients(:, :, :)
      INTEGER, INTENT(IN)                                :: overlap_images(:, :)
      COMPLEX(dp), INTENT(IN)                            :: overlaps(:, :, :)
      REAL(dp), INTENT(OUT)                              :: coefficient_error, bloch_error, &
                                                            lower_bound, solve_floor
      INTEGER, INTENT(OUT)                               :: info

      COMPLEX(dp), ALLOCATABLE                           :: residual(:, :, :)
      REAL(dp)                                           :: b_norm, c_norm, interior_norm, norm1, &
                                                            norm2, roundoff, terms, w_norm

      coefficient_error = HUGE(0.0_dp)
      bloch_error = HUGE(0.0_dp)
      solve_floor = HUGE(0.0_dp)
      lower_bound = 0.0_dp
      info = 2
      IF (.NOT. ALL(ieee_is_finite(REAL(coefficients, dp))) .OR. &
          .NOT. ALL(ieee_is_finite(AIMAG(coefficients))) .OR. &
          .NOT. ALL(ieee_is_finite(REAL(overlaps, dp))) .OR. .NOT. ALL(ieee_is_finite(AIMAG(overlaps)))) RETURN
      CALL upf_inverse_lattice_bound(lattice, lower_bound, info)
      IF (info /= 0) RETURN
      CALL sequence_norms(lattice%coupling, norm2, c_norm)
      CALL sequence_norms(coefficients, norm2, w_norm)
      CALL sequence_norms(overlaps, norm2, b_norm)
      CALL upf_inverse_lattice_residual(lattice, coefficients, overlap_images, overlaps, residual, interior_norm)
      CALL sequence_norms(residual, norm2, norm1, interior_norm)
      ! Count contributions to one residual image. The sequence norms already sum over images.
      ! Each image occurs once in the overlap sequence.
      terms = 2.0_dp + REAL(nonzero_matrices(lattice%coupling), dp)
      roundoff = 32.0_dp*EPSILON(0.0_dp)*REAL(MAX(1, lattice%diagonal%nproj), dp)*terms
      IF (roundoff >= 1.0_dp) THEN
         info = 2
         RETURN
      END IF
      roundoff = roundoff/(1.0_dp - roundoff)
      roundoff = roundoff*((1.0_dp + c_norm)*w_norm + b_norm)
      coefficient_error = (norm2 + roundoff)/lower_bound
      bloch_error = (norm1 + roundoff)/lower_bound
      solve_floor = (interior_norm + roundoff)/lower_bound
      IF (.NOT. ALL(ieee_is_finite([coefficient_error, bloch_error, solve_floor]))) info = 2
   END SUBROUTINE upf_inverse_lattice_error_bounds

! **************************************************************************************************
!> \brief Count exact nonzero kernel blocks without removing any physical images.
!> \param matrices One matrix per kernel image.
!> \return Number of nonzero image blocks.
! **************************************************************************************************
   FUNCTION nonzero_matrices(matrices) RESULT(n)
      COMPLEX(dp), INTENT(IN)                            :: matrices(:, :, :)
      INTEGER                                            :: n

      INTEGER                                            :: image

      n = 0
      DO image = 1, SIZE(matrices, 3)
         IF (ANY(matrices(:, :, image) /= CMPLX(0.0_dp, 0.0_dp, dp))) n = n + 1
      END DO
   END FUNCTION nonzero_matrices

! **************************************************************************************************
!> \brief Compute the Frobenius norm without squaring large entries.
!> \param matrix One coefficient or residual block.
!> \return Frobenius norm.
! **************************************************************************************************
   FUNCTION matrix_norm(matrix) RESULT(norm)
      COMPLEX(dp), INTENT(IN)                            :: matrix(:, :)
      REAL(dp)                                           :: norm

      INTEGER                                            :: column
      REAL(dp), EXTERNAL                                 :: dznrm2

      norm = 0.0_dp
      DO column = 1, SIZE(matrix, 2)
         norm = HYPOT(norm, dznrm2(SIZE(matrix, 1), matrix(:, column), 1))
      END DO
   END FUNCTION matrix_norm

! **************************************************************************************************
!> \brief Bound the sequence and its Fourier sum using stable block norms.
!> \param SEQUENCE One matrix per physical image.
!> \param norm2 Euclidean norm of the block norms.
!> \param norm1 Sum of the block norms.
!> \param interior_norm Apply the same rounding margin to a partial sum of the block norms.
! **************************************************************************************************
   SUBROUTINE sequence_norms(SEQUENCE, norm2, norm1, interior_norm)
      COMPLEX(dp), INTENT(IN)                            :: sequence(:, :, :)
      REAL(dp), INTENT(OUT)                              :: norm2, norm1
      REAL(dp), INTENT(INOUT), OPTIONAL                  :: interior_norm

      INTEGER                                            :: image
      REAL(dp)                                           :: norm, roundoff

      norm2 = 0.0_dp
      norm1 = 0.0_dp
      DO image = 1, SIZE(SEQUENCE, 3)
         norm = matrix_norm(SEQUENCE(:, :, image))
         norm2 = HYPOT(norm2, norm)
         norm1 = norm1 + norm
      END DO
      ! Norm-reduction rounding scales the measured norm, rather than every residual operand.
      roundoff = 32.0_dp*EPSILON(0.0_dp)*(REAL(SIZE(SEQUENCE, 1), dp) + &
                                          REAL(SIZE(SEQUENCE, 2), dp) + REAL(MAX(1, SIZE(SEQUENCE, 3)), dp))
      CPASSERT(roundoff < 1.0_dp)
      norm2 = norm2/(1.0_dp - roundoff)
      norm1 = norm1/(1.0_dp - roundoff)
      IF (PRESENT(interior_norm)) interior_norm = interior_norm/(1.0_dp - roundoff)
   END SUBROUTINE sequence_norms

! **************************************************************************************************
!> \brief Columnwise left-preconditioned GMRES with double modified Gram-Schmidt.
!> \param lattice Physical images, convolution blocks and the home-cell factorization.
!> \param rhs One right-hand side per Gaussian column and image.
!> \param solution Retained coefficient blocks in the same order as rhs.
!> \param tolerance Relative tolerance on the unpreconditioned residual of each column.
!> \param info Zero on success, one at the iteration limit, two for Krylov breakdown.
!> \param adjoint Apply the conjugate transpose for the reverse calculation.
! **************************************************************************************************
   SUBROUTINE solve(lattice, rhs, solution, tolerance, info, adjoint)
      TYPE(upf_inverse_lattice_type), INTENT(IN)         :: lattice
      COMPLEX(dp), INTENT(IN)                            :: rhs(:, :, :)
      COMPLEX(dp), INTENT(OUT)                           :: solution(:, :, :)
      REAL(dp), INTENT(IN)                               :: tolerance
      INTEGER, INTENT(OUT)                               :: info
      LOGICAL, INTENT(IN)                                :: adjoint

      COMPLEX(dp)                                        :: product, rotated
      COMPLEX(dp), ALLOCATABLE                           :: b(:), g(:), h(:, :), r(:), s(:), &
                                                            v(:, :), x(:), y(:), z(:)
      INTEGER                                            :: column, i, iteration, j, limit, m, n, &
                                                            pass, used
      REAL(dp)                                           :: beta, bound, estimate_bound, norm_b, &
                                                            norm_z
      REAL(dp), ALLOCATABLE                              :: c(:)
      REAL(dp), EXTERNAL                                 :: dznrm2
      INTERFACE
         SUBROUTINE zlartg(f, g, cs, sn, r)
            IMPORT :: dp
            COMPLEX(dp), INTENT(IN) :: f, g
            REAL(dp), INTENT(OUT) :: cs
            COMPLEX(dp), INTENT(OUT) :: sn, r
         END SUBROUTINE zlartg
      END INTERFACE

      CPASSERT(lattice%diagonal%ready)
      CPASSERT(tolerance > 0.0_dp .AND. tolerance < 1.0_dp)
      CPASSERT(SIZE(rhs, 1) == lattice%diagonal%nproj)
      CPASSERT(SIZE(rhs, 3) == SIZE(lattice%images, 2))
      CPASSERT(ALL(SHAPE(solution) == SHAPE(rhs)))
      info = 0
      solution = CMPLX(0.0_dp, 0.0_dp, dp)
      CPASSERT(SIZE(rhs, 1, KIND=int_8)*SIZE(rhs, 3) <= HUGE(0))
      n = SIZE(rhs, 1)*SIZE(rhs, 3)
      IF (n == 0 .OR. SIZE(rhs, 2) == 0) RETURN
      limit = 500
      m = MIN(30, n, limit)
      ALLOCATE (b(n), r(n), x(n), z(n), v(n, m + 1), h(m + 1, m), c(m), s(m), g(m + 1), y(m))
      DO column = 1, SIZE(rhs, 2)
         b(:) = RESHAPE(rhs(:, column, :), [n])
         norm_b = dznrm2(n, b, 1)
         IF (norm_b == 0.0_dp) CYCLE
         bound = tolerance*norm_b
         z(:) = b
         CALL precondition(lattice, z, adjoint)
         estimate_bound = tolerance*dznrm2(n, z, 1)
         x = CMPLX(0.0_dp, 0.0_dp, dp)
         iteration = 0
         DO
            CALL apply(lattice, x, r, adjoint)
            r(:) = b - r
            IF (dznrm2(n, r, 1) <= bound) EXIT
            IF (iteration >= limit) THEN
               info = 1
               EXIT
            END IF
            CALL precondition(lattice, r, adjoint)
            beta = dznrm2(n, r, 1)
            CPASSERT(beta > 0.0_dp)
            v(:, 1) = r/beta
            h = CMPLX(0.0_dp, 0.0_dp, dp)
            g = CMPLX(0.0_dp, 0.0_dp, dp)
            g(1) = CMPLX(beta, 0.0_dp, dp)
            used = 0
            DO j = 1, MIN(m, limit - iteration)
               iteration = iteration + 1
               CALL apply(lattice, v(:, j), z, adjoint)
               CALL precondition(lattice, z, adjoint)
               DO pass = 1, 2
                  DO i = 1, j
                     product = DOT_PRODUCT(v(:, i), z)
                     h(i, j) = h(i, j) + product
                     z(:) = z - product*v(:, i)
                  END DO
               END DO
               norm_z = dznrm2(n, z, 1)
               h(j + 1, j) = CMPLX(norm_z, 0.0_dp, dp)
               IF (norm_z > 0.0_dp) v(:, j + 1) = z/norm_z
               DO i = 1, j - 1
                  rotated = c(i)*h(i, j) + s(i)*h(i + 1, j)
                  h(i + 1, j) = -CONJG(s(i))*h(i, j) + c(i)*h(i + 1, j)
                  h(i, j) = rotated
               END DO
               CALL zlartg(h(j, j), h(j + 1, j), c(j), s(j), rotated)
               h(j, j) = rotated
               h(j + 1, j) = CMPLX(0.0_dp, 0.0_dp, dp)
               g(j + 1) = -CONJG(s(j))*g(j)
               g(j) = c(j)*g(j)
               IF (ABS(h(j, j)) == 0.0_dp) THEN
                  info = 2
                  EXIT
               END IF
               used = j
               IF (ABS(g(j + 1)) <= estimate_bound .OR. norm_z == 0.0_dp) EXIT
            END DO
            y(:used) = g(:used)
            DO i = used, 1, -1
               y(i) = (y(i) - SUM(h(i, i + 1:used)*y(i + 1:used)))/h(i, i)
            END DO
            x(:) = x + MATMUL(v(:, :used), y(:used))
            IF (info /= 0) EXIT
         END DO
         solution(:, column, :) = RESHAPE(x, [SIZE(rhs, 1), SIZE(rhs, 3)])
         IF (info /= 0) RETURN
      END DO
   END SUBROUTINE solve

! **************************************************************************************************
!> \brief Apply K or its exact conjugate transpose without wrapping physical indices.
!> \param lattice Physical images, convolution blocks and the home-cell factorization.
!> \param vector One column with the projector index varying fastest.
!> \param RESULT Action of the convolution on the input column.
!> \param adjoint Apply the conjugate transpose for the reverse calculation.
! **************************************************************************************************
   SUBROUTINE apply(lattice, vector, RESULT, adjoint)
      TYPE(upf_inverse_lattice_type), INTENT(IN)         :: lattice
      COMPLEX(dp), INTENT(IN)                            :: vector(:)
      COMPLEX(dp), INTENT(OUT)                           :: result(:)
      LOGICAL, INTENT(IN)                                :: adjoint

      COMPLEX(dp), ALLOCATABLE                           :: coupled(:, :), gathered(:, :)
      INTEGER                                            :: batch_size, column, first, i, j, last, &
                                                            n, np, nr, q, source_first, source_last

      EXTERNAL zgemm

      np = lattice%diagonal%nproj
      RESULT = vector
      IF (np == 0) RETURN
      nr = SIZE(lattice%images, 2)
      batch_size = MIN(128, nr)
      ALLOCATE (coupled(np, batch_size), gathered(np, batch_size))
      DO i = 1, nr, batch_size
         n = MIN(batch_size, nr - i + 1)
         DO column = 1, n
            first = (i + column - 2)*np + 1
            last = (i + column - 1)*np
            IF (adjoint) THEN
               gathered(:, column) = vector(first:last)
            ELSE
               coupled(:, column) = vector(first:last)
            END IF
         END DO
         DO q = 1, SIZE(lattice%kernel_images, 2)
            IF (ALL(lattice%source_index(q, i:i + n - 1) == 0)) CYCLE
            IF (adjoint) THEN
               CALL zgemm('C', 'N', np, n, np, CMPLX(1.0_dp, 0.0_dp, dp), lattice%coupling(:, :, q), np, &
                          gathered, np, CMPLX(0.0_dp, 0.0_dp, dp), coupled, np)
               DO column = 1, n
                  j = lattice%source_index(q, i + column - 1)
                  IF (j == 0) CYCLE
                  source_first = (j - 1)*np + 1
                  source_last = j*np
                  RESULT(source_first:source_last) = RESULT(source_first:source_last) + coupled(:, column)
               END DO
            ELSE
               gathered(:, :n) = CMPLX(0.0_dp, 0.0_dp, dp)
               DO column = 1, n
                  j = lattice%source_index(q, i + column - 1)
                  IF (j == 0) CYCLE
                  source_first = (j - 1)*np + 1
                  source_last = j*np
                  gathered(:, column) = vector(source_first:source_last)
               END DO
               CALL zgemm('N', 'N', np, n, np, CMPLX(1.0_dp, 0.0_dp, dp), lattice%coupling(:, :, q), np, &
                          gathered, np, CMPLX(1.0_dp, 0.0_dp, dp), coupled, np)
            END IF
         END DO
         IF (.NOT. adjoint) THEN
            DO column = 1, n
               first = (i + column - 2)*np + 1
               last = (i + column - 1)*np
               RESULT(first:last) = coupled(:, column)
            END DO
         END IF
      END DO
   END SUBROUTINE apply

! **************************************************************************************************
!> \brief Reuse the one-cell original LU for every image, including the adjoint preconditioner.
!> \param lattice Physical images, convolution blocks and the home-cell factorization.
!> \param vector One column with the projector index varying fastest.
!> \param adjoint Apply the conjugate transpose for the reverse calculation.
! **************************************************************************************************
   SUBROUTINE precondition(lattice, vector, adjoint)
      TYPE(upf_inverse_lattice_type), INTENT(IN)         :: lattice
      COMPLEX(dp), INTENT(INOUT)                         :: vector(:)
      LOGICAL, INTENT(IN)                                :: adjoint

      CHARACTER                                          :: transpose
      INTEGER                                            :: info, np

      EXTERNAL zgetrs

      np = lattice%diagonal%nproj
      transpose = 'N'
      IF (adjoint) transpose = 'C'
      CALL zgetrs(transpose, np, SIZE(lattice%images, 2), lattice%diagonal%lu, np, &
                  lattice%diagonal%pivots, vector, np, info)
      CPASSERT(info == 0)
   END SUBROUTINE precondition

! **************************************************************************************************
!> \brief Address a physical translation without periodic wraparound.
!> \param image Integer lattice translation.
!> \param lower First retained translation.
!> \param upper Last retained translation.
!> \return Index with x varying fastest, or zero outside the domain.
! **************************************************************************************************
   PURE INTEGER FUNCTION box_index(image, lower, upper) RESULT(index)
      INTEGER, INTENT(IN)                                :: image(3), lower(3), upper(3)

      INTEGER                                            :: offset(3), width(3)

      index = 0
      IF (ANY(image < lower) .OR. ANY(image > upper)) RETURN
      offset = image - lower
      width = upper - lower + 1
      index = 1 + offset(1) + width(1)*(offset(2) + width(2)*offset(3))
   END FUNCTION box_index
END MODULE upf_inverse_lattice
