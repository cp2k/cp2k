!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Shared numerical operations for computing the RI-RS matrix Z_lP.
!> \par History
!>      09.2026 created Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_fitting
   USE OMP_LIB,                         ONLY: omp_get_num_threads
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_put_block,&
                                              dbcsr_type
   USE cp_fm_cholesky,                  ONLY: cp_fm_cholesky_decompose,&
                                              cp_fm_cholesky_solve
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_get,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_release,&
                                              cp_fm_set_submatrix,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE message_passing,                 ONLY: mp_para_env_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_fitting'
   REAL(KIND=dp), PARAMETER, PRIVATE :: jacobi_floor = 1.0E-16_dp

   PUBLIC :: evaluate_ri_rs_fit, &
             solve_ri_rs_fit, &
             store_Z_lP_columns

CONTAINS

! **************************************************************************************************
!> \brief Computes the regularized RI-RS fit from an AO collocation matrix and a replicated RHS.
!>
!>          D_ll' = [Σ_μ ϕ_μ(r_l) ϕ_μ(r_l')]²,
!>          d_l = 1/sqrt(max(D_ll, jacobi_floor)),
!>          D'_ll' = d_l D_ll' d_l' + λ δ_ll',
!>          Σ_l' D'_ll' Z'_l'P = d_l d_lP,
!>          Z_lP = d_l Z'_lP.
!>
!>        The RI-RS least-squares construction and balancing are described by Duchemin and
!>        Blase, arXiv:1902.00066, Sec. II.3. Here jacobi_floor bounds D_ll from below in
!>        both the LAPACK and ScaLAPACK paths. The regularization λ is added after Jacobi
!>        scaling; in the unscaled system its diagonal contribution is λ/d_l².
!> \param phi_local AO values on the fitting grid, replicated within the solve subgroup
!> \param d_lp replicated RHS d_lP on entry and fitted coefficients Z_lP on return
!> \param tikhonov regularization parameter λ in the Jacobi-scaled space
!> \param para_env_sub optional subgroup communicator for the distributed solve
!> \param blacs_env_sub optional BLACS context, supplied together with para_env_sub
! **************************************************************************************************
   SUBROUTINE solve_ri_rs_fit(phi_local, d_lp, tikhonov, para_env_sub, blacs_env_sub)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi_local
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: d_lp
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      TYPE(mp_para_env_type), OPTIONAL, POINTER          :: para_env_sub
      TYPE(cp_blacs_env_type), OPTIONAL, POINTER         :: blacs_env_sub

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'solve_ri_rs_fit'

      INTEGER                                            :: handle, handle2, i, info, n_grid, n_rhs
      REAL(KIND=dp), ALLOCATABLE                         :: gram(:, :), jacobi_scale(:)

      CALL timeset(routineN, handle)

      n_grid = SIZE(phi_local, 1)
      n_rhs = SIZE(d_lp, 2)
      CPASSERT(SIZE(d_lp, 1) == n_grid)
      CPASSERT(PRESENT(para_env_sub) .EQV. PRESENT(blacs_env_sub))
      IF (PRESENT(para_env_sub)) THEN
         ! Only the row norms are replicated; the distributed solve builds D_ll' itself.
         ALLOCATE (jacobi_scale(n_grid))
         !$OMP PARALLEL DO DEFAULT(NONE) &
         !$OMP SHARED(n_grid, phi_local, jacobi_scale) &
         !$OMP PRIVATE(i) SCHEDULE(STATIC)
         DO i = 1, n_grid
            jacobi_scale(i) = 1.0_dp/MAX(DOT_PRODUCT(phi_local(i, :), phi_local(i, :)), SQRT(jacobi_floor))
         END DO
         !$OMP END PARALLEL DO
      ELSE
         CALL factor_ri_rs_fit(phi_local, tikhonov, gram, jacobi_scale, info)
         IF (info /= 0) CPABORT('RI-RS Cholesky factorization failed')
      END IF

      ! Pre-scale the right-hand side: d_lP <- d_l d_lP.
      CALL scale_rows_by_diag(d_lp, jacobi_scale)
      IF (PRESENT(para_env_sub)) THEN
         CALL solve_D_lp_distributed(phi_local, jacobi_scale, d_lp, tikhonov, &
                                     para_env_sub, blacs_env_sub)
      ELSE
         ! Solve Σ_l' D'_ll' Z'_l'P = d_l d_lP, overwriting d_lp with Z'_lP.
         CALL timeset(routineN//'_dpotrs', handle2)
         CALL dpotrs('L', n_grid, n_rhs, gram, n_grid, d_lp, n_grid, info)
         CALL timestop(handle2)
         IF (info /= 0) CPABORT('RI-RS Cholesky solve failed')
      END IF
      ! Undo the conditioning on the solution: Z_lP = d_l Z'_lP.
      CALL scale_rows_by_diag(d_lp, jacobi_scale)

      CALL timestop(handle)

   END SUBROUTINE solve_ri_rs_fit

! **************************************************************************************************
!> \brief Build and factor K = d D d + λ I, with D_ll' = [Σ_μ ϕ_μ(r_l) ϕ_μ(r_l')]² and scaling d_l.
!>        The lower triangle is used throughout; the factor is retained for subsequent solves.
!>        See solve_ri_rs_fit for the RI-RS balancing convention and reference.
!> \param phi AO values ϕ_μ(r_l) indexed (grid point, AO)
!> \param tikhonov regularization in the Jacobi-scaled space
!> \param factor lower Cholesky factor of K on successful return
!> \param jacobi_scale pair-feature scales d_l
!> \param info LAPACK factorization status; the caller chooses how to handle failure
! **************************************************************************************************
   SUBROUTINE factor_ri_rs_fit(phi, tikhonov, factor, jacobi_scale, info)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: factor(:, :), jacobi_scale(:)
      INTEGER, INTENT(OUT)                               :: info

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'factor_ri_rs_fit'

      INTEGER                                            :: handle, handle2, i, j, n_grid

      CALL timeset(routineN, handle)
      n_grid = SIZE(phi, 1)
      ALLOCATE (factor(n_grid, n_grid), jacobi_scale(n_grid))
      ! First form S_ll' = Σ_μ ϕ_μ(r_l) ϕ_μ(r_l'); D_ll' = S_ll'².
      CALL timeset(routineN//'_dsyrk', handle2)
      CALL dsyrk('L', 'N', n_grid, SIZE(phi, 2), 1.0_dp, phi, n_grid, 0.0_dp, factor, n_grid)
      CALL timestop(handle2)
      DO i = 1, n_grid
         jacobi_scale(i) = 1.0_dp/MAX(factor(i, i), SQRT(jacobi_floor))
      END DO
      ! Add λ after Jacobi scaling; LAPACK needs only the lower triangle.
      !$OMP PARALLEL DO DEFAULT(NONE) &
      !$OMP SHARED(n_grid, factor, jacobi_scale, tikhonov) &
      !$OMP PRIVATE(j, i) SCHEDULE(DYNAMIC)
      DO j = 1, n_grid
         DO i = j, n_grid
            factor(i, j) = factor(i, j)**2*jacobi_scale(i)*jacobi_scale(j)
         END DO
         factor(j, j) = factor(j, j) + tikhonov
      END DO
      !$OMP END PARALLEL DO
      CALL timeset(routineN//'_dpotrf', handle2)
      CALL dpotrf('L', n_grid, factor, n_grid, info)
      CALL timestop(handle2)
      CALL timestop(handle)
   END SUBROUTINE factor_ri_rs_fit

! **************************************************************************************************
!> \brief Evaluate the normalized cluster residual and its exact derivative in AO space.
!>
!>        V_lμ = sqrt(d_l) ϕ_μ(r_l), S = V V^T, K = S∘S + λI, and K Z' = b, with
!>        b_lP = V_l^T B_P V_l with the symmetric AO matrices B_P.
!>        The objective is ||B - A Z'||²/||B||², A_:l = svec(V_l V_l^T), without a penalty term.
!>        For λ>0 the derivative includes the response of the regularized coefficients.
!>        Each rank of atom_env holds a contiguous range of RI columns. K does not depend on P
!>        and is factored on every rank. The fit and its derivative contract packed AO pairs
!>        with all local RI columns. Only the scalar error needs a subgroup sum here.
!>        The balancing convention and RI-RS reference are given in solve_ri_rs_fit.
!> \param phi unscaled AO values ϕ_μ(r_l) indexed (grid point, AO)
!> \param int_3c upper-triangle three-center integrals indexed (local RI column, AO pair)
!> \param integral_norm2 ||B||² over all RI columns of the cluster
!> \param tikhonov regularization in the Jacobi-scaled space
!> \param atom_env MPI group sharing the RI columns of the cluster
!> \param normalized_error normalized squared residual
!> \param fit_successful false if the target is empty or the regularized fit cannot be solved
!> \param ao_gradient rank-local contribution to the derivative with respect to the unscaled AO values
!> \param max_abs_error optional largest absolute unweighted integral error
! **************************************************************************************************
   SUBROUTINE evaluate_ri_rs_fit(phi, int_3c, integral_norm2, tikhonov, atom_env, &
                                 normalized_error, fit_successful, ao_gradient, max_abs_error)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         INTENT(IN)                                      :: int_3c
      REAL(KIND=dp), INTENT(IN)                          :: integral_norm2, tikhonov
      TYPE(mp_para_env_type), POINTER                    :: atom_env
      REAL(KIND=dp), INTENT(OUT)                         :: normalized_error
      LOGICAL, INTENT(OUT)                               :: fit_successful
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT), &
         OPTIONAL                                        :: ao_gradient
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: max_abs_error

      CHARACTER(LEN=*), PARAMETER :: routineN = 'evaluate_ri_rs_fit'
      INTEGER, PARAMETER                                 :: ri_panel_size = 32

      INTEGER                                            :: first, handle, handle2, i, imu, info, &
                                                            inu, ip, j, last, n_ao, n_grid, &
                                                            n_pair, n_ri
      INTEGER, ALLOCATABLE                               :: mu(:), nu(:)
      REAL(KIND=dp)                                      :: error_scale, projection, residual_max, &
                                                            residual_norm2, roundoff_estimate, &
                                                            row_norm2, value, weight
      REAL(KIND=dp), ALLOCATABLE                         :: coefficient_work(:, :), &
                                                            column_terms(:, :), factor(:, :), &
                                                            jacobi_scale(:), v(:, :), z_prime(:, :)
      REAL(KIND=dp), DIMENSION(2)                        :: fit_terms

      CALL timeset(routineN, handle)
      n_grid = SIZE(phi, 1)
      n_ao = SIZE(phi, 2)
      n_pair = SIZE(int_3c, 2)
      n_ri = SIZE(int_3c, 1)
      CPASSERT(n_pair == INT(n_ao, int_8)*(n_ao + 1_int_8)/2)
      IF (PRESENT(ao_gradient)) THEN
         CPASSERT(ALL(SHAPE(ao_gradient) == SHAPE(phi)))
         ao_gradient = 0.0_dp
      END IF
      CPASSERT(tikhonov >= 0.0_dp)
      normalized_error = HUGE(normalized_error)
      IF (PRESENT(max_abs_error)) max_abs_error = HUGE(max_abs_error)
      fit_successful = .FALSE.
      IF (n_grid < 1 .OR. integral_norm2 <= TINY(1.0_dp)) THEN
         CALL timestop(handle)
         RETURN
      END IF

      ! Every rank factors the same K, so all ranks of atom_env return together on failure.
      CALL factor_ri_rs_fit(phi, tikhonov, factor, jacobi_scale, info)
      IF (info /= 0) THEN
         CALL timestop(handle)
         RETURN
      END IF
      ALLOCATE (v(n_grid, n_ao), &
                coefficient_work(n_grid, n_ri), z_prime(n_grid, n_ri))
      !$OMP PARALLEL DO DEFAULT(NONE) &
      !$OMP SHARED(n_ao, v, jacobi_scale, phi) PRIVATE(imu) SCHEDULE(STATIC)
      DO imu = 1, n_ao
         v(:, imu) = SQRT(jacobi_scale)*phi(:, imu)
      END DO
      !$OMP END PARALLEL DO
      ! Keep the fitted coefficients and their response for the grid-space gradient.
      fit_terms(:) = 0.0_dp
      CALL timeset(routineN//'_ri_panels', handle2)
      ALLOCATE (mu(n_pair), nu(n_pair), column_terms(2, n_ri))
      j = 0
      DO inu = 1, n_ao
         DO imu = 1, inu
            j = j + 1
            mu(j) = imu
            nu(j) = inu
         END DO
      END DO
      CALL contract_ao_pairs(v, int_3c, mu, nu, n_ri, coefficient_work)
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(n_grid, n_ri, z_prime, coefficient_work, column_terms, factor, tikhonov, ao_gradient) &
      !$OMP PRIVATE(first, last, ip, info)
      DO first = 1, n_ri, ri_panel_size
         last = MIN(first + ri_panel_size - 1, n_ri)
         z_prime(:, first:last) = coefficient_work(:, first:last)
         CALL dpotrs('L', n_grid, last - first + 1, factor, n_grid, &
                     z_prime(:, first:last), n_grid, info)
         IF (info /= 0) CPABORT("RI-RS grid fit Cholesky solve failed")
         DO ip = first, last
            column_terms(1, ip) = DOT_PRODUCT(z_prime(:, ip), coefficient_work(:, ip))
            column_terms(2, ip) = DOT_PRODUCT(z_prime(:, ip), z_prime(:, ip))
         END DO
         IF (.NOT. PRESENT(ao_gradient)) CYCLE
         ! Reuse the RHS for Y = K^-1 Z' and then C = Z' + λY; λ=0 needs no response solve.
         coefficient_work(:, first:last) = z_prime(:, first:last)
         IF (tikhonov > 0.0_dp) THEN
            CALL dpotrs('L', n_grid, last - first + 1, factor, n_grid, &
                        coefficient_work(:, first:last), n_grid, info)
            IF (info /= 0) CPABORT("RI-RS grid fit response solve failed")
            coefficient_work(:, first:last) = z_prime(:, first:last) + &
                                              tikhonov*coefficient_work(:, first:last)
         END IF
      END DO
      !$OMP END PARALLEL DO
      ! Sum the objective in RI column order, independently of the panel and team sizes.
      DO ip = 1, n_ri
         fit_terms = fit_terms + column_terms(:, ip)
      END DO
      DEALLOCATE (column_terms)
      CALL timestop(handle2)
      CALL atom_env%sum(fit_terms)
      ! K Z' = b implies ||B-AZ'||² = ||B||² - tr(Z'^T b) - λ ||Z'||².
      value = fit_terms(1)
      weight = tikhonov*fit_terms(2)
      residual_norm2 = integral_norm2 - value - weight
      error_scale = integral_norm2 + ABS(value) + weight
      ! Large coefficients can also amplify the factorization's backward error. The matrix
      ! d D d has diagonal <= 1, hence ||K||_2 <= n_grid + λ; use a conservative roundoff estimate.
      roundoff_estimate = 8.0_dp*EPSILON(1.0_dp)*REAL(n_grid, dp)* &
                          (REAL(n_grid, dp) + tikhonov)*fit_terms(2)
      ! Near an exact fit, use bounded AO-pair tiles to avoid cancellation. This path also
      ! supplies the final maximum-error diagnostic, without storing a pair-by-RI residual.
      IF (PRESENT(max_abs_error) .OR. &
          residual_norm2 <= MAX(SQRT(EPSILON(1.0_dp))*error_scale, roundoff_estimate)) THEN
         CALL timeset(routineN//'_residual', handle2)
         CALL explicit_residual(v, int_3c, z_prime, mu, nu, residual_norm2, residual_max)
         CALL atom_env%sum(residual_norm2)
         IF (PRESENT(max_abs_error)) THEN
            max_abs_error = residual_max
            CALL atom_env%max(max_abs_error)
         END IF
         CALL timestop(handle2)
      END IF
      normalized_error = residual_norm2/integral_norm2

      fit_successful = .TRUE.
      IF (.NOT. PRESENT(ao_gradient) .OR. n_ri == 0) THEN
         CALL timestop(handle)
         RETURN
      END IF
      CALL timeset(routineN//'_gradient', handle2)
      CALL contract_ao_pairs(v, int_3c, mu, nu, n_ri, coefficient_work, ao_gradient)
      ! Reuse the Cholesky buffer for Z' T^T, where T = C - Z'/2.
      CALL add_grid_gradient(n_grid, n_ao, n_ri, v, z_prime, coefficient_work, factor, ao_gradient)
      ! V_lμ = sqrt(d_l) ϕ_μ(r_l). Differentiate the normalization only above the floor;
      ! on the clamped branch d_l is constant, including at the branch boundary.
      !$OMP PARALLEL DO DEFAULT(NONE) &
      !$OMP SHARED(n_grid, integral_norm2, phi, ao_gradient, jacobi_scale) &
      !$OMP PRIVATE(i, row_norm2, projection) SCHEDULE(STATIC)
      DO i = 1, n_grid
         ao_gradient(i, :) = (4.0_dp/integral_norm2)*ao_gradient(i, :)
         row_norm2 = DOT_PRODUCT(phi(i, :), phi(i, :))
         IF (row_norm2 > SQRT(jacobi_floor)) THEN
            projection = DOT_PRODUCT(phi(i, :), ao_gradient(i, :))/row_norm2
            ao_gradient(i, :) = ao_gradient(i, :) - projection*phi(i, :)
         END IF
         ao_gradient(i, :) = SQRT(jacobi_scale(i))*ao_gradient(i, :)
      END DO
      !$OMP END PARALLEL DO
      CALL timestop(handle2)
      CALL timestop(handle)
   END SUBROUTINE evaluate_ri_rs_fit

! **************************************************************************************************
!> \brief Form b_lP = V_l^T B_P V_l, or accumulate -Σ_P C_lP (V B_P)_l for its derivative.
!>        Each worker owns grid rows and streams tiles of packed AO pairs through GEMM.
!> \param v scaled AO values
!> \param int_3c upper triangle of the target integrals
!> \param mu first AO of each pair
!> \param nu second AO of each pair
!> \param n_ri local RI column count
!> \param coefficients fitted RHS on output, or response coefficients C on input for the gradient
!> \param gradient optional rank-local AO derivative accumulator
! **************************************************************************************************
   SUBROUTINE contract_ao_pairs(v, int_3c, mu, nu, n_ri, coefficients, gradient)
      REAL(KIND=dp), INTENT(IN)                          :: v(:, :)
      INTEGER, INTENT(IN)                                :: mu(:), nu(:), n_ri
      REAL(KIND=dp), INTENT(IN)                          :: int_3c(n_ri, *)
      REAL(KIND=dp), INTENT(INOUT)                       :: coefficients(SIZE(v, 1), n_ri)
      REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: gradient(:, :)

      INTEGER, PARAMETER                                 :: pair_block = 256

      INTEGER                                            :: a, b, first, grid_block, l, last, &
                                                            last_row, n_grid, npairs, nrows, p, q
      REAL(KIND=dp)                                      :: weight
      REAL(KIND=dp), ALLOCATABLE                         :: tile(:, :)

      n_grid = SIZE(v, 1)
      IF (n_ri == 0) RETURN
      !$OMP PARALLEL DEFAULT(NONE) IF(n_grid > 32) SHARED(v, int_3c, coefficients, gradient, mu, nu, n_grid, n_ri) &
      !$OMP PRIVATE(tile, l, last_row, grid_block, nrows, first, last, npairs, p, q, A, b, weight)
      grid_block = (n_grid - 1)/omp_get_num_threads() + 1
      ALLOCATE (tile(grid_block, MIN(pair_block, SIZE(mu))))
      !$OMP DO SCHEDULE(STATIC)
      DO l = 1, n_grid, grid_block
         last_row = MIN(l + grid_block - 1, n_grid)
         nrows = last_row - l + 1
         DO first = 1, SIZE(mu), pair_block
            last = MIN(first + pair_block - 1, SIZE(mu))
            npairs = last - first + 1
            IF (PRESENT(gradient)) THEN
               ! W_l,(μν) = Σ_P C_lP B_(μν),P. No scatter between workers.
               CALL dgemm('N', 'N', nrows, npairs, n_ri, 1.0_dp, coefficients(l, 1), n_grid, &
                          int_3c(1, first), n_ri, 0.0_dp, tile, SIZE(tile, 1))
               DO p = first, last
                  q = p - first + 1
                  a = mu(p)
                  b = nu(p)
                  gradient(l:last_row, a) = gradient(l:last_row, a) - tile(:nrows, q)*v(l:last_row, b)
                  IF (a /= b) gradient(l:last_row, b) = gradient(l:last_row, b) - tile(:nrows, q)*v(l:last_row, a)
               END DO
            ELSE
               DO p = first, last
                  weight = MERGE(1.0_dp, 2.0_dp, mu(p) == nu(p))
                  tile(:nrows, p - first + 1) = weight*v(l:last_row, mu(p))*v(l:last_row, nu(p))
               END DO
               CALL dgemm('N', 'T', nrows, n_ri, npairs, 1.0_dp, tile, SIZE(tile, 1), &
                          int_3c(1, first), n_ri, MERGE(0.0_dp, 1.0_dp, first == 1), coefficients(l, 1), n_grid)
            END IF
         END DO
      END DO
      !$OMP END DO NOWAIT
      DEALLOCATE (tile)
      !$OMP END PARALLEL
   END SUBROUTINE contract_ao_pairs

! **************************************************************************************************
!> \brief Add [(Z'T^T + TZ'^T) ∘ (VV^T)] V to this rank's AO gradient using grid-column tiles.
!> \param n_grid number of grid rows
!> \param n_ao number of AO columns
!> \param n_ri number of rank-local RI columns
!> \param v scaled AO values
!> \param z fitted coefficients
!> \param c response coefficients C on entry, T = C - Z'/2 on return
!> \param cross former Cholesky buffer, reused for Z'T^T
!> \param gradient rank-local AO gradient accumulator
! **************************************************************************************************
   SUBROUTINE add_grid_gradient(n_grid, n_ao, n_ri, v, z, c, cross, gradient)
      INTEGER, INTENT(IN)                                :: n_grid, n_ao, n_ri
      REAL(KIND=dp), INTENT(IN)                          :: v(n_grid, n_ao), z(n_grid, n_ri)
      REAL(KIND=dp), INTENT(INOUT)                       :: c(n_grid, n_ri), cross(n_grid, n_grid), &
                                                            gradient(n_grid, n_ao)

      INTEGER, PARAMETER                                 :: grid_block = 64

      INTEGER                                            :: first, i, j, width
      REAL(KIND=dp), ALLOCATABLE                         :: overlap(:, :)

      !$OMP PARALLEL DEFAULT(NONE) IF(n_grid > grid_block) SHARED(n_grid, n_ao, n_ri, v, z, c, cross, gradient) &
      !$OMP PRIVATE(first, width, overlap, j, i)
      !$OMP DO SCHEDULE(STATIC)
      DO first = 1, n_grid, grid_block
         width = MIN(grid_block, n_grid - first + 1)
         c(first:first + width - 1, :) = c(first:first + width - 1, :) - 0.5_dp*z(first:first + width - 1, :)
         CALL dgemm('N', 'T', n_grid, width, n_ri, 1.0_dp, z, n_grid, c(first, 1), n_grid, &
                    0.0_dp, cross(1, first), n_grid)
      END DO
      !$OMP END DO
      ALLOCATE (overlap(n_grid, MIN(n_grid, grid_block)))
      !$OMP DO SCHEDULE(STATIC)
      DO first = 1, n_grid, grid_block
         width = MIN(grid_block, n_grid - first + 1)
         CALL dgemm('N', 'T', n_grid, width, n_ao, 1.0_dp, v, n_grid, v(first, 1), n_grid, &
                    0.0_dp, overlap, n_grid)
         DO j = 1, width
            DO i = 1, n_grid
               overlap(i, j) = overlap(i, j)*(cross(i, first + j - 1) + cross(first + j - 1, i))
            END DO
         END DO
         CALL dgemm('T', 'N', width, n_ao, n_grid, 1.0_dp, overlap, n_grid, v, n_grid, &
                    1.0_dp, gradient(first, 1), n_grid)
      END DO
      !$OMP END DO NOWAIT
      DEALLOCATE (overlap)
      !$OMP END PARALLEL
   END SUBROUTINE add_grid_gradient

! **************************************************************************************************
!> \brief Reconstruct integral residuals in upper-triangle tiles for the near-exact and diagnostic paths.
!> \param v scaled AO values
!> \param int_3c upper triangle of target integrals
!> \param z fitted coefficients
!> \param mu first AO of each pair
!> \param nu second AO of each pair
!> \param norm2 rank-local squared Frobenius norm
!> \param maximum rank-local maximum absolute residual
! **************************************************************************************************
   SUBROUTINE explicit_residual(v, int_3c, z, mu, nu, norm2, maximum)
      REAL(KIND=dp), INTENT(IN)                          :: v(:, :), int_3c(:, :), z(:, :)
      INTEGER, INTENT(IN)                                :: mu(:), nu(:)
      REAL(KIND=dp), INTENT(OUT)                         :: norm2, maximum

      INTEGER, PARAMETER                                 :: pair_block = 64

      INTEGER                                            :: first, last, n_grid, n_ri, p
      REAL(KIND=dp)                                      :: block_norm, weight
      REAL(KIND=dp), ALLOCATABLE                         :: fitted(:, :), partial_norm2(:), &
                                                            products(:, :)

      n_grid = SIZE(v, 1)
      n_ri = SIZE(z, 2)
      norm2 = 0.0_dp
      maximum = 0.0_dp
      IF (n_ri == 0) RETURN
      ALLOCATE (partial_norm2((SIZE(mu) - 1)/pair_block + 1))
      !$OMP PARALLEL DEFAULT(NONE) IF(SIZE(mu) > pair_block) SHARED(v, int_3c, z, mu, nu, n_grid, n_ri, partial_norm2) &
      !$OMP PRIVATE(first, last, products, fitted, p, weight, block_norm) REDUCTION(MAX:maximum)
      ALLOCATE (products(n_grid, MIN(pair_block, SIZE(mu))), fitted(n_ri, MIN(pair_block, SIZE(mu))))
      !$OMP DO SCHEDULE(STATIC)
      DO first = 1, SIZE(mu), pair_block
         last = MIN(first + pair_block - 1, SIZE(mu))
         DO p = first, last
            products(:, p - first + 1) = v(:, mu(p))*v(:, nu(p))
         END DO
         CALL dgemm('T', 'N', n_ri, last - first + 1, n_grid, 1.0_dp, z, n_grid, products, n_grid, &
                    0.0_dp, fitted, n_ri)
         block_norm = 0.0_dp
         DO p = first, last
            fitted(:, p - first + 1) = int_3c(:, p) - fitted(:, p - first + 1)
            weight = MERGE(1.0_dp, 2.0_dp, mu(p) == nu(p))
            block_norm = block_norm + weight*SUM(fitted(:, p - first + 1)**2)
            maximum = MAX(maximum, MAXVAL(ABS(fitted(:, p - first + 1))))
         END DO
         partial_norm2(1 + (first - 1)/pair_block) = block_norm
      END DO
      !$OMP END DO NOWAIT
      DEALLOCATE (products, fitted)
      !$OMP END PARALLEL
      norm2 = SUM(partial_norm2)
   END SUBROUTINE explicit_residual

! **************************************************************************************************
!> \brief Multiplies every matrix row by the corresponding diagonal entry:
!>        A(l, :) <- d_l A(l, :).
!> \param matrix ...
!> \param diagonal ...
! **************************************************************************************************
   SUBROUTINE scale_rows_by_diag(matrix, diagonal)

      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: matrix
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: diagonal

      CHARACTER(LEN=*), PARAMETER :: routineN = 'scale_rows_by_diag'

      INTEGER                                            :: handle, i, j

      CALL timeset(routineN, handle)
      CPASSERT(SIZE(diagonal) == SIZE(matrix, 1))

      !$OMP PARALLEL DO DEFAULT(NONE) &
      !$OMP SHARED(matrix, diagonal) &
      !$OMP PRIVATE(j, i) &
      !$OMP SCHEDULE(STATIC)
      DO j = 1, SIZE(matrix, 2)
         DO i = 1, SIZE(matrix, 1)
            matrix(i, j) = matrix(i, j)*diagonal(i)
         END DO
      END DO
      !$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE scale_rows_by_diag

! **************************************************************************************************
!> \brief Stores dense Z_lP columns in the distributed block-sparse matrix.
!> \param mat_Z_lP ...
!> \param Z_local ...
!> \param local_grid_idx ...
!> \param n_local_grid ...
!> \param n_loc_ri ...
!> \param atom_P ...
!> \param r_blk_sizes ...
!> \param row_offset ...
!> \param eps_filter ...
! **************************************************************************************************
   SUBROUTINE store_Z_lP_columns(mat_Z_lP, Z_local, local_grid_idx, n_local_grid, n_loc_ri, &
                                 atom_P, r_blk_sizes, row_offset, eps_filter)

      TYPE(dbcsr_type), INTENT(INOUT)                    :: mat_Z_lP
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: Z_local
      INTEGER, DIMENSION(:), INTENT(IN)                  :: local_grid_idx
      INTEGER, INTENT(IN)                                :: n_local_grid, n_loc_ri, atom_P
      INTEGER, DIMENSION(:), INTENT(IN)                  :: r_blk_sizes, row_offset
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter

      CHARACTER(LEN=*), PARAMETER :: routineN = 'store_Z_lP_columns'

      INTEGER                                            :: current_chunk_size, g_pt, handle, i_blk, &
                                                            loc_ptr, r_end, r_start
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: Z_blk

      CALL timeset(routineN, handle)

      ALLOCATE (Z_blk(MAXVAL(r_blk_sizes), n_loc_ri))
      ! local_grid_idx is ascending, so one walking pointer maps sphere rows to global grid blocks.
      loc_ptr = 1

      DO i_blk = 1, SIZE(r_blk_sizes)
         r_start = row_offset(i_blk) + 1
         r_end = row_offset(i_blk) + r_blk_sizes(i_blk)
         current_chunk_size = r_blk_sizes(i_blk)
         Z_blk = 0.0_dp

         DO WHILE (loc_ptr <= n_local_grid)
            g_pt = local_grid_idx(loc_ptr)
            IF (g_pt > r_end) EXIT
            Z_blk(g_pt - r_start + 1, 1:n_loc_ri) = Z_local(loc_ptr, 1:n_loc_ri)
            loc_ptr = loc_ptr + 1
         END DO

         ! The block stays on this rank; compute_Z_lP moves it to its owner (place_blocks_on_owners).
         IF (MAXVAL(ABS(Z_blk(1:current_chunk_size, 1:n_loc_ri))) > eps_filter) THEN
            CALL dbcsr_put_block(mat_Z_lP, row=i_blk, col=atom_P, &
                                 block=Z_blk(1:current_chunk_size, 1:n_loc_ri))
         END IF
      END DO

      DEALLOCATE (Z_blk)

      CALL timestop(handle)

   END SUBROUTINE store_Z_lP_columns

! **************************************************************************************************
!> \brief Solves the Jacobi-scaled, regularized RI-RS system with ScaLAPACK.
!>
!>        Each rank builds its block-cyclic part of
!>
!>          D'_ll' = d_l [Σ_μ ϕ_μ(r_l) ϕ_μ(r_l')]² d_l' + λ δ_ll'.
!>
!>        The Cholesky solution Z'_lP is gathered into the replicated right-hand side.
!>        The caller then restores Z_lP = d_l Z'_lP.
!> \param phi_local replicated AO values on the fitting grid
!> \param d_vec Jacobi scaling vector d_l, with the same floor as in the dense solve
!> \param d_lp replicated scaled RHS d_l d_lP on entry, intermediate solution Z'_lP on return
!> \param tikhonov ...
!> \param para_env_sub ...
!> \param blacs_env_sub ...
! **************************************************************************************************
   SUBROUTINE solve_D_lp_distributed(phi_local, d_vec, d_lp, tikhonov, para_env_sub, blacs_env_sub)

      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: phi_local
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: d_vec
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: d_lp
      REAL(KIND=dp), INTENT(IN)                          :: tikhonov
      TYPE(mp_para_env_type), POINTER                    :: para_env_sub
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env_sub

      CHARACTER(LEN=*), PARAMETER :: routineN = 'solve_D_lp_distributed'

      INTEGER                                            :: handle, i_loc, ig, info, j_loc, jg, &
                                                            n_ao, n_loc, n_rhs, ncol_local, &
                                                            nrow_block_D, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: local_data
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_b, fm_struct_D
      TYPE(cp_fm_type)                                   :: fm_b, fm_D

      CALL timeset(routineN, handle)
      n_loc = SIZE(phi_local, 1)
      n_ao = SIZE(phi_local, 2)
      n_rhs = SIZE(d_lp, 2)

      NULLIFY (fm_struct_D, fm_struct_b)
      CALL cp_fm_struct_create(fm_struct_D, para_env=para_env_sub, &
                               context=blacs_env_sub, &
                               nrow_global=n_loc, ncol_global=n_loc)
      CALL cp_fm_struct_get(fm_struct_D, nrow_block=nrow_block_D)
      CALL cp_fm_struct_create(fm_struct_b, para_env=para_env_sub, &
                               context=blacs_env_sub, &
                               nrow_global=n_loc, ncol_global=n_rhs, &
                               nrow_block=nrow_block_D, ncol_block=nrow_block_D, &
                               square_blocks=.FALSE., force_block=.TRUE.)
      CALL cp_fm_create(fm_D, fm_struct_D)
      CALL cp_fm_create(fm_b, fm_struct_b)

      CALL cp_fm_get_info(fm_D, nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices, &
                          local_data=local_data)

      ! Build only the blocks of D_ll' owned by this rank, no replicated n_grid × n_grid matrix.
      IF (nrow_local > 0 .AND. ncol_local > 0) THEN
         BLOCK
            INTEGER, PARAMETER :: ntile = 1024
            INTEGER :: ib, ie, jb, je, mb, kb, ti, tj, handle_dgemm
            REAL(KIND=dp), ALLOCATABLE :: gram_t(:, :), phi_cols_t(:, :), phi_rows_t(:, :)
            ALLOCATE (phi_rows_t(ntile, n_ao), phi_cols_t(n_ao, ntile), gram_t(ntile, ntile))
            ! Pack AO values for the grid rows/columns selected by the block-cyclic FM layout.
            DO ib = 1, nrow_local, ntile
               ie = MIN(ib + ntile - 1, nrow_local)
               mb = ie - ib + 1
               !$OMP PARALLEL DO DEFAULT(NONE) &
               !$OMP SHARED(mb, n_ao, phi_rows_t, phi_local, row_indices, ib) &
               !$OMP PRIVATE(ti, j_loc) SCHEDULE(STATIC)
               DO j_loc = 1, n_ao
                  DO ti = 1, mb
                     phi_rows_t(ti, j_loc) = phi_local(row_indices(ib + ti - 1), j_loc)
                  END DO
               END DO
               !$OMP END PARALLEL DO
               DO jb = 1, ncol_local, ntile
                  je = MIN(jb + ntile - 1, ncol_local)
                  kb = je - jb + 1
                  !$OMP PARALLEL DO DEFAULT(NONE) &
                  !$OMP SHARED(kb, n_ao, phi_cols_t, phi_local, col_indices, jb) &
                  !$OMP PRIVATE(tj, i_loc) SCHEDULE(STATIC)
                  DO tj = 1, kb
                     DO i_loc = 1, n_ao
                        phi_cols_t(i_loc, tj) = phi_local(col_indices(jb + tj - 1), i_loc)
                     END DO
                  END DO
                  !$OMP END PARALLEL DO
                  CALL timeset(routineN//'_dgemm', handle_dgemm)
                  CALL dgemm('N', 'N', mb, kb, n_ao, &
                             1.0_dp, phi_rows_t, ntile, phi_cols_t, n_ao, &
                             0.0_dp, gram_t, ntile)
                  CALL timestop(handle_dgemm)
                  ! Square Σ_μ ϕ_μ(r_l) ϕ_μ(r_l') to D_ll', apply d_l d_l', and add λ on the global diagonal.
                  !$OMP PARALLEL DO DEFAULT(NONE) &
                  !$OMP SHARED(mb, kb, gram_t, d_vec, row_indices, col_indices, ib, jb) &
                  !$OMP SHARED(local_data, tikhonov) &
                  !$OMP PRIVATE(ti, tj, ig, jg) SCHEDULE(STATIC)
                  DO tj = 1, kb
                     jg = col_indices(jb + tj - 1)
                     DO ti = 1, mb
                        ig = row_indices(ib + ti - 1)
                        local_data(ib + ti - 1, jb + tj - 1) = &
                           gram_t(ti, tj)*gram_t(ti, tj)*d_vec(ig)*d_vec(jg)
                        IF (ig == jg) THEN
                           local_data(ib + ti - 1, jb + tj - 1) = &
                              local_data(ib + ti - 1, jb + tj - 1) + tikhonov
                        END IF
                     END DO
                  END DO
                  !$OMP END PARALLEL DO
               END DO
            END DO
            DEALLOCATE (phi_rows_t, phi_cols_t, gram_t)
         END BLOCK
      END IF

      ! Distribute the pre-scaled RHS and solve for Z'_lP within the BLACS subgroup.
      CALL cp_fm_set_submatrix(fm_b, d_lp)

      CALL cp_fm_cholesky_decompose(fm_D, n=n_loc, info_out=info)
      IF (info /= 0) CPABORT("pdpotrf failed in solve_D_lp_distributed")

      CALL cp_fm_cholesky_solve(fm_D, fm_b, n=n_loc, info_out=info)
      IF (info /= 0) CPABORT("pdpotrs failed in solve_D_lp_distributed")

      ! Replicate Z'_lP within the subgroup; the caller applies the final Jacobi rescaling.
      CALL cp_fm_get_submatrix(fm_b, d_lp)

      CALL cp_fm_release(fm_D)
      CALL cp_fm_release(fm_b)
      CALL cp_fm_struct_release(fm_struct_D)
      CALL cp_fm_struct_release(fm_struct_b)

      CALL timestop(handle)

   END SUBROUTINE solve_D_lp_distributed

END MODULE ri_rs_fitting
