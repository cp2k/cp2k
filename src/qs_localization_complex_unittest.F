!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Unit tests of the complex Jacobi rotations used to localize complex orbitals, on any
!>        number of ranks, also on more ranks than states
! **************************************************************************************************
PROGRAM qs_localization_complex_unittest
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type,&
                                              mp_world_finalize,&
                                              mp_world_init
   USE parallel_rng_types,              ONLY: UNIFORM,&
                                              rng_stream_type
   USE qs_localization_methods,         ONLY: get_state_blocks,&
                                              joint_diagonalization

   IMPLICIT NONE

   INTEGER, PARAMETER                                 :: n = 12, nd = 6
   REAL(KIND=dp), PARAMETER                           :: eps = 1.0E-11_dp, thr = 1.0E-10_dp
   ! unequal weights as in a triclinic cell
   REAL(KIND=dp), DIMENSION(nd), PARAMETER :: w = [3.0_dp, 1.0_dp, 0.4_dp, 0.3_dp, 0.2_dp, 0.1_dp]

   COMPLEX(KIND=dp), DIMENSION(n, n)                  :: u, v
   COMPLEX(KIND=dp), DIMENSION(n, n, nd)              :: z, z0
   INTEGER                                            :: i, id, sweeps
   REAL(KIND=dp)                                      :: f, f0, f_real, tol
   REAL(KIND=dp), DIMENSION(n, n)                     :: a, b
   TYPE(mp_para_env_type), POINTER                    :: para_env
   TYPE(rng_stream_type)                              :: rng

   ALLOCATE (para_env)
   CALL mp_world_init(para_env)

   ! the default seed gives the same numbers on all ranks
   rng = rng_stream_type(name="qs_localization_complex_unittest", distribution_type=UNIFORM)

   ! 1. Unitary diagonal matrices, hidden by a random unitary matrix, are recovered
   CALL random_unitary(v)
   DO id = 1, nd
      CALL rng%fill(a)
      z0(:, :, id) = 0.0_dp
      DO i = 1, n
         z0(i, i, id) = EXP(CMPLX(0.0_dp, 6.0_dp*a(i, 1), KIND=dp))
      END DO
      z0(:, :, id) = MATMUL(CONJG(TRANSPOSE(v)), MATMUL(z0(:, :, id), v))
   END DO
   z = z0
   CALL localize(100)
   CALL check_result("diagonalizable")
   IF (ABS(functional(z) - n*SUM(w)) > thr) ERROR STOP "Diagonal matrices not recovered"

   ! 2. Matrices without a common eigenbasis: stationary point above the starting value
   DO id = 1, nd
      CALL rng%fill(a)
      CALL rng%fill(b)
      z0(:, :, id) = CMPLX(a - 0.5_dp, b - 0.5_dp, KIND=dp)
   END DO
   z = z0
   f0 = functional(z)
   CALL localize(10000)
   CALL check_result("general")
   IF (functional(z) <= f0) ERROR STOP "The functional did not increase"

   ! 3. Symmetric matrices (real orbitals): the rotation is real
   DO id = 1, nd
      CALL rng%fill(a)
      CALL rng%fill(b)
      z0(:, :, id) = 0.1_dp*CMPLX(a + TRANSPOSE(a), b + TRANSPOSE(b), KIND=dp)
      DO i = 1, n
         z0(i, i, id) = EXP(CMPLX(0.0_dp, 6.0_dp*a(i, 1), KIND=dp))
      END DO
   END DO
   z = z0
   CALL localize(10000)
   CALL check_result("symmetric")
   IF (MAXVAL(ABS(AIMAG(u))) > thr) ERROR STOP "Complex rotation of real orbitals"
   f_real = functional(z)

   ! 4. The same orbitals with the phases of a stationary state, exp(-i e_k t): same functional
   CALL rng%fill(a)
   DO i = 1, n
      z0(i, :, :) = z0(i, :, :)*EXP(CMPLX(0.0_dp, 6.0_dp*a(i, 1), KIND=dp))
      z0(:, i, :) = z0(:, i, :)*EXP(CMPLX(0.0_dp, -6.0_dp*a(i, 1), KIND=dp))
   END DO
   z = z0
   CALL localize(10000)
   CALL check_result("phases")
   f = functional(z)
   IF (ABS(f - f_real) > thr) ERROR STOP "The functional depends on the phases of the orbitals"

   ! 5. Degenerate input: nothing to rotate
   z0 = 0.0_dp
   z = z0
   CALL localize(10)
   CALL check_result("zero")
   IF (sweeps /= 1 .OR. MAXVAL(ABS(u)) > 1.0_dp) ERROR STOP "Rotations for zero matrices"

   IF (para_env%is_source()) WRITE (*, "(A)") " Complex localization unit tests passed"
   CALL mp_world_finalize()
   DEALLOCATE (para_env)

CONTAINS

! **************************************************************************************************
!> \brief Distributes z, localizes, and collects z and u on all ranks
!> \param max_iter ...
! **************************************************************************************************
   SUBROUTINE localize(max_iter)
      INTEGER, INTENT(IN)                                :: max_iter

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)  :: zu
      INTEGER                                            :: i1, i2, nloc
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: blocks

      ALLOCATE (blocks(2, 0:para_env%num_pe - 1))
      CALL get_state_blocks(n, blocks)
      i1 = blocks(1, para_env%mepos)
      nloc = blocks(2, para_env%mepos)
      i2 = i1 + nloc - 1
      ALLOCATE (zu(n, MAX(1, MAXVAL(blocks(2, :))), nd + 1))
      zu(:, 1:nloc, 1:nd) = z(:, i1:i2, :)
      CALL joint_diagonalization(w, zu, blocks, para_env, max_iter, eps, sweeps, tol)
      z = 0.0_dp
      u = 0.0_dp
      z(:, i1:i2, :) = zu(:, 1:nloc, 1:nd)
      u(:, i1:i2) = zu(:, 1:nloc, nd + 1)
      CALL para_env%sum(z)
      CALL para_env%sum(u)
   END SUBROUTINE localize

! **************************************************************************************************
!> \brief ...
!> \param z ...
!> \return ...
! **************************************************************************************************
   PURE FUNCTION functional(z) RESULT(f)
      COMPLEX(KIND=dp), DIMENSION(:, :, :), INTENT(IN)   :: z
      REAL(KIND=dp)                                      :: f

      INTEGER                                            :: i, id

      f = 0.0_dp
      DO id = 1, SIZE(z, 3)
         DO i = 1, SIZE(z, 1)
            f = f + w(id)*ABS(z(i, i, id))**2
         END DO
      END DO
   END FUNCTION functional

! **************************************************************************************************
!> \brief Convergence, unitarity of u, and z = u^H z0 u
!> \param label ...
! **************************************************************************************************
   SUBROUTINE check_result(label)
      CHARACTER(LEN=*), INTENT(IN)                       :: label

      COMPLEX(KIND=dp), DIMENSION(n, n)                  :: t
      INTEGER                                            :: i, id

      IF (para_env%is_source()) WRITE (*, "(1X,A,T20,A,I6,A,ES10.2,A,F18.12)") &
         label, "sweeps", sweeps, "  gradient", tol, "  functional", functional(z)
      IF (tol >= eps) ERROR STOP "Not converged"
      t = MATMUL(CONJG(TRANSPOSE(u)), u)
      DO i = 1, n
         t(i, i) = t(i, i) - 1.0_dp
      END DO
      IF (MAXVAL(ABS(t)) > thr) ERROR STOP "The rotation is not unitary"
      DO id = 1, nd
         t = MATMUL(CONJG(TRANSPOSE(u)), MATMUL(z0(:, :, id), u))
         IF (MAXVAL(ABS(t - z(:, :, id))) > thr) ERROR STOP "Inconsistent matrices and rotation"
      END DO
   END SUBROUTINE check_result

! **************************************************************************************************
!> \brief Gram-Schmidt orthonormalization of a random complex matrix
!> \param v ...
! **************************************************************************************************
   SUBROUTINE random_unitary(v)
      COMPLEX(KIND=dp), DIMENSION(n, n), INTENT(OUT)     :: v

      INTEGER                                            :: i, j, k
      REAL(KIND=dp), DIMENSION(n, n)                     :: a, b

      CALL rng%fill(a)
      CALL rng%fill(b)
      v = CMPLX(a - 0.5_dp, b - 0.5_dp, KIND=dp)
      DO i = 1, n
         DO k = 1, 2
            DO j = 1, i - 1
               v(:, i) = v(:, i) - DOT_PRODUCT(v(:, j), v(:, i))*v(:, j)
            END DO
         END DO
         v(:, i) = v(:, i)/SQRT(REAL(DOT_PRODUCT(v(:, i), v(:, i)), KIND=dp))
      END DO
   END SUBROUTINE random_unitary

END PROGRAM qs_localization_complex_unittest
