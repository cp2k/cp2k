!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Basic linear algebra operations for complex full matrices.
!> \note
!>      - not all functionality implemented
!> \par History
!>      Nearly literal copy of Fawzi's routines
!> \author Joost VandeVondele
! **************************************************************************************************
MODULE cp_cfm_basic_linalg
   USE OMP_LIB,                         ONLY: omp_get_max_threads
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_release,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_equivalent
   USE cp_fm_types,                     ONLY: cp_fm_type
   USE cp_log_handling,                 ONLY: cp_to_string
   USE kahan_sum,                       ONLY: accurate_dot_product
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   LOGICAL, PRIVATE, PARAMETER :: debug_this_module = .TRUE.
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'cp_cfm_basic_linalg'

   PUBLIC :: cp_cfm_add_on_diag, &
             cp_cfm_column_scale, &
             cp_cfm_gemm, &
             cp_cfm_get_diag, &
             cp_cfm_gram, &
             cp_cfm_hermitian_part, &
             cp_cfm_lu_decompose, &
             cp_cfm_lu_invert, &
             cp_cfm_norm, &
             cp_cfm_scale, &
             cp_cfm_scale_and_add, &
             cp_cfm_scale_and_add_fm, &
             cp_cfm_schur_product, &
             cp_cfm_schur_product_cc, &
             cp_cfm_solve, &
             cp_cfm_contract_AB_diag, &
             cp_cfm_trace, &
             cp_cfm_transpose, &
             cp_cfm_triangular_invert, &
             cp_cfm_triangular_multiply, &
             cp_cfm_rot_rows, &
             cp_cfm_rot_cols, &
             cp_cfm_det, & ! determinant of a complex matrix with correct sign
             cp_cfm_uplo_to_full, &
             cp_cfm_vectorsnorm

   REAL(KIND=dp), EXTERNAL :: zlange, pzlange

   INTERFACE cp_cfm_column_scale
      MODULE PROCEDURE cp_cfm_dcolumn_scale, cp_cfm_zcolumn_scale
   END INTERFACE cp_cfm_column_scale

   INTERFACE cp_cfm_scale
      MODULE PROCEDURE cp_cfm_dscale, cp_cfm_zscale
   END INTERFACE cp_cfm_scale

! **************************************************************************************************

CONTAINS

! **************************************************************************************************
!> \brief Computes the determinant (with a correct sign even in parallel environment!) of a complex square matrix
!> \param matrix_a ...
!> \param det_a ...
!> \author A. Sinyavskiy (andrey.sinyavskiy@chem.uzh.ch)
! **************************************************************************************************
   SUBROUTINE cp_cfm_det(matrix_a, det_a)

      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_a
      COMPLEX(KIND=dp), INTENT(OUT)                      :: det_a
      COMPLEX(KIND=dp)                                   :: determinant
      TYPE(cp_cfm_type)                                  :: matrix_lu
      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a
      INTEGER                                            :: n, i, info, P
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ipivot
      COMPLEX(KIND=dp), DIMENSION(:), POINTER            :: diag

#if defined(__parallel)
      INTEGER                                  :: myprow, nprow, npcol, nrow_local, irow_local, &
                                                  mypcol, ncol_local, icol_local, j
      INTEGER, DIMENSION(9)                              :: desca
#endif

      CALL cp_cfm_create(matrix=matrix_lu, &
                         matrix_struct=matrix_a%matrix_struct, &
                         name="A_lu"//TRIM(ADJUSTL(cp_to_string(1)))//"MATRIX")
      CALL cp_cfm_to_cfm(matrix_a, matrix_lu)

      a => matrix_lu%local_data
      n = matrix_lu%matrix_struct%nrow_global
      ALLOCATE (ipivot(n))
      ipivot(:) = 0
      P = 0
      ALLOCATE (diag(n))
      diag(:) = 0.0_dp
#if defined(__parallel)
      ! Use LU decomposition
      desca(:) = matrix_lu%matrix_struct%descriptor(:)
      CALL pzgetrf(n, n, a(1, 1), 1, 1, desca, ipivot, info)
      myprow = matrix_lu%matrix_struct%context%mepos(1)
      mypcol = matrix_lu%matrix_struct%context%mepos(2)
      nprow = matrix_lu%matrix_struct%context%num_pe(1)
      npcol = matrix_lu%matrix_struct%context%num_pe(2)
      nrow_local = matrix_lu%matrix_struct%nrow_locals(myprow)
      ncol_local = matrix_lu%matrix_struct%ncol_locals(mypcol)

      DO irow_local = 1, nrow_local
         i = matrix_lu%matrix_struct%row_indices(irow_local)
         DO icol_local = 1, ncol_local
            j = matrix_lu%matrix_struct%col_indices(icol_local)
            IF (i == j) diag(i) = matrix_lu%local_data(irow_local, icol_local)
         END DO
      END DO
      CALL matrix_lu%matrix_struct%para_env%sum(diag)
      determinant = PRODUCT(diag)
      DO irow_local = 1, nrow_local
         i = matrix_lu%matrix_struct%row_indices(irow_local)
         IF (ipivot(irow_local) /= i) P = P + 1
      END DO
      CALL matrix_lu%matrix_struct%para_env%sum(P)
      ! very important fix
      P = P/npcol
#else
      CALL zgetrf(n, n, a(1, 1), n, ipivot, info)
      DO i = 1, n
         diag(i) = matrix_lu%local_data(i, i)
      END DO
      determinant = PRODUCT(diag)
      DO i = 1, n
         IF (ipivot(i) /= i) P = P + 1
      END DO
#endif
      DEALLOCATE (ipivot)
      DEALLOCATE (diag)
      CALL cp_cfm_release(matrix_lu)
      det_a = determinant*(-2*MOD(P, 2) + 1.0_dp)
   END SUBROUTINE cp_cfm_det

! **************************************************************************************************
!> \brief Computes the element-wise (Schur) product of two matrices: C = A \circ B .
!> \param matrix_a the first input matrix
!> \param matrix_b the second input matrix
!> \param matrix_c matrix to store the result
! **************************************************************************************************
   SUBROUTINE cp_cfm_schur_product(matrix_a, matrix_b, matrix_c)

      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_a, matrix_b, matrix_c

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_schur_product'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a, b, c
      INTEGER                                            :: handle, icol_local, irow_local, mypcol, &
                                                            myprow, ncol_local, nrow_local

      CALL timeset(routineN, handle)

      myprow = matrix_a%matrix_struct%context%mepos(1)
      mypcol = matrix_a%matrix_struct%context%mepos(2)

      a => matrix_a%local_data
      b => matrix_b%local_data
      c => matrix_c%local_data

      nrow_local = matrix_a%matrix_struct%nrow_locals(myprow)
      ncol_local = matrix_a%matrix_struct%ncol_locals(mypcol)

      DO icol_local = 1, ncol_local
         DO irow_local = 1, nrow_local
            c(irow_local, icol_local) = a(irow_local, icol_local)*b(irow_local, icol_local)
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_schur_product

! **************************************************************************************************
!> \brief Computes the element-wise (Schur) product of two matrices: C = A \circ conjg(B) .
!> \param matrix_a the first input matrix
!> \param matrix_b the second input matrix
!> \param matrix_c matrix to store the result
! **************************************************************************************************
   SUBROUTINE cp_cfm_schur_product_cc(matrix_a, matrix_b, matrix_c)

      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_a, matrix_b, matrix_c

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_schur_product_cc'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a, b, c
      INTEGER                                            :: handle, icol_local, irow_local, mypcol, &
                                                            myprow, ncol_local, nrow_local

      CALL timeset(routineN, handle)

      myprow = matrix_a%matrix_struct%context%mepos(1)
      mypcol = matrix_a%matrix_struct%context%mepos(2)

      a => matrix_a%local_data
      b => matrix_b%local_data
      c => matrix_c%local_data

      nrow_local = matrix_a%matrix_struct%nrow_locals(myprow)
      ncol_local = matrix_a%matrix_struct%ncol_locals(mypcol)

      DO icol_local = 1, ncol_local
         DO irow_local = 1, nrow_local
            c(irow_local, icol_local) = a(irow_local, icol_local)*CONJG(b(irow_local, icol_local))
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_schur_product_cc

! **************************************************************************************************
!> \brief Scale and add two BLACS matrices (a = alpha*a + beta*b).
!> \param alpha ...
!> \param matrix_a ...
!> \param beta ...
!> \param matrix_b ...
!> \date    11.06.2001
!> \author  Matthias Krack
!> \version 1.0
!> \note
!>    Use explicit loops to avoid temporary arrays, as a compiler reasonably assumes that arrays
!>    matrix_a%local_data and matrix_b%local_data may overlap (they are referenced by pointers).
!>    In general case (alpha*a + beta*b) explicit loops appears to be up to two times more efficient
!>    than equivalent LAPACK calls (zscale, zaxpy). This is because using LAPACK calls implies
!>    two passes through each array, so data need to be retrieved twice if arrays are large
!>    enough to not fit into the processor's cache.
! **************************************************************************************************
   SUBROUTINE cp_cfm_scale_and_add(alpha, matrix_a, beta, matrix_b)
      COMPLEX(KIND=dp), INTENT(IN)                       :: alpha
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_a
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: beta
      TYPE(cp_cfm_type), INTENT(IN), OPTIONAL            :: matrix_b

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_scale_and_add'

      COMPLEX(KIND=dp)                                   :: my_beta
      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a, b
      INTEGER                                            :: handle, icol_local, irow_local, mypcol, &
                                                            myprow, ncol_local, nrow_local

      CALL timeset(routineN, handle)

      my_beta = z_zero
      IF (PRESENT(beta)) my_beta = beta
      NULLIFY (a, b)

      ! to do: use dscal,dcopy,daxp
      myprow = matrix_a%matrix_struct%context%mepos(1)
      mypcol = matrix_a%matrix_struct%context%mepos(2)

      nrow_local = matrix_a%matrix_struct%nrow_locals(myprow)
      ncol_local = matrix_a%matrix_struct%ncol_locals(mypcol)

      a => matrix_a%local_data

      IF (my_beta == z_zero) THEN

         IF (alpha == z_zero) THEN
            a(:, :) = z_zero
         ELSE IF (alpha == z_one) THEN
            CALL timestop(handle)
            RETURN
         ELSE
            a(:, :) = alpha*a(:, :)
         END IF

      ELSE
         CPASSERT(PRESENT(matrix_b))
         IF (matrix_a%matrix_struct%context /= matrix_b%matrix_struct%context) &
            CPABORT("matrixes must be in the same blacs context")

         IF (cp_fm_struct_equivalent(matrix_a%matrix_struct, &
                                     matrix_b%matrix_struct)) THEN

            b => matrix_b%local_data

            IF (alpha == z_zero) THEN
               IF (my_beta == z_one) THEN
                  !a(:, :) = b(:, :)
                  DO icol_local = 1, ncol_local
                     DO irow_local = 1, nrow_local
                        a(irow_local, icol_local) = b(irow_local, icol_local)
                     END DO
                  END DO
               ELSE
                  !a(:, :) = my_beta*b(:, :)
                  DO icol_local = 1, ncol_local
                     DO irow_local = 1, nrow_local
                        a(irow_local, icol_local) = my_beta*b(irow_local, icol_local)
                     END DO
                  END DO
               END IF
            ELSE IF (alpha == z_one) THEN
               IF (my_beta == z_one) THEN
                  !a(:, :) = a(:, :)+b(:, :)
                  DO icol_local = 1, ncol_local
                     DO irow_local = 1, nrow_local
                        a(irow_local, icol_local) = a(irow_local, icol_local) + b(irow_local, icol_local)
                     END DO
                  END DO
               ELSE
                  !a(:, :) = a(:, :)+my_beta*b(:, :)
                  DO icol_local = 1, ncol_local
                     DO irow_local = 1, nrow_local
                        a(irow_local, icol_local) = a(irow_local, icol_local) + my_beta*b(irow_local, icol_local)
                     END DO
                  END DO
               END IF
            ELSE
               !a(:, :) = alpha*a(:, :)+my_beta*b(:, :)
               DO icol_local = 1, ncol_local
                  DO irow_local = 1, nrow_local
                     a(irow_local, icol_local) = alpha*a(irow_local, icol_local) + my_beta*b(irow_local, icol_local)
                  END DO
               END DO
            END IF
         ELSE
            CALL cp_abort(__LOCATION__, &
                          "cp_cfm_scale_and_add is not yet implemented for cases "// &
                          "where input two matrix structures are not equivalent")
         END IF
      END IF
      CALL timestop(handle)
   END SUBROUTINE cp_cfm_scale_and_add

! **************************************************************************************************
!> \brief Scale and add two BLACS matrices (a = alpha*a + beta*b).
!>        where b is a real matrix (adapted from cp_cfm_scale_and_add).
!> \param alpha ...
!> \param matrix_a ...
!> \param beta ...
!> \param matrix_b ...
!> \date    01.08.2014
!> \author  JGH
!> \version 1.0
! **************************************************************************************************
   SUBROUTINE cp_cfm_scale_and_add_fm(alpha, matrix_a, beta, matrix_b)
      COMPLEX(KIND=dp), INTENT(IN)                       :: alpha
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_a
      COMPLEX(KIND=dp), INTENT(IN)                       :: beta
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix_b

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_scale_and_add_fm'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a
      INTEGER                                            :: handle, icol_local, irow_local, mypcol, &
                                                            myprow, ncol_local, nrow_local
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: b

      CALL timeset(routineN, handle)

      NULLIFY (a, b)

      myprow = matrix_a%matrix_struct%context%mepos(1)
      mypcol = matrix_a%matrix_struct%context%mepos(2)

      nrow_local = matrix_a%matrix_struct%nrow_locals(myprow)
      ncol_local = matrix_a%matrix_struct%ncol_locals(mypcol)

      a => matrix_a%local_data

      IF (beta == z_zero) THEN

         IF (alpha == z_zero) THEN
            a(:, :) = z_zero
         ELSE IF (alpha == z_one) THEN
            CALL timestop(handle)
            RETURN
         ELSE
            a(:, :) = alpha*a(:, :)
         END IF

      ELSE
         IF (matrix_a%matrix_struct%context /= matrix_b%matrix_struct%context) &
            CPABORT("matrices must be in the same blacs context")

         IF (cp_fm_struct_equivalent(matrix_a%matrix_struct, &
                                     matrix_b%matrix_struct)) THEN

            b => matrix_b%local_data

            IF (alpha == z_zero) THEN
               IF (beta == z_one) THEN
                  !a(:, :) = b(:, :)
                  DO icol_local = 1, ncol_local
                     DO irow_local = 1, nrow_local
                        a(irow_local, icol_local) = b(irow_local, icol_local)
                     END DO
                  END DO
               ELSE
                  !a(:, :) = beta*b(:, :)
                  DO icol_local = 1, ncol_local
                     DO irow_local = 1, nrow_local
                        a(irow_local, icol_local) = beta*b(irow_local, icol_local)
                     END DO
                  END DO
               END IF
            ELSE IF (alpha == z_one) THEN
               IF (beta == z_one) THEN
                  !a(:, :) = a(:, :)+b(:, :)
                  DO icol_local = 1, ncol_local
                     DO irow_local = 1, nrow_local
                        a(irow_local, icol_local) = a(irow_local, icol_local) + b(irow_local, icol_local)
                     END DO
                  END DO
               ELSE
                  !a(:, :) = a(:, :)+beta*b(:, :)
                  DO icol_local = 1, ncol_local
                     DO irow_local = 1, nrow_local
                        a(irow_local, icol_local) = a(irow_local, icol_local) + beta*b(irow_local, icol_local)
                     END DO
                  END DO
               END IF
            ELSE
               !a(:, :) = alpha*a(:, :)+beta*b(:, :)
               DO icol_local = 1, ncol_local
                  DO irow_local = 1, nrow_local
                     a(irow_local, icol_local) = alpha*a(irow_local, icol_local) + beta*b(irow_local, icol_local)
                  END DO
               END DO
            END IF
         ELSE
            CALL cp_abort(__LOCATION__, &
                          "cp_cfm_scale_and_add_fm is not yet implemented for cases "// &
                          "where two input matrix structures are not equivalent")
         END IF
      END IF
      CALL timestop(handle)
   END SUBROUTINE cp_cfm_scale_and_add_fm

! **************************************************************************************************
!> \brief Computes LU decomposition of a given matrix.
!> \param matrix_a     full matrix
!> \param determinant  determinant
!> \date    11.06.2001
!> \author  Matthias Krack
!> \version 1.0
!> \note
!>    The actual purpose right now is to efficiently compute the determinant of a given matrix.
!>    The original content of the matrix is destroyed.
! **************************************************************************************************
   SUBROUTINE cp_cfm_lu_decompose(matrix_a, determinant)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_a
      COMPLEX(KIND=dp), INTENT(OUT)                      :: determinant

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_lu_decompose'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a
      INTEGER                                            :: counter, handle, info, irow, &
                                                            nrow_global
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ipivot

#if defined(__parallel)
      INTEGER                                            :: icol, ncol_local, nrow_local
      INTEGER, DIMENSION(9)                              :: desca
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
#else
      INTEGER                                            :: lda
#endif

      CALL timeset(routineN, handle)

      nrow_global = matrix_a%matrix_struct%nrow_global
      a => matrix_a%local_data

      ALLOCATE (ipivot(nrow_global))
#if defined(__parallel)
      CALL cp_cfm_get_info(matrix_a, nrow_local=nrow_local, ncol_local=ncol_local, &
                           row_indices=row_indices, col_indices=col_indices)

      desca(:) = matrix_a%matrix_struct%descriptor(:)
      CALL pzgetrf(nrow_global, nrow_global, a(1, 1), 1, 1, desca, ipivot, info)

      counter = 0
      DO irow = 1, nrow_local
         IF (ipivot(irow) /= row_indices(irow)) counter = counter + 1
      END DO

      IF (MOD(counter, 2) == 0) THEN
         determinant = z_one
      ELSE
         determinant = -z_one
      END IF

      ! compute product of diagonal elements
      irow = 1
      icol = 1
      DO WHILE (irow <= nrow_local .AND. icol <= ncol_local)
         IF (row_indices(irow) < col_indices(icol)) THEN
            irow = irow + 1
         ELSE IF (row_indices(irow) > col_indices(icol)) THEN
            icol = icol + 1
         ELSE ! diagonal element
            determinant = determinant*a(irow, icol)
            irow = irow + 1
            icol = icol + 1
         END IF
      END DO
      CALL matrix_a%matrix_struct%para_env%prod(determinant)
#else
      lda = SIZE(a, 1)
      CALL zgetrf(nrow_global, nrow_global, a(1, 1), lda, ipivot, info)
      counter = 0
      determinant = z_one
      DO irow = 1, nrow_global
         IF (ipivot(irow) /= irow) counter = counter + 1
         determinant = determinant*a(irow, irow)
      END DO
      IF (MOD(counter, 2) == 1) determinant = -1.0_dp*determinant
#endif

      ! info is allowed to be zero
      ! this does just signal a zero diagonal element
      DEALLOCATE (ipivot)

      CALL timestop(handle)
   END SUBROUTINE cp_cfm_lu_decompose

! **************************************************************************************************
!> \brief Performs one of the matrix-matrix operations:
!>        matrix_c = alpha * op1( matrix_a ) * op2( matrix_b ) + beta*matrix_c.
!> \param transa       form of op1( matrix_a ):
!>                     op1( matrix_a ) = matrix_a,   when transa == 'N' ,
!>                     op1( matrix_a ) = matrix_a^T, when transa == 'T' ,
!>                     op1( matrix_a ) = matrix_a^H, when transa == 'C' ,
!> \param transb       form of op2( matrix_b )
!> \param m            number of rows of the matrix op1( matrix_a )
!> \param n            number of columns of the matrix op2( matrix_b )
!> \param k            number of columns of the matrix op1( matrix_a ) as well as
!>                     number of rows of the matrix op2( matrix_b )
!> \param alpha        scale factor
!> \param matrix_a     matrix A
!> \param matrix_b     matrix B
!> \param beta         scale factor
!> \param matrix_c     matrix C
!> \param a_first_col  (optional) the first column of the matrix_a to multiply
!> \param a_first_row  (optional) the first row of the matrix_a to multiply
!> \param b_first_col  (optional) the first column of the matrix_b to multiply
!> \param b_first_row  (optional) the first row of the matrix_b to multiply
!> \param c_first_col  (optional) the first column of the matrix_c
!> \param c_first_row  (optional) the first row of the matrix_c
!> \date    07.06.2001
!> \author  Matthias Krack
!> \version 1.0
! **************************************************************************************************
   SUBROUTINE cp_cfm_gemm(transa, transb, m, n, k, alpha, matrix_a, matrix_b, beta, &
                          matrix_c, a_first_col, a_first_row, b_first_col, b_first_row, c_first_col, &
                          c_first_row)
      CHARACTER(LEN=1), INTENT(IN)                       :: transa, transb
      INTEGER, INTENT(IN)                                :: m, n, k
      COMPLEX(KIND=dp), INTENT(IN)                       :: alpha
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_a, matrix_b
      COMPLEX(KIND=dp), INTENT(IN)                       :: beta
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix_c
      INTEGER, INTENT(IN), OPTIONAL                      :: a_first_col, a_first_row, b_first_col, &
                                                            b_first_row, c_first_col, c_first_row

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_gemm'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a, b, c
      INTEGER                                            :: handle, i_a, i_b, i_c, j_a, j_b, j_c
#if defined(__parallel)
      INTEGER, DIMENSION(9)                              :: desca, descb, descc
#else
      INTEGER                                            :: lda, ldb, ldc
#endif

      CALL timeset(routineN, handle)
      a => matrix_a%local_data
      b => matrix_b%local_data
      c => matrix_c%local_data

      i_a = 1
      IF (PRESENT(a_first_row)) i_a = a_first_row

      j_a = 1
      IF (PRESENT(a_first_col)) j_a = a_first_col

      i_b = 1
      IF (PRESENT(b_first_row)) i_b = b_first_row

      j_b = 1
      IF (PRESENT(b_first_col)) j_b = b_first_col

      i_c = 1
      IF (PRESENT(c_first_row)) i_c = c_first_row

      j_c = 1
      IF (PRESENT(c_first_col)) j_c = c_first_col

#if defined(__parallel)
      desca(:) = matrix_a%matrix_struct%descriptor(:)
      descb(:) = matrix_b%matrix_struct%descriptor(:)
      descc(:) = matrix_c%matrix_struct%descriptor(:)

      CALL pzgemm(transa, transb, m, n, k, alpha, a(1, 1), i_a, j_a, desca, &
                  b(1, 1), i_b, j_b, descb, beta, c(1, 1), i_c, j_c, descc)
#else
      lda = SIZE(a, 1)
      ldb = SIZE(b, 1)
      ldc = SIZE(c, 1)

      ! consider zgemm3m
      CALL zgemm(transa, transb, m, n, k, alpha, a(i_a, j_a), &
                 lda, b(i_b, j_b), ldb, beta, c(i_c, j_c), ldc)
#endif
      CALL timestop(handle)
   END SUBROUTINE cp_cfm_gemm

! **************************************************************************************************
!> \brief Compute the full Hermitian product C = A A^H using HERK for square matrices.
!> \param matrix_a input matrix, reused as transpose workspace on distributed grids
!> \param matrix_c output matrix with the same distribution, distinct from matrix_a
! **************************************************************************************************
   SUBROUTINE cp_cfm_gram(matrix_a, matrix_c)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix_a, matrix_c

      COMPLEX(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: a, c
      INTEGER                                            :: i, j, n

      n = matrix_a%matrix_struct%nrow_global
      a => matrix_a%local_data
      c => matrix_c%local_data

#if defined(__parallel)
      IF (matrix_a%matrix_struct%para_env%num_pe > 1) THEN
         CALL pzherk("U", "N", n, n, 1.0_dp, a(1, 1), 1, 1, matrix_a%matrix_struct%descriptor, &
                     0.0_dp, c(1, 1), 1, 1, matrix_c%matrix_struct%descriptor)
         CALL cp_cfm_uplo_to_full(matrix_c, matrix_a)
         RETURN
      END IF
#endif
      CALL zherk("U", "N", n, n, 1.0_dp, a(1, 1), SIZE(a, 1), 0.0_dp, c(1, 1), SIZE(c, 1))
      DO j = 1, n
         DO i = j + 1, n
            c(i, j) = CONJG(c(j, i))
         END DO
      END DO
   END SUBROUTINE cp_cfm_gram

! **************************************************************************************************
!> \brief Scales columns of the full matrix by corresponding factors.
!> \param matrix_a target matrix; columns outside the selected window are unchanged
!> \param scaling factors for consecutive columns starting at first_col;
!>        the window is truncated at the last global column of the matrix
!> \param first_col first global column to scale (defaults to 1)
!> \param source optional source with the same shape and distribution as matrix_a;
!>        if omitted, matrix_a is scaled in place
!> \author Joost VandeVondele
! **************************************************************************************************
   SUBROUTINE cp_cfm_zcolumn_scale(matrix_a, scaling, first_col, source)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix_a
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: scaling
      INTEGER, INTENT(IN), OPTIONAL                      :: first_col
      TYPE(cp_cfm_type), INTENT(IN), OPTIONAL            :: source

      CALL cp_cfm_column_scale_impl(matrix_a, first_col, source, complex_factors=scaling)
   END SUBROUTINE cp_cfm_zcolumn_scale

! **************************************************************************************************
!> \brief Scale complex columns by real factors without converting the scaling vector.
!> \param matrix_a target matrix
!> \param scaling real factors for consecutive columns
!> \param first_col first global column to scale (defaults to 1)
!> \param source optional input matrix for out-of-place scaling
! **************************************************************************************************
   SUBROUTINE cp_cfm_dcolumn_scale(matrix_a, scaling, first_col, source)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix_a
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: scaling
      INTEGER, INTENT(IN), OPTIONAL                      :: first_col
      TYPE(cp_cfm_type), INTENT(IN), OPTIONAL            :: source

      CALL cp_cfm_column_scale_impl(matrix_a, first_col, source, real_factors=scaling)
   END SUBROUTINE cp_cfm_dcolumn_scale

! **************************************************************************************************
!> \brief Apply the real or complex factors supplied by the generic interface.
!> \param matrix_a target matrix
!> \param first_col first global column to scale
!> \param source optional input matrix for out-of-place scaling
!> \param real_factors real scaling vector
!> \param complex_factors complex scaling vector
! **************************************************************************************************
   SUBROUTINE cp_cfm_column_scale_impl(matrix_a, first_col, source, real_factors, complex_factors)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix_a
      INTEGER, INTENT(IN), OPTIONAL                      :: first_col
      TYPE(cp_cfm_type), INTENT(IN), OPTIONAL            :: source
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: real_factors
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN), &
         OPTIONAL                                        :: complex_factors

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_column_scale_impl'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a, b
      INTEGER                                            :: first, handle, i_factor, icol_local, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices
      LOGICAL                                            :: compatible_layout

      CALL timeset(routineN, handle)

      a => matrix_a%local_data
      b => a
      IF (PRESENT(source)) THEN
         compatible_layout = cp_fm_struct_equivalent(matrix_a%matrix_struct, source%matrix_struct)
         CPASSERT(compatible_layout)
         b => source%local_data
      END IF
      first = 1
      IF (PRESENT(first_col)) first = first_col
      CPASSERT(first >= 1)
      CALL cp_cfm_get_info(matrix_a, nrow_local=nrow_local, ncol_local=ncol_local, col_indices=col_indices)

      DO icol_local = 1, ncol_local
         i_factor = col_indices(icol_local) - first + 1
         IF (i_factor < 1) CYCLE
         IF (PRESENT(real_factors)) THEN
            IF (i_factor > SIZE(real_factors)) CYCLE
            a(1:nrow_local, icol_local) = real_factors(i_factor)*b(1:nrow_local, icol_local)
         ELSE
            IF (i_factor > SIZE(complex_factors)) CYCLE
            a(1:nrow_local, icol_local) = complex_factors(i_factor)*b(1:nrow_local, icol_local)
         END IF
      END DO

      CALL timestop(handle)
   END SUBROUTINE cp_cfm_column_scale_impl

! **************************************************************************************************
!> \brief Scales a complex matrix by a real number.
!>      matrix_a = alpha * matrix_b
!> \param alpha    scale factor
!> \param matrix_a complex matrix to scale
! **************************************************************************************************
   SUBROUTINE cp_cfm_dscale(alpha, matrix_a)
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix_a

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_dscale'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a
      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      NULLIFY (a)

      a => matrix_a%local_data

      CALL zdscal(SIZE(a), alpha, a(1, 1), 1)

      CALL timestop(handle)
   END SUBROUTINE cp_cfm_dscale

! **************************************************************************************************
!> \brief Scales a complex matrix by a complex number.
!>      matrix_a = alpha * matrix_b
!> \param alpha    scale factor
!> \param matrix_a complex matrix to scale
!> \note
!>      use cp_fm_set_all to zero (avoids problems with nan)
! **************************************************************************************************
   SUBROUTINE cp_cfm_zscale(alpha, matrix_a)
      COMPLEX(KIND=dp), INTENT(IN)                       :: alpha
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix_a

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_zscale'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a
      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      NULLIFY (a)

      a => matrix_a%local_data

      a(:, :) = alpha*a(:, :)

      CALL timestop(handle)
   END SUBROUTINE cp_cfm_zscale

! **************************************************************************************************
!> \brief Solve the system of linear equations A*b=A_general using LU decomposition.
!>        Pay attention that both matrices are overwritten on exit and that
!>        the result is stored into the matrix 'general_a'.
!> \param matrix_a     matrix A (overwritten on exit)
!> \param general_a    (input) matrix A_general, (output) matrix B
!> \param determinant  (optional) determinant
!> \author Florian Schiffmann
! **************************************************************************************************
   SUBROUTINE cp_cfm_solve(matrix_a, general_a, determinant)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_a, general_a
      COMPLEX(KIND=dp), OPTIONAL                         :: determinant

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_solve'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: a, a_general
      INTEGER                                            :: counter, handle, info, irow, &
                                                            nrow_global
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ipivot

#if defined(__parallel)
      INTEGER                                            :: icol, ncol_local, nrow_local
      INTEGER, DIMENSION(9)                              :: desca, descb
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
#else
      INTEGER                                            :: lda, ldb
#endif

      CALL timeset(routineN, handle)

      a => matrix_a%local_data
      a_general => general_a%local_data
      nrow_global = matrix_a%matrix_struct%nrow_global
      ALLOCATE (ipivot(nrow_global))

#if defined(__parallel)
      desca(:) = matrix_a%matrix_struct%descriptor(:)
      descb(:) = general_a%matrix_struct%descriptor(:)
      CALL pzgetrf(nrow_global, nrow_global, a(1, 1), 1, 1, desca, ipivot, info)
      IF (PRESENT(determinant)) THEN
         CALL cp_cfm_get_info(matrix_a, nrow_local=nrow_local, ncol_local=ncol_local, &
                              row_indices=row_indices, col_indices=col_indices)

         counter = 0
         DO irow = 1, nrow_local
            IF (ipivot(irow) /= row_indices(irow)) counter = counter + 1
         END DO

         IF (MOD(counter, 2) == 0) THEN
            determinant = z_one
         ELSE
            determinant = -z_one
         END IF

         ! compute product of diagonal elements
         irow = 1
         icol = 1
         DO WHILE (irow <= nrow_local .AND. icol <= ncol_local)
            IF (row_indices(irow) < col_indices(icol)) THEN
               irow = irow + 1
            ELSE IF (row_indices(irow) > col_indices(icol)) THEN
               icol = icol + 1
            ELSE ! diagonal element
               determinant = determinant*a(irow, icol)
               irow = irow + 1
               icol = icol + 1
            END IF
         END DO
         CALL matrix_a%matrix_struct%para_env%prod(determinant)
      END IF

      CALL pzgetrs("N", nrow_global, nrow_global, a(1, 1), 1, 1, desca, &
                   ipivot, a_general(1, 1), 1, 1, descb, info)
#else
      lda = SIZE(a, 1)
      ldb = SIZE(a_general, 1)
      CALL zgetrf(nrow_global, nrow_global, a(1, 1), lda, ipivot, info)
      IF (PRESENT(determinant)) THEN
         counter = 0
         determinant = z_one
         DO irow = 1, nrow_global
            IF (ipivot(irow) /= irow) counter = counter + 1
            determinant = determinant*a(irow, irow)
         END DO
         IF (MOD(counter, 2) == 1) determinant = -1.0_dp*determinant
      END IF
      CALL zgetrs("N", nrow_global, nrow_global, a(1, 1), lda, ipivot, a_general(1, 1), ldb, info)
#endif

      ! info is allowed to be zero
      ! this does just signal a zero diagonal element
      DEALLOCATE (ipivot)
      CALL timestop(handle)

   END SUBROUTINE cp_cfm_solve

! **************************************************************************************************
!> \brief Inverts a matrix using LU decomposition. The input matrix will be overwritten.
!> \param matrix     input a general square non-singular matrix, outputs its inverse
!> \param info_out   optional, if present outputs the info from (p)zgetri
!> \author Lianheng Tong
! **************************************************************************************************
   SUBROUTINE cp_cfm_lu_invert(matrix, info_out)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix
      INTEGER, INTENT(OUT), OPTIONAL                     :: info_out

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_lu_invert'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: work
      COMPLEX(KIND=dp), DIMENSION(1)                     :: work1
      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: mat
      INTEGER                                            :: handle, info, lwork, nrows_global
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: ipivot

#if defined(__parallel)
      INTEGER                                            :: liwork
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: iwork
      INTEGER, DIMENSION(1)                              :: iwork1
      INTEGER, DIMENSION(9)                              :: desca
#else
      INTEGER                                            :: lda
#endif

      CALL timeset(routineN, handle)

      mat => matrix%local_data
      nrows_global = matrix%matrix_struct%nrow_global
      CPASSERT(nrows_global == matrix%matrix_struct%ncol_global)
      ALLOCATE (ipivot(nrows_global))

      ! do LU decomposition
#if defined(__parallel)
      desca = matrix%matrix_struct%descriptor
      CALL pzgetrf(nrows_global, nrows_global, &
                   mat(1, 1), 1, 1, desca, ipivot, info)
#else
      lda = SIZE(mat, 1)
      CALL zgetrf(nrows_global, nrows_global, &
                  mat(1, 1), lda, ipivot, info)
#endif
      IF (info /= 0) THEN
         CALL cp_abort(__LOCATION__, "LU decomposition has failed")
      END IF

      ! do inversion
#if defined(__parallel)
      CALL pzgetri(nrows_global, mat(1, 1), 1, 1, desca, &
                   ipivot, work1, -1, iwork1, -1, info)
      lwork = INT(work1(1))
      liwork = INT(iwork1(1))
      ALLOCATE (work(lwork))
      ALLOCATE (iwork(liwork))
      CALL pzgetri(nrows_global, mat(1, 1), 1, 1, desca, &
                   ipivot, work, lwork, iwork, liwork, info)
      DEALLOCATE (iwork)
#else
      CALL zgetri(nrows_global, mat(1, 1), lda, ipivot, work1, -1, info)
      lwork = INT(work1(1))
      ALLOCATE (work(lwork))
      CALL zgetri(nrows_global, mat(1, 1), lda, ipivot, work, lwork, info)
#endif
      DEALLOCATE (work)
      DEALLOCATE (ipivot)

      IF (PRESENT(info_out)) THEN
         info_out = info
      ELSE
         IF (info /= 0) &
            CALL cp_abort(__LOCATION__, "LU inversion has failed")
      END IF

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_lu_invert

! **************************************************************************************************
!> \brief Contract matching distributed columns to obtain the real part of diag(A^H B).
!> \param A left matrix
!> \param B right matrix with the same dimensions as A
!> \param diag replicated result for SIZE(diag) consecutive columns
!> \param first_col first global column to contract (default 1)
!> \note Each rank pairs entries by local index. A and B must use the same BLACS process grid,
!>       block sizes and source process.
! **************************************************************************************************
   SUBROUTINE cp_cfm_contract_AB_diag(A, B, diag, first_col)
      TYPE(cp_cfm_type), INTENT(IN)                      :: A, B
      REAL(KIND=dp), CONTIGUOUS, INTENT(OUT)             :: diag(:)
      INTEGER, INTENT(IN), OPTIONAL                      :: first_col

      INTEGER                                            :: first, i, j, ncol_local, nrow_local
      INTEGER, POINTER                                   :: col_indices(:)

      first = 1
      IF (PRESENT(first_col)) first = first_col
      CPASSERT(first >= 1)
      CPASSERT(SIZE(diag) <= A%matrix_struct%ncol_global - first + 1)
      CPASSERT(cp_fm_struct_equivalent(A%matrix_struct, B%matrix_struct))
      IF (SIZE(diag) == 0) RETURN

      CALL cp_cfm_get_info(A, nrow_local=nrow_local, ncol_local=ncol_local, col_indices=col_indices)
      diag = 0.0_dp
      DO j = 1, ncol_local
         i = col_indices(j) - first + 1
         IF (i < 1 .OR. i > SIZE(diag)) CYCLE
         diag(i) = REAL(DOT_PRODUCT(A%local_data(:nrow_local, j), B%local_data(:nrow_local, j)), dp)
      END DO
      CALL A%matrix_struct%para_env%sum(diag)
   END SUBROUTINE cp_cfm_contract_AB_diag

! **************************************************************************************************
!> \brief By default, returns the trace of matrix_a^T matrix_b, i.e
!>      sum_{i,j}(matrix_a(i,j)*matrix_b(i,j)) .
!> \param matrix_a a complex matrix
!> \param matrix_b another complex matrix
!> \param trace    value of the trace operator
!> \param conjugate_a conjugate the first matrix for a Hermitian Frobenius inner product (default: false)
!> \param local return only the local contribution, leaving the reduction to the caller (default: false)
!> \par History
!>    * 09.2017 created [Sergey Chulkov]
!> \author Sergey Chulkov
!> \note As in cp_fm_trace, each rank pairs entries by local index. Both matrices must use
!>       the same BLACS process grid, block sizes and source process.
! **************************************************************************************************
   SUBROUTINE cp_cfm_trace(matrix_a, matrix_b, trace, conjugate_a, local)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_a, matrix_b
      COMPLEX(KIND=dp), INTENT(OUT)                      :: trace
      LOGICAL, INTENT(IN), OPTIONAL                      :: conjugate_a, local

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_trace'

      INTEGER                                            :: handle, mypcol, myprow, ncol_local, &
                                                            npcol, nprow, nrow_local
      LOGICAL                                            :: reduce
      TYPE(cp_blacs_env_type), POINTER                   :: context

      CALL timeset(routineN, handle)

      context => matrix_a%matrix_struct%context
      myprow = context%mepos(1)
      mypcol = context%mepos(2)
      nprow = context%num_pe(1)
      npcol = context%num_pe(2)

      nrow_local = MIN(matrix_a%matrix_struct%nrow_locals(myprow), matrix_b%matrix_struct%nrow_locals(myprow))
      ncol_local = MIN(matrix_a%matrix_struct%ncol_locals(mypcol), matrix_b%matrix_struct%ncol_locals(mypcol))

      ! compute an accurate dot-product
      trace = accurate_dot_product(matrix_a%local_data(1:nrow_local, 1:ncol_local), &
                                   matrix_b%local_data(1:nrow_local, 1:ncol_local), conjugate_a=conjugate_a)

      reduce = .TRUE.
      IF (PRESENT(local)) reduce = .NOT. local
      IF (reduce) CALL matrix_a%matrix_struct%para_env%sum(trace)

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_trace

! **************************************************************************************************
!> \brief Multiplies in place by a triangular matrix:
!>       matrix_b = alpha op(triangular_matrix) matrix_b
!>      or (if side='R')
!>       matrix_b = alpha matrix_b op(triangular_matrix)
!>      op(triangular_matrix) is:
!>       triangular_matrix (if transa="N" and invert_tr=.false.)
!>       triangular_matrix^T (if transa="T" and invert_tr=.false.)
!>       triangular_matrix^H (if transa="C" and invert_tr=.false.)
!>       triangular_matrix^(-1) (if transa="N" and invert_tr=.true.)
!>       triangular_matrix^(-T) (if transa="T" and invert_tr=.true.)
!>       triangular_matrix^(-H) (if transa="C" and invert_tr=.true.)
!> \param triangular_matrix the triangular matrix that multiplies the other
!> \param matrix_b the matrix that gets multiplied and stores the result
!> \param side on which side of matrix_b stays op(triangular_matrix)
!>        (defaults to 'L')
!> \param transa_tr ...
!> \param invert_tr if the triangular matrix should be inverted
!>        (defaults to false)
!> \param uplo_tr if triangular_matrix is stored in the upper ('U') or
!>        lower ('L') triangle (defaults to 'U')
!> \param unit_diag_tr if the diagonal elements of triangular_matrix should
!>        be assumed to be 1 (defaults to false)
!> \param n_rows the number of rows of the result (defaults to
!>        size(matrix_b,1))
!> \param n_cols the number of columns of the result (defaults to
!>        size(matrix_b,2))
!> \param alpha ...
!> \par History
!>      08.2002 created [fawzi]
!> \author Fawzi Mohamed
!> \note
!>      needs an mpi env
! **************************************************************************************************
   SUBROUTINE cp_cfm_triangular_multiply(triangular_matrix, matrix_b, side, &
                                         transa_tr, invert_tr, uplo_tr, unit_diag_tr, n_rows, n_cols, &
                                         alpha)
      TYPE(cp_cfm_type), INTENT(IN)                      :: triangular_matrix, matrix_b
      CHARACTER, INTENT(IN), OPTIONAL                    :: side, transa_tr
      LOGICAL, INTENT(IN), OPTIONAL                      :: invert_tr
      CHARACTER, INTENT(IN), OPTIONAL                    :: uplo_tr
      LOGICAL, INTENT(IN), OPTIONAL                      :: unit_diag_tr
      INTEGER, INTENT(IN), OPTIONAL                      :: n_rows, n_cols
      COMPLEX(KIND=dp), INTENT(IN), OPTIONAL             :: alpha

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_triangular_multiply'

      CHARACTER                                          :: side_char, transa, unit_diag, uplo
      COMPLEX(KIND=dp)                                   :: al
      INTEGER                                            :: handle, m, n
      LOGICAL                                            :: invert

      CALL timeset(routineN, handle)
      side_char = 'L'
      unit_diag = 'N'
      uplo = 'U'
      transa = 'N'
      invert = .FALSE.
      al = z_one
      CALL cp_cfm_get_info(matrix_b, nrow_global=m, ncol_global=n)
      IF (PRESENT(side)) side_char = side
      IF (PRESENT(invert_tr)) invert = invert_tr
      IF (PRESENT(uplo_tr)) uplo = uplo_tr
      IF (PRESENT(unit_diag_tr)) THEN
         IF (unit_diag_tr) THEN
            unit_diag = 'U'
         ELSE
            unit_diag = 'N'
         END IF
      END IF
      IF (PRESENT(transa_tr)) transa = transa_tr
      IF (PRESENT(alpha)) al = alpha
      IF (PRESENT(n_rows)) m = n_rows
      IF (PRESENT(n_cols)) n = n_cols

      IF (invert) THEN

#if defined(__parallel)
         CALL pztrsm(side_char, uplo, transa, unit_diag, m, n, al, &
                     triangular_matrix%local_data(1, 1), 1, 1, &
                     triangular_matrix%matrix_struct%descriptor, &
                     matrix_b%local_data(1, 1), 1, 1, &
                     matrix_b%matrix_struct%descriptor(1))
#else
         CALL ztrsm(side_char, uplo, transa, unit_diag, m, n, al, &
                    triangular_matrix%local_data(1, 1), &
                    SIZE(triangular_matrix%local_data, 1), &
                    matrix_b%local_data(1, 1), SIZE(matrix_b%local_data, 1))
#endif

      ELSE

#if defined(__parallel)
         CALL pztrmm(side_char, uplo, transa, unit_diag, m, n, al, &
                     triangular_matrix%local_data(1, 1), 1, 1, &
                     triangular_matrix%matrix_struct%descriptor, &
                     matrix_b%local_data(1, 1), 1, 1, &
                     matrix_b%matrix_struct%descriptor(1))
#else
         CALL ztrmm(side_char, uplo, transa, unit_diag, m, n, al, &
                    triangular_matrix%local_data(1, 1), &
                    SIZE(triangular_matrix%local_data, 1), &
                    matrix_b%local_data(1, 1), SIZE(matrix_b%local_data, 1))
#endif

      END IF

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_triangular_multiply

! **************************************************************************************************
!> \brief Inverts a triangular matrix.
!> \param matrix_a ...
!> \param uplo ...
!> \param info_out ...
!> \author MI
! **************************************************************************************************
   SUBROUTINE cp_cfm_triangular_invert(matrix_a, uplo, info_out)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_a
      CHARACTER, INTENT(IN), OPTIONAL                    :: uplo
      INTEGER, INTENT(OUT), OPTIONAL                     :: info_out

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_triangular_invert'

      CHARACTER                                          :: unit_diag, my_uplo
      INTEGER                                            :: handle, info, ncol_global
      COMPLEX(KIND=dp), DIMENSION(:, :), &
         POINTER                               :: a
#if defined(__parallel)
      INTEGER, DIMENSION(9)                              :: desca
#endif

      CALL timeset(routineN, handle)

      unit_diag = 'N'
      my_uplo = 'U'
      IF (PRESENT(uplo)) my_uplo = uplo

      ncol_global = matrix_a%matrix_struct%ncol_global

      a => matrix_a%local_data

#if defined(__parallel)
      desca(:) = matrix_a%matrix_struct%descriptor(:)
      CALL pztrtri(my_uplo, unit_diag, ncol_global, a(1, 1), 1, 1, desca, info)
#else
      CALL ztrtri(my_uplo, unit_diag, ncol_global, a(1, 1), ncol_global, info)
#endif

      IF (PRESENT(info_out)) THEN
         info_out = info
      ELSE
         IF (info /= 0) &
            CALL cp_abort(__LOCATION__, &
                          "triangular invert failed: matrix is not positive definite  or ill-conditioned")
      END IF

      CALL timestop(handle)
   END SUBROUTINE cp_cfm_triangular_invert

! **************************************************************************************************
!> \brief Transposes a BLACS distributed complex matrix.
!> \param matrix    input matrix
!> \param trans     'T' for transpose, 'C' for Hermitian conjugate
!> \param matrixt   output matrix
!> \author Lianheng Tong
! **************************************************************************************************
   SUBROUTINE cp_cfm_transpose(matrix, trans, matrixt)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix
      CHARACTER, INTENT(IN)                              :: trans
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrixt

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_transpose'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: aa, cc
      INTEGER                                            :: handle, ncol_global, nrow_global
#if defined(__parallel)
      INTEGER, DIMENSION(9)                              :: desca, descc
#elif !defined(__MKL)
      INTEGER                                            :: ii, jj
#endif

      CALL timeset(routineN, handle)

      nrow_global = matrix%matrix_struct%nrow_global
      ncol_global = matrix%matrix_struct%ncol_global

      CPASSERT(matrixt%matrix_struct%nrow_global == ncol_global)
      CPASSERT(matrixt%matrix_struct%ncol_global == nrow_global)

      aa => matrix%local_data
      cc => matrixt%local_data

#if defined(__parallel)
      desca = matrix%matrix_struct%descriptor
      descc = matrixt%matrix_struct%descriptor
      SELECT CASE (trans)
      CASE ('T')
         CALL pztranu(nrow_global, ncol_global, &
                      z_one, aa(1, 1), 1, 1, desca, &
                      z_zero, cc(1, 1), 1, 1, descc)
      CASE ('C')
         CALL pztranc(nrow_global, ncol_global, &
                      z_one, aa(1, 1), 1, 1, desca, &
                      z_zero, cc(1, 1), 1, 1, descc)
      CASE DEFAULT
         CPABORT("trans only accepts 'T' or 'C'")
      END SELECT
#elif defined(__MKL)
      CALL mkl_zomatcopy('C', trans, nrow_global, ncol_global, 1.0_dp, aa(1, 1), nrow_global, cc(1, 1), ncol_global)
#else
      SELECT CASE (trans)
      CASE ('T')
         DO jj = 1, ncol_global
            DO ii = 1, nrow_global
               cc(ii, jj) = aa(jj, ii)
            END DO
         END DO
      CASE ('C')
         DO jj = 1, ncol_global
            DO ii = 1, nrow_global
               cc(ii, jj) = CONJG(aa(jj, ii))
            END DO
         END DO
      CASE DEFAULT
         CPABORT("trans only accepts 'T' or 'C'")
      END SELECT
#endif

      CALL timestop(handle)
   END SUBROUTINE cp_cfm_transpose

! **************************************************************************************************
!> \brief Norm of matrix using (p)zlange.
!> \param matrix     input a general matrix
!> \param mode       'M' max abs element value,
!>                   '1' or 'O' one norm, i.e. maximum column sum,
!>                   'I' infinity norm, i.e. maximum row sum,
!>                   'F' or 'E' Frobenius norm, i.e. sqrt of sum of all squares of elements
!> \return the norm according to mode
!> \author Lianheng Tong
! **************************************************************************************************
   FUNCTION cp_cfm_norm(matrix, mode) RESULT(res)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix
      CHARACTER, INTENT(IN)                              :: mode
      REAL(KIND=dp)                                      :: res

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_norm'

      COMPLEX(KIND=dp), DIMENSION(:, :), POINTER         :: aa
      INTEGER                                            :: handle, lwork, ncols, ncols_local, &
                                                            nrows, nrows_local
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: work

#if defined(__parallel)
      INTEGER, DIMENSION(9)                              :: desca
#else
      INTEGER                                            :: lda
#endif

      CALL timeset(routineN, handle)

      CALL cp_cfm_get_info(matrix=matrix, &
                           nrow_global=nrows, &
                           ncol_global=ncols, &
                           nrow_local=nrows_local, &
                           ncol_local=ncols_local)
      aa => matrix%local_data

      SELECT CASE (mode)
      CASE ('M', 'm')
         lwork = 1
      CASE ('1', 'O', 'o')
#if defined(__parallel)
         lwork = ncols_local
#else
         lwork = 1
#endif
      CASE ('I', 'i')
#if defined(__parallel)
         lwork = nrows_local
#else
         lwork = nrows
#endif
      CASE ('F', 'f', 'E', 'e')
         lwork = 1
      CASE DEFAULT
         CPABORT("mode input is not valid")
      END SELECT

      ALLOCATE (work(lwork))

#if defined(__parallel)
      desca = matrix%matrix_struct%descriptor
      res = pzlange(mode, nrows, ncols, aa(1, 1), 1, 1, desca, work)
#else
      lda = SIZE(aa, 1)
      res = zlange(mode, nrows, ncols, aa(1, 1), lda, work)
#endif

      DEALLOCATE (work)
      CALL timestop(handle)
   END FUNCTION cp_cfm_norm

! **************************************************************************************************
!> \brief Applies a planar rotation defined by cs and sn to the i'th and j'th rows.
!> \param matrix ...
!> \param irow ...
!> \param jrow ...
!> \param cs cosine of the rotation angle
!> \param sn sinus of the rotation angle
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE cp_cfm_rot_rows(matrix, irow, jrow, cs, sn)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix
      INTEGER, INTENT(IN)                                :: irow, jrow
      REAL(dp), INTENT(IN)                               :: cs, sn

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_rot_rows'
      INTEGER                                            :: handle, ncol
      COMPLEX(KIND=dp)                                   :: sn_cmplx

#if defined(__parallel)
      INTEGER                                            :: info, lwork
      INTEGER, DIMENSION(9)                              :: desc
      REAL(dp), DIMENSION(:), ALLOCATABLE                :: work
#endif
      CALL timeset(routineN, handle)
      CALL cp_cfm_get_info(matrix, ncol_global=ncol)
      sn_cmplx = CMPLX(sn, 0.0_dp, dp)
#if defined(__parallel)
      IF (1 /= matrix%matrix_struct%context%n_pid) THEN
         lwork = 2*ncol + 1
         ALLOCATE (work(lwork))
         desc(:) = matrix%matrix_struct%descriptor(:)
         info = 0
         CALL pzrot(ncol, &
                    matrix%local_data(1, 1), irow, 1, desc, ncol, &
                    matrix%local_data(1, 1), jrow, 1, desc, ncol, &
                    cs, sn_cmplx, work, lwork, info)
         CPASSERT(info == 0)
         DEALLOCATE (work)
      ELSE
#endif
         CALL zrot(ncol, matrix%local_data(irow, 1), ncol, matrix%local_data(jrow, 1), ncol, cs, sn_cmplx)
#if defined(__parallel)
      END IF
#endif
      CALL timestop(handle)
   END SUBROUTINE cp_cfm_rot_rows

! **************************************************************************************************
!> \brief Applies a planar rotation defined by cs and sn to the i'th and j'th columnns.
!> \param matrix ...
!> \param icol ...
!> \param jcol ...
!> \param cs cosine of the rotation angle
!> \param sn sinus of the rotation angle
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE cp_cfm_rot_cols(matrix, icol, jcol, cs, sn)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix
      INTEGER, INTENT(IN)                                :: icol, jcol
      REAL(dp), INTENT(IN)                               :: cs, sn

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_rot_cols'
      INTEGER                                            :: handle, nrow
      COMPLEX(KIND=dp)                                   :: sn_cmplx

#if defined(__parallel)
      INTEGER                                            :: info, lwork
      INTEGER, DIMENSION(9)                              :: desc
      REAL(dp), DIMENSION(:), ALLOCATABLE                :: work
#endif
      CALL timeset(routineN, handle)
      CALL cp_cfm_get_info(matrix, nrow_global=nrow)
      sn_cmplx = CMPLX(sn, 0.0_dp, dp)
#if defined(__parallel)
      IF (1 /= matrix%matrix_struct%context%n_pid) THEN
         lwork = 2*nrow + 1
         ALLOCATE (work(lwork))
         desc(:) = matrix%matrix_struct%descriptor(:)
         info = 0
         CALL pzrot(nrow, &
                    matrix%local_data(1, 1), 1, icol, desc, 1, &
                    matrix%local_data(1, 1), 1, jcol, desc, 1, &
                    cs, sn_cmplx, work, lwork, info)
         CPASSERT(info == 0)
         DEALLOCATE (work)
      ELSE
#endif
         CALL zrot(nrow, matrix%local_data(1, icol), 1, matrix%local_data(1, jcol), 1, cs, sn_cmplx)
#if defined(__parallel)
      END IF
#endif
      CALL timestop(handle)
   END SUBROUTINE cp_cfm_rot_cols

! **************************************************************************************************
!> \brief ...
!> \param matrix ...
!> \param workspace ...
!> \param uplo triangular format; defaults to 'U'
!> \par History
!>      12.2024 Added optional workspace as input [Rocco Meli]
!> \author Jan Wilhelm
! **************************************************************************************************
   SUBROUTINE cp_cfm_uplo_to_full(matrix, workspace, uplo)

      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix
      TYPE(cp_cfm_type), INTENT(IN), OPTIONAL            :: workspace
      CHARACTER, INTENT(IN), OPTIONAL                    :: uplo

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_uplo_to_full'

      CHARACTER                                          :: myuplo
      INTEGER                                            :: handle, i_global, iiB, j_global, jjB, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      TYPE(cp_cfm_type)                                  :: work

      CALL timeset(routineN, handle)

      IF (.NOT. PRESENT(workspace)) THEN
         CALL cp_cfm_create(work, matrix%matrix_struct)
      ELSE
         work = workspace
      END IF

      myuplo = 'U'
      IF (PRESENT(uplo)) myuplo = uplo

      ! get info of fm_mat_Q
      CALL cp_cfm_get_info(matrix=matrix, &
                           nrow_local=nrow_local, &
                           ncol_local=ncol_local, &
                           row_indices=row_indices, &
                           col_indices=col_indices)

      DO jjB = 1, ncol_local
         j_global = col_indices(jjB)
         DO iiB = 1, nrow_local
            i_global = row_indices(iiB)
            IF (MERGE(j_global < i_global, j_global > i_global, (myuplo == "U") .OR. (myuplo == "u"))) THEN
               matrix%local_data(iiB, jjB) = z_zero
            ELSE IF (j_global == i_global) THEN
               matrix%local_data(iiB, jjB) = matrix%local_data(iiB, jjB)/(2.0_dp, 0.0_dp)
            END IF
         END DO
      END DO

      CALL cp_cfm_transpose(matrix, 'C', work)

      CALL cp_cfm_scale_and_add(z_one, matrix, z_one, work)

      IF (.NOT. PRESENT(workspace)) THEN
         CALL cp_cfm_release(work)
      END IF

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_uplo_to_full

! **************************************************************************************************
!> \brief Replaces a complex matrix by its Hermitian part, matrix = (matrix + matrix^H)/2.
!> \param matrix square matrix, overwritten by its Hermitian part
!> \param workspace matrix of the same structure, overwritten by matrix^H
! **************************************************************************************************
   SUBROUTINE cp_cfm_hermitian_part(matrix, workspace)

      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix, workspace

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_hermitian_part'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL cp_cfm_transpose(matrix, 'C', workspace)
      CALL cp_cfm_scale_and_add(CMPLX(0.5_dp, 0.0_dp, KIND=dp), matrix, &
                                CMPLX(0.5_dp, 0.0_dp, KIND=dp), workspace)

      CALL timestop(handle)

   END SUBROUTINE cp_cfm_hermitian_part

! **************************************************************************************************
!> \brief find the norm of each column norm_{j}= sqrt( \sum_{i} A_{ij}*conjg(A_{ij}) )
!>        Complex-valued mirror of cp_fm_vectorsnorm.
!> \param matrix ...
!> \param norm_array ...
!> \param squared return squared norms instead (default: false)
! **************************************************************************************************
   SUBROUTINE cp_cfm_vectorsnorm(matrix, norm_array, squared)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: norm_array
      LOGICAL, INTENT(IN), OPTIONAL                      :: squared

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_cfm_vectorsnorm'

      INTEGER                                            :: handle, i, j, ncol_local, nrow_local

!$    INTEGER                                            :: nworkers
      INTEGER, DIMENSION(:), POINTER                     :: col_indices
      LOGICAL                                            :: take_sqrt
      REAL(KIND=dp)                                      :: norm_sq
      COMPLEX(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: local_data

      CALL timeset(routineN, handle)

      local_data => matrix%local_data
      CALL cp_cfm_get_info(matrix, col_indices=col_indices, nrow_local=nrow_local, &
                           ncol_local=ncol_local)

      norm_array = 0.0_dp
      ! Own whole columns and keep at least 8192 elements per worker to amortize team startup.
!$    nworkers = MAX(1, MIN(omp_get_max_threads(), ncol_local))
!$    nworkers = MAX(1, MIN(nworkers, (nrow_local*ncol_local + 1)/8192))
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
!$OMP SHARED(local_data, col_indices, nrow_local, ncol_local, norm_array) PRIVATE(i, j, norm_sq) &
!$OMP NUM_THREADS(nworkers) IF(nworkers > 1)
      DO j = 1, ncol_local
         norm_sq = 0.0_dp
!$OMP SIMD REDUCTION(+:norm_sq)
         DO i = 1, nrow_local
            norm_sq = norm_sq + REAL(local_data(i, j), KIND=dp)**2 + AIMAG(local_data(i, j))**2
         END DO
!$OMP END SIMD
         norm_array(col_indices(j)) = norm_sq
      END DO
!$OMP END PARALLEL DO
      CALL matrix%matrix_struct%para_env%sum(norm_array)
      take_sqrt = .TRUE.
      IF (PRESENT(squared)) take_sqrt = .NOT. squared
      IF (take_sqrt) norm_array = SQRT(norm_array)

      CALL timestop(handle)
   END SUBROUTINE cp_cfm_vectorsnorm

! **************************************************************************************************
!> \brief Adds a scalar to the diagonal of a distributed complex full matrix.
!> \param matrix input/output matrix
!> \param alpha scalar added to each diagonal element
!> \param n_active optional number of physical rows/columns
! **************************************************************************************************
   SUBROUTINE cp_cfm_add_on_diag(matrix, alpha, n_active)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix
      COMPLEX(KIND=dp), INTENT(IN)                       :: alpha
      INTEGER, INTENT(IN), OPTIONAL                      :: n_active

      INTEGER                                            :: i_global, n_diag, ncol_global, &
                                                            nrow_global
#if defined(__parallel)
      INTEGER                                            :: icol_local, ipcol, iprow, irow, irow_local, &
                                                            mypcol, myprow, npcol, nprow, nrow_local
      INTEGER, DIMENSION(9)                              :: desca
      INTEGER, DIMENSION(:), POINTER                     :: row_indices
      TYPE(cp_blacs_env_type), POINTER                   :: context
#endif

      CALL cp_cfm_get_info(matrix, nrow_global=nrow_global, ncol_global=ncol_global)

      n_diag = MIN(nrow_global, ncol_global)
      IF (PRESENT(n_active)) n_diag = n_active
      CPASSERT(n_diag >= 0 .AND. n_diag <= MIN(nrow_global, ncol_global))

#if defined(__parallel)
      CALL cp_cfm_get_info(matrix, nrow_local=nrow_local, row_indices=row_indices)
      context => matrix%matrix_struct%context
      myprow = context%mepos(1)
      mypcol = context%mepos(2)
      nprow = context%num_pe(1)
      npcol = context%num_pe(2)
      desca(:) = matrix%matrix_struct%descriptor(:)

      DO irow = 1, nrow_local
         i_global = row_indices(irow)
         IF (i_global > n_diag) EXIT
         CALL infog2l(i_global, i_global, desca, nprow, npcol, myprow, mypcol, &
                      irow_local, icol_local, iprow, ipcol)
         IF ((iprow == myprow) .AND. (ipcol == mypcol)) THEN
            matrix%local_data(irow_local, icol_local) = matrix%local_data(irow_local, icol_local) + alpha
         END IF
      END DO
#else
      DO i_global = 1, n_diag
         matrix%local_data(i_global, i_global) = matrix%local_data(i_global, i_global) + alpha
      END DO
#endif

   END SUBROUTINE cp_cfm_add_on_diag

! **************************************************************************************************
!> \brief returns the diagonal of a complex full matrix: diag(i)= A_{ii}.
!>        Each diagonal entry is owned by one process. The sum over the
!>        process grid collects the entries.
!> \param matrix ...
!> \param diag ...
!> \param n_active optional number of leading diagonal elements to return
! **************************************************************************************************
   SUBROUTINE cp_cfm_get_diag(matrix, diag, n_active)
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(OUT)        :: diag
      INTEGER, INTENT(IN), OPTIONAL                      :: n_active

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_cfm_get_diag'

      INTEGER                                            :: handle, i_global, n_diag, ncol_global, &
                                                            nrow_global
#if defined(__parallel)
      INTEGER                                            :: icol_local, ipcol, iprow, irow, irow_local, &
                                                            mypcol, myprow, npcol, nprow, nrow_local
      INTEGER, DIMENSION(9)                              :: desca
      INTEGER, DIMENSION(:), POINTER                     :: row_indices
      TYPE(cp_blacs_env_type), POINTER                   :: context
#endif

      CALL timeset(routineN, handle)

      CALL cp_cfm_get_info(matrix, nrow_global=nrow_global, ncol_global=ncol_global)

      n_diag = MIN(nrow_global, ncol_global)
      IF (PRESENT(n_active)) n_diag = n_active
      CPASSERT(n_diag >= 0 .AND. n_diag <= MIN(nrow_global, ncol_global))
      CPASSERT(SIZE(diag) >= n_diag)

      diag = z_zero
#if defined(__parallel)
      CALL cp_cfm_get_info(matrix, nrow_local=nrow_local, row_indices=row_indices)
      context => matrix%matrix_struct%context
      myprow = context%mepos(1)
      mypcol = context%mepos(2)
      nprow = context%num_pe(1)
      npcol = context%num_pe(2)
      desca(:) = matrix%matrix_struct%descriptor(:)

      DO irow = 1, nrow_local
         i_global = row_indices(irow)
         IF (i_global > n_diag) EXIT
         CALL infog2l(i_global, i_global, desca, nprow, npcol, myprow, mypcol, &
                      irow_local, icol_local, iprow, ipcol)
         IF ((iprow == myprow) .AND. (ipcol == mypcol)) THEN
            diag(i_global) = matrix%local_data(irow_local, icol_local)
         END IF
      END DO
#else
      DO i_global = 1, n_diag
         diag(i_global) = matrix%local_data(i_global, i_global)
      END DO
#endif
      CALL matrix%matrix_struct%para_env%sum(diag)

      CALL timestop(handle)
   END SUBROUTINE cp_cfm_get_diag

END MODULE cp_cfm_basic_linalg
