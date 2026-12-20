!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief basic linear algebra operations for full matrixes
!> \par History
!>      08.2002 splitted out of qs_blacs [fawzi]
!> \author Fawzi Mohamed
! **************************************************************************************************
MODULE parallel_gemm_api
   USE ISO_C_BINDING,                   ONLY: C_CHAR,&
                                              C_DOUBLE,&
                                              C_INT,&
                                              C_LOC,&
                                              C_PTR
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_gemm
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_release,&
                                              cp_cfm_type
   USE cp_fm_basic_linalg,              ONLY: cp_fm_gemm
   USE cp_fm_struct,                    ONLY: cp_fm_struct_equivalent
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_get_mm_type,&
                                              cp_fm_release,&
                                              cp_fm_set_all_submatrix,&
                                              cp_fm_type
   USE input_constants,                 ONLY: do_cosma,&
                                              do_scalapack
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE offload_api,                     ONLY: offload_activate_chosen_device
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'parallel_gemm_api'

   PUBLIC :: cfm_contract_ABA, contract_AB_diag, contract_ABA_diag, fm_contract_ABA, parallel_gemm

   INTERFACE parallel_gemm
      MODULE PROCEDURE parallel_gemm_fm
      MODULE PROCEDURE parallel_gemm_cfm
   END INTERFACE parallel_gemm

   INTERFACE contract_AB_diag
      MODULE PROCEDURE fm_contract_AB_diag, cfm_contract_AB_diag
   END INTERFACE contract_AB_diag

   INTERFACE contract_ABA_diag
      MODULE PROCEDURE fm_contract_ABA_diag, cfm_contract_ABA_diag
   END INTERFACE contract_ABA_diag

   INTERFACE fm_contract_ABA
      MODULE PROCEDURE fm_contract_ABA, fm_contract_ABA_set
   END INTERFACE fm_contract_ABA

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param transa ...
!> \param transb ...
!> \param m ...
!> \param n ...
!> \param k ...
!> \param alpha ...
!> \param matrix_a ...
!> \param matrix_b ...
!> \param beta ...
!> \param matrix_c ...
!> \param a_first_col ...
!> \param a_first_row ...
!> \param b_first_col ...
!> \param b_first_row ...
!> \param c_first_col ...
!> \param c_first_row ...
! **************************************************************************************************
   SUBROUTINE parallel_gemm_fm(transa, transb, m, n, k, alpha, matrix_a, matrix_b, beta, &
                               matrix_c, a_first_col, a_first_row, b_first_col, b_first_row, &
                               c_first_col, c_first_row)
      CHARACTER(LEN=1), INTENT(IN)                       :: transa, transb
      INTEGER, INTENT(IN)                                :: m, n, k
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix_a, matrix_b
      REAL(KIND=dp), INTENT(IN)                          :: beta
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix_c
      INTEGER, INTENT(IN), OPTIONAL                      :: a_first_col, a_first_row, b_first_col, &
                                                            b_first_row, c_first_col, c_first_row

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'parallel_gemm_fm'

      INTEGER                                            :: cfc, cfr, handle, my_multi

      MARK_USED(cfc)
      MARK_USED(cfr)

      my_multi = cp_fm_get_mm_type()

      SELECT CASE (my_multi)
      CASE (do_scalapack)
         CALL timeset(routineN//"_gemm", handle)
         CALL cp_fm_gemm(transa, transb, m, n, k, alpha, matrix_a, matrix_b, beta, matrix_c, &
                         a_first_col=a_first_col, &
                         a_first_row=a_first_row, &
                         b_first_col=b_first_col, &
                         b_first_row=b_first_row, &
                         c_first_col=c_first_col, &
                         c_first_row=c_first_row)
      CASE (do_cosma)
#if defined(__COSMA)
         CALL timeset(routineN//"_cosma", handle)
         !> This seems not to be correct in COSMA! See BLAS definition:
         !>           On entry,  BETA  specifies the scalar  beta.  When  BETA  is
         !>           supplied as zero then C need not be set on input.
         IF (beta == 0.0_dp) THEN
            cfr = 1
            cfc = 1
            IF (PRESENT(c_first_row)) cfr = c_first_row
            IF (PRESENT(c_first_col)) cfc = c_first_col
            CALL cp_fm_set_all_submatrix(matrix_c, 0.0_dp, cfr, cfc, m, n)
         END IF
         CALL offload_activate_chosen_device()
         CALL cosma_pdgemm(transa=transa, transb=transb, m=m, n=n, k=k, alpha=alpha, &
                           matrix_a=matrix_a, matrix_b=matrix_b, beta=beta, matrix_c=matrix_c, &
                           a_first_col=a_first_col, &
                           a_first_row=a_first_row, &
                           b_first_col=b_first_col, &
                           b_first_row=b_first_row, &
                           c_first_col=c_first_col, &
                           c_first_row=c_first_row)
#else
         CPABORT("CP2K compiled without the COSMA library.")
#endif
      END SELECT
      CALL timestop(handle)

   END SUBROUTINE parallel_gemm_fm

! **************************************************************************************************
!> \brief ...
!> \param transa ...
!> \param transb ...
!> \param m ...
!> \param n ...
!> \param k ...
!> \param alpha ...
!> \param matrix_a ...
!> \param matrix_b ...
!> \param beta ...
!> \param matrix_c ...
!> \param a_first_col ...
!> \param a_first_row ...
!> \param b_first_col ...
!> \param b_first_row ...
!> \param c_first_col ...
!> \param c_first_row ...
! **************************************************************************************************
   SUBROUTINE parallel_gemm_cfm(transa, transb, m, n, k, alpha, matrix_a, matrix_b, beta, &
                                matrix_c, a_first_col, a_first_row, b_first_col, b_first_row, &
                                c_first_col, c_first_row)
      CHARACTER(LEN=1), INTENT(IN)                       :: transa, transb
      INTEGER, INTENT(IN)                                :: m, n, k
      COMPLEX(KIND=dp), INTENT(IN)                       :: alpha
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_a, matrix_b
      COMPLEX(KIND=dp), INTENT(IN)                       :: beta
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: matrix_c
      INTEGER, INTENT(IN), OPTIONAL                      :: a_first_col, a_first_row, b_first_col, &
                                                            b_first_row, c_first_col, c_first_row

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'parallel_gemm_cfm'

      INTEGER                                            :: handle, handle1, my_multi

      CALL timeset(routineN, handle)

      my_multi = cp_fm_get_mm_type()

      SELECT CASE (my_multi)
      CASE (do_scalapack)
         CALL timeset(routineN//"_gemm", handle1)
         CALL cp_cfm_gemm(transa, transb, m, n, k, alpha, matrix_a, matrix_b, beta, matrix_c, &
                          a_first_col=a_first_col, &
                          a_first_row=a_first_row, &
                          b_first_col=b_first_col, &
                          b_first_row=b_first_row, &
                          c_first_col=c_first_col, &
                          c_first_row=c_first_row)
         CALL timestop(handle1)
      CASE (do_cosma)
#if defined(__COSMA)
         CALL timeset(routineN//"_cosma", handle1)
         CALL offload_activate_chosen_device()
         CALL cosma_pzgemm(transa=transa, transb=transb, m=m, n=n, k=k, alpha=alpha, &
                           matrix_a=matrix_a, matrix_b=matrix_b, beta=beta, matrix_c=matrix_c, &
                           a_first_col=a_first_col, &
                           a_first_row=a_first_row, &
                           b_first_col=b_first_col, &
                           b_first_row=b_first_row, &
                           c_first_col=c_first_col, &
                           c_first_row=c_first_row)
         CALL timestop(handle1)
#else
         CPABORT("CP2K compiled without the COSMA library.")
#endif
      END SELECT
      CALL timestop(handle)

   END SUBROUTINE parallel_gemm_cfm

! **************************************************************************************************
!> \brief Computes A^T B A for square matrices: A, B and C are n x n matrices with the same
!>        layout. A rectangular A (n x m, with B n x n and C m x m) is not supported.
!> \param matrix_A left and right matrix A (n x n)
!> \param matrix_B input matrix B (n x n); overwritten by A^T B A if matrix_C is absent
!> \param matrix_C optional output matrix C = A^T B A (n x n)
!> \param workspace optional reusable scratch matrix with the same layout as A;
!>        its contents are overwritten and it must not alias the input or output matrices
! **************************************************************************************************
   SUBROUTINE fm_contract_ABA(matrix_A, matrix_B, matrix_C, workspace)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix_A
      TYPE(cp_fm_type), INTENT(INOUT)                    :: matrix_B
      TYPE(cp_fm_type), INTENT(INOUT), OPTIONAL          :: matrix_C, workspace

      INTEGER                                            :: ncol, nrow
      LOGICAL                                            :: compatible_workspace
      TYPE(cp_fm_type)                                   :: work

      CPASSERT(ASSOCIATED(matrix_A%matrix_struct))
      CPASSERT(ASSOCIATED(matrix_B%matrix_struct))
      CALL cp_fm_get_info(matrix_A, nrow_global=nrow, ncol_global=ncol)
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
         CALL cp_fm_create(work, matrix_A%matrix_struct)
      END IF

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

      IF (.NOT. PRESENT(workspace)) CALL cp_fm_release(work)

   END SUBROUTINE fm_contract_ABA

! **************************************************************************************************
!> \brief Computes A^T B_i A for a set of square matrices B_i: A, B_i and C_i are n x n matrices
!>        with the same layout, as in fm_contract_ABA.
!> \param matrix_A left and right matrix A (n x n)
!> \param matrix_B input matrices B_i (n x n); overwritten by A^T B_i A if matrix_C is absent
!> \param matrix_C optional output matrices C_i = A^T B_i A (n x n), as many as matrices B_i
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
         IF (PRESENT(matrix_C)) THEN
            CALL fm_contract_ABA(matrix_A, matrix_B(i), matrix_C(i), workspace=work)
         ELSE
            CALL fm_contract_ABA(matrix_A, matrix_B(i), workspace=work)
         END IF
      END DO

      CALL cp_fm_release(work)

   END SUBROUTINE fm_contract_ABA_set

! **************************************************************************************************
!> \brief Computes A^H B A for square complex matrices: A, B and C are n x n matrices with the same
!>        layout. A rectangular A (n x m, with B n x n and C m x m) is not supported.
!> \param matrix_A left and right matrix A (n x n); H denotes its Hermitian transpose
!> \param matrix_B input matrix B (n x n); overwritten by A^H B A if matrix_C is absent
!> \param matrix_C optional output matrix C = A^H B A (n x n)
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
!> \brief Contract matching distributed columns to obtain the real part of diag(A^T B).
!> \param A left matrix
!> \param B right matrix with the same layout as A
!> \param diag replicated result for SIZE(diag) consecutive columns
!> \param first_col first global column to contract (default 1)
! **************************************************************************************************
   SUBROUTINE fm_contract_AB_diag(A, B, diag, first_col)
      TYPE(cp_fm_type), INTENT(IN)                       :: A, B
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

      CALL cp_fm_get_info(A, nrow_local=nrow_local, ncol_local=ncol_local, col_indices=col_indices)
      diag = 0.0_dp
      DO j = 1, ncol_local
         i = col_indices(j) - first + 1
         IF (i < 1 .OR. i > SIZE(diag)) CYCLE
         diag(i) = DOT_PRODUCT(A%local_data(:nrow_local, j), B%local_data(:nrow_local, j))
      END DO
      CALL A%matrix_struct%para_env%sum(diag)
   END SUBROUTINE fm_contract_AB_diag

! **************************************************************************************************
!> \brief Contract matching distributed columns to obtain the real part of diag(A^H B).
!> \param A left matrix
!> \param B right matrix with the same layout as A
!> \param diag replicated result for SIZE(diag) consecutive columns
!> \param first_col first global column to contract (default 1)
! **************************************************************************************************
   SUBROUTINE cfm_contract_AB_diag(A, B, diag, first_col)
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
   END SUBROUTINE cfm_contract_AB_diag

! **************************************************************************************************
!> \brief Compute the real part of diag(A^T B A) for a range of columns of A.
!> \param A coefficient matrix (m x n)
!> \param B operator (m x m)
!> \param diag replicated result for SIZE(diag) consecutive columns
!> \param work separate matrix with the layout of A, receives B A in the selected columns
!> \param first_col first global column to contract (default 1)
! **************************************************************************************************
   SUBROUTINE fm_contract_ABA_diag(A, B, diag, work, first_col)
      TYPE(cp_fm_type), INTENT(IN)                       :: A, B
      REAL(KIND=dp), CONTIGUOUS, INTENT(OUT)             :: diag(:)
      TYPE(cp_fm_type), INTENT(INOUT)                    :: work
      INTEGER, INTENT(IN), OPTIONAL                      :: first_col

      INTEGER                                            :: first, m, n

      m = A%matrix_struct%nrow_global
      n = SIZE(diag)
      first = 1
      IF (PRESENT(first_col)) first = first_col
      CPASSERT(first >= 1)
      CPASSERT(n <= A%matrix_struct%ncol_global - first + 1)
      CPASSERT(B%matrix_struct%nrow_global == m)
      CPASSERT(B%matrix_struct%ncol_global == m)
      CPASSERT(cp_fm_struct_equivalent(A%matrix_struct, work%matrix_struct))
      CPASSERT(.NOT. ASSOCIATED(work%local_data, A%local_data))
      CPASSERT(.NOT. ASSOCIATED(work%local_data, B%local_data))
      IF (n == 0) RETURN

      CALL parallel_gemm('N', 'N', m, n, m, 1.0_dp, B, A, 0.0_dp, work, b_first_col=first, c_first_col=first)
      CALL contract_AB_diag(A, work, diag, first)
   END SUBROUTINE fm_contract_ABA_diag

! **************************************************************************************************
!> \brief Compute the real part of diag(A^H B A) for a range of columns of A.
!> \param A coefficient matrix (m x n)
!> \param B operator (m x m)
!> \param diag replicated result for SIZE(diag) consecutive columns
!> \param work separate matrix with the layout of A, receives B A in the selected columns
!> \param first_col first global column to contract (default 1)
! **************************************************************************************************
   SUBROUTINE cfm_contract_ABA_diag(A, B, diag, work, first_col)
      TYPE(cp_cfm_type), INTENT(IN)                      :: A, B
      REAL(KIND=dp), CONTIGUOUS, INTENT(OUT)             :: diag(:)
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: work
      INTEGER, INTENT(IN), OPTIONAL                      :: first_col

      INTEGER                                            :: first, m, n

      m = A%matrix_struct%nrow_global
      n = SIZE(diag)
      first = 1
      IF (PRESENT(first_col)) first = first_col
      CPASSERT(first >= 1)
      CPASSERT(n <= A%matrix_struct%ncol_global - first + 1)
      CPASSERT(B%matrix_struct%nrow_global == m)
      CPASSERT(B%matrix_struct%ncol_global == m)
      CPASSERT(cp_fm_struct_equivalent(A%matrix_struct, work%matrix_struct))
      CPASSERT(.NOT. ASSOCIATED(work%local_data, A%local_data))
      CPASSERT(.NOT. ASSOCIATED(work%local_data, B%local_data))
      IF (n == 0) RETURN

      CALL parallel_gemm('N', 'N', m, n, m, z_one, B, A, z_zero, work, b_first_col=first, c_first_col=first)
      CALL contract_AB_diag(A, work, diag, first)
   END SUBROUTINE cfm_contract_ABA_diag

#if defined(__COSMA)
! **************************************************************************************************
!> \brief Fortran wrapper for cosma_pdgemm.
!> \param transa ...
!> \param transb ...
!> \param m ...
!> \param n ...
!> \param k ...
!> \param alpha ...
!> \param matrix_a ...
!> \param matrix_b ...
!> \param beta ...
!> \param matrix_c ...
!> \param a_first_col ...
!> \param a_first_row ...
!> \param b_first_col ...
!> \param b_first_row ...
!> \param c_first_col ...
!> \param c_first_row ...
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE cosma_pdgemm(transa, transb, m, n, k, alpha, matrix_a, matrix_b, beta, matrix_c, &
                           a_first_col, a_first_row, b_first_col, b_first_row, &
                           c_first_col, c_first_row)
      CHARACTER(LEN=1), INTENT(IN)                       :: transa, transb
      INTEGER, INTENT(IN)                                :: m, n, k
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix_a, matrix_b
      REAL(KIND=dp), INTENT(IN)                          :: beta
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix_c
      INTEGER, INTENT(IN), OPTIONAL                      :: a_first_col, a_first_row, b_first_col, &
                                                            b_first_row, c_first_col, c_first_row

      INTEGER                                            :: i_a, i_b, i_c, j_a, j_b, j_c
      INTERFACE
         SUBROUTINE cosma_pdgemm_c(transa, transb, m, n, k, alpha, a, ia, ja, desca, &
                                   b, ib, jb, descb, beta, c, ic, jc, descc) &
            BIND(C, name="cosma_pdgemm")
            IMPORT :: C_PTR, C_INT, C_DOUBLE, C_CHAR
            CHARACTER(KIND=C_CHAR)                    :: transa
            CHARACTER(KIND=C_CHAR)                    :: transb
            INTEGER(KIND=C_INT)                       :: m
            INTEGER(KIND=C_INT)                       :: n
            INTEGER(KIND=C_INT)                       :: k
            REAL(KIND=C_DOUBLE)                       :: alpha
            TYPE(C_PTR), VALUE                        :: a
            INTEGER(KIND=C_INT)                       :: ia
            INTEGER(KIND=C_INT)                       :: ja
            TYPE(C_PTR), VALUE                        :: desca
            TYPE(C_PTR), VALUE                        :: b
            INTEGER(KIND=C_INT)                       :: ib
            INTEGER(KIND=C_INT)                       :: jb
            TYPE(C_PTR), VALUE                        :: descb
            REAL(KIND=C_DOUBLE)                       :: beta
            TYPE(C_PTR), VALUE                        :: c
            INTEGER(KIND=C_INT)                       :: ic
            INTEGER(KIND=C_INT)                       :: jc
            TYPE(C_PTR), VALUE                        :: descc
         END SUBROUTINE cosma_pdgemm_c
      END INTERFACE

      IF (PRESENT(a_first_row)) THEN
         i_a = a_first_row
      ELSE
         i_a = 1
      END IF
      IF (PRESENT(a_first_col)) THEN
         j_a = a_first_col
      ELSE
         j_a = 1
      END IF
      IF (PRESENT(b_first_row)) THEN
         i_b = b_first_row
      ELSE
         i_b = 1
      END IF
      IF (PRESENT(b_first_col)) THEN
         j_b = b_first_col
      ELSE
         j_b = 1
      END IF
      IF (PRESENT(c_first_row)) THEN
         i_c = c_first_row
      ELSE
         i_c = 1
      END IF
      IF (PRESENT(c_first_col)) THEN
         j_c = c_first_col
      ELSE
         j_c = 1
      END IF

      CALL cosma_pdgemm_c(transa=transa, transb=transb, m=m, n=n, k=k, &
                          alpha=alpha, &
                          a=C_LOC(matrix_a%local_data(1, 1)), ia=i_a, ja=j_a, &
                          desca=C_LOC(matrix_a%matrix_struct%descriptor(1)), &
                          b=C_LOC(matrix_b%local_data(1, 1)), ib=i_b, jb=j_b, &
                          descb=C_LOC(matrix_b%matrix_struct%descriptor(1)), &
                          beta=beta, &
                          c=C_LOC(matrix_c%local_data(1, 1)), ic=i_c, jc=j_c, &
                          descc=C_LOC(matrix_c%matrix_struct%descriptor(1)))

   END SUBROUTINE cosma_pdgemm

! **************************************************************************************************
!> \brief Fortran wrapper for cosma_pdgemm.
!> \param transa ...
!> \param transb ...
!> \param m ...
!> \param n ...
!> \param k ...
!> \param alpha ...
!> \param matrix_a ...
!> \param matrix_b ...
!> \param beta ...
!> \param matrix_c ...
!> \param a_first_col ...
!> \param a_first_row ...
!> \param b_first_col ...
!> \param b_first_row ...
!> \param c_first_col ...
!> \param c_first_row ...
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE cosma_pzgemm(transa, transb, m, n, k, alpha, matrix_a, matrix_b, beta, matrix_c, &
                           a_first_col, a_first_row, b_first_col, b_first_row, &
                           c_first_col, c_first_row)
      CHARACTER(LEN=1), INTENT(IN)                       :: transa, transb
      INTEGER, INTENT(IN)                                :: m, n, k
      COMPLEX(KIND=dp), INTENT(IN)                       :: alpha
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_a, matrix_b
      COMPLEX(KIND=dp), INTENT(IN)                       :: beta
      TYPE(cp_cfm_type), INTENT(IN)                      :: matrix_c
      INTEGER, INTENT(IN), OPTIONAL                      :: a_first_col, a_first_row, b_first_col, &
                                                            b_first_row, c_first_col, c_first_row

      INTEGER                                            :: i_a, i_b, i_c, j_a, j_b, j_c
      REAL(KIND=dp), DIMENSION(2), TARGET                :: alpha_t, beta_t
      INTERFACE
         SUBROUTINE cosma_pzgemm_c(transa, transb, m, n, k, alpha, a, ia, ja, desca, &
                                   b, ib, jb, descb, beta, c, ic, jc, descc) &
            BIND(C, name="cosma_pzgemm")
            IMPORT :: C_PTR, C_INT, C_CHAR
            CHARACTER(KIND=C_CHAR)                    :: transa
            CHARACTER(KIND=C_CHAR)                    :: transb
            INTEGER(KIND=C_INT)                       :: m
            INTEGER(KIND=C_INT)                       :: n
            INTEGER(KIND=C_INT)                       :: k
            TYPE(C_PTR), VALUE                        :: alpha
            TYPE(C_PTR), VALUE                        :: a
            INTEGER(KIND=C_INT)                       :: ia
            INTEGER(KIND=C_INT)                       :: ja
            TYPE(C_PTR), VALUE                        :: desca
            TYPE(C_PTR), VALUE                        :: b
            INTEGER(KIND=C_INT)                       :: ib
            INTEGER(KIND=C_INT)                       :: jb
            TYPE(C_PTR), VALUE                        :: descb
            TYPE(C_PTR), VALUE                        :: beta
            TYPE(C_PTR), VALUE                        :: c
            INTEGER(KIND=C_INT)                       :: ic
            INTEGER(KIND=C_INT)                       :: jc
            TYPE(C_PTR), VALUE                        :: descc
         END SUBROUTINE cosma_pzgemm_c
      END INTERFACE

      IF (PRESENT(a_first_row)) THEN
         i_a = a_first_row
      ELSE
         i_a = 1
      END IF
      IF (PRESENT(a_first_col)) THEN
         j_a = a_first_col
      ELSE
         j_a = 1
      END IF
      IF (PRESENT(b_first_row)) THEN
         i_b = b_first_row
      ELSE
         i_b = 1
      END IF
      IF (PRESENT(b_first_col)) THEN
         j_b = b_first_col
      ELSE
         j_b = 1
      END IF
      IF (PRESENT(c_first_row)) THEN
         i_c = c_first_row
      ELSE
         i_c = 1
      END IF
      IF (PRESENT(c_first_col)) THEN
         j_c = c_first_col
      ELSE
         j_c = 1
      END IF

      alpha_t(1) = REAL(alpha, KIND=dp)
      alpha_t(2) = REAL(AIMAG(alpha), KIND=dp)
      beta_t(1) = REAL(beta, KIND=dp)
      beta_t(2) = REAL(AIMAG(beta), KIND=dp)

      CALL cosma_pzgemm_c(transa=transa, transb=transb, m=m, n=n, k=k, &
                          alpha=C_LOC(alpha_t), &
                          a=C_LOC(matrix_a%local_data(1, 1)), ia=i_a, ja=j_a, &
                          desca=C_LOC(matrix_a%matrix_struct%descriptor(1)), &
                          b=C_LOC(matrix_b%local_data(1, 1)), ib=i_b, jb=j_b, &
                          descb=C_LOC(matrix_b%matrix_struct%descriptor(1)), &
                          beta=C_LOC(beta_t), &
                          c=C_LOC(matrix_c%local_data(1, 1)), ic=i_c, jc=j_c, &
                          descc=C_LOC(matrix_c%matrix_struct%descriptor(1)))

   END SUBROUTINE cosma_pzgemm
#endif

END MODULE parallel_gemm_api
