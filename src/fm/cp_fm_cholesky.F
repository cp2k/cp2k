!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief various cholesky decomposition related routines
!> \par History
!>      09.2002 created [fawzi]
!> \author Fawzi Mohamed
! **************************************************************************************************
MODULE cp_fm_cholesky
   USE cp_cfm_elpa,                     ONLY: cp_cfm_elpa_cholesky_finalize,&
                                              set_elpa_c_kernel
   USE cp_dlaf_utils_api,               ONLY: cp_dlaf_create_grid,&
                                              cp_dlaf_initialize
   USE cp_fm_basic_linalg,              ONLY: cp_fm_uplo_to_full
   USE cp_fm_dlaf_api,                  ONLY: cp_pdpotrf_dlaf,&
                                              cp_pdpotri_dlaf
   USE cp_fm_elpa,                      ONLY: cp_fm_cholesky_elpa,&
                                              cp_fm_cholesky_invert_elpa,&
                                              cp_fm_elpa_cholesky_finalize,&
                                              cp_fm_elpa_cholesky_usable,&
                                              elpa_cholesky_gpu_kind,&
                                              ensure_elpa_initialized,&
                                              set_elpa_kernel,&
                                              set_elpa_options
   USE cp_fm_types,                     ONLY: cp_fm_type
   USE cp_log_handling,                 ONLY: cp_to_string
   USE kinds,                           ONLY: dp
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   LOGICAL, PRIVATE, PARAMETER :: debug_this_module = .TRUE.
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'cp_fm_cholesky'

   PUBLIC :: cp_fm_cholesky_decompose, cp_fm_cholesky_invert, &
             cp_fm_cholesky_reduce, cp_fm_cholesky_restore, &
             cp_fm_cholesky_solve, cholesky_init, cholesky_finalize

   ! The following saved variables are Cholesky decomposition global
   ! Stores the default library for Cholesky decomposition
   INTEGER, SAVE, PUBLIC   :: cholesky_type = 0
   ! Minimum matrix size for the use of the DLAF Cholesky decomposition.
   ! ScaLAPACK is used as fallback for all smaller cases.
   INTEGER, SAVE, PUBLIC    :: dlaf_cholesky_n_min = 0
   ! Minimum matrix size for the use of the ELPA Cholesky decomposition.
   ! ScaLAPACK is used as fallback for all smaller cases.
   INTEGER, SAVE, PUBLIC    :: elpa_cholesky_n_min = 0
   ! Constants for the diag_type above
   INTEGER, PARAMETER, PUBLIC  :: FM_CHOLESKY_TYPE_SCALAPACK = 101, &
                                  FM_CHOLESKY_TYPE_ELPA = 102, &
                                  FM_CHOLESKY_TYPE_DLAF = 104
   INTEGER, PARAMETER, PUBLIC :: FM_CHOLESKY_TYPE_DEFAULT = FM_CHOLESKY_TYPE_SCALAPACK

!***
CONTAINS

! **************************************************************************************************
!> \brief Initialize the Cholesky decomposition backend (analogous to diag_init).
!> \param cholesky_lib Cholesky library name from GLOBAL%PREFERRED_CHOLESKY_LIBRARY
!> \param fallback_applied .TRUE. if support for the requested library was not compiled-in and
!>                        fallback to ScaLAPACK was applied
!> \param elpa_cholesky_n_min_input minimum matrix size for ELPA Cholesky usage
!> \param dlaf_cholesky_n_min_input minimum matrix size for DLAF Cholesky usage
!> \param elpa_kernel integer that determines which ELPA real kernel to use
!> \param elpa_c_kernel integer that determines which ELPA complex kernel to use
!> \param elpa_qr enable the ELPA two-stage QR variant on suitable real matrices
!> \param elpa_print print ELPA diagonalization information
!> \param elpa_one_stage force the one-stage ELPA solver
!> \param elpa_auto_stage_input select the ELPA stage automatically
!> \param elpa_gpu_available_input every participating rank has a device
! **************************************************************************************************
   SUBROUTINE cholesky_init(cholesky_lib, fallback_applied, elpa_cholesky_n_min_input, &
                            dlaf_cholesky_n_min_input, elpa_kernel, elpa_c_kernel, elpa_qr, &
                            elpa_print, elpa_one_stage, elpa_auto_stage_input, elpa_gpu_available_input)
      CHARACTER(LEN=*), INTENT(IN)                       :: cholesky_lib
      LOGICAL, INTENT(OUT)                               :: fallback_applied
      INTEGER, INTENT(IN)                                :: elpa_cholesky_n_min_input, &
                                                            dlaf_cholesky_n_min_input, elpa_kernel
      INTEGER, INTENT(IN), OPTIONAL                      :: elpa_c_kernel
      LOGICAL, INTENT(IN)                                :: elpa_qr, elpa_print, elpa_one_stage, &
                                                            elpa_auto_stage_input, &
                                                            elpa_gpu_available_input

      fallback_applied = .FALSE.

      IF (TRIM(cholesky_lib) == "ScaLAPACK") THEN
         cholesky_type = FM_CHOLESKY_TYPE_SCALAPACK
      ELSE IF (TRIM(cholesky_lib) == "ELPA") THEN
#if defined(__ELPA)
         cholesky_type = FM_CHOLESKY_TYPE_ELPA
#else
         ! ELPA library requested but not linked, switch back to ScaLAPACK
         cholesky_type = FM_CHOLESKY_TYPE_SCALAPACK
         fallback_applied = .TRUE.
#endif
      ELSE IF (TRIM(cholesky_lib) == "DLAF") THEN
#if defined(__DLAF)
         cholesky_type = FM_CHOLESKY_TYPE_DLAF
#else
         CPABORT("ERROR in cholesky_init: CP2K was not compiled with DLA-Future support")
#endif
      ELSE
         CPABORT("ERROR in cholesky_init: Unknown Cholesky decomposition library requested")
      END IF

      dlaf_cholesky_n_min = dlaf_cholesky_n_min_input
      elpa_cholesky_n_min = elpa_cholesky_n_min_input

#if defined(__ELPA)
      IF (cholesky_type == FM_CHOLESKY_TYPE_ELPA) THEN
         CALL ensure_elpa_initialized()
         CALL set_elpa_options(elpa_one_stage, elpa_qr, elpa_print, &
                               auto_stage=elpa_auto_stage_input, gpu_available=elpa_gpu_available_input)
         CALL set_elpa_kernel(elpa_kernel)
         IF (PRESENT(elpa_c_kernel)) CALL set_elpa_c_kernel(elpa_c_kernel)
      END IF
#else
      MARK_USED(elpa_kernel)
      MARK_USED(elpa_qr)
      MARK_USED(elpa_print)
      MARK_USED(elpa_one_stage)
      MARK_USED(elpa_auto_stage_input)
      MARK_USED(elpa_gpu_available_input)
      IF (PRESENT(elpa_c_kernel)) MARK_USED(elpa_c_kernel)
#endif

   END SUBROUTINE cholesky_init

! **************************************************************************************************
!> \brief Finalize the Cholesky decomposition backend (analogous to diag_finalize).
!>        Deallocates cached ELPA Cholesky handles; the ELPA library itself is finalized by
!>        diag_finalize after this routine has been called.
! **************************************************************************************************
   SUBROUTINE cholesky_finalize()
#if defined(__ELPA)
      CALL cp_fm_elpa_cholesky_finalize()
      CALL cp_cfm_elpa_cholesky_finalize()
#endif
   END SUBROUTINE cholesky_finalize

! **************************************************************************************************
!> \brief used to replace a symmetric positive def. matrix M with its cholesky
!>      decomposition U: M = U^T * U, with U upper triangular
!> \param matrix the matrix to replace with its cholesky decomposition
!> \param n the number of row (and columns) of the matrix &
!>        (defaults to the min(size(matrix)))
!> \param info_out ...
!> \par History
!>      05.2002 created [JVdV]
!>      12.2002 updated, added n optional parm [fawzi]
!> \author Joost
! **************************************************************************************************
   SUBROUTINE cp_fm_cholesky_decompose(matrix, n, info_out)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix
      INTEGER, INTENT(IN), OPTIONAL                      :: n
      INTEGER, INTENT(OUT), OPTIONAL                     :: info_out

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_fm_cholesky_decompose'

      INTEGER                                            :: handle, info, my_n
#if defined(__ELPA)
      LOGICAL                                            :: use_elpa
#endif
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: a
#if defined(__parallel)
      INTEGER, DIMENSION(9)                              :: desca
#endif

      CALL timeset(routineN, handle)

      my_n = MIN(matrix%matrix_struct%nrow_global, &
                 matrix%matrix_struct%ncol_global)
      IF (PRESENT(n)) THEN
         CPASSERT(n <= my_n)
         my_n = n
      END IF

      a => matrix%local_data

#if defined(__parallel)
      desca(:) = matrix%matrix_struct%descriptor(:)
#if defined(__DLAF)
      IF (cholesky_type == FM_CHOLESKY_TYPE_DLAF .AND. matrix%matrix_struct%nrow_global >= dlaf_cholesky_n_min) THEN
         ! Initialize DLA-Future on-demand; if already initialized, does nothing
         CALL cp_dlaf_initialize()

         ! Create DLAF grid from BLACS context; if already present, does nothing
         CALL cp_dlaf_create_grid(matrix%matrix_struct%context%get_handle())

         CALL cp_pdpotrf_dlaf('U', my_n, a(:, :), 1, 1, desca, info)
      ELSE
#endif
#if defined(__ELPA)
         ! ELPA is used for full-size matrices. Nested conditions so the collective
         ! usability check is only executed for candidate matrices (Fortran does not
         ! guarantee short-circuit .AND.).
         ! ELPA's CPU Cholesky (and the GPU path of ELPA builds without cuSOLVER/rocSOLVER)
         ! deadlocks on non-positive-definite matrices when more than one MPI rank is used,
         ! because the failing rank returns before the collective broadcasts. Therefore
         ! callers that can recover from a failed decomposition (info_out present) stay on
         ! ScaLAPACK unless an ELPA GPU kernel is active.
         use_elpa = .FALSE.
         IF (cholesky_type == FM_CHOLESKY_TYPE_ELPA) THEN
            IF (my_n == matrix%matrix_struct%nrow_global .AND. my_n >= elpa_cholesky_n_min) THEN
               use_elpa = cp_fm_elpa_cholesky_usable(matrix)
               IF (use_elpa .AND. elpa_cholesky_gpu_kind() == 0 .AND. PRESENT(info_out)) use_elpa = .FALSE.
            END IF
         END IF
         IF (use_elpa) THEN
            CALL cp_fm_cholesky_elpa(matrix, info)
         ELSE
#endif
            CALL pdpotrf('U', my_n, a(1, 1), 1, 1, desca, info)
#if defined(__ELPA)
         END IF
#endif
#if defined(__DLAF)
      END IF
#endif
#else
      CALL dpotrf('U', my_n, a(1, 1), SIZE(a, 1), info)
#endif

      IF (PRESENT(info_out)) THEN
         info_out = info
      ELSE IF (info /= 0) THEN
         CALL cp_abort(__LOCATION__, &
                       "Cholesky decompose failed: the matrix is not positive definite or ill-conditioned.")
      END IF

      CALL timestop(handle)

   END SUBROUTINE cp_fm_cholesky_decompose

! **************************************************************************************************
!> \brief solves A*X = B for X, given the Cholesky decomposition U of the
!>      symmetric positive def. matrix A (A = U^T*U, U upper triangular),
!>      as produced by cp_fm_cholesky_decompose
!> \param matrix the Cholesky factor U of A, as produced by cp_fm_cholesky_decompose
!> \param matrixb on input the right-hand side(s) B, on output the solution(s) X
!> \param n the number of rows (and columns) of matrix (defaults to the min(size(matrix)))
!> \param info_out ...
! **************************************************************************************************
   SUBROUTINE cp_fm_cholesky_solve(matrix, matrixb, n, info_out)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix
      TYPE(cp_fm_type), INTENT(INOUT)                    :: matrixb
      INTEGER, INTENT(IN), OPTIONAL                      :: n
      INTEGER, INTENT(OUT), OPTIONAL                     :: info_out

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_fm_cholesky_solve'

      INTEGER                                            :: handle, info, my_n, nrhs
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: a, b
#if defined(__parallel)
      INTEGER, DIMENSION(9)                              :: desca, descb
#endif

      CALL timeset(routineN, handle)

      my_n = MIN(matrix%matrix_struct%nrow_global, &
                 matrix%matrix_struct%ncol_global)
      IF (PRESENT(n)) THEN
         CPASSERT(n <= my_n)
         my_n = n
      END IF
      nrhs = matrixb%matrix_struct%ncol_global

      a => matrix%local_data
      b => matrixb%local_data

#if defined(__parallel)
      desca(:) = matrix%matrix_struct%descriptor(:)
      descb(:) = matrixb%matrix_struct%descriptor(:)
      CALL pdpotrs('U', my_n, nrhs, a(1, 1), 1, 1, desca, b(1, 1), 1, 1, descb, info)
#else
      CALL dpotrs('U', my_n, nrhs, a(1, 1), SIZE(a, 1), b(1, 1), SIZE(b, 1), info)
#endif

      IF (PRESENT(info_out)) THEN
         info_out = info
      ELSE IF (info /= 0) THEN
         CALL cp_abort(__LOCATION__, &
                       "Cholesky solve failed: "// &
                       "the matrix is not positive definite or ill-conditioned, info="//cp_to_string(info))
      END IF

      CALL timestop(handle)

   END SUBROUTINE cp_fm_cholesky_solve

! **************************************************************************************************
!> \brief Replace the upper Cholesky factor by the upper triangle of the inverse.
!>        When work is provided, expand the upper triangle to a full symmetric matrix.
!> \param matrix the matrix to invert (must be an upper triangular matrix)
!> \param n size of the matrix to invert (defaults to the min(size(matrix)))
!> \param info_out ...
!> \param work optional workspace of the same size and distribution for expanding the upper triangle
!> \par History
!>      05.2002 created [JVdV]
!> \author Joost VandeVondele
! **************************************************************************************************
   SUBROUTINE cp_fm_cholesky_invert(matrix, n, info_out, work)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix
      INTEGER, INTENT(IN), OPTIONAL                      :: n
      INTEGER, INTENT(OUT), OPTIONAL                     :: info_out
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: work

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_fm_cholesky_invert'
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: a
      INTEGER                                            :: info, handle, my_n
#if defined(__ELPA)
      LOGICAL                                            :: use_elpa
#endif
#if defined(__parallel)
      INTEGER, DIMENSION(9)                              :: desca
#endif

      CALL timeset(routineN, handle)

      my_n = MIN(matrix%matrix_struct%nrow_global, &
                 matrix%matrix_struct%ncol_global)
      IF (PRESENT(n)) THEN
         CPASSERT(n <= my_n)
         my_n = n
      END IF

      a => matrix%local_data

#if defined(__parallel)

      desca(:) = matrix%matrix_struct%descriptor(:)

#if defined(__DLAF)
      IF (cholesky_type == FM_CHOLESKY_TYPE_DLAF .AND. matrix%matrix_struct%nrow_global >= dlaf_cholesky_n_min) THEN
         ! Initialize DLA-Future on-demand; if already initialized, does nothing
         CALL cp_dlaf_initialize()

         ! Create DLAF grid from BLACS context; if already present, does nothing
         CALL cp_dlaf_create_grid(matrix%matrix_struct%context%get_handle())

         CALL cp_pdpotri_dlaf('U', my_n, a(:, :), 1, 1, desca, info)
      ELSE
#endif
#if defined(__ELPA)
         ! ELPA is used for full-size matrices. Nested conditions so the collective
         ! usability check is only executed for candidate matrices (Fortran does not
         ! guarantee short-circuit .AND.).
         ! ELPA's CPU Cholesky (and the GPU path of ELPA builds without cuSOLVER/rocSOLVER)
         ! deadlocks on non-positive-definite matrices when more than one MPI rank is used,
         ! because the failing rank returns before the collective broadcasts. Therefore
         ! callers that can recover from a failed decomposition (info_out present) stay on
         ! ScaLAPACK unless an ELPA GPU kernel is active.
         use_elpa = .FALSE.
         IF (cholesky_type == FM_CHOLESKY_TYPE_ELPA) THEN
            IF (my_n == matrix%matrix_struct%nrow_global .AND. my_n >= elpa_cholesky_n_min) THEN
               use_elpa = cp_fm_elpa_cholesky_usable(matrix)
               IF (use_elpa .AND. elpa_cholesky_gpu_kind() == 0 .AND. PRESENT(info_out)) use_elpa = .FALSE.
            END IF
         END IF
         IF (use_elpa) THEN
            CALL cp_fm_cholesky_invert_elpa(matrix, info)
         ELSE
#endif
            CALL pdpotri('U', my_n, a(1, 1), 1, 1, desca, info)
#if defined(__ELPA)
         END IF
#endif
#if defined(__DLAF)
      END IF
#endif

#else

      CALL dpotri('U', my_n, a(1, 1), SIZE(a, 1), info)

#endif

      IF (PRESENT(info_out)) THEN
         info_out = info
      ELSE
         IF (info /= 0) &
            CPABORT("Cholesky invert failed: the matrix is not positive definite or ill-conditioned.")
      END IF

      IF (PRESENT(work) .AND. info == 0) CALL cp_fm_uplo_to_full(matrix, work)

      CALL timestop(handle)

   END SUBROUTINE cp_fm_cholesky_invert

! **************************************************************************************************
!> \brief reduce a matrix pencil A,B to normal form
!>      B has to be cholesky decomposed with  cp_fm_cholesky_decompose
!>      before calling this routine
!>      A,B -> inv(U^T)*A*inv(U),1
!>      (AX=BX -> inv(U^T)*A*inv(U)*U*X=U*X hence evecs U*X)
!> \param matrix the symmetric matrix A
!> \param matrixb the cholesky decomposition of matrix B
!> \param itype ...
!> \par History
!>      05.2002 created [JVdV]
!> \author Joost VandeVondele
! **************************************************************************************************
   SUBROUTINE cp_fm_cholesky_reduce(matrix, matrixb, itype)
      TYPE(cp_fm_type), INTENT(IN)                       :: matrix, matrixb
      INTEGER, OPTIONAL                                  :: itype

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_fm_cholesky_reduce'
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: a, b
      INTEGER                                            :: info, handle
      INTEGER                                            :: n, my_itype
#if defined(__parallel)
      REAL(KIND=dp)                                      :: scale
      INTEGER, DIMENSION(9)                              :: desca, descb
#endif

      CALL timeset(routineN, handle)

      n = matrix%matrix_struct%nrow_global

      my_itype = 1
      IF (PRESENT(itype)) my_itype = itype

      a => matrix%local_data
      b => matrixb%local_data

#if defined(__parallel)

      desca(:) = matrix%matrix_struct%descriptor(:)
      descb(:) = matrixb%matrix_struct%descriptor(:)

      CALL pdsygst(my_itype, 'U', n, a(1, 1), 1, 1, desca, b(1, 1), 1, 1, descb, scale, info)

      ! this is supposed to be one in current version of lapack
      ! if not, eigenvalues have to be scaled by this number
      IF (scale /= 1.0_dp) &
         CPABORT("scale not equal 1 (scale="//cp_to_string(scale)//")")
#else

      CALL dsygst(my_itype, 'U', n, a(1, 1), n, b(1, 1), n, info)

#endif

      CPASSERT(info == 0)

      CALL timestop(handle)

   END SUBROUTINE cp_fm_cholesky_reduce

! **************************************************************************************************
!> \brief apply Cholesky decomposition
!>        op can be "SOLVE" (out = U^-1 * in) or "MULTIPLY"  (out = U * in)
!>        pos can be "LEFT" or "RIGHT" (U at the left or at the right)
!> \param fm_matrix ...
!> \param neig ...
!> \param fm_matrixb ...
!> \param fm_matrixout ...
!> \param op ...
!> \param pos ...
!> \param transa ...
! **************************************************************************************************
   SUBROUTINE cp_fm_cholesky_restore(fm_matrix, neig, fm_matrixb, fm_matrixout, op, pos, transa)
      TYPE(cp_fm_type), INTENT(IN)                       :: fm_matrix, fm_matrixb, fm_matrixout
      INTEGER, INTENT(IN)                                :: neig
      CHARACTER(LEN=*), INTENT(IN)                       :: op
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: pos
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: transa

      CHARACTER(LEN=*), PARAMETER :: routineN = 'cp_fm_cholesky_restore'
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: a, b, outm
      REAL(KIND=dp)                                      :: alpha
      INTEGER                                            :: handle, mdim, n
      CHARACTER                                          :: chol_pos, chol_transa
#if defined(__parallel)
      INTEGER                                            :: i
      INTEGER, DIMENSION(9)                              :: desca, descb, descout
#elif defined(__MKL) && (2025 <= __INTEL_MKL__)
      REAL(KIND=dp)                                      :: beta
#endif

      CALL timeset(routineN, handle)

      ! wrong argument op
      CPASSERT((op == "SOLVE") .OR. (op == "MULTIPLY"))

      chol_pos = 'L'
      IF (PRESENT(pos)) chol_pos = pos(1:1)
      CPASSERT((chol_pos == 'L') .OR. (chol_pos == 'R'))

      chol_transa = 'N'
      IF (PRESENT(transa)) chol_transa = transa

      ! notice b is the cholesky guy
      a => fm_matrix%local_data
      b => fm_matrixb%local_data
      outm => fm_matrixout%local_data
      n = fm_matrix%matrix_struct%nrow_global
      mdim = MERGE(1, 2, 'L' == chol_pos)
      alpha = 1.0_dp

#if defined(__parallel)
      desca(:) = fm_matrix%matrix_struct%descriptor(:)
      descb(:) = fm_matrixb%matrix_struct%descriptor(:)
      descout(:) = fm_matrixout%matrix_struct%descriptor(:)
      DO i = 1, neig
         CALL pdcopy(n, a(1, 1), 1, i, desca, 1, outm(1, 1), 1, i, descout, 1)
      END DO
      IF (op == "SOLVE") THEN
         CALL pdtrsm(chol_pos, 'U', chol_transa, 'N', n, neig, alpha, b(1, 1), 1, 1, descb, outm(1, 1), 1, 1, descout)
      ELSE
         CALL pdtrmm(chol_pos, 'U', chol_transa, 'N', n, neig, alpha, b(1, 1), 1, 1, descb, outm(1, 1), 1, 1, descout)
      END IF
#elif defined(__MKL) && (2025 <= __INTEL_MKL__)
      beta = 0.0_dp
      IF (op == "SOLVE") THEN
         CALL dtrsm_oop(chol_pos, 'U', chol_transa, 'N', n, neig, alpha, b(1, 1), SIZE(b, mdim), a(1, 1), n, beta, outm(1, 1), n)
      ELSE
         CALL dtrmm_oop(chol_pos, 'U', chol_transa, 'N', n, neig, alpha, b(1, 1), SIZE(b, mdim), a(1, 1), n, beta, outm(1, 1), n)
      END IF
#else
      CALL dcopy(neig*n, a(1, 1), 1, outm(1, 1), 1)
      IF (op == "SOLVE") THEN
         CALL dtrsm(chol_pos, 'U', chol_transa, 'N', n, neig, alpha, b(1, 1), SIZE(b, mdim), outm(1, 1), n)
      ELSE
         CALL dtrmm(chol_pos, 'U', chol_transa, 'N', n, neig, alpha, b(1, 1), SIZE(b, mdim), outm(1, 1), n)
      END IF
#endif

      CALL timestop(handle)

   END SUBROUTINE cp_fm_cholesky_restore

END MODULE cp_fm_cholesky
