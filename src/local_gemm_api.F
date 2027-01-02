!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

MODULE local_gemm_api
   USE ISO_C_BINDING, ONLY: C_NULL_PTR, &
                            C_PTR
   USE kinds, ONLY: dp, int_8
   USE ISO_C_BINDING, ONLY: C_F_POINTER, C_LOC
#if defined(__SPLA) && defined(__OFFLOAD_GEMM)
   USE input_constants, ONLY: do_dgemm_spla
   USE ISO_C_BINDING, ONLY: C_ASSOCIATED
   USE spla, ONLY: SPLA_OP_NONE, &
                   SPLA_OP_TRANSPOSE, &
                   SPLA_OP_CONJ_TRANSPOSE, &
                   spla_ctx_create, &
                   spla_ctx_destroy, &
                   spla_dgemm, &
                   spla_zgemm, &
                   spla_ctx_set_op_threshold_gpu, &
                   SPLA_SUCCESS
#endif

   USE cp_log_handling, ONLY: cp_to_string
   USE offload_api, ONLY: offload_activate_chosen_device, offload_buffer_type, offload_create_buffer, &
                          offload_free_buffer, offload_get_buffer_device_pointer, offload_buffer_h2d, &
                          offload_buffer_d2h, offload_device_synchronize, offload_get_device_count, offload_mem_info

#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'local_gemm_api'

   PUBLIC :: local_gemm_ctxt_type, local_gemm_pool_type, &
             local_gemm_set_library, local_gemm_ewald_available

   INTEGER, PARAMETER, PUBLIC :: &
      LOCAL_GEMM_PU_HOST = 0, &
      LOCAL_GEMM_PU_GPU = 1

   INTEGER, PRIVATE :: do_dgemm = 1

   TYPE local_gemm_ctxt_type
      TYPE(C_PTR) :: spla_context = C_NULL_PTR
      LOGICAL, PRIVATE :: timing = .TRUE.
   CONTAINS
      PROCEDURE, PASS(ctx), NON_OVERRIDABLE :: create => local_gemm_create
      PROCEDURE, PASS(ctx), NON_OVERRIDABLE :: destroy => local_gemm_destroy
      PROCEDURE, PASS(ctx), NON_OVERRIDABLE :: set_op_threshold_gpu => local_gemm_set_op_threshold_gpu
      ! The specific bindings also accept a submatrix starting at an array element.
      PROCEDURE, PASS(ctx), NON_OVERRIDABLE :: gemm_d => local_dgemm
      PROCEDURE, PASS(ctx), NON_OVERRIDABLE :: gemm_z => local_zgemm
      PROCEDURE, PASS(ctx), PRIVATE :: matrix_d => local_dgemm_matrix
      PROCEDURE, PASS(ctx), PRIVATE :: matrix_z => local_zgemm_matrix
      PROCEDURE, PASS(ctx), NON_OVERRIDABLE, PRIVATE :: gemm_d_ptr => local_dgemm_ptr
      PROCEDURE, PASS(ctx), NON_OVERRIDABLE, PRIVATE :: gemm_z_ptr => local_zgemm_ptr
      GENERIC :: gemm => gemm_d, gemm_z, matrix_d, matrix_z, gemm_d_ptr, gemm_z_ptr
   END TYPE

   ! One independent context per concurrent caller on this rank's chosen device.
   TYPE local_gemm_pool_type
      TYPE(local_gemm_ctxt_type), ALLOCATABLE :: worker(:)
      INTEGER, PRIVATE :: backend = -1
      LOGICAL, PRIVATE :: resident = .FALSE.
   CONTAINS
      PROCEDURE :: prepare => local_gemm_pool_prepare
      PROCEDURE :: is_resident => local_gemm_pool_is_resident
      PROCEDURE :: release => local_gemm_pool_release
   END TYPE

   #:for scalar, prefix in [('REAL', 'd'), ('COMPLEX', 'z')]
      TYPE, PUBLIC :: local_${prefix}$matrix
         PRIVATE
         TYPE(offload_buffer_type) :: buffer
         ${scalar}$ (dp), CONTIGUOUS, POINTER :: values(:, :) => NULL(), staging(:, :) => NULL()
      CONTAINS
         PROCEDURE :: create => create_${prefix}$matrix
         PROCEDURE :: upload => upload_${prefix}$matrix
         PROCEDURE :: download => download_${prefix}$matrix
         PROCEDURE :: free => free_${prefix}$matrix
      END TYPE
   #:endfor
   PUBLIC :: prepare_matrices

   TYPE, PUBLIC :: local_zfactor
      PRIVATE
      TYPE(local_gemm_pool_type) :: pool
      TYPE(local_zmatrix) :: matrix
   CONTAINS
      PROCEDURE :: upload => upload_zfactor
      PROCEDURE :: multiply => multiply_zfactor
      PROCEDURE :: release => release_zfactor
   END TYPE

CONTAINS

! **************************************************************************************************
!> \brief Cache a fixed left operand if the per-rank device budget allows it.
!> \param factor cached matrix and context
!> \param a host operand
!> \param ranks upper bound on the ranks sharing a device
! **************************************************************************************************
   SUBROUTINE upload_zfactor(factor, a, ranks)
      CLASS(local_zfactor), INTENT(INOUT) :: factor
      COMPLEX(dp), INTENT(IN), TARGET :: a(:, :)
      INTEGER, INTENT(IN) :: ranks

      CALL factor%release()
      IF (.NOT. local_gemm_ewald_available()) RETURN
      IF (SIZE(a, KIND=int_8) == 0 .OR. .NOT. IS_CONTIGUOUS(a)) RETURN
      CPASSERT(ranks > 0)
      CALL prepare_matrices(factor%pool, 1, ranks, [2*SIZE(a, KIND=int_8)], [1])
      IF (.NOT. factor%pool%is_resident()) RETURN
      CALL factor%matrix%create(factor%pool, a)
      CALL factor%matrix%upload(a)
   END SUBROUTINE upload_zfactor

! **************************************************************************************************
!> \brief Multiply a host panel by a fixed left operand using its device copy when available.
!> \param factor cache for this operand
!> \param a original, unchanged host operand
!> \param b input panel
!> \param c output panel
! **************************************************************************************************
   SUBROUTINE multiply_zfactor(factor, a, b, c)
      CLASS(local_zfactor), INTENT(INOUT) :: factor
      COMPLEX(dp), INTENT(IN) :: a(:, :), b(:, :)
      COMPLEX(dp), INTENT(OUT) :: c(:, :)
      COMPLEX(dp), PARAMETER :: one = (1.0_dp, 0.0_dp), zero = (0.0_dp, 0.0_dp)
      INTEGER :: m, n, k

      m = SIZE(a, 1)
      k = SIZE(a, 2)
      n = SIZE(b, 2)
      CPASSERT(SIZE(b, 1) == k .AND. SIZE(c, 1) == m .AND. SIZE(c, 2) == n)
      IF (m == 0 .OR. n == 0) RETURN
      IF (k == 0) THEN
         c(:, :) = zero
      ELSE IF (ASSOCIATED(factor%matrix%values)) THEN
         CPASSERT(ALL(SHAPE(factor%matrix%values) == SHAPE(a)))
         CALL factor%pool%worker(1)%gemm_z('N', 'N', m, n, k, one, factor%matrix%values, m, b, k, zero, c, m)
      ELSE
         CALL zgemm('N', 'N', m, n, k, one, a, m, b, k, zero, c, m)
      END IF
   END SUBROUTINE multiply_zfactor

! **************************************************************************************************
!> \brief Drop the device copy and its context.
!> \param factor cache to release
! **************************************************************************************************
   SUBROUTINE release_zfactor(factor)
      CLASS(local_zfactor), INTENT(INOUT) :: factor

      CALL factor%matrix%free()
      CALL factor%pool%release()
   END SUBROUTINE release_zfactor

! **************************************************************************************************
!> \brief Budget all live matrices before creating any buffer. Assume all ranks share the device.
!> \param pool contexts for concurrent calls, without SPLA handles on the BLAS path
!> \param workers number of concurrent callers
!> \param ranks number of participating ranks
!> \param lengths per-buffer sizes in double precision words
!> \param copies number of buffers for each length, zero for unused buffers
!> \param partitions optional CPU column partitions, combined for a single resident product
!> \param width caller column block size, unchanged on host fallback
!> \param resident_width column block size used to calculate device lengths
! **************************************************************************************************
   SUBROUTINE prepare_matrices(pool, workers, ranks, lengths, copies, partitions, width, resident_width)
      TYPE(local_gemm_pool_type), INTENT(INOUT)          :: pool
      INTEGER, INTENT(IN)                                :: workers, ranks, copies(:)
      INTEGER(int_8), INTENT(IN)                         :: lengths(:)
      INTEGER, OPTIONAL, INTENT(INOUT)                   :: partitions
      INTEGER, OPTIONAL, INTENT(INOUT)                   :: width
      INTEGER, OPTIONAL, INTENT(IN)                      :: resident_width

#if defined(__SPLA) && defined(__OFFLOAD_GEMM) && !defined(__OFFLOAD_UNIFIED_MEMORY)
      INTEGER                                            :: index_buffer
      INTEGER(int_8)                                     :: available, capacity, reserve, remaining

      CALL pool%release()
      ALLOCATE (pool%worker(workers))
      IF (do_dgemm /= do_dgemm_spla) RETURN
      IF (ANY(lengths <= 0 .OR. lengths > HUGE(0))) RETURN
      IF (offload_get_device_count() <= 0) RETURN
      CALL offload_activate_chosen_device()
      CALL offload_mem_info(available, capacity)
      reserve = MAX(capacity/5, 512_int_8*1024*1024)
      IF (available <= reserve) RETURN
      remaining = (available - reserve)/8/ranks
      DO index_buffer = 1, SIZE(lengths)
         IF (copies(index_buffer) < 0) RETURN
         IF (copies(index_buffer) == 0) CYCLE
         IF (lengths(index_buffer) > remaining/copies(index_buffer)) RETURN
         remaining = remaining - lengths(index_buffer)*copies(index_buffer)
      END DO
      DEALLOCATE (pool%worker)
      IF (PRESENT(partitions)) partitions = 1
      IF (PRESENT(width) .AND. PRESENT(resident_width)) width = resident_width
      CALL pool%prepare(MERGE(1, workers, PRESENT(partitions)))
      pool%resident = .TRUE.
#else
      CALL pool%release()
      ALLOCATE (pool%worker(workers))
      MARK_USED(ranks)
      MARK_USED(lengths)
      MARK_USED(copies)
      MARK_USED(partitions)
      MARK_USED(width)
      MARK_USED(resident_width)
#endif
   END SUBROUTINE prepare_matrices

   #:for scalar, prefix in [('REAL', 'd'), ('COMPLEX', 'z')]
      #:set words = 2 if prefix == 'z' else 1
! **************************************************************************************************
!> \brief Bind caller storage for BLAS or allocate matching pinned and device storage.
!> \param matrix matrix view
!> \param pool execution contexts for this group
!> \param storage contiguous caller array kept alive until free
! **************************************************************************************************
      SUBROUTINE create_${prefix}$matrix(matrix, pool, storage)
         CLASS(local_${prefix}$matrix), INTENT(OUT) :: matrix
         TYPE(local_gemm_pool_type), INTENT(IN) :: pool
         ${scalar}$ (dp), CONTIGUOUS, TARGET, INTENT(IN) :: storage(:, :)

         TYPE(C_PTR) :: address

         IF (pool%is_resident()) THEN
            CALL offload_create_buffer(${words}$*SIZE(storage), matrix%buffer)
            CALL offload_get_buffer_device_pointer(matrix%buffer, address)
            CALL C_F_POINTER(address, matrix%values, SHAPE(storage))
            CALL C_F_POINTER(C_LOC(matrix%buffer%host_buffer(1)), matrix%staging, SHAPE(storage))
         ELSE
            matrix%values => storage
         END IF
      END SUBROUTINE create_${prefix}$matrix

! **************************************************************************************************
!> \brief Refresh the leading columns of a device matrix before use by any worker.
!> \param matrix bound matrix
!> \param storage original caller array
!> \param columns number of columns to transfer, default all
! **************************************************************************************************
      SUBROUTINE upload_${prefix}$matrix(matrix, storage, columns)
         CLASS(local_${prefix}$matrix), INTENT(INOUT) :: matrix
         ${scalar}$ (dp), CONTIGUOUS, INTENT(IN) :: storage(:, :)
         INTEGER, OPTIONAL, INTENT(IN) :: columns

         INTEGER :: count_cols

         IF (.NOT. ASSOCIATED(matrix%staging)) RETURN
         count_cols = SIZE(storage, 2)
         IF (PRESENT(columns)) count_cols = columns
         matrix%staging(:, :count_cols) = storage(:, :count_cols)
         CALL offload_buffer_h2d(matrix%buffer, ${words}$*SIZE(storage, 1)*count_cols)
         CALL offload_device_synchronize()
      END SUBROUTINE upload_${prefix}$matrix

! **************************************************************************************************
!> \brief Publish the accumulated matrix in the original array.
!> \param matrix bound matrix
!> \param storage original caller array
! **************************************************************************************************
      SUBROUTINE download_${prefix}$matrix(matrix, storage)
         CLASS(local_${prefix}$matrix), INTENT(INOUT) :: matrix
         ${scalar}$ (dp), CONTIGUOUS, INTENT(INOUT) :: storage(:, :)

         IF (.NOT. ASSOCIATED(matrix%staging)) RETURN
         CALL offload_buffer_d2h(matrix%buffer, ${words}$*SIZE(storage))
         CALL offload_device_synchronize()
         storage = matrix%staging
      END SUBROUTINE download_${prefix}$matrix

! **************************************************************************************************
!> \brief Release owned storage and detach the caller array.
!> \param matrix matrix to release
! **************************************************************************************************
      SUBROUTINE free_${prefix}$matrix(matrix)
         CLASS(local_${prefix}$matrix), INTENT(INOUT) :: matrix

         IF (ASSOCIATED(matrix%staging)) CALL offload_free_buffer(matrix%buffer)
         NULLIFY (matrix%values, matrix%staging)
      END SUBROUTINE free_${prefix}$matrix

! **************************************************************************************************
!> \brief Multiply submatrices using one context per worker or direct BLAS.
!> \param ctx execution context
!> \param opA first operation
!> \param opB second operation
!> \param m product rows
!> \param n product columns
!> \param k contraction dimension
!> \param alpha product scale
!> \param factor first operand
!> \param multiplier second operand
!> \param beta accumulation scale
!> \param accumulator output matrix
!> \param factor_row starting row of first operand
!> \param multiplier_col starting column of second operand
!> \param factor_col starting column of first operand
!> \param multiplier_row starting row of second operand
! **************************************************************************************************
      SUBROUTINE local_${prefix}$gemm_matrix(opA, opB, m, n, k, alpha, factor, multiplier, beta, accumulator, &
                                             ctx, factor_row, multiplier_col, factor_col, multiplier_row)
         CHARACTER, INTENT(IN) :: opA, opB
         INTEGER, INTENT(IN) :: m, n, k
         ${scalar}$ (dp), INTENT(IN) :: alpha, beta
         TYPE(local_${prefix}$matrix), INTENT(IN) :: factor, multiplier
         TYPE(local_${prefix}$matrix), INTENT(INOUT) :: accumulator
         CLASS(local_gemm_ctxt_type), INTENT(INOUT) :: ctx
         INTEGER, OPTIONAL, INTENT(IN) :: factor_row, multiplier_col, factor_col, multiplier_row

         INTEGER :: ia, ja, ib, jb

         ia = 1
         ja = 1
         ib = 1
         jb = 1
         IF (PRESENT(factor_row)) ia = factor_row
         IF (PRESENT(factor_col)) ja = factor_col
         IF (PRESENT(multiplier_row)) ib = multiplier_row
         IF (PRESENT(multiplier_col)) jb = multiplier_col
         CPASSERT(ASSOCIATED(factor%staging) .EQV. ASSOCIATED(accumulator%staging))
         CPASSERT(ASSOCIATED(multiplier%staging) .EQV. ASSOCIATED(accumulator%staging))
         CALL multiply(factor%values, multiplier%values, accumulator%values)
      CONTAINS
! **************************************************************************************************
!> \brief Use explicit leading dimensions to pass offsets without packing.
!> \param operand first matrix
!> \param weights second matrix
!> \param product accumulated output
! **************************************************************************************************
         SUBROUTINE multiply(operand, weights, product)
            ${scalar}$ (dp), INTENT(IN) :: operand(SIZE(factor%values, 1), *), weights(SIZE(multiplier%values, 1), *)
            ${scalar}$ (dp), INTENT(INOUT) :: product(SIZE(accumulator%values, 1), *)

            IF (ASSOCIATED(accumulator%staging)) THEN
               CALL local_${prefix}$gemm(opA, opB, m, n, k, alpha, operand(ia, ja), SIZE(operand, 1), &
                                         weights(ib, jb), SIZE(weights, 1), beta, product, SIZE(product, 1), ctx)
            ELSE
               CALL ${prefix}$gemm(opA, opB, m, n, k, alpha, operand(ia, ja), SIZE(operand, 1), &
                                   weights(ib, jb), SIZE(weights, 1), beta, product, SIZE(product, 1))
            END IF
         END SUBROUTINE multiply
      END SUBROUTINE local_${prefix}$gemm_matrix
   #:endfor

! **************************************************************************************************
!> \brief Can a reciprocal Ewald sum keep its GEMM output on the selected device?
!> \return True for a GPU SPLA backend with Ewald offloading enabled.
! **************************************************************************************************
   LOGICAL FUNCTION local_gemm_ewald_available() RESULT(enabled)
      enabled = .FALSE.
#if defined(__SPLA) && defined(__OFFLOAD_GEMM) && !defined(__NO_OFFLOAD_EWALD)
      IF (do_dgemm == do_dgemm_spla) enabled = offload_get_device_count() > 0
#endif
   END FUNCTION local_gemm_ewald_available

! **************************************************************************************************
!> \brief Whether matrices created with this pool use device storage.
!> \param pool execution contexts
!> \return True after a successful device budget check.
! **************************************************************************************************
   PURE LOGICAL FUNCTION local_gemm_pool_is_resident(pool) RESULT(resident)
      CLASS(local_gemm_pool_type), INTENT(IN) :: pool

      resident = pool%resident
   END FUNCTION local_gemm_pool_is_resident

! **************************************************************************************************
!> \brief Prepare GPU-capable contexts before entering an OpenMP region.
!> \param pool caller-owned contexts
!> \param nworkers maximum simultaneous users
! **************************************************************************************************
   SUBROUTINE local_gemm_pool_prepare(pool, nworkers)
      CLASS(local_gemm_pool_type), INTENT(INOUT)         :: pool
      INTEGER, INTENT(IN)                                :: nworkers

      INTEGER                                            :: j

      pool%resident = .FALSE.
      IF (ALLOCATED(pool%worker)) THEN
         IF (pool%backend == do_dgemm .AND. SIZE(pool%worker) >= nworkers) RETURN
         CALL pool%release()
      END IF
      ALLOCATE (pool%worker(nworkers))
      DO j = 1, nworkers
         CALL pool%worker(j)%create(LOCAL_GEMM_PU_GPU, timing=.FALSE.)
      END DO
      pool%backend = do_dgemm
   END SUBROUTINE local_gemm_pool_prepare

! **************************************************************************************************
!> \brief Release contexts after all workers have finished.
!> \param pool caller-owned contexts
! **************************************************************************************************
   SUBROUTINE local_gemm_pool_release(pool)
      CLASS(local_gemm_pool_type), INTENT(INOUT)         :: pool

      INTEGER                                            :: j

      pool%backend = -1
      pool%resident = .FALSE.
      IF (.NOT. ALLOCATED(pool%worker)) RETURN
      DO j = 1, SIZE(pool%worker)
         CALL pool%worker(j)%destroy()
      END DO
      DEALLOCATE (pool%worker)
   END SUBROUTINE local_gemm_pool_release

   #:for scalar, prefix in [('REAL', 'd'), ('COMPLEX', 'z')]
! **************************************************************************************************
!> \brief Local GEMM on contiguous arrays, using BLAS or the configured SPLA backend.
!>        Each concurrent caller must own its context. No distributed matrix metadata is used.
!> \param opA operation on A (N/T/C, case insensitive)
!> \param opB operation on B (N/T/C, case insensitive)
!> \param m output rows
!> \param n output columns
!> \param k contraction dimension
!> \param alpha product scale
!> \param A left operand
!> \param lda leading dimension of A
!> \param B right operand
!> \param ldb leading dimension of B
!> \param beta output scale
!> \param C output, must not overlap A or B
!> \param ldc leading dimension of C
!> \param ctx caller-owned context
! **************************************************************************************************
      SUBROUTINE local_${prefix}$gemm(opA, opB, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc, ctx)
         CHARACTER, INTENT(IN)                              :: opA, opB
         INTEGER, INTENT(IN)                                :: m, n, k, lda, ldb, ldc
         ${scalar}$ (KIND=dp), INTENT(IN)                    :: alpha, beta
         ${scalar}$ (KIND=dp), INTENT(IN), TARGET            :: A(lda, *), B(ldb, *)
         ${scalar}$ (KIND=dp), INTENT(INOUT), TARGET         :: C(ldc, *)
         CLASS(local_gemm_ctxt_type), INTENT(INOUT)         :: ctx

         INTEGER                                            :: handle
         CHARACTER(LEN=*), PARAMETER                        :: routineN = 'local_gemm'

         IF (m == 0 .OR. n == 0) RETURN
         IF (ctx%timing) CALL timeset(routineN, handle)
#if defined(__SPLA) && defined(__OFFLOAD_GEMM)
         IF (do_dgemm == do_dgemm_spla) THEN
            CALL local_${prefix}$gemm_ptr(opA, opB, m, n, k, alpha, A, lda, B, ldb, beta, C_LOC(C(1, 1)), ldc, ctx)
         ELSE
#endif
            CALL ${prefix}$gemm(opA, opB, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc)
#if defined(__SPLA) && defined(__OFFLOAD_GEMM)
         END IF
#endif
         IF (ctx%timing) CALL timestop(handle)

      END SUBROUTINE local_${prefix}$gemm

! **************************************************************************************************
!> \brief SPLA GEMM with host operands and a host or device output pointer.
!>        SPLA waits for stream zero on entry and synchronizes its GEMM streams before returning.
!> \param opA operation on A (N/T/C, case insensitive)
!> \param opB operation on B (N/T/C, case insensitive)
!> \param m output rows
!> \param n output columns
!> \param k contraction dimension
!> \param alpha product scale
!> \param A left operand
!> \param lda leading dimension of A
!> \param B right operand
!> \param ldb leading dimension of B
!> \param beta output scale
!> \param C output pointer, must not overlap A or B
!> \param ldc leading dimension of C
!> \param ctx caller-owned context
! **************************************************************************************************
      SUBROUTINE local_${prefix}$gemm_ptr(opA, opB, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc, ctx)
         CHARACTER, INTENT(IN)                              :: opA, opB
         INTEGER, INTENT(IN)                                :: m, n, k, lda, ldb, ldc
         ${scalar}$ (KIND=dp), INTENT(IN)                    :: alpha, beta
         ${scalar}$ (KIND=dp), INTENT(IN), TARGET            :: A(lda, *), B(ldb, *)
         TYPE(C_PTR), INTENT(IN)                            :: C
         CLASS(local_gemm_ctxt_type), INTENT(INOUT)         :: ctx

#if defined(__SPLA) && defined(__OFFLOAD_GEMM)
         INTEGER                                            :: spla_error

         IF (m == 0 .OR. n == 0) RETURN
         CPASSERT(C_ASSOCIATED(ctx%spla_context))
         CALL offload_activate_chosen_device()
         spla_error = spla_${prefix}$gemm(spla_operation(opA), spla_operation(opB), m, n, k, alpha, &
                                          C_LOC(A(1, 1)), lda, C_LOC(B(1, 1)), ldb, beta, &
                                          C, ldc, ctx%spla_context)
         IF (spla_error /= SPLA_SUCCESS) &
            CALL cp_abort(__LOCATION__, "spla_${prefix}$gemm failed: "//cp_to_string(spla_error))
#else
         MARK_USED(opA)
         MARK_USED(opB)
         MARK_USED(m)
         MARK_USED(n)
         MARK_USED(k)
         MARK_USED(alpha)
         MARK_USED(A(1, 1))
         MARK_USED(lda)
         MARK_USED(B(1, 1))
         MARK_USED(ldb)
         MARK_USED(beta)
         MARK_USED(C)
         MARK_USED(ldc)
         MARK_USED(ctx)
         CPABORT("Pointer output requires SPLA GEMM offloading.")
#endif
      END SUBROUTINE local_${prefix}$gemm_ptr
   #:endfor

#if defined(__SPLA) && defined(__OFFLOAD_GEMM)
! **************************************************************************************************
!> \brief Translate a BLAS transpose flag for SPLA, including complex conjugation.
!> \param trans BLAS operation
!> \return SPLA operation
! **************************************************************************************************
   FUNCTION spla_operation(trans) RESULT(op)
      CHARACTER, INTENT(IN)                              :: trans
      INTEGER                                            :: op

      SELECT CASE (trans)
      CASE ('N', 'n')
         op = SPLA_OP_NONE
      CASE ('T', 't')
         op = SPLA_OP_TRANSPOSE
      CASE ('C', 'c')
         op = SPLA_OP_CONJ_TRANSPOSE
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, "Invalid local GEMM transpose flag.")
      END SELECT
   END FUNCTION spla_operation
#endif

! **************************************************************************************************
!> \brief Create a local GEMM context; destroy an existing context before recreating it.
!> \param ctx newly created context, with timing enabled by default
!> \param pu processing unit for local GEMM
!> \param timing collect per-GEMM timings (default true); disable for timed batches
! **************************************************************************************************
   SUBROUTINE local_gemm_create(ctx, pu, timing)
      CLASS(local_gemm_ctxt_type), INTENT(OUT)           :: ctx
      INTEGER, INTENT(IN)                                :: pu
      LOGICAL, INTENT(IN), OPTIONAL                      :: timing

#if defined(__SPLA) && defined(__OFFLOAD_GEMM)
      INTEGER                                            :: spla_error
#endif

      IF (PRESENT(timing)) ctx%timing = timing
#if defined(__SPLA) && defined(__OFFLOAD_GEMM)
      IF (do_dgemm == do_dgemm_spla) THEN
         CALL offload_activate_chosen_device()

         spla_error = spla_ctx_create(ctx%spla_context, pu)
         IF (spla_error /= SPLA_SUCCESS) &
            CALL cp_abort(__LOCATION__, &
                          "spla_ctx_create failed: "//cp_to_string(spla_error))
      END IF
#else
      MARK_USED(pu)
#endif
   END SUBROUTINE local_gemm_create

! **************************************************************************************************
!> \brief Release an owned SPLA context, independently of the current backend preference.
!> \param ctx context to release; an empty context is allowed
! **************************************************************************************************
   SUBROUTINE local_gemm_destroy(ctx)
      CLASS(local_gemm_ctxt_type), INTENT(INOUT)         :: ctx

#if defined(__SPLA) && defined(__OFFLOAD_GEMM)
      INTEGER                                            :: spla_error

      IF (C_ASSOCIATED(ctx%spla_context)) THEN
         CALL offload_activate_chosen_device()

         spla_error = spla_ctx_destroy(ctx%spla_context)
         IF (spla_error /= SPLA_SUCCESS) &
            CALL cp_abort(__LOCATION__, &
                          "spla_ctx_destroy failed: "//cp_to_string(spla_error))
      END IF
#endif
      ctx%spla_context = C_NULL_PTR
   END SUBROUTINE local_gemm_destroy

! **************************************************************************************************
!> \brief Set the SPLA GPU operation threshold; no-op when no SPLA context is allocated.
!> \param ctx local GEMM context
!> \param opThresholdGPU operation-count threshold for GPU offloading
! **************************************************************************************************
   SUBROUTINE local_gemm_set_op_threshold_gpu(ctx, opThresholdGPU)
      CLASS(local_gemm_ctxt_type), INTENT(INOUT)         :: ctx
      INTEGER, INTENT(IN)                                :: opThresholdGPU

#if defined(__SPLA) && defined(__OFFLOAD_GEMM)
      INTEGER                                            :: spla_error

      IF (C_ASSOCIATED(ctx%spla_context)) THEN
         CALL offload_activate_chosen_device()

         spla_error = spla_ctx_set_op_threshold_gpu(ctx%spla_context, opThresholdGPU)
         IF (spla_error /= SPLA_SUCCESS) &
            CALL cp_abort(__LOCATION__, &
                          "spla_ctx_set_op_threshold_gpu failed: "//cp_to_string(spla_error))
      END IF
#else
      MARK_USED(ctx)
      MARK_USED(opThresholdGPU)
#endif
   END SUBROUTINE local_gemm_set_op_threshold_gpu

! **************************************************************************************************
!> \brief Select the backend for subsequent local GEMM calls and context creation.
!> \param dgemm_library backend selector from input_constants (SPLA or BLAS)
! **************************************************************************************************
   SUBROUTINE local_gemm_set_library(dgemm_library)
      INTEGER, INTENT(IN)                                :: dgemm_library

      do_dgemm = dgemm_library
   END SUBROUTINE local_gemm_set_library

END MODULE local_gemm_api
