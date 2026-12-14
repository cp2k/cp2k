!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

MODULE cp_dbcsr_contrib
   USE OMP_LIB,                         ONLY: omp_get_num_threads
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_clear, dbcsr_create, dbcsr_distribution_get, dbcsr_distribution_type, &
        dbcsr_finalize, dbcsr_get_data_size, dbcsr_get_info, dbcsr_get_num_blocks, &
        dbcsr_get_occupation, dbcsr_get_readonly_block_p, dbcsr_get_stored_coordinates, &
        dbcsr_has_symmetry, dbcsr_iterator_blocks_left, dbcsr_iterator_next_block, &
        dbcsr_iterator_readonly_start, dbcsr_iterator_start, dbcsr_iterator_stop, &
        dbcsr_iterator_type, dbcsr_multiply, dbcsr_p_type, dbcsr_put_block, dbcsr_release, &
        dbcsr_reserve_blocks, dbcsr_type, dbcsr_work_create
   USE dbm_tests,                       ONLY: generate_larnv_seed
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE machine,                         ONLY: default_output_unit
   USE message_passing,                 ONLY: mp_comm_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: dbcsr_hadamard_product
   PUBLIC :: dbcsr_hadamard_product_inplace
   PUBLIC :: dbcsr_contract_ABA
   PUBLIC :: dbcsr_maxabs
   PUBLIC :: dbcsr_frobenius_norm
   PUBLIC :: dbcsr_gershgorin_norm
   PUBLIC :: dbcsr_init_random
   PUBLIC :: dbcsr_reserve_diag_blocks
   PUBLIC :: dbcsr_reserve_all_blocks
   PUBLIC :: dbcsr_add_on_diag
   PUBLIC :: dbcsr_dot, dbcsr_dot_batch
   PUBLIC :: dbcsr_trace
   PUBLIC :: dbcsr_get_block_diag
   PUBLIC :: dbcsr_block_diag_type, dbcsr_block_diag_create, dbcsr_block_diag_sum_add, &
             dbcsr_block_diag_release
   PUBLIC :: dbcsr_scale_by_vector
   PUBLIC :: dbcsr_get_diag
   PUBLIC :: dbcsr_set_diag
   PUBLIC :: dbcsr_checksum
   PUBLIC :: dbcsr_print

   TYPE dbcsr_diag_block_type
      REAL(KIND=dp), DIMENSION(:, :), POINTER :: block => NULL()
   END TYPE dbcsr_diag_block_type

   TYPE dbcsr_block_diag_type
      TYPE(dbcsr_diag_block_type), ALLOCATABLE, DIMENSION(:) :: blocks
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:), POINTER       :: data => NULL()
      TYPE(mp_comm_type)                                     :: group = mp_comm_type()
   END TYPE dbcsr_block_diag_type

CONTAINS

! **************************************************************************************************
!> \brief Hadamard product: C = A . B (C needs to be different from A and B). C gets the blocks present
!>        in both A and B; see dbcsr_hadamard_product_inplace for the in-place product A = factor A . B.
!> \param matrix_a ...
!> \param matrix_b ...
!> \param matrix_c ...
! **************************************************************************************************
   SUBROUTINE dbcsr_hadamard_product(matrix_a, matrix_b, matrix_c)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_a, matrix_b
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_c

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_hadamard_product'

      INTEGER                                            :: col, handle, nblkrows_tot_a, &
                                                            nblkrows_tot_b, nblkrows_tot_c, row
      LOGICAL                                            :: found_b
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block_a, block_b
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      CALL dbcsr_get_info(matrix_a, nblkrows_total=nblkrows_tot_a)
      CALL dbcsr_get_info(matrix_b, nblkrows_total=nblkrows_tot_b)
      CALL dbcsr_get_info(matrix_c, nblkrows_total=nblkrows_tot_c)
      IF (nblkrows_tot_a /= nblkrows_tot_b .OR. nblkrows_tot_a /= nblkrows_tot_c) THEN
         CPABORT("matrices not consistent")
      END IF

      CALL dbcsr_clear(matrix_c)
      CALL dbcsr_work_create(matrix_c, work_mutable=.TRUE.)
!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix_a, matrix_b, matrix_c) &
!$OMP PRIVATE(iter, row, col, block_a, block_b, found_b)
      CALL dbcsr_iterator_readonly_start(iter, matrix_a)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block_a)
         CALL dbcsr_get_readonly_block_p(matrix_b, row, col, block_b, found_b)
         IF (found_b) THEN
            CALL dbcsr_put_block(matrix_c, row, col, block_a*block_b)
         END IF
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL
      CALL dbcsr_finalize(matrix_c)
      CALL timestop(handle)
   END SUBROUTINE dbcsr_hadamard_product

! **************************************************************************************************
!> \brief Form A = factor * (A element-wise B) in place, without changing A's block structure: blocks of A
!>        without a partner in B are set to zero. Unlike dbcsr_hadamard_product, no third matrix C.
!> \param matrix_A First factor, overwritten by the product.
!> \param matrix_B Second factor; a missing block represents zero.
!> \param factor Product scale factor.
! **************************************************************************************************
   SUBROUTINE dbcsr_hadamard_product_inplace(matrix_A, matrix_B, factor)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_A
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix_B
      REAL(KIND=dp), INTENT(IN)                          :: factor

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_hadamard_product_inplace'

      INTEGER                                            :: handle, icol, irow
      LOGICAL                                            :: found
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block_A, block_B
      TYPE(dbcsr_iterator_type)                          :: iterator

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix_A, matrix_B, factor) &
!$OMP PRIVATE(iterator, irow, icol, block_A, block_B, found)
      CALL dbcsr_iterator_start(iterator, matrix_A)
      DO WHILE (dbcsr_iterator_blocks_left(iterator))
         CALL dbcsr_iterator_next_block(iterator, irow, icol, block_A)
         CALL dbcsr_get_readonly_block_p(matrix_B, irow, icol, block_B, found)
         IF (found) THEN
            block_A(:, :) = factor*block_A(:, :)*block_B(:, :)
         ELSE
            block_A(:, :) = 0.0_dp
         END IF
      END DO
      CALL dbcsr_iterator_stop(iterator)
!$OMP END PARALLEL

      CALL timestop(handle)
   END SUBROUTINE dbcsr_hadamard_product_inplace

! **************************************************************************************************
!> \brief Computes C = op(A) B op(A)^T for DBCSR matrices, with op(A) = A or op(A) = A^T.
!> \param trans_A "N": op(A) = A, C = A B A^T; "T": op(A) = A^T, C = A^T B A
!> \param matrix_A left and right matrix A
!> \param matrix_B input matrix B
!> \param matrix_C output matrix C
!> \param eps_filter filtering threshold for both matrix multiplications
!> \param retain_sparsity if true, only existing blocks of C are filled
! **************************************************************************************************
   SUBROUTINE dbcsr_contract_ABA(trans_A, matrix_A, matrix_B, matrix_C, eps_filter, retain_sparsity)
      CHARACTER(LEN=1), INTENT(IN)                       :: trans_A
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_A, matrix_B, matrix_C
      REAL(KIND=dp), INTENT(IN)                          :: eps_filter
      LOGICAL, INTENT(IN), OPTIONAL                      :: retain_sparsity

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_contract_ABA'

      INTEGER                                            :: handle
      LOGICAL                                            :: my_retain_sparsity
      TYPE(dbcsr_type)                                   :: work

      CALL timeset(routineN, handle)

      my_retain_sparsity = .FALSE.
      IF (PRESENT(retain_sparsity)) my_retain_sparsity = retain_sparsity

      CALL dbcsr_create(work, template=matrix_A)

      SELECT CASE (trans_A)
      CASE ("N")
         ! C = A B A^T
         CALL dbcsr_multiply("N", "N", 1.0_dp, matrix_A, matrix_B, &
                             0.0_dp, work, filter_eps=eps_filter)
         CALL dbcsr_multiply("N", "T", 1.0_dp, work, matrix_A, &
                             0.0_dp, matrix_C, filter_eps=eps_filter, &
                             retain_sparsity=my_retain_sparsity)
      CASE ("T")
         ! C = A^T B A
         CALL dbcsr_multiply("N", "N", 1.0_dp, matrix_B, matrix_A, &
                             0.0_dp, work, filter_eps=eps_filter)
         CALL dbcsr_multiply("T", "N", 1.0_dp, matrix_A, work, &
                             0.0_dp, matrix_C, filter_eps=eps_filter, &
                             retain_sparsity=my_retain_sparsity)
      CASE DEFAULT
         CPABORT("trans_A of dbcsr_contract_ABA must be N or T")
      END SELECT
      CALL dbcsr_release(work)

      CALL timestop(handle)

   END SUBROUTINE dbcsr_contract_ABA

! **************************************************************************************************
!> \brief Compute the maxabs norm of a dbcsr matrix
!> \param matrix ...
!> \return ...
! **************************************************************************************************
   FUNCTION dbcsr_maxabs(matrix) RESULT(norm)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      REAL(dp)                                           :: norm

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'dbcsr_maxabs'

      INTEGER                                            :: handle
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(mp_comm_type)                                 :: group

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      norm = 0.0_dp
!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix) PRIVATE(iter, block) REDUCTION(MAX:norm)
      CALL dbcsr_iterator_readonly_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, block=block)
         norm = MAX(norm, MAXVAL(ABS(block)))
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

      CALL dbcsr_get_info(matrix, group=group)
      CALL group%max(norm)

      CALL timestop(handle)
   END FUNCTION dbcsr_maxabs

! **************************************************************************************************
!> \brief Compute the frobenius norm of a dbcsr matrix
!> \param matrix ...
!> \return ...
! **************************************************************************************************
   FUNCTION dbcsr_frobenius_norm(matrix) RESULT(norm)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      REAL(dp)                                           :: norm

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_frobenius_norm'

      INTEGER                                            :: col, handle, row
      LOGICAL                                            :: has_symmetry
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(mp_comm_type)                                 :: group

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      has_symmetry = dbcsr_has_symmetry(matrix)
      norm = 0.0_dp
!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, has_symmetry) &
!$OMP PRIVATE(iter, row, col, block) REDUCTION(+:norm)
      CALL dbcsr_iterator_readonly_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block)
         IF (has_symmetry .AND. row /= col) THEN
            norm = norm + 2.0_dp*SUM(block**2)
         ELSE
            norm = norm + SUM(block**2)
         END IF
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

      CALL dbcsr_get_info(matrix, group=group)
      CALL group%sum(norm)
      norm = SQRT(norm)

      CALL timestop(handle)
   END FUNCTION dbcsr_frobenius_norm

! **************************************************************************************************
!> \brief Compute the gershgorin norm of a dbcsr matrix
!> \param matrix ...
!> \return ...
! **************************************************************************************************
   FUNCTION dbcsr_gershgorin_norm(matrix) RESULT(norm)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      REAL(dp)                                           :: norm

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_gershgorin_norm'

      INTEGER                                            :: col, col_offset, handle, i, j, ncol, &
                                                            nrow, row, row_offset
      LOGICAL                                            :: has_symmetry
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: buffer, buffer_priv
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(mp_comm_type)                                 :: group

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      has_symmetry = dbcsr_has_symmetry(matrix)
      CALL dbcsr_get_info(matrix, nfullrows_total=nrow, nfullcols_total=ncol)
      CPASSERT(nrow == ncol)
      ALLOCATE (buffer(nrow))
      buffer = 0.0_dp

!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, has_symmetry, nrow, buffer) &
!$OMP PRIVATE(iter, row, col, block, row_offset, col_offset, i, j, buffer_priv)
      ALLOCATE (buffer_priv(nrow))
      buffer_priv(:) = 0.0_dp
      CALL dbcsr_iterator_readonly_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block, row_offset=row_offset, col_offset=col_offset)
         DO j = 1, SIZE(block, 2)
            DO i = 1, SIZE(block, 1)
               buffer_priv(row_offset + i - 1) = buffer_priv(row_offset + i - 1) + ABS(block(i, j))
               IF (has_symmetry .AND. row /= col) THEN
                  buffer_priv(col_offset + j - 1) = buffer_priv(col_offset + j - 1) + ABS(block(i, j))
               END IF
            END DO
         END DO
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP CRITICAL(dbcsr_gershgorin_crit)
      buffer(:) = buffer(:) + buffer_priv(:)
!$OMP END CRITICAL(dbcsr_gershgorin_crit)
      DEALLOCATE (buffer_priv)
!$OMP END PARALLEL

      CALL dbcsr_get_info(matrix, group=group)
      CALL group%sum(buffer)
      norm = MAXVAL(buffer)
      DEALLOCATE (buffer)

      CALL timestop(handle)
   END FUNCTION dbcsr_gershgorin_norm

! **************************************************************************************************
!> \brief Fills the given matrix with random numbers.
!> \param matrix ...
!> \param keep_sparsity ...
! **************************************************************************************************
   SUBROUTINE dbcsr_init_random(matrix, keep_sparsity)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      LOGICAL, OPTIONAL                                  :: keep_sparsity

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'dbcsr_init_random'

      INTEGER                                            :: col, col_size, handle, ncol, nrow, row, &
                                                            row_size
      INTEGER, DIMENSION(4)                              :: iseed
      LOGICAL                                            :: my_keep_sparsity
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      my_keep_sparsity = .FALSE.
      IF (PRESENT(keep_sparsity)) my_keep_sparsity = keep_sparsity
      IF (.NOT. my_keep_sparsity) CALL dbcsr_reserve_all_blocks(matrix)
      CALL dbcsr_get_info(matrix, nblkrows_total=nrow, nblkcols_total=ncol)

!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, nrow, ncol) &
!$OMP PRIVATE(iter, row, col, block, row_size, col_size, iseed)
      CALL dbcsr_iterator_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block, row_size=row_size, col_size=col_size)
         ! set the seed for dlarnv, is here to guarantee same value of the random numbers
         ! for all layouts (and block distributions)
         iseed = generate_larnv_seed(row, nrow, col, ncol, 1)
         CALL dlarnv(1, iseed, row_size*col_size, block(1, 1))
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

      CALL timestop(handle)
   END SUBROUTINE dbcsr_init_random

! **************************************************************************************************
!> \brief Reserves all diagonal blocks.
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbcsr_reserve_diag_blocks(matrix)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_reserve_diag_blocks'

      INTEGER                                            :: handle, i, k, mynode, nblkcols_total, &
                                                            nblkrows_total, owner
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: local_diag
      INTEGER, DIMENSION(:), POINTER                     :: local_rows
      TYPE(dbcsr_distribution_type)                      :: dist

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      CALL dbcsr_get_info(matrix, nblkrows_total=nblkrows_total, nblkcols_total=nblkcols_total)
      CPASSERT(nblkrows_total == nblkcols_total)

      CALL dbcsr_get_info(matrix, local_rows=local_rows, distribution=dist)
      CALL dbcsr_distribution_get(dist, mynode=mynode)
      ALLOCATE (local_diag(SIZE(local_rows)))

      k = 0
      DO i = 1, SIZE(local_rows)
         CALL dbcsr_get_stored_coordinates(matrix, row=local_rows(i), column=local_rows(i), processor=owner)
         IF (owner == mynode) THEN
            k = k + 1
            local_diag(k) = local_rows(i)
         END IF
      END DO

      CALL dbcsr_reserve_blocks(matrix, rows=local_diag(1:k), cols=local_diag(1:k))
      DEALLOCATE (local_diag)

      CALL timestop(handle)
   END SUBROUTINE dbcsr_reserve_diag_blocks

! **************************************************************************************************
!> \brief Reserves all blocks.
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbcsr_reserve_all_blocks(matrix)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_reserve_all_blocks'

      INTEGER                                            :: handle, i, j, k, n
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: cols, rows
      INTEGER, DIMENSION(:), POINTER                     :: local_cols, local_rows

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      CALL dbcsr_get_info(matrix, local_rows=local_rows, local_cols=local_cols)
      n = SIZE(local_rows)*SIZE(local_cols)
      ALLOCATE (rows(n), cols(n))

      k = 0
      DO i = 1, SIZE(local_rows)
      DO j = 1, SIZE(local_cols)
         k = k + 1
         rows(k) = local_rows(i)
         cols(k) = local_cols(j)
      END DO
      END DO

      CALL dbcsr_reserve_blocks(matrix, rows=rows(1:k), cols=cols(1:k))
      DEALLOCATE (rows, cols)

      CALL timestop(handle)
   END SUBROUTINE dbcsr_reserve_all_blocks

! **************************************************************************************************
!> \brief Adds the given scalar to the diagonal of the matrix. Reserves any missing diagonal blocks.
!> \param matrix ...
!> \param alpha ...
! **************************************************************************************************
   SUBROUTINE dbcsr_add_on_diag(matrix, alpha)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      REAL(KIND=dp), INTENT(IN)                          :: alpha

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'dbcsr_add_on_diag'

      INTEGER                                            :: col, col_size, handle, i, row, row_size
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      CALL dbcsr_reserve_diag_blocks(matrix)

!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, alpha) &
!$OMP PRIVATE(iter, row, col, block, row_size, col_size, i)
      CALL dbcsr_iterator_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block, row_size=row_size, col_size=col_size)
         IF (row == col) THEN
            CPASSERT(row_size == col_size)
            DO i = 1, row_size
               block(i, i) = block(i, i) + alpha
            END DO
         END IF
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

      CALL timestop(handle)
   END SUBROUTINE dbcsr_add_on_diag

! **************************************************************************************************
!> \brief Computes the dot product of two matrices, also known as the trace of their matrix product.
!> \param matrix_a ...
!> \param matrix_b ...
!> \param trace ...
! **************************************************************************************************
   SUBROUTINE dbcsr_dot(matrix_a, matrix_b, trace)
      TYPE(dbcsr_type), INTENT(IN), TARGET               :: matrix_a, matrix_b
      REAL(KIND=dp), INTENT(OUT)                         :: trace

      REAL(KIND=dp)                                      :: values(1)
      TYPE(dbcsr_p_type)                                 :: a(1), b(1)

      a(1)%matrix => matrix_a
      b(1)%matrix => matrix_b
      CALL dbcsr_dot_batch(a, b, values)
      trace = values(1)
   END SUBROUTINE dbcsr_dot

! **************************************************************************************************
!> \brief Evaluate several dot products in one OpenMP region; MPI reductions remain outside it.
!> \param matrix_a first operands, in reduction order
!> \param matrix_b second operands
!> \param trace dot products
!> \param comm optional common communicator; all operands must use this exact communicator
! **************************************************************************************************
   SUBROUTINE dbcsr_dot_batch(matrix_a, matrix_b, trace, comm)
      TYPE(dbcsr_p_type), INTENT(IN)                     :: matrix_a(:), matrix_b(:)
      REAL(KIND=dp), INTENT(OUT)                         :: trace(SIZE(matrix_a))
      CLASS(mp_comm_type), INTENT(IN), OPTIONAL          :: comm

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'dbcsr_dot_batch'

      INTEGER                                            :: col, handle, i, row
      LOGICAL                                            :: found_b, has_symmetry
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block_a, block_b
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(mp_comm_type)                                 :: group

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      CPASSERT(SIZE(matrix_a) == SIZE(matrix_b))
      DO i = 1, SIZE(matrix_a)
         has_symmetry = dbcsr_has_symmetry(matrix_a(i)%matrix)
         CPASSERT(has_symmetry .EQV. dbcsr_has_symmetry(matrix_b(i)%matrix))
         IF (PRESENT(comm)) THEN
            CALL dbcsr_get_info(matrix_a(i)%matrix, group=group)
            CPASSERT(group == comm)
         END IF
      END DO

      trace = 0.0_dp
!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix_a, matrix_b) &
!$OMP PRIVATE(i, iter, row, col, block_a, block_b, found_b, has_symmetry) REDUCTION(+:trace)
      DO i = 1, SIZE(matrix_a)
         has_symmetry = dbcsr_has_symmetry(matrix_a(i)%matrix)
         CALL dbcsr_iterator_readonly_start(iter, matrix_a(i)%matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, row, col, block_a)
            IF (SIZE(block_a) == 0) CYCLE ! Skip zero-sized blocks.
            CALL dbcsr_get_readonly_block_p(matrix_b(i)%matrix, row, col, block_b, found_b)
            IF (found_b) THEN
               IF (has_symmetry .AND. row /= col) THEN
                  trace(i) = trace(i) + 2.0_dp*SUM(block_a*block_b)
               ELSE
                  trace(i) = trace(i) + SUM(block_a*block_b)
               END IF
            END IF
         END DO
         CALL dbcsr_iterator_stop(iter)
      END DO
!$OMP END PARALLEL

      IF (PRESENT(comm)) THEN
         IF (SIZE(trace) > 0 .AND. comm%num_pe > 1) CALL comm%sum(trace)
      ELSE
         DO i = 1, SIZE(matrix_a)
            CALL dbcsr_get_info(matrix_a(i)%matrix, group=group)
            IF (group%num_pe > 1) CALL group%sum(trace(i))
         END DO
      END IF

      CALL timestop(handle)
   END SUBROUTINE dbcsr_dot_batch

! **************************************************************************************************
!> \brief Computes the trace of the given matrix, also known as the sum of its diagonal elements.
!> \param matrix ...
!> \param trace ...
! **************************************************************************************************
   SUBROUTINE dbcsr_trace(matrix, trace)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      REAL(KIND=dp), INTENT(OUT)                         :: trace

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'dbcsr_trace'

      INTEGER                                            :: col, col_size, handle, i, row, row_size
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(mp_comm_type)                                 :: group

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      trace = 0.0_dp
!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix) &
!$OMP PRIVATE(iter, row, col, block, row_size, col_size, i) REDUCTION(+:trace)
      CALL dbcsr_iterator_readonly_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block, row_size=row_size, col_size=col_size)
         IF (row == col) THEN
            CPASSERT(row_size == col_size)
            DO i = 1, row_size
               trace = trace + block(i, i)
            END DO
         END IF
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

      CALL dbcsr_get_info(matrix, group=group)
      CALL group%sum(trace)

      CALL timestop(handle)
   END SUBROUTINE dbcsr_trace

! **************************************************************************************************
!> \brief Copies the diagonal blocks of matrix into diag.
!> \param matrix ...
!> \param diag ...
! **************************************************************************************************
   SUBROUTINE dbcsr_get_block_diag(matrix, diag)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      TYPE(dbcsr_type), INTENT(INOUT)                    :: diag

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_get_block_diag'

      CHARACTER(LEN=default_string_length)               :: name
      INTEGER                                            :: col, handle, row
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      CALL dbcsr_get_info(matrix, name=name)
      CALL dbcsr_create(diag, template=matrix, name='diag of '//name)
      CALL dbcsr_work_create(diag, work_mutable=.TRUE.)

!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, diag) PRIVATE(iter, row, col, block)
      CALL dbcsr_iterator_readonly_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block)
         IF (row == col) THEN
            CALL dbcsr_put_block(diag, row, col, block)
         END IF
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL
      CALL dbcsr_finalize(diag)

      CALL timestop(handle)
   END SUBROUTINE dbcsr_get_block_diag

! **************************************************************************************************
!> \brief Creates a replicated array of all diagonal blocks of matrix.
!> \param diag ...
!> \param matrix ...
!> \param copy_data If .TRUE. (default), copies and replicates matrix's diagonal blocks;
!>                  if .FALSE., initializes all diagonal blocks to zero.
! **************************************************************************************************
   SUBROUTINE dbcsr_block_diag_create(diag, matrix, copy_data)
      TYPE(dbcsr_block_diag_type), INTENT(OUT)           :: diag
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      LOGICAL, INTENT(IN), OPTIONAL                      :: copy_data

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_block_diag_create'

      INTEGER                                            :: col, handle, i, nblk, nze, off, row
      INTEGER, DIMENSION(:), POINTER                     :: col_blk_size, row_blk_size
      LOGICAL                                            :: my_copy_data
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      my_copy_data = .TRUE.
      IF (PRESENT(copy_data)) my_copy_data = copy_data

      CALL dbcsr_get_info(matrix, row_blk_size=row_blk_size, col_blk_size=col_blk_size, &
                          group=diag%group)
      nblk = MIN(SIZE(row_blk_size), SIZE(col_blk_size))
      nze = SUM(row_blk_size(1:nblk)*col_blk_size(1:nblk))

      ALLOCATE (diag%data(MAX(1, nze)))
      diag%data(:) = 0.0_dp
      ALLOCATE (diag%blocks(nblk))
      off = 0
      DO i = 1, nblk
         IF (row_blk_size(i) > 0 .AND. col_blk_size(i) > 0) THEN
            diag%blocks(i)%block(1:row_blk_size(i), 1:col_blk_size(i)) => &
               diag%data(off + 1:off + row_blk_size(i)*col_blk_size(i))
            off = off + row_blk_size(i)*col_blk_size(i)
         ELSE
            diag%blocks(i)%block(1:row_blk_size(i), 1:col_blk_size(i)) => diag%data(1:0)
         END IF
      END DO

      IF (my_copy_data) THEN
!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, diag) PRIVATE(iter, row, col, block)
         CALL dbcsr_iterator_readonly_start(iter, matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, row, col, block)
            IF (row == col) THEN
               diag%blocks(row)%block(:, :) = block(:, :)
            END IF
         END DO
         CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL
         IF (nze > 0) CALL diag%group%sum(diag%data(1:nze))
      END IF

      CALL timestop(handle)
   END SUBROUTINE dbcsr_block_diag_create

! **************************************************************************************************
!> \brief Sums replicated diagonal blocks across ranks and adds them to matrix's diagonal blocks.
!> \param diag ...
!> \param matrix ...
! **************************************************************************************************
   SUBROUTINE dbcsr_block_diag_sum_add(diag, matrix)
      TYPE(dbcsr_block_diag_type), INTENT(INOUT)         :: diag
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_block_diag_sum_add'

      INTEGER                                            :: col, handle, row
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      CALL diag%group%sum(diag%data)

!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, diag) PRIVATE(iter, row, col, block)
      CALL dbcsr_iterator_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block)
         IF (row == col) THEN
            block(:, :) = block(:, :) + diag%blocks(row)%block(:, :)
         END IF
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

      CALL timestop(handle)
   END SUBROUTINE dbcsr_block_diag_sum_add

! **************************************************************************************************
!> \brief Releases a replicated block-diagonal container.
!> \param diag ...
! **************************************************************************************************
   SUBROUTINE dbcsr_block_diag_release(diag)
      TYPE(dbcsr_block_diag_type), INTENT(INOUT)         :: diag

      IF (ALLOCATED(diag%blocks)) DEALLOCATE (diag%blocks)
      IF (ASSOCIATED(diag%data)) DEALLOCATE (diag%data)
   END SUBROUTINE dbcsr_block_diag_release

! **************************************************************************************************
!> \brief Scales the rows/columns of given matrix.
!> \param matrix Matrix to be scaled in-place.
!> \param alpha Vector with scaling factors.
!> \param side Side from which to apply the vector. Allowed values are 'right' and 'left'.
! **************************************************************************************************
   SUBROUTINE dbcsr_scale_by_vector(matrix, alpha, side)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: alpha
      CHARACTER(LEN=*), INTENT(IN)                       :: side

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_scale_by_vector'

      INTEGER                                            :: col_offset, col_size, handle, i, &
                                                            nfullcols_total, nfullrows_total, &
                                                            row_offset, row_size
      LOGICAL                                            :: right
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      IF (side == 'right') THEN
         right = .TRUE.
      ELSE IF (side == 'left') THEN
         right = .FALSE.
      ELSE
         CPABORT("Unknown side: "//TRIM(side))
      END IF

      ! Check that alpha and matrix have matching sizes.
      CALL dbcsr_get_info(matrix, nfullrows_total=nfullrows_total, nfullcols_total=nfullcols_total)
      IF (right) THEN
         CPASSERT(nfullcols_total == SIZE(alpha))
      ELSE
         CPASSERT(nfullrows_total == SIZE(alpha))
      END IF

!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, alpha, right) &
!$OMP PRIVATE(iter, block, row_size, col_size, row_offset, col_offset, i)
      CALL dbcsr_iterator_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, block=block, row_size=row_size, col_size=col_size, &
                                        row_offset=row_offset, col_offset=col_offset)
         IF (SIZE(block) == 0) CYCLE ! Skip zero-sized blocks.
         IF (right) THEN
            DO i = 1, col_size
               block(:, i) = block(:, i)*alpha(col_offset + i - 1)
            END DO
         ELSE
            DO i = 1, row_size
               block(i, :) = block(i, :)*alpha(row_offset + i - 1)
            END DO
         END IF
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

      CALL timestop(handle)
   END SUBROUTINE dbcsr_scale_by_vector

! **************************************************************************************************
!> \brief Copies the diagonal elements from the given matrix into the given array.
!> \param matrix ...
!> \param diag ...
! **************************************************************************************************
   SUBROUTINE dbcsr_get_diag(matrix, diag)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: diag

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'dbcsr_get_diag'

      INTEGER                                            :: col, col_size, handle, i, &
                                                            nfullcols_total, nfullrows_total, row, &
                                                            row_offset, row_size
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      CALL dbcsr_get_info(matrix, nfullrows_total=nfullrows_total, nfullcols_total=nfullcols_total)
      CPASSERT(nfullrows_total == nfullcols_total)
      CPASSERT(nfullrows_total == SIZE(diag))

      diag(:) = 0.0_dp
!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, diag) &
!$OMP PRIVATE(iter, row, col, block, row_size, col_size, row_offset, i)
      CALL dbcsr_iterator_readonly_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block, row_size=row_size, &
                                        col_size=col_size, row_offset=row_offset)
         IF (row == col) THEN
            CPASSERT(row_size == col_size)
            DO i = 1, row_size
               diag(row_offset + i - 1) = block(i, i)
            END DO
         END IF
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

      CALL timestop(handle)
   END SUBROUTINE dbcsr_get_diag

! **************************************************************************************************
!> \brief Copies the diagonal elements from the given array into the given matrix.
!> \param matrix ...
!> \param diag ...
! **************************************************************************************************
   SUBROUTINE dbcsr_set_diag(matrix, diag)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: diag

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'dbcsr_set_diag'

      INTEGER                                            :: col, col_size, handle, i, &
                                                            nfullcols_total, nfullrows_total, row, &
                                                            row_offset, row_size
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      CALL dbcsr_get_info(matrix, nfullrows_total=nfullrows_total, nfullcols_total=nfullcols_total)
      CPASSERT(nfullrows_total == nfullcols_total)
      CPASSERT(nfullrows_total == SIZE(diag))

      CALL dbcsr_reserve_diag_blocks(matrix)

!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, diag) &
!$OMP PRIVATE(iter, row, col, block, row_size, col_size, row_offset, i)
      CALL dbcsr_iterator_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, row, col, block, row_size=row_size, &
                                        col_size=col_size, row_offset=row_offset)
         IF (row == col) THEN
            CPASSERT(row_size == col_size)
            DO i = 1, row_size
               block(i, i) = diag(row_offset + i - 1)
            END DO
         END IF
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

      CALL timestop(handle)
   END SUBROUTINE dbcsr_set_diag

! **************************************************************************************************
!> \brief Calculates the checksum of a DBCSR matrix.
!> \param matrix ...
!> \param pos Enable position-dependent checksum.
!> \return ...
! **************************************************************************************************
   FUNCTION dbcsr_checksum(matrix, pos) RESULT(checksum)

      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      LOGICAL, INTENT(IN), OPTIONAL                      :: pos
      REAL(KIND=dp)                                      :: checksum

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'dbcsr_checksum'

      INTEGER                                            :: col_offset, col_size, handle, i, j, &
                                                            row_offset, row_size
      LOGICAL                                            :: my_pos
      REAL(KIND=dp)                                      :: position_factor
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter
      TYPE(mp_comm_type)                                 :: group

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      my_pos = .FALSE.
      IF (PRESENT(pos)) THEN
         my_pos = pos
      END IF

      checksum = 0.0_dp
!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, my_pos) &
!$OMP PRIVATE(iter, block, row_size, col_size, row_offset, col_offset, i, j, position_factor) &
!$OMP REDUCTION(+:checksum)
      CALL dbcsr_iterator_readonly_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, block=block, row_size=row_size, col_size=col_size, &
                                        row_offset=row_offset, col_offset=col_offset)
         IF (my_pos) THEN
            DO i = 1, row_size
            DO j = 1, col_size
               position_factor = LOG(REAL((row_offset + i - 1)*(col_offset + j - 1), KIND=dp))
               checksum = checksum + block(i, j)*position_factor
            END DO
            END DO
         ELSE
            checksum = checksum + SUM(block**2)
         END IF
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

      CALL dbcsr_get_info(matrix, group=group)
      CALL group%sum(checksum)

      CALL timestop(handle)
   END FUNCTION dbcsr_checksum

! **************************************************************************************************
!> \brief Prints given matrix in matlab format (only present blocks).
!> \param matrix ...
!> \param variable_name ...
!> \param unit_nr ...
! **************************************************************************************************
   SUBROUTINE dbcsr_print(matrix, variable_name, unit_nr)
      TYPE(dbcsr_type), INTENT(IN)                       :: matrix
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: variable_name
      INTEGER, INTENT(IN), OPTIONAL                      :: unit_nr

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'dbcsr_print'

      CHARACTER(LEN=default_string_length)               :: my_variable_name, name
      INTEGER :: col_offset, col_size, handle, i, iw, j, nblkcols_total, nblkrows_total, &
         nfullcols_total, nfullrows_total, row_offset, row_size
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block
      TYPE(dbcsr_iterator_type)                          :: iter

      CALL timeset(routineN, handle)
      CPASSERT(omp_get_num_threads() == 1)

      iw = default_output_unit
      IF (PRESENT(unit_nr)) iw = unit_nr

      my_variable_name = 'a'
      IF (PRESENT(variable_name)) my_variable_name = variable_name

      ! Print matrix properties.
      CALL dbcsr_get_info(matrix, name=name, &
                          nblkrows_total=nblkrows_total, nblkcols_total=nblkcols_total, &
                          nfullrows_total=nfullrows_total, nfullcols_total=nfullcols_total)
      WRITE (iw, *) "===", routineN, "==="
      WRITE (iw, *) "Name:", name
      WRITE (iw, *) "Symmetry:", dbcsr_has_symmetry(matrix)
      WRITE (iw, *) "Number of blocks:", dbcsr_get_num_blocks(matrix)
      WRITE (iw, *) "Data size:", dbcsr_get_data_size(matrix)
      WRITE (iw, *) "Occupation:", dbcsr_get_occupation(matrix)
      WRITE (iw, *) "Full size:", nfullrows_total, "x", nfullcols_total
      WRITE (iw, *) "Blocked size:", nblkrows_total, "x", nblkcols_total

      ! Print matrix blocks.
!$OMP PARALLEL DEFAULT(NONE) SHARED(matrix, iw, my_variable_name) &
!$OMP PRIVATE(iter, block, row_size, col_size, row_offset, col_offset, i, j)
      CALL dbcsr_iterator_readonly_start(iter, matrix)
      DO WHILE (dbcsr_iterator_blocks_left(iter))
         CALL dbcsr_iterator_next_block(iter, block=block, row_size=row_size, col_size=col_size, &
                                        row_offset=row_offset, col_offset=col_offset)
!$OMP CRITICAL(dbcsr_print_crit)
         DO i = 1, row_size
         DO j = 1, col_size
            WRITE (iw, '(A,I4,A,I4,A,E23.16,A)') TRIM(my_variable_name)//'(', &
               row_offset + i - 1, ',', col_offset + j - 1, ')=', block(i, j), ';'
         END DO
         END DO
!$OMP END CRITICAL(dbcsr_print_crit)
      END DO
      CALL dbcsr_iterator_stop(iter)
!$OMP END PARALLEL

      CALL timestop(handle)
   END SUBROUTINE dbcsr_print

END MODULE cp_dbcsr_contrib
