!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Common DBCSR matrix operations used by GW modules.
!> \par History
!>      09.2026 created Jan Wilhelm
! **************************************************************************************************
MODULE gw_utils_dbcsr
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_create, dbcsr_get_block_p, dbcsr_iterator_blocks_left, &
        dbcsr_iterator_next_block, dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_type, &
        dbcsr_multiply, dbcsr_p_type, dbcsr_release, dbcsr_set, dbcsr_type
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_fm_types,                     ONLY: cp_fm_type
   USE kinds,                           ONLY: dp
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: dbcsr_contract_ABA, dbcsr_weighted_sum_to_fm, hadamard_product_inplace

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_utils_dbcsr'

CONTAINS

! **************************************************************************************************
!> \brief Form A = factor * (A element-wise B) without changing A's block structure.
!> \param matrix_A First factor, overwritten by the product.
!> \param matrix_B Second factor; a missing block represents zero.
!> \param factor Product scale factor.
! **************************************************************************************************
   SUBROUTINE hadamard_product_inplace(matrix_A, matrix_B, factor)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix_A, matrix_B
      REAL(KIND=dp), INTENT(IN)                          :: factor

      CHARACTER(LEN=*), PARAMETER :: routineN = 'hadamard_product_inplace'

      INTEGER                                            :: handle, icol, irow
      LOGICAL                                            :: found
      REAL(KIND=dp), DIMENSION(:, :), POINTER            :: block_A, block_B
      TYPE(dbcsr_iterator_type)                          :: iterator

      CALL timeset(routineN, handle)

      CALL dbcsr_iterator_start(iterator, matrix_A)
      DO WHILE (dbcsr_iterator_blocks_left(iterator))
         CALL dbcsr_iterator_next_block(iterator, irow, icol, block_A)
         CALL dbcsr_get_block_p(matrix_B, irow, icol, block_B, found)
         IF (found) THEN
            block_A(:, :) = factor*block_A(:, :)*block_B(:, :)
         ELSE
            block_A(:, :) = 0.0_dp
         END IF
      END DO
      CALL dbcsr_iterator_stop(iterator)

      CALL timestop(handle)
   END SUBROUTINE hadamard_product_inplace

! **************************************************************************************************
!> \brief Computes C=A B A^T or C=A^T B A for DBCSR matrices.
!> \param trans_A_left transposition applied to the left occurrence of A
!> \param trans_A_right transposition applied to the right occurrence of A
!> \param matrix_A left and right matrix A
!> \param matrix_B input matrix B
!> \param matrix_C output matrix C
!> \param eps_filter filtering threshold for both matrix multiplications
!> \param retain_sparsity if true, only existing blocks of C are filled
! **************************************************************************************************
   SUBROUTINE dbcsr_contract_ABA(trans_A_left, trans_A_right, matrix_A, matrix_B, matrix_C, &
                                 eps_filter, retain_sparsity)
      CHARACTER(LEN=1), INTENT(IN)                       :: trans_A_left, trans_A_right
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

      IF (trans_A_left == "N" .AND. trans_A_right == "T") THEN
         ! C = A B A^T
         CALL dbcsr_multiply("N", "N", 1.0_dp, matrix_A, matrix_B, &
                             0.0_dp, work, filter_eps=eps_filter)
         CALL dbcsr_multiply("N", "T", 1.0_dp, work, matrix_A, &
                             0.0_dp, matrix_C, filter_eps=eps_filter, &
                             retain_sparsity=my_retain_sparsity)
      ELSE IF (trans_A_left == "T" .AND. trans_A_right == "N") THEN
         ! C = A^T B A
         CALL dbcsr_multiply("N", "N", 1.0_dp, matrix_B, matrix_A, &
                             0.0_dp, work, filter_eps=eps_filter)
         CALL dbcsr_multiply("T", "N", 1.0_dp, matrix_A, work, &
                             0.0_dp, matrix_C, filter_eps=eps_filter, &
                             retain_sparsity=my_retain_sparsity)
      ELSE
         CPABORT("Unsupported transposition pair in dbcsr_contract_ABA")
      END IF
      CALL dbcsr_release(work)

      CALL timestop(handle)

   END SUBROUTINE dbcsr_contract_ABA

! **************************************************************************************************
!> \brief Weighted sum of DBCSR matrices, copied to a full matrix, e.g. the time-to-frequency
!>        transform χ_PQ(iω_j) = Σ_t w_jt χ_PQ(iτ_t):
!>          mat_work = Σ_t weights(t) mat_terms(t),   fm_sum ← mat_work
!> \param mat_work DBCSR work matrix with the structure of the terms; overwritten
!> \param mat_terms terms of the sum, t = 1 .. SIZE(weights)
!> \param weights weights of the terms
!> \param fm_sum full matrix that receives the sum
! **************************************************************************************************
   SUBROUTINE dbcsr_weighted_sum_to_fm(mat_work, mat_terms, weights, fm_sum)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: mat_work
      TYPE(dbcsr_p_type), DIMENSION(:), INTENT(IN)       :: mat_terms
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: weights
      TYPE(cp_fm_type), INTENT(INOUT)                    :: fm_sum

      CHARACTER(LEN=*), PARAMETER :: routineN = 'dbcsr_weighted_sum_to_fm'

      INTEGER                                            :: handle, i_t

      CALL timeset(routineN, handle)

      CALL dbcsr_set(mat_work, 0.0_dp)
      DO i_t = 1, SIZE(weights)
         CALL dbcsr_add(mat_work, mat_terms(i_t)%matrix, 1.0_dp, weights(i_t))
      END DO
      CALL copy_dbcsr_to_fm(mat_work, fm_sum)

      CALL timestop(handle)

   END SUBROUTINE dbcsr_weighted_sum_to_fm

END MODULE gw_utils_dbcsr
