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
   USE cp_dbcsr_api,                    ONLY: dbcsr_add,&
                                              dbcsr_p_type,&
                                              dbcsr_set,&
                                              dbcsr_type
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm
   USE cp_fm_types,                     ONLY: cp_fm_type
   USE kinds,                           ONLY: dp
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: dbcsr_weighted_sum_to_fm

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gw_utils_dbcsr'

CONTAINS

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
