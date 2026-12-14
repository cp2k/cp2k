!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Sizes of stored numbers and the share of the available memory that RI-RS arrays may use.
! **************************************************************************************************
MODULE ri_rs_memory_budget
   USE kinds,                           ONLY: dp,&
                                              dp_size
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_memory_budget'

   PUBLIC :: budget_after_reserve

   ! Bytes per stored real and complex number.
   REAL(KIND=dp), PARAMETER, PUBLIC :: real_bytes = REAL(dp_size, dp), &
                                       complex_bytes = 2.0_dp*real_bytes

   ! Memory estimates (mp_mem_avail_per_rank_GB): stages that keep earlier data alive reserve
   ! reserve_share of the available memory (at least min_reserve_GB) and add library_bytes.
   REAL(KIND=dp), PARAMETER, PUBLIC :: bytes_per_GB = 1.0E9_dp, reserve_share = 0.1_dp, &
                                       min_reserve_GB = 1.0_dp, library_bytes = 256.0_dp*1024.0_dp**2

CONTAINS

! **************************************************************************************************
!> \brief Bytes left for a stage after the reserve for data that stays alive and for libraries.
!> \param available_GB ...
!> \return ...
! **************************************************************************************************
   PURE REAL(KIND=dp) FUNCTION budget_after_reserve(available_GB) RESULT(budget)
      REAL(KIND=dp), INTENT(IN)                          :: available_GB

      budget = MAX(0.0_dp, available_GB - MAX(min_reserve_GB, reserve_share*available_GB))*bytes_per_GB
   END FUNCTION budget_after_reserve

END MODULE ri_rs_memory_budget
