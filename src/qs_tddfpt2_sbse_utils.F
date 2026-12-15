!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Simplified Bethe-Salpeter equation (sBSE).
! **************************************************************************************************
MODULE qs_tddfpt2_sbse_utils

   USE cp_fm_types,                     ONLY: cp_fm_release
   USE qs_tddfpt2_stda_types,           ONLY: stda_env_type
   USE qs_tddfpt2_types,                ONLY: tddfpt_work_matrices
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_tddfpt2_sbse_utils'

   PUBLIC::  release_sbse_integrals

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param stda_kernel ...
!> \param work_matrices ...
! **************************************************************************************************
   SUBROUTINE release_sbse_integrals(stda_kernel, work_matrices)
      TYPE(stda_env_type)                                :: stda_kernel
      TYPE(tddfpt_work_matrices)                         :: work_matrices

      CHARACTER(LEN=*), PARAMETER :: routineN = 'release_sbse_integrals'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      IF (ASSOCIATED(stda_kernel%bse_v_semi)) THEN
         CALL cp_fm_release(stda_kernel%bse_v_semi)
         DEALLOCATE (stda_kernel%bse_v_semi)
      END IF
      IF (ASSOCIATED(stda_kernel%bse_vijia_semi)) THEN
         CALL cp_fm_release(stda_kernel%bse_vijia_semi)
         DEALLOCATE (stda_kernel%bse_vijia_semi)
      END IF
      IF (ASSOCIATED(stda_kernel%bse_viabc_semi)) THEN
         CALL cp_fm_release(stda_kernel%bse_viabc_semi)
         DEALLOCATE (stda_kernel%bse_viabc_semi)
      END IF

      IF (ASSOCIATED(work_matrices%ctransformedvirt)) THEN
         CALL cp_fm_release(work_matrices%ctransformedvirt)
         NULLIFY (work_matrices%ctransformedvirt)
      END IF

      CALL timestop(handle)
   END SUBROUTINE release_sbse_integrals

! **************************************************************************************************

END MODULE qs_tddfpt2_sbse_utils
