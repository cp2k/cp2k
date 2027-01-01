!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

MODULE soc_pseudopotential_utils
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_set_all,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_get_info,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'soc_pseudopotential_utils'

   PUBLIC :: cfm_add_on_diag, add_cfm_submat, get_cfm_submat, create_cfm_double

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param cfm ...
!> \param alpha ...
! **************************************************************************************************
   SUBROUTINE cfm_add_on_diag(cfm, alpha)

      TYPE(cp_cfm_type)                                  :: cfm
      REAL(KIND=dp), DIMENSION(:)                        :: alpha

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cfm_add_on_diag'

      INTEGER                                            :: handle, i_global, i_row, j_col, &
                                                            j_global, nao, ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices

      CALL timeset(routineN, handle)

      CALL cp_cfm_get_info(matrix=cfm, &
                           nrow_local=nrow_local, &
                           ncol_local=ncol_local, &
                           row_indices=row_indices, &
                           col_indices=col_indices)

      nao = SIZE(alpha)

      DO j_col = 1, ncol_local
         j_global = col_indices(j_col)
         DO i_row = 1, nrow_local
            i_global = row_indices(i_row)
            IF (j_global == i_global) THEN
               IF (i_global <= nao) THEN
                  cfm%local_data(i_row, j_col) = cfm%local_data(i_row, j_col) + &
                                                 alpha(i_global)*z_one
               ELSE
                  cfm%local_data(i_row, j_col) = cfm%local_data(i_row, j_col) + &
                                                 alpha(i_global - nao)*z_one
               END IF
            END IF
         END DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE cfm_add_on_diag

! **************************************************************************************************
!> \brief Add a scaled matrix to a spin block.
!> \param cfm_mat_target Spinor matrix
!> \param cfm_mat_source Block to add
!> \param nstart_row First target row
!> \param nstart_col First target column
!> \param factor Optional scale factor
! **************************************************************************************************
   SUBROUTINE add_cfm_submat(cfm_mat_target, cfm_mat_source, nstart_row, nstart_col, factor)

      TYPE(cp_cfm_type)                                  :: cfm_mat_target, cfm_mat_source
      INTEGER                                            :: nstart_row, nstart_col
      COMPLEX(KIND=dp), OPTIONAL                         :: factor

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'add_cfm_submat'

      INTEGER                                            :: handle, ncols, nrows

      CALL timeset(routineN, handle)
      CALL cp_cfm_get_info(cfm_mat_source, nrow_global=nrows, ncol_global=ncols)
      CALL cp_cfm_to_cfm(cfm_mat_source, cfm_mat_target, nrows, ncols, 1, 1, nstart_row, nstart_col, &
                         alpha=factor, beta=z_one)
      CALL timestop(handle)

   END SUBROUTINE add_cfm_submat

! **************************************************************************************************
!> \brief Extract a spin block.
!> \param cfm_mat_target Destination block
!> \param cfm_mat_source Spinor matrix
!> \param nstart_row First source row
!> \param nstart_col First source column
! **************************************************************************************************
   SUBROUTINE get_cfm_submat(cfm_mat_target, cfm_mat_source, nstart_row, nstart_col)

      TYPE(cp_cfm_type)                                  :: cfm_mat_target, cfm_mat_source
      INTEGER                                            :: nstart_row, nstart_col

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'get_cfm_submat'

      INTEGER                                            :: handle, ncols, nrows

      CALL timeset(routineN, handle)
      CALL cp_cfm_get_info(cfm_mat_target, nrow_global=nrows, ncol_global=ncols)
      ! Callers use all of local_data, including padding left untouched by PZGEADD.
      CALL cp_cfm_set_all(cfm_mat_target, z_zero)
      CALL cp_cfm_to_cfm(cfm_mat_source, cfm_mat_target, nrows, ncols, nstart_row, nstart_col, 1, 1)
      CALL timestop(handle)

   END SUBROUTINE get_cfm_submat

! **************************************************************************************************
!> \brief ...
!> \param cfm_double ...
!> \param fm_orig ...
!> \param cfm_orig ...
! **************************************************************************************************
   SUBROUTINE create_cfm_double(cfm_double, fm_orig, cfm_orig)
      TYPE(cp_cfm_type)                                  :: cfm_double
      TYPE(cp_fm_type), OPTIONAL                         :: fm_orig
      TYPE(cp_cfm_type), OPTIONAL                        :: cfm_orig

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'create_cfm_double'

      INTEGER                                            :: handle, ncol_global_orig, &
                                                            nrow_global_orig
      LOGICAL                                            :: do_cfm_templ, do_fm_templ
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct, matrix_struct_double

      CALL timeset(routineN, handle)

      do_fm_templ = PRESENT(fm_orig)
      do_cfm_templ = PRESENT(cfm_orig)

      ! either fm template or cfm template
      CPASSERT(do_fm_templ .NEQV. do_cfm_templ)

      IF (do_fm_templ) THEN
         CALL cp_fm_get_info(matrix=fm_orig, nrow_global=nrow_global_orig, &
                             ncol_global=ncol_global_orig)
         matrix_struct => fm_orig%matrix_struct
      END IF
      IF (do_cfm_templ) THEN
         CALL cp_cfm_get_info(matrix=cfm_orig, nrow_global=nrow_global_orig, &
                              ncol_global=ncol_global_orig)
         matrix_struct => cfm_orig%matrix_struct
      END IF

      CALL cp_fm_struct_create(matrix_struct_double, &
                               nrow_global=2*nrow_global_orig, &
                               ncol_global=2*ncol_global_orig, &
                               template_fmstruct=matrix_struct)

      CALL cp_cfm_create(cfm_double, matrix_struct_double)

      CALL cp_cfm_set_all(cfm_double, z_zero)

      CALL cp_fm_struct_release(matrix_struct_double)

      CALL timestop(handle)

   END SUBROUTINE create_cfm_double

END MODULE soc_pseudopotential_utils
