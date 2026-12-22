!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Checks that cp_fm_init_random with a column range fills these columns only, with the same
!>        numbers as a call for the whole matrix.
! **************************************************************************************************
PROGRAM cp_fm_init_random_unittest
   USE cp_blacs_env,                    ONLY: cp_blacs_env_create,&
                                              cp_blacs_env_release,&
                                              cp_blacs_env_type
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_submatrix,&
                                              cp_fm_init_random,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_type
   USE kinds,                           ONLY: dp
   USE machine,                         ONLY: default_output_unit
   USE message_passing,                 ONLY: mp_para_env_type,&
                                              mp_world_finalize,&
                                              mp_world_init

   IMPLICIT NONE

   ! matrix of nrow x ncol in blocks of nblock; nfill columns are filled, starting at first_col
   INTEGER, PARAMETER                                 :: first_col = 3, nblock = 2, ncol = 6, &
                                                         nfill = 2, nrow = 5
   ! value of all elements before columns are filled; the random numbers are between 0 and 1
   REAL(KIND=dp), PARAMETER                           :: not_filled = -1.0_dp

   REAL(KIND=dp), DIMENSION(nrow, ncol)               :: all_columns
   TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
   TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
   TYPE(cp_fm_type)                                   :: matrix
   TYPE(mp_para_env_type), POINTER                    :: para_env

   NULLIFY (blacs_env, fm_struct)
   ALLOCATE (para_env)
   CALL mp_world_init(para_env)
   CALL cp_blacs_env_create(blacs_env, para_env)
   CALL cp_fm_struct_create(fm_struct, nrow_global=nrow, ncol_global=ncol, context=blacs_env, &
                            nrow_block=nblock, ncol_block=nblock, force_block=.TRUE.)
   CALL cp_fm_create(matrix, fm_struct)

   CALL cp_fm_init_random(matrix)
   CALL cp_fm_get_submatrix(matrix, all_columns)

   CALL cp_fm_set_all(matrix, not_filled)
   CALL cp_fm_init_random(matrix, ncol=nfill, start_col=first_col)
   CALL check_columns(first_col, first_col + nfill - 1)

   ! without ncol, all columns from start_col on are filled
   CALL cp_fm_set_all(matrix, not_filled)
   CALL cp_fm_init_random(matrix, start_col=first_col)
   CALL check_columns(first_col, ncol)

   ! without start_col, the first ncol columns are filled
   CALL cp_fm_set_all(matrix, not_filled)
   CALL cp_fm_init_random(matrix, ncol=nfill)
   CALL check_columns(1, nfill)

   CALL cp_fm_release(matrix)
   CALL cp_fm_struct_release(fm_struct)
   CALL cp_blacs_env_release(blacs_env)
   CALL mp_world_finalize()
   DEALLOCATE (para_env)

CONTAINS

! **************************************************************************************************
!> \brief Prints which columns of the matrix were filled and stops if these are not the columns
!>        first_filled to last_filled with the random numbers of the call for the whole matrix.
!> \param first_filled first column that has to be filled
!> \param last_filled last column that has to be filled
! **************************************************************************************************
   SUBROUTINE check_columns(first_filled, last_filled)
      INTEGER, INTENT(IN)                                :: first_filled, last_filled

      INTEGER                                            :: icol
      REAL(KIND=dp), DIMENSION(nrow, ncol)               :: expected, values

      CALL cp_fm_get_submatrix(matrix, values)

      expected = not_filled
      expected(:, first_filled:last_filled) = all_columns(:, first_filled:last_filled)

      IF (para_env%is_source()) THEN
         WRITE (default_output_unit, "(A,I0,A,I0)") &
            " cp_fm_init_random for the columns ", first_filled, " to ", last_filled
         DO icol = 1, ncol
            IF (ALL(values(:, icol) == not_filled)) THEN
               WRITE (default_output_unit, "(A,I0,A)") " column ", icol, ": not changed"
            ELSE
               WRITE (default_output_unit, "(A,I0,A)") " column ", icol, ": filled"
            END IF
         END DO
      END IF

      IF (ANY(values /= expected)) THEN
         ERROR STOP "cp_fm_init_random returned unexpected matrix elements"
      END IF

   END SUBROUTINE check_columns

END PROGRAM cp_fm_init_random_unittest
