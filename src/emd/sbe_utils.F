!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
! **************************************************************************************************
!> \brief Utility functions for SBE code
!> \author Stepan Marek
!> \date 10.2025
! **************************************************************************************************
MODULE sbe_utils
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type,&
                                              mp_request_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'sbe_utils'

   PUBLIC :: print_sbe_header_info, &
             polymorphic_gather

   INTERFACE polymorphic_gather
      MODULE PROCEDURE polymorphic_gather_z, polymorphic_gather_r
   END INTERFACE

CONTAINS
! **************************************************************************************************
!> \brief Print basic information about the SBE to be run
!> \param unit_nr Output unit
!> \date 10.2025
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE print_sbe_header_info(unit_nr)
      INTEGER                                            :: unit_nr

      WRITE (unit_nr, "(A80)") &
         " /-----------------------------------------------------------------------------\"
      WRITE (unit_nr, "(A2,A78)") " |", "|"
      WRITE (unit_nr, "(A2,A59,A19)") " |", "Real-time Semiconductor Bloch Equations (SBEs)", "|"
      WRITE (unit_nr, "(A2,A78)") " |", "|"
      WRITE (unit_nr, "(A80)") &
         " \-----------------------------------------------------------------------------/"
   END SUBROUTINE print_sbe_header_info
! TODO : Redo via interfaces
! TODO : classic dist everywhere?
! **************************************************************************************************
!> \brief Gathers complex scattered data, which are however different in size on different ranks
!> \param local_vec Locally stored elements of the global vector
!> \param global_vec Destination vector of the stored elements
!> \param para_env Relevant parallel environment
!> \param dist Distribution of vector lengths among the processes
!> \date 10.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE polymorphic_gather_z(local_vec, global_vec, para_env, dist)
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(IN)         :: local_vec
      COMPLEX(KIND=dp), DIMENSION(:), INTENT(OUT)        :: global_vec
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, DIMENSION(:), INTENT(IN)                  :: dist

      CHARACTER(LEN=*), PARAMETER :: routineN = 'polymorphic_gather_z'

      INTEGER                                            :: handle, i, offset
      TYPE(mp_request_type), ALLOCATABLE, DIMENSION(:)   :: requests

! Determine whether lengths only is better than classic

      CALL timeset(routineN, handle)

      offset = 0

      ALLOCATE (requests(para_env%num_pe))

      ! TODO : Might be able to redo via non-separated irecv/isend and waitall
      IF (para_env%mepos == para_env%source) THEN
         ! Receive everything on source
         DO i = 1, para_env%num_pe
            IF (i == para_env%mepos + 1) THEN
               ! Just copy
               global_vec(offset + 1:offset + dist(i)) = local_vec(1:dist(i))
            ELSE
               ! MP ireceive
               CALL para_env%irecv(global_vec(offset + 1:offset + dist(i)), & ! message
                                   i - 1, &! source
                                   requests(i)) ! request
            END IF
            offset = offset + dist(i)
         END DO
      ELSE
         ! Send from this rank to source
         CALL para_env%isend(local_vec, & ! message
                             para_env%source, & ! destination
                             requests(para_env%mepos + 1)) ! request
      END IF

      ! Sync
      IF (para_env%mepos == para_env%source) THEN
         DO i = 1, para_env%num_pe

            ! We are not waiting for anything on source
            IF (i - 1 == para_env%source) CYCLE

            CALL requests(i)%wait()

         END DO
      ELSE
         CALL requests(para_env%mepos + 1)%wait()
      END IF

      DEALLOCATE (requests)

      CALL timestop(handle)

   END SUBROUTINE polymorphic_gather_z
! **************************************************************************************************
!> \brief Gathers real scattered data, which are however different in size on different ranks
!> \param local_vec Locally stored elements of the global vector
!> \param global_vec Destination vector of the stored elements
!> \param para_env Relevant parallel environment
!> \param dist Distribution of vector lengths among the processes
!> \date 10.2026
!> \author Stepan Marek
! **************************************************************************************************
   SUBROUTINE polymorphic_gather_r(local_vec, global_vec, para_env, dist)
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: local_vec
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: global_vec
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: dist

      CHARACTER(LEN=*), PARAMETER :: routineN = 'polymorphic_gather_r'

      INTEGER                                            :: handle, i, offset
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: len_dist
      TYPE(mp_request_type), ALLOCATABLE, DIMENSION(:)   :: requests

! Determine whether lengths only is better than classic

      CALL timeset(routineN, handle)

      offset = 0

      ALLOCATE (requests(para_env%num_pe))

      ALLOCATE (len_dist(para_env%num_pe), source=0)

      DO i = 1, para_env%num_pe
         len_dist(i) = dist(2, i) - dist(1, i) + 1
      END DO

      ! TODO : Might be able to redo via non-separated irecv/isend and waitall
      IF (para_env%mepos == para_env%source) THEN
         ! Receive everything on source
         DO i = 1, para_env%num_pe
            IF (i == para_env%mepos + 1) THEN
               ! Just copy
               global_vec(offset + 1:offset + len_dist(i)) = local_vec(1:len_dist(i))
            ELSE
               ! MP ireceive
               CALL para_env%irecv(global_vec(offset + 1:offset + len_dist(i)), & ! message
                                   i - 1, &! source
                                   requests(i)) ! request
            END IF
            offset = offset + len_dist(i)
         END DO
      ELSE
         ! Send from this rank to source
         CALL para_env%isend(local_vec, & ! message
                             para_env%source, & ! destination
                             requests(para_env%mepos + 1)) ! request
      END IF

      ! Sync
      IF (para_env%mepos == para_env%source) THEN
         DO i = 1, para_env%num_pe

            ! We are not waiting for anything on source
            IF (i - 1 == para_env%source) CYCLE

            CALL requests(i)%wait()

         END DO
      ELSE
         CALL requests(para_env%mepos + 1)%wait()
      END IF

      DEALLOCATE (requests)

      CALL timestop(handle)

   END SUBROUTINE polymorphic_gather_r
END MODULE sbe_utils
