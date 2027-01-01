!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Exchange numerical matrix payloads and integer metadata between MPI ranks.
! **************************************************************************************************
MODULE matrix_communication
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE message_passing,                 ONLY: mp_comm_type,&
                                              mp_request_type,&
                                              mp_waitall
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'matrix_communication'
   PUBLIC :: matrix_buffer_type, allocate_matrix_buffers, exchange_matrix_buffers
   PUBLIC :: matrix_offsets_type, set_matrix_offsets

   TYPE matrix_buffer_type
      REAL(KIND=dp), DIMENSION(:), ALLOCATABLE           :: msg
      ! Metadata records are columns, contiguous within each rank's segment.
      INTEGER, DIMENSION(:, :), ALLOCATABLE              :: indx
   END TYPE matrix_buffer_type

   ! Packing and unpacking never need random access at the same time. Share one
   ! pair of 64-bit prefix tables in place of two pairs of default integers.
   TYPE matrix_offsets_type
      INTEGER(KIND=int_8), DIMENSION(:), ALLOCATABLE     :: msg, indx
   END TYPE matrix_offsets_type

CONTAINS

! **************************************************************************************************
!> \brief Compute zero-based segment starts and the final totals, reusing storage when possible.
!> \param offsets shared workspace for packing or unpacking
!> \param counts payload lengths per peer
!> \param blocks metadata records per peer (defaults to one per payload element)
! **************************************************************************************************
   SUBROUTINE set_matrix_offsets(offsets, counts, blocks)
      TYPE(matrix_offsets_type), INTENT(INOUT)           :: offsets
      INTEGER, INTENT(IN)                                :: counts(0:)
      INTEGER, INTENT(IN), OPTIONAL                      :: blocks(0:)

      INTEGER                                            :: nprocs, peer

      nprocs = SIZE(counts)
      IF (ALLOCATED(offsets%msg)) THEN
         IF (UBOUND(offsets%msg, 1) /= nprocs) DEALLOCATE (offsets%msg, offsets%indx)
      END IF
      IF (.NOT. ALLOCATED(offsets%msg)) ALLOCATE (offsets%msg(0:nprocs), offsets%indx(0:nprocs))
      offsets%msg(0) = 0
      offsets%indx(0) = 0
      DO peer = 0, nprocs - 1
         CPASSERT(counts(peer) >= 0)
         offsets%msg(peer + 1) = offsets%msg(peer) + counts(peer)
         IF (PRESENT(blocks)) THEN
            CPASSERT(blocks(peer) >= 0)
            offsets%indx(peer + 1) = offsets%indx(peer) + blocks(peer)
         ELSE
            offsets%indx(peer + 1) = offsets%msg(peer + 1)
         END IF
      END DO
   END SUBROUTINE set_matrix_offsets

! **************************************************************************************************
!> \brief Allocate flat, rank-grouped matrix buffers and their zero-based offsets.
!> \param send_count numerical payload length sent to each rank
!> \param recv_count numerical payload length received from each rank
!> \param n_index number of integer coordinates per metadata record
!> \param buffer_send output send buffer
!> \param buffer_rec output receive buffer
!> \param offsets segment offsets for packing the send buffer
!> \param send_blocks optional metadata-record counts, distinct from payload counts
!> \param recv_blocks optional received metadata-record counts
! **************************************************************************************************
   SUBROUTINE allocate_matrix_buffers(send_count, recv_count, n_index, buffer_send, buffer_rec, offsets, &
                                      send_blocks, recv_blocks)
      INTEGER, DIMENSION(0:), INTENT(IN)                 :: send_count, recv_count
      INTEGER, INTENT(IN)                                :: n_index
      TYPE(matrix_buffer_type), INTENT(OUT)              :: buffer_send, buffer_rec
      TYPE(matrix_offsets_type), INTENT(INOUT)           :: offsets
      INTEGER, DIMENSION(0:), INTENT(IN), OPTIONAL       :: send_blocks, recv_blocks

      INTEGER                                            :: nprocs

      CPASSERT(PRESENT(send_blocks) .EQV. PRESENT(recv_blocks))
      nprocs = SIZE(send_count)
      CALL set_matrix_offsets(offsets, recv_count, recv_blocks)
      ALLOCATE (buffer_rec%msg(offsets%msg(nprocs)), buffer_rec%indx(n_index, offsets%indx(nprocs)))
      CALL set_matrix_offsets(offsets, send_count, send_blocks)
      ALLOCATE (buffer_send%msg(offsets%msg(nprocs)), buffer_send%indx(n_index, offsets%indx(nprocs)))
   END SUBROUTINE allocate_matrix_buffers

! **************************************************************************************************
!> \brief Synchronously exchange flat matrix buffers with nonempty peers.
!> \param comm communicator covering all sending and receiving ranks
!> \param buffer_rec preallocated receive buffer
!> \param buffer_send populated send buffer
!> \param offsets send segment offsets on entry, receive segment offsets on return
!> \param recv_count payload lengths received from each peer
!> \param recv_blocks metadata records received from each peer (defaults to recv_count)
!> \param do_indx whether to exchange integer metadata (default: true)
!> \param do_msg whether to exchange numerical payloads (default: true)
! **************************************************************************************************
   SUBROUTINE exchange_matrix_buffers(comm, buffer_rec, buffer_send, offsets, recv_count, recv_blocks, do_indx, do_msg)
      CLASS(mp_comm_type), INTENT(IN)                    :: comm
      TYPE(matrix_buffer_type), INTENT(INOUT)            :: buffer_rec, buffer_send
      TYPE(matrix_offsets_type), INTENT(INOUT)           :: offsets
      INTEGER, INTENT(IN)                                :: recv_count(0:)
      INTEGER, INTENT(IN), OPTIONAL                      :: recv_blocks(0:)
      LOGICAL, INTENT(IN), OPTIONAL                      :: do_indx, do_msg

      CHARACTER(LEN=*), PARAMETER :: routineN = 'exchange_matrix_buffers'

      INTEGER                                            :: handle, nblocks, nprocs, nreq, peer
      INTEGER(KIND=int_8)                                :: first, indx, last, msg, nindex
      LOGICAL                                            :: my_do_indx, my_do_msg
      TYPE(mp_request_type), ALLOCATABLE, DIMENSION(:)   :: requests

      CALL timeset(routineN, handle)
      nprocs = comm%num_pe
      my_do_indx = .TRUE.
      IF (PRESENT(do_indx)) my_do_indx = do_indx
      my_do_msg = .TRUE.
      IF (PRESENT(do_msg)) my_do_msg = do_msg

      ! The MPI wrappers take a default-integer element count, including all metadata rows.
      nindex = SIZE(buffer_send%indx, 1, KIND=int_8)
      nreq = 0
      IF (nprocs > 1) THEN
         IF (my_do_indx) THEN
            nreq = COUNT(offsets%indx(1:) > offsets%indx(:nprocs - 1))
            IF (PRESENT(recv_blocks)) THEN
               nreq = nreq + COUNT(recv_blocks > 0)
            ELSE
               nreq = nreq + COUNT(recv_count > 0)
            END IF
         END IF
         IF (my_do_msg) nreq = nreq + COUNT(recv_count > 0) + COUNT(offsets%msg(1:) > offsets%msg(:nprocs - 1))
         ALLOCATE (requests(nreq))
         nreq = 0
      END IF

      ! Walk the receive layout sequentially while the tables still describe the send buffer.
      msg = 0
      indx = 0
      DO peer = 0, nprocs - 1
         nblocks = recv_count(peer)
         IF (PRESENT(recv_blocks)) nblocks = recv_blocks(peer)
         IF (peer == comm%mepos) THEN
            IF (my_do_indx) buffer_rec%indx(:, indx + 1:indx + nblocks) = &
               buffer_send%indx(:, offsets%indx(peer) + 1:offsets%indx(peer + 1))
            IF (my_do_msg) buffer_rec%msg(msg + 1:msg + recv_count(peer)) = &
               buffer_send%msg(offsets%msg(peer) + 1:offsets%msg(peer + 1))
         ELSE
            IF (my_do_indx .AND. nblocks > 0) THEN
               CPASSERT(nindex*nblocks <= HUGE(0))
               nreq = nreq + 1
               CALL comm%irecv(buffer_rec%indx(:, indx + 1:indx + nblocks), peer, requests(nreq), tag=4)
            END IF
            IF (my_do_msg .AND. recv_count(peer) > 0) THEN
               nreq = nreq + 1
               CALL comm%irecv(buffer_rec%msg(msg + 1:msg + recv_count(peer)), peer, requests(nreq), tag=7)
            END IF
         END IF
         msg = msg + recv_count(peer)
         indx = indx + nblocks
      END DO

      IF (nprocs > 1) THEN
         DO peer = 0, nprocs - 1
            IF (peer == comm%mepos) CYCLE
            IF (my_do_indx) THEN
               first = offsets%indx(peer) + 1
               last = offsets%indx(peer + 1)
               IF (last >= first) THEN
                  CPASSERT(nindex*(last - first + 1) <= HUGE(0))
                  nreq = nreq + 1
                  CALL comm%isend(buffer_send%indx(:, first:last), peer, requests(nreq), tag=4)
               END IF
            END IF
            IF (my_do_msg .AND. offsets%msg(peer + 1) > offsets%msg(peer)) THEN
               first = offsets%msg(peer) + 1
               last = offsets%msg(peer + 1)
               nreq = nreq + 1
               CALL comm%isend(buffer_send%msg(first:last), peer, requests(nreq), tag=7)
            END IF
         END DO
      END IF
      CALL set_matrix_offsets(offsets, recv_count, recv_blocks)
      IF (nreq > 0) CALL mp_waitall(requests(:nreq))
      CALL timestop(handle)
   END SUBROUTINE exchange_matrix_buffers

END MODULE matrix_communication
