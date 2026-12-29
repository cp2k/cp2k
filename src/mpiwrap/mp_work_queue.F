!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Distribute independent, numbered jobs among MPI ranks and OpenMP threads.
!> \note All ranks must use the same job numbering. A worker must be able to execute
!>       any job without a matching collective on the other workers.
!>       Each claim increments one counter on rank zero. A single rank uses
!>       an OpenMP atomic counter without creating an MPI window.
! **************************************************************************************************
MODULE mp_work_queue
   USE OMP_LIB,                         ONLY: omp_in_parallel
   USE kinds,                           ONLY: int_8
   USE message_passing,                 ONLY: mp_comm_null,&
                                              mp_comm_type,&
                                              mp_win_null,&
                                              mp_win_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

!> \brief Share a queue among local threads. Create, reset and free it collectively
!>        outside parallel regions. Do not copy a live queue.
   TYPE, PUBLIC :: mp_work_queue_type
      PRIVATE
      TYPE(mp_comm_type) :: comm = mp_comm_null
      TYPE(mp_win_type) :: window = mp_win_null
      INTEGER(int_8) :: njobs = 0, chunk_size = 0, nchunks = 0
      INTEGER(int_8) :: next = 0
   CONTAINS
      PROCEDURE, PUBLIC, NON_OVERRIDABLE :: create => work_queue_create
      PROCEDURE, PUBLIC, NON_OVERRIDABLE :: claim => work_queue_claim
      PROCEDURE, PUBLIC, NON_OVERRIDABLE :: reset => work_queue_reset
      PROCEDURE, PUBLIC, NON_OVERRIDABLE :: free => work_queue_free
   END TYPE mp_work_queue_type

CONTAINS

! **************************************************************************************************
!> \brief Create a queue with a caller-defined number of jobs per chunk.
!> \param queue uninitialized or previously freed queue
!> \param comm initialized communicator, which must remain valid for the lifetime of the queue
!> \param njobs total number of jobs, identical on all ranks
!> \param chunk_size maximum jobs per thread claim, identical on all ranks
! **************************************************************************************************
   SUBROUTINE work_queue_create(queue, comm, njobs, chunk_size)
      CLASS(mp_work_queue_type), INTENT(INOUT)           :: queue
      CLASS(mp_comm_type), INTENT(IN)                    :: comm
      INTEGER(int_8), INTENT(IN)                         :: njobs, chunk_size

      CPASSERT(.NOT. omp_in_parallel())
      CPASSERT(queue%chunk_size == 0)
      CPASSERT(comm%num_pe > 0)
      CPASSERT(njobs >= 0 .AND. chunk_size > 0)

      queue%njobs = njobs
      queue%chunk_size = chunk_size
      queue%nchunks = njobs/chunk_size
      IF (MOD(njobs, chunk_size) /= 0) queue%nchunks = queue%nchunks + 1
      IF (comm%num_pe > 1 .AND. njobs > 0) THEN
         queue%comm = comm
         CALL queue%window%allocate_counter(comm, rank=0)
         CALL queue%window%lock_all()
      END IF
      CALL queue%reset()
   END SUBROUTINE work_queue_create

! **************************************************************************************************
!> \brief Claim the zero-based jobs [first, last), or return first = last = njobs
!>        once all chunks have been claimed. Other workers may still be computing.
!> \param queue queue shared by the calling threads
!> \param first first job in the chunk
!> \param last exclusive end of the chunk
! **************************************************************************************************
   SUBROUTINE work_queue_claim(queue, first, last)
      CLASS(mp_work_queue_type), INTENT(INOUT)           :: queue
      INTEGER(int_8), INTENT(OUT)                        :: first, last

      INTEGER(int_8)                                     :: chunk

      CPASSERT(queue%chunk_size > 0)
      IF (queue%window == mp_win_null) THEN
!$OMP ATOMIC CAPTURE
         chunk = queue%next
         queue%next = queue%next + 1
!$OMP END ATOMIC
      ELSE
         ! Concurrent fetch-and-add calls from one rank can hang with Open MPI 5.0.8 and UCX.
!$OMP CRITICAL(mp_work_queue_claim)
         CALL queue%window%fetch_add(1_int_8, chunk, rank=0)
!$OMP END CRITICAL(mp_work_queue_claim)
      END IF

      first = queue%njobs
      IF (chunk < 0) first = (queue%nchunks + chunk)*queue%chunk_size
      last = first + MIN(queue%chunk_size, queue%njobs - first)
   END SUBROUTINE work_queue_claim

! **************************************************************************************************
!> \brief Collectively restart the same job space after all local workers have stopped.
!> \param queue active queue
! **************************************************************************************************
   SUBROUTINE work_queue_reset(queue)
      CLASS(mp_work_queue_type), INTENT(INOUT)           :: queue

      CPASSERT(.NOT. omp_in_parallel())
      CPASSERT(queue%chunk_size > 0)
      ! Count up to zero so that even a full 64-bit job range leaves room for
      ! every worker to request another chunk after exhaustion.
      IF (queue%window == mp_win_null) THEN
         queue%next = -queue%nchunks
      ELSE
         ! All claims flush their target. Wait for the last one before writing
         ! the counter, then publish the new value before any rank claims work.
         CALL queue%comm%sync()
         IF (queue%comm%mepos == 0) CALL queue%window%set_counter(-queue%nchunks, rank=0)
         CALL queue%comm%sync()
      END IF
   END SUBROUTINE work_queue_reset

! **************************************************************************************************
!> \brief Release the queue collectively after all local workers have stopped claiming jobs.
!> \param queue active queue
! **************************************************************************************************
   SUBROUTINE work_queue_free(queue)
      CLASS(mp_work_queue_type), INTENT(INOUT)           :: queue

      CPASSERT(.NOT. omp_in_parallel())
      CPASSERT(queue%chunk_size > 0)
      IF (queue%window /= mp_win_null) THEN
         CALL queue%window%unlock_all()
         CALL queue%window%free()
         queue%comm = mp_comm_null
      END IF
      queue%chunk_size = 0
   END SUBROUTINE work_queue_free

END MODULE mp_work_queue
