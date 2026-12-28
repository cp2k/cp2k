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
! **************************************************************************************************
MODULE mp_work_queue
   USE OMP_LIB,                         ONLY: omp_destroy_lock,&
                                              omp_get_num_threads,&
                                              omp_in_parallel,&
                                              omp_init_lock,&
                                              omp_lock_kind,&
                                              omp_set_lock,&
                                              omp_unset_lock
   USE kinds,                           ONLY: int_8
   USE message_passing,                 ONLY: mp_comm_type,&
                                              mp_win_null,&
                                              mp_win_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

!> \brief One queue per communicator and job space. Share the queue among local threads.
!>        Create and free it collectively outside parallel regions. Do not copy a live queue.
   TYPE, PUBLIC :: mp_work_queue_type
      PRIVATE
      TYPE(mp_win_type) :: window = mp_win_null
      INTEGER(KIND=omp_lock_kind) :: lock = 0
      INTEGER(int_8) :: njobs = 0, chunk_size = 0, nchunks = 0
      INTEGER(int_8) :: next = 0, limit = 0, max_batch = 0
   CONTAINS
      PROCEDURE, PUBLIC, NON_OVERRIDABLE :: create => work_queue_create
      PROCEDURE, PUBLIC, NON_OVERRIDABLE :: claim => work_queue_claim
      PROCEDURE, PUBLIC, NON_OVERRIDABLE :: free => work_queue_free
   END TYPE mp_work_queue_type

CONTAINS

! **************************************************************************************************
!> \brief Initialize an empty or nonempty queue on one shared-memory domain.
!> \param queue uninitialized or previously freed queue
!> \param comm initialized communicator
!> \param njobs total number of jobs, identical on all ranks
!> \param chunk_size maximum jobs per thread claim, identical on all ranks
!> \param available returns false without creating a queue if comm spans multiple domains.
!>        When omitted, a shared-memory communicator is required.
! **************************************************************************************************
   SUBROUTINE work_queue_create(queue, comm, njobs, chunk_size, available)
      CLASS(mp_work_queue_type), INTENT(INOUT)           :: queue
      CLASS(mp_comm_type), INTENT(IN)                    :: comm
      INTEGER(int_8), INTENT(IN)                         :: njobs, chunk_size
      LOGICAL, INTENT(OUT), OPTIONAL                     :: available

      CPASSERT(.NOT. omp_in_parallel())
      CPASSERT(queue%chunk_size == 0)
      CPASSERT(comm%num_pe > 0)
      CPASSERT(njobs >= 0 .AND. chunk_size > 0)
      IF (.NOT. comm%is_shared_memory_local()) THEN
         IF (.NOT. PRESENT(available)) CPABORT("Work queue requires a shared-memory communicator")
         available = .FALSE.
         RETURN
      END IF
      IF (PRESENT(available)) available = .TRUE.

      queue%njobs = njobs
      queue%chunk_size = chunk_size
      queue%nchunks = njobs/chunk_size
      IF (MOD(njobs, chunk_size) /= 0) queue%nchunks = queue%nchunks + 1
      queue%next = 0
      queue%limit = queue%nchunks
      IF (comm%num_pe > 1 .AND. njobs > 0) THEN
         ! Count chunks, so the last job index can approach the 64-bit limit.
         ! Leave room for one final fetch per rank beyond the last complete batch.
         queue%max_batch = MIN(MAX(1_int_8, queue%nchunks/comm%num_pe), &
                               (HUGE(njobs) - queue%nchunks)/comm%num_pe)
         CPASSERT(queue%max_batch > 0)
         CALL queue%window%create_shared_counters(comm, MERGE(1, 0, comm%mepos == 0))
         queue%limit = 0
      END IF
      CALL omp_init_lock(queue%lock)
   END SUBROUTINE work_queue_create

! **************************************************************************************************
!> \brief Claim a zero-based half-open job range. Exhaustion returns [njobs, njobs)
!>        and does not imply that other workers have finished their jobs.
!> \param queue active queue shared by the calling threads
!> \param first first job in the range
!> \param last exclusive end of the range
! **************************************************************************************************
   SUBROUTINE work_queue_claim(queue, first, last)
      CLASS(mp_work_queue_type), INTENT(INOUT)           :: queue
      INTEGER(int_8), INTENT(OUT)                        :: first, last

      INTEGER(int_8)                                     :: batch, chunk

      CPASSERT(queue%chunk_size > 0)
      CALL omp_set_lock(queue%lock)
      IF (queue%next == queue%limit .AND. queue%next < queue%nchunks) THEN
         ! Only the thread refilling this rank's range touches the MPI counter.
         batch = MIN(INT(omp_get_num_threads(), int_8), queue%max_batch)
         CALL queue%window%fetch_add(batch, chunk, 0, 0)
         queue%next = MIN(chunk, queue%nchunks)
         queue%limit = queue%next + MIN(batch, queue%nchunks - queue%next)
      END IF
      chunk = queue%next
      IF (chunk < queue%limit) queue%next = chunk + 1
      CALL omp_unset_lock(queue%lock)

      first = queue%njobs
      IF (chunk < queue%nchunks) first = chunk*queue%chunk_size
      last = first + MIN(queue%chunk_size, queue%njobs - first)
   END SUBROUTINE work_queue_claim

! **************************************************************************************************
!> \brief Release the queue collectively after all local workers have stopped claiming jobs.
!> \param queue active queue
! **************************************************************************************************
   SUBROUTINE work_queue_free(queue)
      CLASS(mp_work_queue_type), INTENT(INOUT)           :: queue

      CPASSERT(.NOT. omp_in_parallel())
      CPASSERT(queue%chunk_size > 0)
      CALL omp_destroy_lock(queue%lock)
      IF (queue%window /= mp_win_null) THEN
         CALL queue%window%unlock_all()
         CALL queue%window%free()
      END IF
      queue%chunk_size = 0
   END SUBROUTINE work_queue_free

END MODULE mp_work_queue
