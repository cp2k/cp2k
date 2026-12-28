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
!>       Domains fetch batches on demand. A single domain distributes batches
!>       directly to ranks, and a single rank needs no MPI window.
! **************************************************************************************************
MODULE mp_work_queue
   USE OMP_LIB,                         ONLY: omp_destroy_lock,&
                                              omp_get_max_threads,&
                                              omp_get_num_threads,&
                                              omp_in_parallel,&
                                              omp_init_lock,&
                                              omp_lock_kind,&
                                              omp_set_lock,&
                                              omp_unset_lock
   USE kinds,                           ONLY: int_8
   USE message_passing,                 ONLY: mp_comm_null,&
                                              mp_comm_type,&
                                              mp_win_null,&
                                              mp_win_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

!> \brief A run of equally sized batches, starting at the given ticket and chunk.
   TYPE batch_run_type
      INTEGER(int_8) :: ticket = 0, chunk = 0, width = 0
   END TYPE batch_run_type

   ! Window slot zero on rank zero issues global tickets. Slot one on each
   ! domain leader holds the next unclaimed chunk of its current batch.
   INTEGER, PARAMETER :: ticket_slot = 0, domain_slot = 1
   INTEGER(int_8), PARAMETER :: empty = 0, refilling = -1

!> \brief Share a queue among local threads. Create, reset and free it collectively
!>        outside parallel regions. Do not copy a live queue.
   TYPE, PUBLIC :: mp_work_queue_type
      PRIVATE
      TYPE(mp_comm_type) :: comm = mp_comm_null
      TYPE(mp_win_type) :: window = mp_win_null
      TYPE(batch_run_type), ALLOCATABLE :: runs(:)
      INTEGER(int_8), ALLOCATABLE :: initial(:)
      INTEGER(KIND=omp_lock_kind) :: lock = 0
      INTEGER :: leader = 0, nlocal = 1
      INTEGER(int_8) :: njobs = 0, chunk_size = 0, nchunks = 0, ntickets = 0
      INTEGER(int_8) :: next = 0, limit = 0
   CONTAINS
      PROCEDURE, PUBLIC, NON_OVERRIDABLE :: create => work_queue_create
      PROCEDURE, PUBLIC, NON_OVERRIDABLE :: claim => work_queue_claim
      PROCEDURE, PUBLIC, NON_OVERRIDABLE :: reset => work_queue_reset
      PROCEDURE, PUBLIC, NON_OVERRIDABLE :: free => work_queue_free
   END TYPE mp_work_queue_type

CONTAINS

! **************************************************************************************************
!> \brief Set up the guided schedule and allocate the counters once for all iterations.
!> \param queue uninitialized or previously freed queue
!> \param comm initialized communicator, which must remain valid for the lifetime of the queue
!> \param njobs total number of jobs, identical on all ranks
!> \param chunk_size maximum jobs per thread claim, identical on all ranks
!> \param domain optional local communicator overriding the default MPI shared-memory split.
!>        If provided, the domains must form a disjoint partition of comm.
! **************************************************************************************************
   SUBROUTINE work_queue_create(queue, comm, njobs, chunk_size, domain)
      CLASS(mp_work_queue_type), INTENT(INOUT)           :: queue
      CLASS(mp_comm_type), INTENT(IN)                    :: comm
      INTEGER(int_8), INTENT(IN)                         :: njobs, chunk_size
      CLASS(mp_comm_type), INTENT(IN), OPTIONAL          :: domain

      INTEGER                                            :: count
      INTEGER(int_8)                                     :: groups, totals(2)

      CPASSERT(.NOT. omp_in_parallel())
      CPASSERT(queue%chunk_size == 0)
      CPASSERT(comm%num_pe > 0)
      CPASSERT(njobs >= 0 .AND. chunk_size > 0)

      queue%njobs = njobs
      queue%chunk_size = chunk_size
      queue%nchunks = njobs/chunk_size
      IF (MOD(njobs, chunk_size) /= 0) queue%nchunks = queue%nchunks + 1
      queue%next = -queue%nchunks
      IF (comm%num_pe == 1 .OR. njobs == 0) RETURN

      queue%comm = comm
      IF (PRESENT(domain)) THEN
         queue%nlocal = domain%num_pe
         queue%leader = comm%mepos
         CALL domain%bcast(queue%leader, 0)
      ELSE
         CALL comm%get_shared_domain(queue%nlocal, queue%leader)
      END IF
      totals = [MERGE(1_int_8, 0_int_8, comm%mepos == queue%leader), INT(omp_get_max_threads(), int_8)]
      CALL comm%sum(totals)
      ! With one domain, ranks can take tickets directly from the shared window.
      groups = MERGE(INT(comm%num_pe, int_8), totals(1), totals(1) == 1)
      CALL plan_batches(queue, groups, totals(2)/groups)

      count = MERGE(1, 0, comm%mepos == 0)
      IF (queue%nlocal > 1 .AND. totals(1) > 1 .AND. comm%mepos == queue%leader) count = 2
      ALLOCATE (queue%initial(0:count - 1), source=empty)
      ! Count up from -ntickets to leave headroom for concurrent end-of-queue requests.
      IF (comm%mepos == 0) queue%initial(ticket_slot) = -queue%ntickets
      CALL queue%window%create_counters(comm, queue%initial, shared=totals(1) == 1 .AND. .NOT. PRESENT(domain))
      queue%next = 0
      queue%limit = 0
      CALL omp_init_lock(queue%lock)
   END SUBROUTINE work_queue_create

! **************************************************************************************************
!> \brief Give each group up to its average thread count in chunks per ticket.
!>        Each round distributes at most half the remaining chunks until the
!>        final single-chunk tickets. Collapse consecutive full-width rounds.
!> \param queue queue to populate
!> \param groups number of domains, or ranks on a single domain
!> \param max_width maximum number of chunks in one batch
! **************************************************************************************************
   SUBROUTINE plan_batches(queue, groups, max_width)
      CLASS(mp_work_queue_type), INTENT(INOUT)           :: queue
      INTEGER(int_8), INTENT(IN)                         :: groups, max_width

      INTEGER                                            :: n
      INTEGER(int_8)                                     :: count, remaining, width
      TYPE(batch_run_type)                               :: runs(BIT_SIZE(0_int_8))

      n = 0
      remaining = queue%nchunks
      queue%ntickets = 0
      DO WHILE (remaining > 0)
         width = MAX(1_int_8, MIN(max_width, remaining/(2*groups)))
         n = n + 1
         runs(n) = batch_run_type(queue%ntickets, queue%nchunks - remaining, width)
         count = remaining
         ! Leave at least one round but less than two at this width, so
         ! the following round has a smaller width. Never iterate per ticket.
         IF (width > 1) count = groups*(remaining/(groups*width) - 1)
         queue%ntickets = queue%ntickets + count
         remaining = remaining - count*width
      END DO
      ALLOCATE (queue%runs(n), source=runs(:n))
   END SUBROUTINE plan_batches

! **************************************************************************************************
!> \brief Map a global ticket to a half-open chunk range. Every rank has the same
!>        schedule, so only the ticket increment requires communication.
!> \param queue active queue
!> \param first first chunk
!> \param last exclusive end of the batch
! **************************************************************************************************
   SUBROUTINE fetch_batch(queue, first, last)
      CLASS(mp_work_queue_type), INTENT(IN)              :: queue
      INTEGER(int_8), INTENT(OUT)                        :: first, last

      INTEGER                                            :: i
      INTEGER(int_8)                                     :: ticket

      CALL queue%window%fetch_add(1_int_8, ticket, 0, ticket_slot)
      IF (ticket >= 0) THEN
         first = queue%nchunks
         last = queue%nchunks
         RETURN
      END IF
      ticket = ticket + queue%ntickets
      DO i = 1, SIZE(queue%runs) - 1
         IF (ticket < queue%runs(i + 1)%ticket) EXIT
      END DO
      first = queue%runs(i)%chunk + (ticket - queue%runs(i)%ticket)*queue%runs(i)%width
      last = first + queue%runs(i)%width
   END SUBROUTINE fetch_batch

! **************************************************************************************************
!> \brief Reserve a rank's share of a domain batch. Only the rank changing empty
!>        to refilling requests a global ticket. It publishes the next chunk,
!>        empty at a batch boundary, or nchunks permanently on exhaustion.
!> \param queue queue shared by the local threads, with the rank lock held
! **************************************************************************************************
   SUBROUTINE refill_work(queue)
      CLASS(mp_work_queue_type), INTENT(INOUT)           :: queue

      INTEGER                                            :: i
      INTEGER(int_8)                                     :: cursor, first, last, observed, &
                                                            replacement, share, width

      IF (queue%nlocal == 1 .OR. queue%nlocal == queue%comm%num_pe) THEN
         CALL fetch_batch(queue, first, last)
         queue%next = first
         queue%limit = last
         RETURN
      END IF

      cursor = empty
      DO
         IF (cursor == queue%nchunks) THEN
            queue%next = cursor
            queue%limit = cursor
            RETURN
         ELSE IF (cursor == empty) THEN
            CALL queue%window%compare_swap(empty, refilling, observed, queue%leader, domain_slot)
            IF (observed /= empty) THEN
               cursor = MAX(empty, observed)
               CYCLE
            END IF
            cursor = refilling
            CALL fetch_batch(queue, first, last)
            width = last - first
         ELSE
            ! A partial batch can be identified by its next chunk alone.
            first = cursor
            DO i = 1, SIZE(queue%runs) - 1
               IF (first < queue%runs(i + 1)%chunk) EXIT
            END DO
            width = queue%runs(i)%width
            last = first + (width - MOD(first - queue%runs(i)%chunk, width))
         END IF

         ! Use the full batch width so the first ranks do not progressively
         ! shorten the shares of later ranks. Clip the last share to the tail.
         share = MIN(INT(omp_get_num_threads(), int_8), 1 + MAX(0_int_8, width - 1)/queue%nlocal)
         queue%next = first
         queue%limit = first + MIN(share, last - first)
         replacement = queue%limit
         IF (replacement == last .AND. last < queue%nchunks) replacement = empty
         CALL queue%window%compare_swap(cursor, replacement, observed, queue%leader, domain_slot)
         IF (observed == cursor) RETURN
         ! A competing rank advanced the cursor. Retry with the observed value.
         CPASSERT(cursor /= refilling)
         cursor = MAX(empty, observed)
      END DO
   END SUBROUTINE refill_work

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

      INTEGER(int_8)                                     :: chunk

      CPASSERT(queue%chunk_size > 0)
      IF (queue%window == mp_win_null) THEN
!$OMP ATOMIC CAPTURE
         chunk = queue%next
         queue%next = queue%next + 1
!$OMP END ATOMIC
         chunk = queue%nchunks + MIN(chunk, 0_int_8)
      ELSE
         CALL omp_set_lock(queue%lock)
         IF (queue%next == queue%limit .AND. queue%next < queue%nchunks) CALL refill_work(queue)
         chunk = queue%next
         IF (chunk < queue%limit) queue%next = chunk + 1
         CALL omp_unset_lock(queue%lock)
      END IF

      first = queue%njobs
      IF (chunk < queue%nchunks) first = chunk*queue%chunk_size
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
      IF (queue%window == mp_win_null) THEN
         queue%next = -queue%nchunks
      ELSE
         ! Every atomic operation flushes its target. Wait for the last origin
         ! before overwriting the counters, then publish them before reuse.
         CALL queue%comm%sync()
         CALL queue%window%set_counters(queue%comm, queue%initial)
         queue%next = 0
         queue%limit = 0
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
         CALL omp_destroy_lock(queue%lock)
         CALL queue%window%unlock_all()
         CALL queue%window%free()
         DEALLOCATE (queue%runs, queue%initial)
      END IF
      queue%chunk_size = 0
   END SUBROUTINE work_queue_free

END MODULE mp_work_queue
