!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Verify that distributed queues return every chunk exactly once across ranks and threads.
! **************************************************************************************************
PROGRAM mp_work_queue_unittest
   USE OMP_LIB,                         ONLY: omp_get_thread_num
   USE kinds,                           ONLY: int_8
   USE message_passing,                 ONLY: mp_comm_split_type_shared,&
                                              mp_comm_type,&
                                              mp_win_type,&
                                              mp_world_finalize,&
                                              mp_world_init
   USE mp_work_queue,                   ONLY: mp_work_queue_type
#include "../base/base_uses.f90"

   IMPLICIT NONE

   INTEGER                                            :: leader, nlocal, root
   TYPE(mp_comm_type)                                 :: domain, node, world
   TYPE(mp_work_queue_type)                           :: queues(2)

   CALL mp_world_init(world)
   CALL node%from_split_type(world, mp_comm_split_type_shared, key=world%mepos)
   CALL world%get_shared_domain(nlocal, leader)
   root = world%mepos
   CALL node%bcast(root, 0)
   CPASSERT(nlocal == node%num_pe .AND. leader == root)

   IF (node%num_pe > 1) CALL check_counters(node, .TRUE.)
   CALL check_ranges(node, 4096_int_8, 1_int_8)
   CALL node%free()
   CALL check_ranges(world, 0_int_8, 1_int_8)
   CALL check_ranges(world, 1_int_8, 8_int_8)
   CALL check_ranges(world, 1009_int_8, 7_int_8)
   CALL check_ranges(world, HUGE(0_int_8), 2_int_8**62)
   ! Check a full 64-bit ticket space without iterating through it.
   CALL queues(1)%create(world, HUGE(0_int_8), 1_int_8)
   CALL check_first_chunk(world)
   CALL queues(1)%reset()
   CALL check_first_chunk(world)
   CALL queues(1)%free()
   IF (world%num_pe > 1) THEN
      CALL check_counters(world, .FALSE.)
      ! Exercise interleaved domains with reversed rank order even on one node.
      CALL domain%from_split(world, color=MOD(world%mepos, 2), key=-world%mepos)
      CALL check_ranges(world, 4099_int_8, 3_int_8, domain)
      CALL check_single_worker(world, domain)
      CALL domain%free()
      ! More domains than available batches.
      CALL domain%from_split(world, color=world%mepos)
      CALL check_ranges(world, 1_int_8, 1_int_8, domain)
      CALL check_ranges(world, HUGE(0_int_8), 2_int_8**62, domain)
      CALL check_ranges(world, 1009_int_8, 7_int_8, domain)
      CALL check_single_worker(world, domain)
      CALL domain%free()
   END IF
   CALL mp_world_finalize()

CONTAINS

! **************************************************************************************************
!> \brief The first worker can start at zero with an arbitrarily large queue.
!> \param comm queue communicator
! **************************************************************************************************
   SUBROUTINE check_first_chunk(comm)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm

      INTEGER(int_8)                                     :: first, last

      IF (comm%mepos == 0) THEN
         CALL queues(1)%claim(first, last)
         CPASSERT(first == 0 .AND. last == 1)
      END IF
   END SUBROUTINE check_first_chunk

! **************************************************************************************************
!> \brief Check independent 64-bit counters on a nonzero rank.
!> \param comm counter communicator
!> \param shared use a shared-memory window
! **************************************************************************************************
   SUBROUTINE check_counters(comm, shared)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      LOGICAL, INTENT(IN)                                :: shared

      INTEGER(int_8), PARAMETER                          :: step = 2_int_8**32

      INTEGER                                            :: count, owner, winners
      INTEGER(int_8)                                     :: initial(2), previous
      TYPE(mp_win_type)                                  :: window

      owner = comm%num_pe - 1
      count = MERGE(2, 0, comm%mepos == owner)
      initial = 0_int_8
      CALL window%create_counters(comm, initial(:count), shared)
      CALL window%fetch_add(step, previous, owner, 1)
      CPASSERT(MOD(previous, step) == 0)
      CALL comm%sync()
      CALL window%fetch_add(0_int_8, previous, owner, 1)
      CPASSERT(previous == comm%num_pe*step)
      CALL window%fetch_add(0_int_8, previous, owner, 0)
      CPASSERT(previous == 0)
      CALL comm%sync()
      initial = [step, -step]
      CALL window%set_counters(comm, initial(:count))
      CALL window%compare_swap(step, -step, previous, owner, 0)
      CPASSERT(ABS(previous) == step)
      winners = MERGE(1, 0, previous == step)
      CALL comm%sum(winners)
      CPASSERT(winners == 1)
      CALL window%compare_swap(0_int_8, step, previous, owner, 0)
      CPASSERT(previous == -step)
      CALL window%unlock_all()
      CALL window%free()
   END SUBROUTINE check_counters

! **************************************************************************************************
!> \brief Let the last domain drain the queue while every other rank remains idle.
!> \param comm queue communicator
!> \param domain local group of ranks
! **************************************************************************************************
   SUBROUTINE check_single_worker(comm, domain)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm, domain

      INTEGER(int_8), PARAMETER                          :: njobs = 257_int_8

      INTEGER                                            :: i
      INTEGER(int_8)                                     :: first, last

      CALL queues(1)%create(comm, njobs, 1_int_8, domain)
      IF (comm%mepos == comm%num_pe - 1) THEN
         DO i = 1, INT(njobs)
            CALL queues(1)%claim(first, last)
            CPASSERT(first == i - 1 .AND. last == i)
         END DO
         CALL queues(1)%claim(first, last)
         CPASSERT(first == njobs .AND. last == njobs)
      END IF
      CALL queues(1)%free()
   END SUBROUTINE check_single_worker

! **************************************************************************************************
!> \brief Drain two queues in opposite orders on alternating workers and check the global counts.
!> \param comm queue communicator
!> \param njobs size of the job space
!> \param chunk_size number of jobs per full chunk
!> \param domain optional local group of ranks
! **************************************************************************************************
   SUBROUTINE check_ranges(comm, njobs, chunk_size, domain)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      INTEGER(int_8), INTENT(IN)                         :: njobs, chunk_size
      TYPE(mp_comm_type), INTENT(IN), OPTIONAL           :: domain

      INTEGER                                            :: i, iteration, q
      INTEGER(int_8)                                     :: chunk, first, last, nchunks
      INTEGER, ALLOCATABLE                               :: visits(:, :)

      nchunks = 0
      IF (njobs > 0) nchunks = 1 + (njobs - 1)/chunk_size
      ALLOCATE (visits(0:nchunks - 1, 2))
      DO q = 1, 2
         CALL queues(q)%create(comm, njobs, chunk_size, domain)
      END DO

      ! Reset after a partially consumed batch, then repeat after exhaustion.
      CALL queues(1)%claim(first, last)
      DO iteration = 1, 2
         DO q = 1, 2
            CALL queues(q)%reset()
         END DO
         visits(:, :) = 0
!$OMP PARALLEL DEFAULT(NONE) SHARED(queues,comm,njobs,chunk_size,visits) PRIVATE(i,q,chunk,first,last)
         DO i = 0, 1
            q = 1 + MOD(i + comm%mepos + omp_get_thread_num(), 2)
            DO
               CALL queues(q)%claim(first, last)
               IF (first == last) EXIT
               CPASSERT(first >= 0 .AND. first < njobs)
               CPASSERT(MOD(first, chunk_size) == 0)
               CPASSERT(last == first + MIN(chunk_size, njobs - first))
               chunk = first/chunk_size
!$OMP ATOMIC UPDATE
               visits(chunk, q) = visits(chunk, q) + 1
            END DO
            CPASSERT(first == njobs)
            CALL queues(q)%claim(first, last)
            CPASSERT(first == njobs .AND. last == njobs)
         END DO
!$OMP END PARALLEL

         IF (nchunks > 0) CALL comm%sum(visits)
         CPASSERT(ALL(visits == 1))
      END DO
      DO q = 1, 2
         CALL queues(q)%free()
      END DO
   END SUBROUTINE check_ranges

END PROGRAM mp_work_queue_unittest
