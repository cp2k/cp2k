!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Verify that shared queues return every chunk exactly once across ranks and threads.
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

   LOGICAL                                            :: available
   TYPE(mp_comm_type)                                 :: node, world
   TYPE(mp_work_queue_type)                           :: queues(2)

   CALL mp_world_init(world)
   CALL node%from_split_type(world, mp_comm_split_type_shared, key=world%mepos)
   CALL queues(1)%create(world, 0_int_8, 1_int_8, available)
   CPASSERT(available .EQV. (node%num_pe == world%num_pe))
   IF (available) CALL queues(1)%free()

   IF (node%num_pe > 1) CALL check_counters(node)
   CALL check_ranges(node, 0_int_8, 1_int_8)
   CALL check_ranges(node, 1_int_8, 8_int_8)
   CALL check_ranges(node, 4096_int_8, 1_int_8)
   CALL check_ranges(node, 1009_int_8, 7_int_8)
   CALL check_ranges(node, HUGE(0_int_8), 2_int_8**62)
   CALL node%free()
   CALL mp_world_finalize()

CONTAINS

! **************************************************************************************************
!> \brief Check independent 64-bit counters on a nonzero rank.
!> \param comm shared-memory communicator
! **************************************************************************************************
   SUBROUTINE check_counters(comm)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm

      INTEGER(int_8), PARAMETER                          :: step = 2_int_8**32

      INTEGER                                            :: owner
      INTEGER(int_8)                                     :: previous
      TYPE(mp_win_type)                                  :: window

      owner = comm%num_pe - 1
      CALL window%create_shared_counters(comm, MERGE(2, 0, comm%mepos == owner))
      CALL window%fetch_add(step, previous, owner, 1)
      CPASSERT(MOD(previous, step) == 0)
      CALL comm%sync()
      CALL window%fetch_add(0_int_8, previous, owner, 1)
      CPASSERT(previous == comm%num_pe*step)
      CALL window%fetch_add(0_int_8, previous, owner, 0)
      CPASSERT(previous == 0)
      CALL window%unlock_all()
      CALL window%free()
   END SUBROUTINE check_counters

! **************************************************************************************************
!> \brief Drain two queues in opposite orders on alternating workers and check the global counts.
!> \param comm shared-memory communicator
!> \param njobs size of the job space
!> \param chunk_size number of jobs per full chunk
! **************************************************************************************************
   SUBROUTINE check_ranges(comm, njobs, chunk_size)
      TYPE(mp_comm_type), INTENT(IN)                     :: comm
      INTEGER(int_8), INTENT(IN)                         :: njobs, chunk_size

      INTEGER                                            :: i, q
      INTEGER(int_8)                                     :: chunk, first, last, nchunks
      INTEGER, ALLOCATABLE                               :: visits(:, :)

      nchunks = 0
      IF (njobs > 0) nchunks = 1 + (njobs - 1)/chunk_size
      ALLOCATE (visits(0:nchunks - 1, 2), source=0)
      DO q = 1, 2
         CALL queues(q)%create(comm, njobs, chunk_size)
      END DO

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

      DO q = 1, 2
         CALL queues(q)%free()
      END DO
      IF (nchunks > 0) CALL comm%sum(visits)
      CPASSERT(ALL(visits == 1))
   END SUBROUTINE check_ranges

END PROGRAM mp_work_queue_unittest
