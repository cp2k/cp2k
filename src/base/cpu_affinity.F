!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Format the allowed CPU sets sampled from the startup OpenMP team.
! **************************************************************************************************
MODULE cpu_affinity
   USE ISO_C_BINDING,                   ONLY: C_INT

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER :: affinity_header = &
                                  "MPI rank|OMP threads|Allowed logical CPUs|Physical cores|NUMA"
   INTEGER, PARAMETER :: wrap_width(5) = [12, 16, 32, 28, 12]

   TYPE :: affinity_cell
      CHARACTER(LEN=:), ALLOCATABLE :: text
   END TYPE affinity_cell

   PUBLIC :: affinity_header, format_cpu_affinity, affinity_table_border, affinity_table_row

CONTAINS

! **************************************************************************************************
!> \brief Group identical masks and cache unpadded, wrapped five-column rows.
!> \param masks startup allowed logical CPUs; negative entries mean unavailable
!> \param rank rank within this CP2K run
!> \param sockets physical_package_id for each logical CPU, or -1
!> \param cores core_id for each logical CPU, or -1
!> \param nodes NUMA node for each logical CPU, or -1
!> \param report pipe-delimited rows, separated by newlines
!> \param widths maximum cell widths including the headers, for a global reduction
! **************************************************************************************************
   SUBROUTINE format_cpu_affinity(masks, rank, sockets, cores, nodes, report, widths)
      INTEGER(C_INT), INTENT(IN)                         :: masks(:, :)
      INTEGER, INTENT(IN)                                :: rank
      INTEGER(C_INT), INTENT(IN)                         :: sockets(:), cores(:), nodes(:)
      CHARACTER(LEN=:), ALLOCATABLE, INTENT(OUT)         :: report
      INTEGER, INTENT(OUT)                               :: widths(5)

      CHARACTER(LEN=:), ALLOCATABLE                      :: physical
      INTEGER                                            :: i, ithread, jthread, socket_id, &
                                                            thread_ids(SIZE(masks, 2)), &
                                                            cpu_ids(SIZE(masks, 1))
      LOGICAL                                            :: allowed(SIZE(masks, 1)), &
                                                            printed(SIZE(masks, 2)), &
                                                            selected(SIZE(masks, 2))
      TYPE(affinity_cell)                                :: cells(5)

      widths = [8, 11, 20, 14, 4]
      report = ""
      cells(1)%text = integer_text(rank)
      DO i = 2, 5
         cells(i)%text = "unavailable"
      END DO
      IF (SIZE(masks, 2) == 0) THEN
         CALL append_affinity_rows(cells, report, widths)
         RETURN
      END IF
      cpu_ids = [(i - 1, i=1, SIZE(cpu_ids))]
      thread_ids = [(i - 1, i=1, SIZE(thread_ids))]
      printed = .FALSE.
      DO ithread = 1, SIZE(masks, 2)
         IF (printed(ithread)) CYCLE
         selected = .FALSE.
         DO jthread = ithread, SIZE(masks, 2)
            selected(jthread) = ALL(masks(:, jthread) == masks(:, ithread))
         END DO
         printed = printed .OR. selected
         cells(2)%text = id_ranges(PACK(thread_ids, selected))
         DO i = 3, 5
            cells(i)%text = "unavailable"
         END DO
         allowed = masks(:, ithread) == 1
         IF (ALL(masks(:, ithread) >= 0) .AND. ANY(allowed)) THEN
            cells(3)%text = id_ranges(PACK(cpu_ids, allowed))
            IF (ALL(PACK(sockets, allowed) >= 0) .AND. ALL(PACK(cores, allowed) >= 0)) THEN
               physical = ""
               socket_id = -1
               DO WHILE (ANY(allowed .AND. sockets > socket_id))
                  socket_id = MINVAL(sockets, MASK=allowed .AND. sockets > socket_id)
                  IF (LEN(physical) > 0) physical = physical//","
                  physical = physical//id_ranges(INT(PACK(cores, allowed .AND. sockets == socket_id)), &
                                                 "S"//integer_text(socket_id)//":")
               END DO
               cells(4)%text = physical
            END IF
            IF (ALL(PACK(nodes, allowed) >= 0)) cells(5)%text = id_ranges(INT(PACK(nodes, allowed)))
         END IF
         CALL append_affinity_rows(cells, report, widths)
         ! The rank applies to all its following groups and wrapped rows.
         cells(1)%text = ""
      END DO
   END SUBROUTINE format_cpu_affinity

! **************************************************************************************************
!> \brief Compress actual, possibly sparse IDs without assuming their numbering.
!> \param ids IDs to sort, deduplicate and compress
!> \param prefix repeat before every range, e.g. the physical socket label
!> \return comma-separated list of complete IDs or ranges
! **************************************************************************************************
   FUNCTION id_ranges(ids, prefix) RESULT(ranges)
      INTEGER, INTENT(IN)                                :: ids(:)
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: prefix
      CHARACTER(LEN=:), ALLOCATABLE                      :: ranges

      CHARACTER(LEN=:), ALLOCATABLE                      :: label
      INTEGER                                            :: first, i, j, last, value, &
                                                            ordered(SIZE(ids))

      label = ""
      IF (PRESENT(prefix)) label = prefix
      ordered = ids
      DO i = 2, SIZE(ordered)
         value = ordered(i)
         j = i - 1
         DO WHILE (j >= 1)
            IF (ordered(j) <= value) EXIT
            ordered(j + 1) = ordered(j)
            j = j - 1
         END DO
         ordered(j + 1) = value
      END DO
      ranges = ""
      i = 1
      DO WHILE (i <= SIZE(ordered))
         first = ordered(i)
         last = first
         i = i + 1
         DO WHILE (i <= SIZE(ordered))
            IF (ordered(i) /= last) THEN
               IF (ordered(i) - last /= 1) EXIT
            END IF
            last = ordered(i)
            i = i + 1
         END DO
         IF (LEN(ranges) > 0) ranges = ranges//","
         ranges = ranges//label//integer_text(first)
         IF (last > first) ranges = ranges//"-"//integer_text(last)
      END DO
   END FUNCTION id_ranges

! **************************************************************************************************
!> \brief Wrap only between complete comma-separated tokens; never truncate.
!> \param cells unwrapped columns, consumed as rows are appended
!> \param report pipe-delimited rows
!> \param widths maximum column widths
! **************************************************************************************************
   SUBROUTINE append_affinity_rows(cells, report, widths)
      TYPE(affinity_cell), INTENT(INOUT)                 :: cells(5)
      CHARACTER(LEN=:), ALLOCATABLE, INTENT(INOUT)       :: report
      INTEGER, INTENT(INOUT)                             :: widths(5)

      CHARACTER(LEN=:), ALLOCATABLE                      :: row
      INTEGER                                            :: column, cut
      LOGICAL                                            :: remaining

      DO
         row = ""
         remaining = .FALSE.
         DO column = 1, 5
            cut = LEN(cells(column)%text)
            IF (cut > wrap_width(column)) THEN
               cut = INDEX(cells(column)%text(:wrap_width(column)), ",", BACK=.TRUE.)
               ! A single token may exceed the preferred width; keep it intact.
               IF (cut == 0) cut = INDEX(cells(column)%text, ",")
               IF (cut == 0) cut = LEN(cells(column)%text)
            END IF
            IF (column > 1) row = row//"|"
            row = row//cells(column)%text(:cut)
            widths(column) = MAX(widths(column), cut)
            cells(column)%text = cells(column)%text(cut + 1:)
            remaining = remaining .OR. LEN(cells(column)%text) > 0
         END DO
         IF (LEN(report) > 0) report = report//NEW_LINE("a")
         report = report//row
         IF (.NOT. remaining) EXIT
      END DO
   END SUBROUTINE append_affinity_rows

! **************************************************************************************************
!> \brief ASCII border using the column widths of the entire MPI run.
!> \param widths globally reduced column widths
!> \return border with the usual CP2K CPU prefix
! **************************************************************************************************
   FUNCTION affinity_table_border(widths) RESULT(line)
      INTEGER, INTENT(IN)                                :: widths(5)
      CHARACTER(LEN=:), ALLOCATABLE                      :: line

      INTEGER                                            :: i

      line = " CPU| +"
      DO i = 1, 5
         line = line//REPEAT("-", widths(i) + 2)//"+"
      END DO
   END FUNCTION affinity_table_border

! **************************************************************************************************
!> \brief Pad every header or data cell on the right, including continuation rows.
!> \param row pipe-delimited row
!> \param widths globally reduced column widths
!> \return left-aligned ASCII table row
! **************************************************************************************************
   FUNCTION affinity_table_row(row, widths) RESULT(line)
      CHARACTER(LEN=*), INTENT(IN)                       :: row
      INTEGER, INTENT(IN)                                :: widths(5)
      CHARACTER(LEN=:), ALLOCATABLE                      :: line

      INTEGER                                            :: column, first, last

      line = " CPU| |"
      first = 1
      DO column = 1, 5
         last = LEN_TRIM(row) + 1
         IF (column < 5) last = first + INDEX(row(first:), "|") - 1
         line = line//" "//row(first:last - 1)//REPEAT(" ", widths(column) - (last - first))//" |"
         first = last + 1
      END DO
   END FUNCTION affinity_table_row

! **************************************************************************************************
!> \brief Decimal integer without leading blanks.
!> \param value integer to format
!> \return decimal representation
! **************************************************************************************************
   FUNCTION integer_text(value) RESULT(text)
      INTEGER, INTENT(IN)                                :: value
      CHARACTER(LEN=:), ALLOCATABLE                      :: text

      CHARACTER(LEN=32)                                  :: buffer

      WRITE (buffer, "(I0)") value
      text = TRIM(buffer)
   END FUNCTION integer_text

END MODULE cpu_affinity
