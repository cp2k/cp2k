!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Some auxiliary functions and subroutines needed for HFX calculations
!> \par History
!>      04.2008 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
MODULE hfx_helpers
#include "./base/base_uses.f90"
   IMPLICIT NONE
   PRIVATE

   PUBLIC :: count_cells_perd, &
             next_image_cell_perd, &
             hfx_libheric_idx_to_quartet_class, &
             hfx_libheric_quartet_class_to_idx

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'hfx_helpers'

!***

CONTAINS

! **************************************************************************************************
!> \brief - Auxiliary function for creating periodic neighbor cells
!> \param shell number of shells in each coordinate direction
!> \param perd ...
!> \return ...
!> \par History
!>      09.2007 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   FUNCTION count_cells_perd(shell, perd)
      INTEGER, INTENT(IN)                                :: shell, perd(3)
      INTEGER                                            :: count_cells_perd

      INTEGER                                            :: i, j, k

      count_cells_perd = 0
      DO i = -shell*perd(1), shell*perd(1)
         DO j = -shell*perd(2), shell*perd(2)
            DO k = -shell*perd(3), shell*perd(3)
               IF ((i**2 + j**2 + k**2 == shell)) count_cells_perd = count_cells_perd + 1
            END DO
         END DO
      END DO
   END FUNCTION count_cells_perd

! **************************************************************************************************
!> \brief - Auxiliary function for creating periodic neighbor cells
!> \param m ...
!> \param perd ...
!> \par History
!>      09.2007 created [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE next_image_cell_perd(m, perd)
      INTEGER                                            :: m(3)
      INTEGER, INTENT(IN)                                :: perd(3)

      INTEGER                                            :: i, j, k, shell
      LOGICAL                                            :: found

      found = .FALSE.
      shell = SUM(m**2)
      outer: DO
         DO i = -shell*perd(1), shell*perd(1)
         DO j = -shell*perd(2), shell*perd(2)
            inner: DO k = -shell*perd(3), shell*perd(3)
               IF (.NOT. (i**2 + j**2 + k**2 == shell)) CYCLE inner
               IF (found) THEN
                  m = [i, j, k]
                  EXIT outer
               END IF
               IF (ALL(M == [i, j, k])) found = .TRUE.
            END DO inner
         END DO
         END DO
         shell = shell + 1
      END DO outer
   END SUBROUTINE next_image_cell_perd

! **************************************************************************************************
!> \brief - Decomposes a linear quartet-class index into the four angular momenta it encodes
!> \param q_idx linear index of the quartet class, in [1, (l_max+1)**4]
!> \param l_max maximum angular momentum of the basis set
!> \return the angular momenta (la, lb, lc, ld) of the quartet class
!> \par History
!>      09.2026 created [Johannes Menzel]
!> \author Johannes Menzel
! **************************************************************************************************
   PURE FUNCTION hfx_libheric_idx_to_quartet_class(q_idx, l_max)
      INTEGER, INTENT(IN)                                :: q_idx, l_max
      INTEGER, DIMENSION(4) :: hfx_libheric_idx_to_quartet_class

      hfx_libheric_idx_to_quartet_class(1) = MODULO((q_idx - 1)/((l_max + 1)**3), l_max + 1)
      hfx_libheric_idx_to_quartet_class(2) = MODULO((q_idx - 1)/((l_max + 1)**2), l_max + 1)
      hfx_libheric_idx_to_quartet_class(3) = MODULO((q_idx - 1)/((l_max + 1)**1), l_max + 1)
      hfx_libheric_idx_to_quartet_class(4) = MODULO((q_idx - 1)/((l_max + 1)**0), l_max + 1)

   END FUNCTION hfx_libheric_idx_to_quartet_class

! **************************************************************************************************
!> \brief Index of a quartet class (la,lb,lc,ld) in the (l_max+1)**4 table, the inverse of
!>        hfx_libheric_idx_to_quartet_class.
!> \param la first angular momentum index of current quartet class
!> \param lb second angular momentum index of current quartet class
!> \param lc third angular momentum index of current quartet class
!> \param ld fourth angular momentum index of current quartet class
!> \param l_max maximum angular momentum to consider
!> \return linearized quartet_class index
!> \author Johannes Menzel
! **************************************************************************************************
   PURE FUNCTION hfx_libheric_quartet_class_to_idx(la, lb, lc, ld, l_max)
      INTEGER, INTENT(IN)                                :: la, lb, lc, ld, l_max
      INTEGER :: hfx_libheric_quartet_class_to_idx

      hfx_libheric_quartet_class_to_idx = la*((l_max + 1)**3) + lb*((l_max + 1)**2) &
                                          + lc*((l_max + 1)**1) + ld*((l_max + 1)**0) + 1

   END FUNCTION hfx_libheric_quartet_class_to_idx

END MODULE hfx_helpers
