!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Provides Cartesian and spherical orbital pointers and indices
!> \author Matthias Krack (07.06.2000)
! **************************************************************************************************
MODULE orbital_pointers

! coset : Cartesian orbital pointer for a set of orbitals.
!         Subtract ncoset(l-1) for the index within shell l.
! nco   : Number of Cartesian orbitals for the angular momentum quantum
!         number l.
! ncoset: Number of Cartesian orbitals up to the angular momentum quantum
!         number l.
! nso   : Number of spherical orbitals for the angular momentum quantum
!         number l.
! nsoset: Number of spherical orbitals up to the angular momentum quantum
!         number l.

!$ USE OMP_LIB, ONLY: omp_get_level

#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

! *** Global parameters ***

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'orbital_pointers'

   INTEGER, SAVE :: current_maxl = -1

   INTEGER, DIMENSION(:), ALLOCATABLE     :: nco, ncoset, nso, nsoset
   INTEGER, DIMENSION(:, :), ALLOCATABLE   :: indco, indso, indso_inv
   INTEGER, DIMENSION(:, :, :), ALLOCATABLE :: coset

! *** Public subroutines ***

   PUBLIC :: deallocate_orbital_pointers, &
             init_orbital_pointers

! *** Public variables ***

   PUBLIC :: coset, &
             current_maxl, &
             indco, &
             indso, &
             indso_inv, &
             nco, &
             ncoset, &
             nso, &
             nsoset

CONTAINS

! **************************************************************************************************
!> \brief Initialize the orbital pointers, rebuilding them if a higher shell is needed.
!> \param maxl highest required shell
! **************************************************************************************************
   SUBROUTINE init_orbital_pointers(maxl)
      INTEGER, INTENT(IN)                                :: maxl

      INTEGER                                            :: ico, iso, l, lx, ly, lz, m, shell_index

!$    IF (omp_get_level() > 0) &
!$       CPABORT("init_orbital_pointers is not thread-safe")
      IF (maxl < 0) THEN
         CALL cp_abort(__LOCATION__, &
                       "A negative maximum angular momentum quantum "// &
                       "number is invalid")
      END IF
      IF (maxl <= current_maxl) RETURN
      CALL deallocate_orbital_pointers()

      ALLOCATE (nco(-1:maxl), ncoset(-1:maxl), nso(-1:maxl), nsoset(-1:maxl))
      nco(-1) = 0
      ncoset(-1) = 0
      nso(-1) = 0
      nsoset(-1) = 0
      DO l = 0, maxl
         nco(l) = (l + 1)*(l + 2)/2
         ncoset(l) = ncoset(l - 1) + nco(l)
         nso(l) = 2*l + 1
         nsoset(l) = nsoset(l - 1) + nso(l)
      END DO

      ALLOCATE (coset(-1:maxl, -1:maxl, -1:maxl), indco(3, ncoset(maxl)))
      coset(:, :, :) = 0
      coset(-1, :, :) = 1
      coset(:, -1, :) = 1
      coset(:, :, -1) = 1

      ! Visit the supported Cartesian powers. The index within a shell
      ! depends on ly and lz and stays fixed as lx varies.
      DO lz = 0, maxl
         DO ly = 0, maxl - lz
            shell_index = 1 + (ly + lz)*(ly + lz + 1)/2 + lz
            DO lx = 0, maxl - ly - lz
               l = lx + ly + lz
               ico = ncoset(l - 1) + shell_index
               coset(lx, ly, lz) = ico
               indco(:, ico) = [lx, ly, lz]
            END DO
         END DO
      END DO

      ALLOCATE (indso(2, nsoset(maxl)), indso_inv(0:maxl, -maxl:maxl))
      indso_inv(:, :) = 0
      DO l = 0, maxl
         DO m = -l, l
            iso = nsoset(l - 1) + l + m + 1
            indso(:, iso) = [l, m]
            indso_inv(l, m) = iso
         END DO
      END DO

      current_maxl = maxl
   END SUBROUTINE init_orbital_pointers

! **************************************************************************************************
!> \brief Release the orbital pointers.
! **************************************************************************************************
   SUBROUTINE deallocate_orbital_pointers()

!$    IF (omp_get_level() > 0) &
!$       CPABORT("deallocate_orbital_pointers is not thread-safe")

      IF (current_maxl > -1) THEN
         DEALLOCATE (coset, indco, indso, indso_inv, nco, ncoset, nso, nsoset)
         current_maxl = -1
      END IF

   END SUBROUTINE deallocate_orbital_pointers

END MODULE orbital_pointers
