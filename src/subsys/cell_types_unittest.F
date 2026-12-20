!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

PROGRAM cell_types_TEST
   USE cell_types,                      ONLY: cell_type,&
                                              minimum_image_weights,&
                                              pbc,&
                                              pbc_stable,&
                                              real_to_scaled,&
                                              scaled_to_real
   USE kinds,                           ONLY: dp
   USE mathlib,                         ONLY: inv_3x3

   IMPLICIT NONE

   TYPE(cell_type), POINTER                           :: cell

   ALLOCATE (cell)
   cell%hmat = 0.0_dp
   cell%h_inv = 0.0_dp
   cell%hmat(1, 1) = 2.0_dp
   cell%hmat(2, 2) = 3.0_dp
   cell%hmat(3, 3) = 4.0_dp
   cell%h_inv(1, 1) = 0.5_dp
   cell%h_inv(2, 2) = 1.0_dp/3.0_dp
   cell%h_inv(3, 3) = 0.25_dp
   cell%perd = 1

   cell%orthorhombic = .TRUE.
   CALL check_half_cell_boundaries(cell)

   cell%orthorhombic = .FALSE.
   cell%hmat(1, 2) = 0.5_dp
   cell%h_inv(1, 2) = -1.0_dp/12.0_dp
   CALL check_half_cell_boundaries(cell)

   DEALLOCATE (cell)

   CALL check_triclinic_min_image()

CONTAINS

! **************************************************************************************************
!> \brief Check that roundoff around half-cell boundaries does not change the periodic image.
!> \param cell ...
! **************************************************************************************************
   SUBROUTINE check_half_cell_boundaries(cell)

      TYPE(cell_type), POINTER                           :: cell

      INTEGER, DIMENSION(3), PARAMETER :: lattice_translation = [-1, 1, -2]
      INTEGER, PARAMETER :: images(3, 3) = RESHAPE([-1, 0, 0, 0, 0, 0, 1, 0, 0], [3, 3])
      REAL(KIND=dp), PARAMETER                           :: delta = 8.0_dp*EPSILON(1.0_dp), &
                                                            origin(3) = 0.0_dp

      REAL(KIND=dp), DIMENSION(3)                        :: r, scaled, weights, wrapped, &
                                                            wrapped_scaled, wrapped_translated, &
                                                            wrapped_translated_scaled

      ! Roundoff must not move either atom to the opposite pair of nearest images.
      CALL scaled_to_real(r, [0.5_dp - delta, 0.0_dp, 0.0_dp], cell)
      CALL minimum_image_weights(r, origin, cell, images, weights, use_stable_pbc=.TRUE.)
      IF (ANY(ABS(weights - [0.5_dp, 0.5_dp, 0.0_dp]) > delta)) ERROR STOP "Unexpected half-cell image weights"
      CALL minimum_image_weights(origin, r, cell, images, weights, use_stable_pbc=.TRUE.)
      IF (ANY(ABS(weights - [0.0_dp, 0.5_dp, 0.5_dp]) > delta)) ERROR STOP "Unexpected reverse half-cell image weights"

      ! Opposite faces coincide in the stable gauge, but ordinary pbc maps them a cell apart.
      CALL scaled_to_real(r, [0.5_dp, 0.0_dp, 0.0_dp], cell)
      CALL minimum_image_weights(-r, r, cell, images, weights, use_stable_pbc=.TRUE.)
      IF (ANY(ABS(weights - [0.0_dp, 1.0_dp, 0.0_dp]) > delta)) ERROR STOP "Unexpected stable boundary image"
      CALL minimum_image_weights(-r, r, cell, images, weights, use_stable_pbc=.FALSE.)
      IF (ANY(ABS(weights - [0.0_dp, 0.0_dp, 1.0_dp]) > delta)) ERROR STOP "Unexpected ordinary boundary image"

      scaled = [0.5_dp - delta, -0.5_dp + delta, 1.5_dp - delta]
      CALL scaled_to_real(r, scaled, cell)
      wrapped = pbc_stable(r, cell)
      CALL real_to_scaled(wrapped_scaled, wrapped, cell)
      IF (ANY(SIGN(1.0_dp, wrapped_scaled) /= [-1.0_dp, -1.0_dp, -1.0_dp])) THEN
         ERROR STOP "Roundoff changed the image at a half-cell boundary"
      END IF
      IF (ANY(ABS(ABS(wrapped_scaled) - 0.5_dp) > 2.0_dp*delta)) THEN
         ERROR STOP "Unexpected wrapped coordinate at a half-cell boundary"
      END IF

      CALL scaled_to_real(r, scaled + REAL(lattice_translation, KIND=dp), cell)
      wrapped_translated = pbc_stable(r, cell)
      CALL real_to_scaled(wrapped_translated_scaled, wrapped_translated, cell)
      IF (ANY(ABS(wrapped_translated_scaled - wrapped_scaled) > 4.0_dp*delta)) THEN
         ERROR STOP "Periodic wrapping changed under a lattice translation"
      END IF

      scaled = [0.5_dp - 128.0_dp*EPSILON(1.0_dp), &
                -0.5_dp - 128.0_dp*EPSILON(1.0_dp), &
                1.5_dp + 128.0_dp*EPSILON(1.0_dp)]
      CALL scaled_to_real(r, scaled, cell)
      wrapped = pbc_stable(r, cell)
      CALL real_to_scaled(wrapped_scaled, wrapped, cell)
      IF (ANY(SIGN(1.0_dp, wrapped_scaled) /= [1.0_dp, 1.0_dp, -1.0_dp])) THEN
         ERROR STOP "Coordinate outside the boundary tolerance changed image"
      END IF

   END SUBROUTINE check_half_cell_boundaries

! **************************************************************************************************
!> \brief Check exact triclinic minimum-image distance in pbc3 beyond the [-1, 1] image shell.
! **************************************************************************************************
   SUBROUTINE check_triclinic_min_image()

      REAL(KIND=dp), DIMENSION(3), PARAMETER :: shift_x = [1.0_dp, 0.0_dp, 0.0_dp]
      REAL(KIND=dp), PARAMETER                           :: tol = 1.0E-12_dp

      REAL(KIND=dp)                                      :: d_ref
      REAL(KIND=dp), DIMENSION(3)                        :: r_ref, ra, rb
      TYPE(cell_type), POINTER                           :: cell

      ALLOCATE (cell)
      cell%hmat = 0.0_dp
      cell%hmat(1, 1) = 4.0_dp
      cell%hmat(1, 2) = 6.0_dp
      cell%hmat(2, 2) = 6.0_dp*SQRT(3.0_dp)
      cell%hmat(3, 3) = 10.0_dp
      cell%h_inv = inv_3x3(cell%hmat)
      cell%deth = cell%hmat(1, 1)*cell%hmat(2, 2)*cell%hmat(3, 3)
      cell%perd = [1, 1, 0]
      cell%orthorhombic = .FALSE.

      CALL scaled_to_real(r_ref, [-1.04_dp, 0.44_dp, 0.0_dp], cell)
      d_ref = NORM2(r_ref)

      CALL scaled_to_real(ra, [0.02_dp, 0.28_dp, 0.50_dp], cell)
      CALL scaled_to_real(rb, [0.98_dp, 0.72_dp, 0.50_dp], cell)
      IF (ABS(NORM2(pbc(ra, rb, cell)) - d_ref) > tol) THEN
         ERROR STOP "Triclinic pbc3 mismatch for [0.02, 0.28] / [0.98, 0.72]"
      END IF
      IF (ABS(NORM2(pbc(ra + shift_x, rb + shift_x, cell)) - d_ref) > tol) THEN
         ERROR STOP "Triclinic pbc3 not invariant under +1 A x-translation"
      END IF
      IF (ABS(NORM2(pbc(ra, rb + 2.0_dp*cell%hmat(:, 1) - cell%hmat(:, 2), cell)) - d_ref) > tol) THEN
         ERROR STOP "Triclinic pbc3 not invariant under periodic lattice translation"
      END IF

      CALL scaled_to_real(ra, [-0.48_dp, -0.22_dp, 0.50_dp], cell)
      CALL scaled_to_real(rb, [0.48_dp, 0.22_dp, 0.50_dp], cell)
      IF (ABS(NORM2(pbc(ra, rb, cell)) - d_ref) > tol) THEN
         ERROR STOP "Triclinic pbc3 mismatch for centered [-0.48, -0.22] / [0.48, 0.22]"
      END IF

      DEALLOCATE (cell)

   END SUBROUTINE check_triclinic_min_image

END PROGRAM cell_types_TEST
