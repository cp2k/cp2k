!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

#:include "four_center_hermite_shapes.fypp"

MODULE four_center_hermite_common
   USE kinds,                           ONLY: dp

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: pair_axis_coefficients
   INTEGER, PARAMETER, PUBLIC :: hermite_max_am = ${hermite_max_am}$

CONTAINS

! **************************************************************************************************
!> \brief Compute the one-dimensional coefficients along each axis.
!> \param upper maximum powers needed on each center
!> \param exponent_fraction fractions of the pair exponent contributed by each center
!> \param u inverse sum of Gaussian exponents
!> \param displacement signed center separation
!> \param coeff ordinary Hermite coefficients
! **************************************************************************************************
   SUBROUTINE pair_axis_coefficients(upper, exponent_fraction, u, displacement, coeff)
      INTEGER, INTENT(IN)                                :: upper(2)
      REAL(dp), INTENT(IN)                               :: exponent_fraction(2), u, displacement(3)
      REAL(dp), INTENT(OUT) :: coeff(-1:SUM(upper) + 1, -1:upper(1), -1:upper(2), 3)

      INTEGER                                            :: a, b, j, t
      REAL(dp)                                           :: prefac

      coeff = 0.0_dp
      ! The Gaussian attenuation is already included in the radial seeds.
      coeff(0, 0, 0, :) = 1.0_dp
      DO j = 1, 3
         DO b = 0, upper(2)
            DO a = 0, upper(1)
               IF (a > 0) THEN
                  prefac = -exponent_fraction(2)*displacement(j)
                  DO t = 0, a + b
                     coeff(t, a, b, j) = 0.5_dp*u*coeff(t - 1, a - 1, b, j) + &
                                         prefac*coeff(t, a - 1, b, j) + (t + 1)*coeff(t + 1, a - 1, b, j)
                  END DO
               ELSE IF (b > 0) THEN
                  prefac = exponent_fraction(1)*displacement(j)
                  DO t = 0, b
                     coeff(t, a, b, j) = 0.5_dp*u*coeff(t - 1, a, b - 1, j) + &
                                         prefac*coeff(t, a, b - 1, j) + (t + 1)*coeff(t + 1, a, b - 1, j)
                  END DO
               END IF
            END DO
         END DO
      END DO
   END SUBROUTINE pair_axis_coefficients

END MODULE four_center_hermite_common
