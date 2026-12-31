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

   #:set axis_name = 'pair_axis_coefficients'
   #:include "four_center_hermite_axis.fypp"

END MODULE four_center_hermite_common
