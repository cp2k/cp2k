!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

#:include "four_center_hermite_shapes.fypp"
#:set projection_pair_ranges = projection_groups[0]
#:include "four_center_hermite_plans.fypp"

MODULE four_center_hermite_forward_0
   USE four_center_hermite_common,      ONLY: pair_axis_coefficients
   USE kinds,                           ONLY: dp
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   #:for shape in projection_pair_ranges
      PUBLIC :: project_first_${shape_name(shape)}$, project_second_${shape_name(shape)}$
   #:endfor

CONTAINS

   #:include "four_center_hermite_forward.fypp"

END MODULE four_center_hermite_forward_0
