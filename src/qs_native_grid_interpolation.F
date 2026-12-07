!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
!> \brief Shared native-grid interpolation, descriptor transposes and geometry responses.
MODULE qs_native_grid_interpolation
   USE cell_types,                      ONLY: cell_type
   USE kinds,                           ONLY: dp
   USE pw_grid_types,                   ONLY: pw_grid_type
   USE qs_native_grid_cache,            ONLY: native_grid_interp_npts,&
                                              native_grid_interp_offset_min
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: native_grid_lagrange_weights
   PUBLIC :: interpolate_native_grid_batch, native_grid_batch_adjoint, native_grid_batch_response

   INTEGER, PARAMETER :: native_grid_batch_npts = native_grid_interp_npts + 1

   TYPE native_grid_batch_stencil_type
      INTEGER :: relative_index(native_grid_batch_npts, 3) = 0
      REAL(dp) :: weight(native_grid_batch_npts, 3) = 0.0_dp
   END TYPE native_grid_batch_stencil_type
CONTAINS

! **************************************************************************************************
!> \brief Build the value and optional derivative weights for the native-grid interpolation.
!> \param fraction fractional coordinate between two grid points
!> \param weights interpolation weights
!> \param derivative_weights optional derivatives with respect to fraction
! **************************************************************************************************
   SUBROUTINE native_grid_lagrange_weights(fraction, weights, derivative_weights)
      REAL(KIND=dp), INTENT(IN)                          :: fraction
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: weights
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT), OPTIONAL :: derivative_weights

      INTEGER                                            :: inode, jnode, knode, npoints
      REAL(KIND=dp)                                      :: denominator, derivative, numerator
      REAL(KIND=dp), DIMENSION(SIZE(weights))            :: nodes

      npoints = SIZE(weights)
      IF (PRESENT(derivative_weights)) THEN
         CPASSERT(SIZE(derivative_weights) == npoints)
      END IF
      DO inode = 1, npoints
         nodes(inode) = REAL(native_grid_interp_offset_min + inode - 1, dp)
      END DO
      DO inode = 1, npoints
         denominator = 1.0_dp
         numerator = 1.0_dp
         DO jnode = 1, npoints
            IF (jnode == inode) CYCLE
            denominator = denominator*(nodes(inode) - nodes(jnode))
            numerator = numerator*(fraction - nodes(jnode))
         END DO
         weights(inode) = numerator/denominator
         IF (PRESENT(derivative_weights)) THEN
            derivative = 0.0_dp
            DO knode = 1, npoints
               IF (knode == inode) CYCLE
               numerator = 1.0_dp
               DO jnode = 1, npoints
                  IF (jnode == inode .OR. jnode == knode) CYCLE
                  numerator = numerator*(fraction - nodes(jnode))
               END DO
               derivative = derivative + numerator/denominator
            END DO
            derivative_weights(inode) = derivative
         END IF
      END DO

   END SUBROUTINE native_grid_lagrange_weights

! **************************************************************************************************
!> \brief Blend neighboring Lagrange stencils for continuously moving atom-grid points.
!> \param stencil ...
!> \param pw_grid ...
!> \param cell ...
!> \param point ...
!> \param derivative_weights ...
! **************************************************************************************************
   SUBROUTINE create_native_grid_batch_stencil(stencil, pw_grid, cell, point, derivative_weights)
      TYPE(native_grid_batch_stencil_type), INTENT(OUT)  :: stencil
      TYPE(pw_grid_type), INTENT(IN), POINTER            :: pw_grid
      TYPE(cell_type), INTENT(IN), POINTER               :: cell
      REAL(dp), INTENT(IN)                               :: point(3)
      REAL(dp), INTENT(OUT), OPTIONAL :: derivative_weights(native_grid_batch_npts, 3)

      INTEGER                                            :: axis, base, inode, relative_index
      REAL(dp) :: blend, blend_derivative, fraction, left(native_grid_interp_npts), &
         left_derivative(native_grid_interp_npts), relative(3), right(native_grid_interp_npts), &
         right_derivative(native_grid_interp_npts), t

      CPASSERT(ASSOCIATED(pw_grid))
      CPASSERT(ASSOCIATED(cell))
      CPASSERT(ALL(cell%perd == 1))
      IF (PRESENT(derivative_weights)) derivative_weights = 0.0_dp
      relative = MATMUL(pw_grid%dh_inv, point)
      DO axis = 1, 3
         relative(axis) = MODULO(relative(axis), REAL(pw_grid%npts(axis), dp))
         base = FLOOR(relative(axis) + 0.5_dp)
         fraction = relative(axis) - REAL(base, dp)
         ! Translating the first polynomial by one node reuses the same native Lagrange routine.
         IF (PRESENT(derivative_weights)) THEN
            CALL native_grid_lagrange_weights(fraction + 1.0_dp, left, left_derivative)
            CALL native_grid_lagrange_weights(fraction, right, right_derivative)
         ELSE
            CALL native_grid_lagrange_weights(fraction + 1.0_dp, left)
            CALL native_grid_lagrange_weights(fraction, right)
         END IF
         t = fraction + 0.5_dp
         blend = t**3*(10.0_dp + t*(-15.0_dp + 6.0_dp*t))
         stencil%weight(:native_grid_interp_npts, axis) = (1.0_dp - blend)*left
         stencil%weight(2:, axis) = stencil%weight(2:, axis) + blend*right
         IF (PRESENT(derivative_weights)) THEN
            blend_derivative = 30.0_dp*t**2*(1.0_dp - t)**2
            derivative_weights(:native_grid_interp_npts, axis) = &
               (1.0_dp - blend)*left_derivative - blend_derivative*left
            derivative_weights(2:, axis) = derivative_weights(2:, axis) + &
                                           blend*right_derivative + blend_derivative*right
         END IF
         DO inode = 1, native_grid_batch_npts
            relative_index = base + native_grid_interp_offset_min - 1 + inode - 1
            relative_index = MODULO(relative_index, pw_grid%npts(axis))
            stencil%relative_index(inode, axis) = relative_index
         END DO
      END DO
   END SUBROUTINE create_native_grid_batch_stencil

! **************************************************************************************************
!> \brief Interpolate replicated native-grid descriptors to a local point batch.
!> \param fields Full grid fields, indexed (x,y,z,descriptor), with no quadrature weights.
!> \param pw_grid Native grid whose ordering is retained.
!> \param cell Periodicity used by the stencil.
!> \param points Local Cartesian points, indexed (axis,point), possibly empty.
!> \param values Point descriptors, indexed (point,descriptor).
! **************************************************************************************************
   SUBROUTINE interpolate_native_grid_batch(fields, pw_grid, cell, points, values)
      REAL(dp), INTENT(IN)                               :: fields(:, :, :, :)
      TYPE(pw_grid_type), INTENT(IN), POINTER            :: pw_grid
      TYPE(cell_type), INTENT(IN), POINTER               :: cell
      REAL(dp), INTENT(IN)                               :: points(:, :)
      REAL(dp), INTENT(OUT)                              :: values(:, :)

      INTEGER                                            :: index(3), ipoint, ix, iy, iz
      REAL(dp)                                           :: coefficient
      TYPE(native_grid_batch_stencil_type)               :: stencil

      CPASSERT(ASSOCIATED(pw_grid))
      CPASSERT(SIZE(fields, 1) == pw_grid%npts(1))
      CPASSERT(SIZE(fields, 2) == pw_grid%npts(2))
      CPASSERT(SIZE(fields, 3) == pw_grid%npts(3))
      CPASSERT(SIZE(points, 1) == 3)
      CPASSERT(ALL(SHAPE(values) == [SIZE(points, 2), SIZE(fields, 4)]))
      values = 0.0_dp
      DO ipoint = 1, SIZE(points, 2)
         CALL create_native_grid_batch_stencil(stencil, pw_grid, cell, points(:, ipoint))
         DO iz = 1, native_grid_batch_npts
            INDEX(3) = 1 + stencil%relative_index(iz, 3)
            DO iy = 1, native_grid_batch_npts
               INDEX(2) = 1 + stencil%relative_index(iy, 2)
               DO ix = 1, native_grid_batch_npts
                  INDEX(1) = 1 + stencil%relative_index(ix, 1)
                  coefficient = stencil%weight(ix, 1)*stencil%weight(iy, 2)*stencil%weight(iz, 3)
                  values(ipoint, :) = values(ipoint, :) + coefficient*fields(INDEX(1), INDEX(2), INDEX(3), :)
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE interpolate_native_grid_batch

! **************************************************************************************************
!> \brief Accumulate the exact descriptor transpose of the same interpolation.
!> \param values Point covectors, indexed (point,descriptor), including any atom-grid measure.
!> \param pw_grid ...
!> \param cell ...
!> \param points ...
!> \param fields Full-grid Euclidean covectors, incremented. This routine has no MPI reduction.
!>               Reduce distributed point batches before restricting them to native grid owners.
!>               Divide by the PW volume element before treating them as unweighted potentials.
! **************************************************************************************************
   SUBROUTINE native_grid_batch_adjoint(values, pw_grid, cell, points, fields)
      REAL(dp), INTENT(IN)                               :: values(:, :)
      TYPE(pw_grid_type), INTENT(IN), POINTER            :: pw_grid
      TYPE(cell_type), INTENT(IN), POINTER               :: cell
      REAL(dp), INTENT(IN)                               :: points(:, :)
      REAL(dp), INTENT(INOUT)                            :: fields(:, :, :, :)

      INTEGER                                            :: index(3), ipoint, ix, iy, iz
      REAL(dp)                                           :: coefficient
      TYPE(native_grid_batch_stencil_type)               :: stencil

      CPASSERT(ASSOCIATED(pw_grid))
      CPASSERT(SIZE(fields, 1) == pw_grid%npts(1))
      CPASSERT(SIZE(fields, 2) == pw_grid%npts(2))
      CPASSERT(SIZE(fields, 3) == pw_grid%npts(3))
      CPASSERT(SIZE(points, 1) == 3)
      CPASSERT(ALL(SHAPE(values) == [SIZE(points, 2), SIZE(fields, 4)]))
      DO ipoint = 1, SIZE(points, 2)
         CALL create_native_grid_batch_stencil(stencil, pw_grid, cell, points(:, ipoint))
         DO iz = 1, native_grid_batch_npts
            INDEX(3) = 1 + stencil%relative_index(iz, 3)
            DO iy = 1, native_grid_batch_npts
               INDEX(2) = 1 + stencil%relative_index(iy, 2)
               DO ix = 1, native_grid_batch_npts
                  INDEX(1) = 1 + stencil%relative_index(ix, 1)
                  coefficient = stencil%weight(ix, 1)*stencil%weight(iy, 2)*stencil%weight(iz, 3)
                  fields(INDEX(1), INDEX(2), INDEX(3), :) = fields(INDEX(1), INDEX(2), INDEX(3), :) + &
                                                            coefficient*values(ipoint, :)
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE native_grid_batch_adjoint

! **************************************************************************************************
!> \brief Joint source-field, point and PW-lattice response of descriptor interpolation.
!> \param fields ...
!> \param fields_response Source descriptor response at fixed native grid indices, absent if zero.
!> \param pw_grid ...
!> \param cell ...
!> \param points ...
!> \param point_response Motion of the Cartesian query points.
!> \param lattice_response Response of the PW lattice, dh(:,axis)*npts(axis), at fixed grid size.
!> \param response Point descriptor response, including both I*delta(fields) and delta(I)*fields.
! **************************************************************************************************
   SUBROUTINE native_grid_batch_response(fields, fields_response, pw_grid, cell, points, &
                                         point_response, lattice_response, response)
      REAL(dp), INTENT(IN)                               :: fields(:, :, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: fields_response(:, :, :, :)
      TYPE(pw_grid_type), INTENT(IN), POINTER            :: pw_grid
      TYPE(cell_type), INTENT(IN), POINTER               :: cell
      REAL(dp), INTENT(IN)                               :: points(:, :), point_response(:, :), &
                                                            lattice_response(3, 3)
      REAL(dp), INTENT(OUT)                              :: response(:, :)

      INTEGER                                            :: axis, INDEX(3), ipoint, ix, iy, iz, &
                                                            nodes(3), other
      REAL(dp) :: coefficient, derivative, derivative_weights(native_grid_batch_npts, 3), &
         relative_response(3), spacing_response(3, 3)
      TYPE(native_grid_batch_stencil_type)               :: stencil

      CPASSERT(ALL(SHAPE(point_response) == SHAPE(points)))
      IF (PRESENT(fields_response)) THEN
         CPASSERT(ALL(SHAPE(fields_response) == SHAPE(fields)))
         CALL interpolate_native_grid_batch(fields_response, pw_grid, cell, points, response)
      ELSE
         CPASSERT(ALL(SHAPE(response) == [SIZE(points, 2), SIZE(fields, 4)]))
         response = 0.0_dp
      END IF
      DO axis = 1, 3
         spacing_response(:, axis) = lattice_response(:, axis)/REAL(pw_grid%npts(axis), dp)
      END DO
      DO ipoint = 1, SIZE(points, 2)
         CALL create_native_grid_batch_stencil(stencil, pw_grid, cell, points(:, ipoint), &
                                               derivative_weights)

         relative_response = MATMUL(pw_grid%dh_inv, point_response(:, ipoint) - &
                                    MATMUL(spacing_response, MATMUL(pw_grid%dh_inv, points(:, ipoint))))
         DO iz = 1, native_grid_batch_npts
            INDEX(3) = 1 + stencil%relative_index(iz, 3)
            DO iy = 1, native_grid_batch_npts
               INDEX(2) = 1 + stencil%relative_index(iy, 2)
               DO ix = 1, native_grid_batch_npts
                  INDEX(1) = 1 + stencil%relative_index(ix, 1)
                  nodes = [ix, iy, iz]
                  coefficient = 0.0_dp
                  DO axis = 1, 3
                     derivative = derivative_weights(nodes(axis), axis)*relative_response(axis)
                     DO other = 1, 3
                        IF (other /= axis) derivative = derivative*stencil%weight(nodes(other), other)
                     END DO
                     coefficient = coefficient + derivative
                  END DO
                  response(ipoint, :) = response(ipoint, :) + coefficient*fields(INDEX(1), INDEX(2), INDEX(3), :)
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE native_grid_batch_response

END MODULE qs_native_grid_interpolation
