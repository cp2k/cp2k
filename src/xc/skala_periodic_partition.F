!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Smooth atom-image weights normalized over translated, equivalent environments.
! **************************************************************************************************
MODULE skala_periodic_partition
   USE cell_types,                      ONLY: cell_type,&
                                              image_bounds_from_matrices
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: fourpi
   USE mathlib,                         ONLY: det_3x3
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   INTEGER, PARAMETER :: image_shell = 1
   TYPE, PUBLIC :: skala_periodic_partition_type
      PRIVATE
      INTEGER :: natom = 0, nneighbor = 0, periodicity(3) = 0
      REAL(dp) :: cell(3, 3) = 0.0_dp, inverse(3, 3) = 0.0_dp
      REAL(dp) :: window_inner = 0.0_dp, window_outer = 0.0_dp
      LOGICAL :: spherical_window = .FALSE.
      REAL(dp), ALLOCATABLE :: atoms(:, :), offset(:, :, :), inverse_distance(:, :)
      REAL(dp), ALLOCATABLE :: cutoff(:, :), cutoff_gradient(:, :, :)
      INTEGER, ALLOCATABLE :: owner(:, :), self(:), atom_count(:)
   END TYPE skala_periodic_partition_type

   !> Reusable per-thread scratch for periodic_atom_image_partition_from_layout.
   TYPE, PUBLIC :: skala_partition_workspace_type
      INTEGER, ALLOCATABLE :: owner(:)
      LOGICAL, ALLOCATABLE :: active(:)
      REAL(dp), ALLOCATABLE :: q(:), centers(:, :)
   END TYPE skala_partition_workspace_type

   PUBLIC :: build_periodic_atom_image_layout
   PUBLIC :: periodic_atom_image_partition_from_layout
CONTAINS

! **************************************************************************************************
!> \brief Prepare geometry shared by the points of an atom block.
!> \param atom_coords Base-atom coordinates.
!> \param cell Simulation cell.
!> \param target_atom Optional reference-cell atom; only used to return target_image.
!> \param image_periodicity Optional periodic directions, including auxiliary-grid periodicity.
!> \param layout Periodized compact Becke geometry.
!> \param target_image Optional reference-atom index in the layout.
! **************************************************************************************************
   SUBROUTINE build_periodic_atom_image_layout(atom_coords, cell, target_atom, image_periodicity, &
                                               layout, target_image)
      REAL(dp), INTENT(IN)                               :: atom_coords(:, :)
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, INTENT(IN), OPTIONAL                      :: target_atom, image_periodicity(3)
      TYPE(skala_periodic_partition_type), INTENT(OUT)   :: layout
      INTEGER, INTENT(OUT), OPTIONAL                     :: target_image

      INTEGER                                            :: a, b, base(3), count, extent(3), i, j, &
                                                            k, lower(3), m, n, shift(3), upper(3)
      INTEGER, ALLOCATABLE                               :: pair_lower(:, :, :), pair_upper(:, :, :)
      REAL(dp)                                           :: delta(3), distance, fractional(3), &
                                                            r_plane

      CPASSERT(ASSOCIATED(cell))
      layout%natom = SIZE(atom_coords, 2)
      CPASSERT(SIZE(atom_coords, 1) == 3 .AND. layout%natom > 0)
      IF (PRESENT(target_atom)) THEN
         CPASSERT(target_atom >= 1 .AND. target_atom <= layout%natom)
      END IF
      layout%periodicity = cell%perd
      IF (PRESENT(image_periodicity)) layout%periodicity = image_periodicity
      CPASSERT(ALL(layout%periodicity == 0 .OR. layout%periodicity == 1))
      layout%cell = cell%hmat
      layout%inverse = cell%h_inv
      ALLOCATE (layout%atoms(3, layout%natom))
      layout%atoms(:, :) = atom_coords

      ! The fractional parallelepiped and fixed fractional-index box are not invariant under a
      ! change of primitive basis. For fully periodic cells use a Cartesian, basis-invariant
      ! spherical compact support and enumerate images through atom_grid_image_bounds. Slabs and
      ! isolated cells keep the previous fractional path (the auxiliary grid can still be treated
      ! as index-periodic there, but the physical cell is not fully periodic).
      layout%spherical_window = ALL(layout%periodicity == 1) .AND. ALL(cell%perd == 1)
      IF (layout%spherical_window) THEN
         ! Volume-based Wigner-Seitz radius scaled by 1.5, which closely matches the old
         ! fractional-window extent for common cells while remaining smooth under strain.
         r_plane = 1.5_dp*(3.0_dp*ABS(det_3x3(layout%cell))/fourpi)**(1.0_dp/3.0_dp)
         layout%window_inner = REAL(image_shell, dp)*r_plane
         layout%window_outer = REAL(image_shell + 1, dp)*r_plane
      ELSE
         extent = (image_shell + 1)*layout%periodicity
      END IF

      ! Always use a complete image set for every base atom: the spherical support decides which
      ! images actually contribute, independently of the chosen primitive basis.
      ALLOCATE (layout%atom_count(layout%natom))
      IF (layout%spherical_window) THEN
         ALLOCATE (pair_lower(3, layout%natom, layout%natom), &
                   pair_upper(3, layout%natom, layout%natom))
         DO a = 1, layout%natom
            count = 0
            DO b = 1, layout%natom
               fractional = MATMUL(layout%inverse, atom_coords(:, a) - atom_coords(:, b))
               CALL image_bounds_from_matrices(layout%cell, layout%inverse, layout%periodicity, &
                                               fractional, layout%window_outer, &
                                               lower=lower, upper=upper)
               pair_lower(:, b, a) = lower
               pair_upper(:, b, a) = upper
               count = count + MAX(0, upper(1) - lower(1) + 1)* &
                       MAX(0, upper(2) - lower(2) + 1)*MAX(0, upper(3) - lower(3) + 1)
            END DO
            layout%atom_count(a) = count
         END DO
         layout%nneighbor = MAXVAL(layout%atom_count)
      ELSE
         layout%nneighbor = layout%natom*PRODUCT(2*extent + 1)
         layout%atom_count(:) = layout%nneighbor
      END IF
      ALLOCATE (layout%offset(3, layout%nneighbor, layout%natom), &
                layout%inverse_distance(layout%nneighbor, layout%natom), &
                layout%cutoff(layout%nneighbor, layout%natom), &
                layout%cutoff_gradient(3, layout%nneighbor, layout%natom), &
                layout%owner(layout%nneighbor, layout%natom), layout%self(layout%natom))
      DO a = 1, layout%natom
         n = 0
         DO b = 1, layout%natom
            delta(:) = atom_coords(:, a) - atom_coords(:, b)
            IF (layout%spherical_window) THEN
               lower = pair_lower(:, b, a)
               upper = pair_upper(:, b, a)
            ELSE
               base = NINT(MATMUL(layout%inverse, delta))*layout%periodicity
               lower = base - extent
               upper = base + extent
            END IF
            DO k = lower(3), upper(3)
               DO j = lower(2), upper(2)
                  DO i = lower(1), upper(1)
                     n = n + 1
                     shift = [i, j, k]
                     layout%owner(n, a) = b
                     layout%offset(:, n, a) = atom_coords(:, b) - atom_coords(:, a) + &
                                              MATMUL(layout%cell, REAL(shift, dp))
                     CALL compact_window(layout, layout%offset(:, n, a), &
                                         layout%cutoff(n, a), layout%cutoff_gradient(:, n, a))
                     IF (a == b .AND. ALL(shift == 0)) THEN
                        layout%self(a) = n
                        layout%inverse_distance(n, a) = 0.0_dp
                     ELSE
                        distance = NORM2(layout%offset(:, n, a))
                        CPASSERT(distance > 1.e-10_dp)
                        layout%inverse_distance(n, a) = 1.0_dp/distance
                     END IF
                  END DO
               END DO
            END DO
         END DO
         CPASSERT(n == layout%atom_count(a))
         DO m = n + 1, layout%nneighbor
            layout%owner(m, a) = 1
            layout%offset(:, m, a) = 0.0_dp
            layout%cutoff(m, a) = 0.0_dp
            layout%cutoff_gradient(:, m, a) = 0.0_dp
            layout%inverse_distance(m, a) = 0.0_dp
         END DO
      END DO
      IF (ALLOCATED(pair_lower)) DEALLOCATE (pair_lower, pair_upper)
      IF (PRESENT(target_image)) THEN
         CPASSERT(PRESENT(target_atom))
         target_image = target_atom
      END IF
   END SUBROUTINE build_periodic_atom_image_layout

! **************************************************************************************************
!> \brief Evaluate a reference-atom weight and optional base-atom and explicit image-strain responses.
!> \param grid_point Cartesian point held fixed when taking the derivatives.
!> \param layout Precomputed atom-image geometry.
!> \param target_image Reference-atom index returned by the builder.
!> \param weight Normalized reference-image weight.
!> \param workspace Reusable per-thread scratch space.
!> \param dweight_datom Optional base-atom derivative at fixed grid point and cell.
!> \param dweight_dstrain Optional cell response at fixed grid point and base-atom coordinates.
! **************************************************************************************************
   SUBROUTINE periodic_atom_image_partition_from_layout(grid_point, layout, target_image, &
                                                        weight, workspace, dweight_datom, dweight_dstrain)
      REAL(dp), INTENT(IN)                               :: grid_point(3)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: target_image
      REAL(dp), INTENT(OUT)                              :: weight
      TYPE(skala_partition_workspace_type), &
         INTENT(INOUT)                                   :: workspace
      REAL(dp), INTENT(OUT), OPTIONAL                    :: dweight_datom(:, :), &
                                                            dweight_dstrain(:, :)

      INTEGER                                            :: a, i, j, k, n, shift(3), TARGET, total
      LOGICAL                                            :: zero
      REAL(dp)                                           :: coefficient, fractional(3)
      INTEGER                                            :: image_upper(3, layout%natom), &
                                                            image_lower(3, layout%natom)

      CPASSERT(target_image >= 1 .AND. target_image <= layout%natom)
      CPASSERT(PRESENT(dweight_datom) .EQV. PRESENT(dweight_dstrain))
      IF (PRESENT(dweight_datom)) THEN
         CPASSERT(SIZE(dweight_datom, 1) == 3)
         CPASSERT(SIZE(dweight_datom, 2) == layout%natom)
         CPASSERT(ALL(SHAPE(dweight_dstrain) == [3, 3]))
         dweight_datom = 0.0_dp
         dweight_dstrain = 0.0_dp
      END IF
      weight = 0.0_dp
      CALL seed_value(layout, target_image, grid_point - layout%atoms(:, target_image), weight, zero, .FALSE.)
      IF (zero) RETURN

      ! Bound the contributing images once per base atom. The same bounds size the local arrays
      ! and drive the evaluation below.
      total = 0
      IF (layout%spherical_window) THEN
         DO a = 1, layout%natom
            fractional = MATMUL(layout%inverse, grid_point - layout%atoms(:, a))
            CALL image_bounds_from_matrices(layout%cell, layout%inverse, layout%periodicity, &
                                            fractional, layout%window_outer, &
                                            lower=image_lower(:, a), upper=image_upper(:, a))
            total = total + MAX(0, image_upper(1, a) - image_lower(1, a) + 1)* &
                    MAX(0, image_upper(2, a) - image_lower(2, a) + 1)* &
                    MAX(0, image_upper(3, a) - image_lower(3, a) + 1)
         END DO
      ELSE
         BLOCK
            INTEGER :: base(3), extent(3)

            extent = (image_shell + 1)*layout%periodicity
            DO a = 1, layout%natom
               base = NINT(MATMUL(layout%inverse, grid_point - layout%atoms(:, a)))*layout%periodicity
               image_lower(:, a) = base - extent
               image_upper(:, a) = base + extent
               total = total + PRODUCT(2*extent + 1)
            END DO
         END BLOCK
      END IF

      BLOCK
         INTEGER                                            :: capacity

         capacity = 0
         IF (ALLOCATED(workspace%owner)) capacity = SIZE(workspace%owner)
         IF (capacity < total) THEN
            IF (ALLOCATED(workspace%owner)) then
              DEALLOCATE (workspace%owner, workspace%active, workspace%q, workspace%centers)
            end if
            capacity = MAX(total, 2*capacity)
            ALLOCATE (workspace%owner(capacity), workspace%active(capacity), &
                      workspace%q(capacity), workspace%centers(3, capacity))
         END IF

         ASSOCIATE (owner => workspace%owner(1:total), active => workspace%active(1:total), &
                    centers => workspace%centers(:, 1:total), q => workspace%q(1:total))
            n = 0
            TARGET = 0
            DO a = 1, layout%natom
               DO k = image_lower(3, a), image_upper(3, a)
                  DO j = image_lower(2, a), image_upper(2, a)
                     DO i = image_lower(1, a), image_upper(1, a)
                        n = n + 1
                        shift = [i, j, k]
                        owner(n) = a
                        centers(:, n) = layout%atoms(:, a) + MATMUL(layout%cell, REAL(shift, dp))
                        CALL seed_value(layout, a, grid_point - centers(:, n), q(n), zero, .FALSE.)
                        active(n) = .NOT. zero
                        IF (a == target_image .AND. ALL(shift == 0)) TARGET = n
                     END DO
                  END DO
               END DO
            END DO
            CPASSERT(n == total)
            CPASSERT(TARGET > 0)
            IF (MAXVAL(q) < 1.e-200_dp) THEN
               DO n = 1, total
                  q(n) = -HUGE(1.0_dp)
                  IF (.NOT. active(n)) CYCLE
                  CALL seed_value(layout, owner(n), grid_point - centers(:, n), q(n), zero, .TRUE.)
               END DO
               q = EXP(q - MAXVAL(q))
            END IF
            CPASSERT(SUM(q) > 0.0_dp)
            q = q/SUM(q)
            weight = q(TARGET)
            IF (PRESENT(dweight_datom)) THEN
               BLOCK
                  REAL(dp)                                           :: datom(3, layout%natom), moment(3, 3)

                  datom = 0.0_dp
                  moment = 0.0_dp
                  DO n = 1, total
                     coefficient = -weight*q(n)
                     IF (n == TARGET) coefficient = coefficient + weight
                     IF (coefficient == 0.0_dp) CYCLE
                     CALL seed_reverse(layout, owner(n), centers(:, n), grid_point, coefficient, datom, moment)
                  END DO
                  DO a = 1, layout%natom
                     DO j = 1, 3
                        moment(:, j) = moment(:, j) - datom(:, a)*layout%atoms(j, a)
                     END DO
                  END DO
                  dweight_datom = datom
                  dweight_dstrain = moment
               END BLOCK
            END IF
         END ASSOCIATE
      END BLOCK
   END SUBROUTINE periodic_atom_image_partition_from_layout

! **************************************************************************************************
!> \brief Compact quintic window in fractional or Cartesian spherical coordinates.
!> \param layout Cell geometry and periodic directions.
!> \param x Cartesian displacement from the window center.
!> \param value Window value.
!> \param gradient Cartesian displacement gradient.
! **************************************************************************************************
   PURE SUBROUTINE compact_window(layout, x, value, gradient)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      REAL(dp), INTENT(IN)                               :: x(3)
      REAL(dp), INTENT(OUT)                              :: value
      REAL(dp), INTENT(OUT), OPTIONAL                    :: gradient(3)

      INTEGER                                            :: d, j
      LOGICAL                                            :: want_gradient
      REAL(dp)                                           :: dh(3), f(3), h(3), r, z

      want_gradient = PRESENT(gradient)
      IF (layout%spherical_window) THEN
         r = NORM2(x)
         IF (r <= layout%window_inner) THEN
            value = 1.0_dp
            IF (want_gradient) gradient = 0.0_dp
         ELSE IF (r >= layout%window_outer) THEN
            value = 0.0_dp
            IF (want_gradient) gradient = 0.0_dp
         ELSE
            z = (r - layout%window_inner)/(layout%window_outer - layout%window_inner)
            value = (1.0_dp - z)**3*(1.0_dp + 3.0_dp*z + 6.0_dp*z**2)
            IF (want_gradient) THEN
               gradient = -30.0_dp*z**2*(1.0_dp - z)**2* &
                          x/(r*(layout%window_outer - layout%window_inner))
            END IF
         END IF
         RETURN
      END IF
      f = MATMUL(layout%inverse, x)
      h = 1.0_dp
      IF (want_gradient) dh = 0.0_dp
      DO d = 1, 3
         IF (layout%periodicity(d) == 0) CYCLE
         z = ABS(f(d)) - REAL(image_shell, dp)
         IF (z >= 1.0_dp) THEN
            value = 0.0_dp
            IF (want_gradient) gradient = 0.0_dp
            RETURN
         END IF
         IF (z <= 0.0_dp) CYCLE
         h(d) = (1.0_dp - z)**3*(1.0_dp + 3.0_dp*z + 6.0_dp*z**2)
         IF (want_gradient) dh(d) = -30.0_dp*z**2*(1.0_dp - z)**2*SIGN(1.0_dp, f(d))
      END DO
      value = PRODUCT(h)
      IF (want_gradient) THEN
         DO d = 1, 3
            DO j = 1, 3
               IF (j /= d) dh(d) = dh(d)*h(j)
            END DO
         END DO
         gradient = MATMUL(TRANSPOSE(layout%inverse), dh)
      END IF
   END SUBROUTINE compact_window

! **************************************************************************************************
!> \brief Isotropic logarithmic strain response of the spherical window radius.
!> \param layout Cell geometry and window radii.
!> \param r Cartesian distance from the window center.
!> \return Isotropic d(log window)/d(strain) from the volume scaling of the window radii.
! **************************************************************************************************
   PURE FUNCTION window_radius_log_derivative(layout, r) RESULT(value)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      REAL(dp), INTENT(IN)                               :: r
      REAL(dp)                                           :: value

      REAL(dp)                                           :: d, q, qp, z

      value = 0.0_dp
      IF (.NOT. layout%spherical_window) RETURN
      IF (r <= layout%window_inner .OR. r >= layout%window_outer) RETURN
      d = layout%window_outer - layout%window_inner
      z = (r - layout%window_inner)/d
      q = (1.0_dp - z)**3*(1.0_dp + 3.0_dp*z + 6.0_dp*z**2)
      qp = -30.0_dp*z**2*(1.0_dp - z)**2
      value = -qp*r/(3.0_dp*d*q)
   END FUNCTION window_radius_log_derivative

! **************************************************************************************************
!> \brief Threefold Becke polynomial and its derivative.
!> \param mu Normalized difference of distances to the two centers.
!> \param value Pair weight.
!> \param derivative Derivative with respect to mu.
! **************************************************************************************************
   PURE SUBROUTINE pair_switch(mu, value, derivative)
      REAL(dp), INTENT(IN)                               :: mu
      REAL(dp), INTENT(OUT)                              :: value
      REAL(dp), INTENT(OUT), OPTIONAL                    :: derivative

      INTEGER                                            :: i
      LOGICAL                                            :: want_derivative

      want_derivative = PRESENT(derivative)
      value = 0.5_dp*(1.0_dp - MAX(-1.0_dp, MIN(1.0_dp, mu)))
      IF (want_derivative) THEN
         derivative = -0.5_dp
         DO i = 1, 3
            derivative = derivative*6.0_dp*value*(1.0_dp - value)
            value = value**2*(3.0_dp - 2.0_dp*value)
         END DO
      ELSE
         DO i = 1, 3
            value = value**2*(3.0_dp - 2.0_dp*value)
         END DO
      END IF
   END SUBROUTINE pair_switch

! **************************************************************************************************
!> \brief Evaluate one compact atom-image seed using its translated neighbor environment.
!> \param layout Cached neighbor geometry.
!> \param atom Base atom identifying the image family.
!> \param x Evaluation point relative to the image center.
!> \param q Seed value or logarithm.
!> \param zero Whether the seed is identically zero at this point.
!> \param logarithmic Return the logarithm to avoid product underflow.
! **************************************************************************************************
   PURE SUBROUTINE seed_value(layout, atom, x, q, zero, logarithmic)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: atom
      REAL(dp), INTENT(IN)                               :: x(3)
      REAL(dp), INTENT(OUT)                              :: q
      LOGICAL, INTENT(OUT)                               :: zero
      LOGICAL, INTENT(IN)                                :: logarithmic

      INTEGER                                            :: k
      REAL(dp)                                           :: c, mu, ri, rj, s

      CALL compact_window(layout, x, c)
      zero = c <= 0.0_dp
      q = 0.0_dp
      IF (zero) RETURN
      q = c
      IF (logarithmic) q = LOG(c)
      ri = NORM2(x)
      DO k = 1, layout%atom_count(atom)
         IF (k == layout%self(atom) .OR. layout%cutoff(k, atom) == 0.0_dp) CYCLE
         rj = NORM2(x - layout%offset(:, k, atom))
         mu = (ri - rj)*layout%inverse_distance(k, atom)
         CALL pair_switch(mu, s)
         s = (1.0_dp - layout%cutoff(k, atom)) + layout%cutoff(k, atom)*s
         IF (s <= 0.0_dp) THEN
            q = 0.0_dp
            zero = .TRUE.
            RETURN
         END IF
         IF (logarithmic) THEN
            q = q + LOG(s)
         ELSE
            q = q*s
         END IF
      END DO
   END SUBROUTINE seed_value

! **************************************************************************************************
!> \brief Reverse one log seed into base-atom derivatives and the affine strain moment.
!> \param layout Cached neighbor geometry.
!> \param atom Base atom identifying the image family.
!> \param center Cartesian image center.
!> \param point Cartesian evaluation point.
!> \param coefficient Adjoint of the log seed after normalization.
!> \param datom Accumulated base-atom derivatives.
!> \param moment Accumulated strain moment including explicit cell and window-radius responses.
! **************************************************************************************************
   SUBROUTINE seed_reverse(layout, atom, center, point, coefficient, datom, moment)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: atom
      REAL(dp), INTENT(IN)                               :: center(3), point(3), coefficient
      REAL(dp), INTENT(INOUT)                            :: datom(:, :), moment(3, 3)

      INTEGER                                            :: b, d, k
      REAL(dp)                                           :: c, dc(3), ds, e(3), factor, gi(3), &
                                                            gj(3), iso, mu, neighbor(3), pair, &
                                                            r_cut, ri, rj, s, u(3), v(3), x(3), &
                                                            y(3)

      x = point - center
      CALL compact_window(layout, x, c, dc)
      IF (c <= 0.0_dp .OR. coefficient == 0.0_dp) RETURN
      gi = -coefficient*dc/c
      datom(:, atom) = datom(:, atom) + gi
      ! Include the explicit cell response of the compact window. The fractional window depends
      ! explicitly on the inverse cell; the spherical window depends on the cell only through the
      ! image center.
      DO d = 1, 3
         IF (layout%spherical_window) THEN
            moment(:, d) = moment(:, d) + gi*center(d)
         ELSE
            moment(:, d) = moment(:, d) + gi*point(d)
         END IF
      END DO
      ri = NORM2(x)
      IF (layout%spherical_window) THEN
         iso = coefficient*window_radius_log_derivative(layout, ri)
         DO d = 1, 3
            moment(d, d) = moment(d, d) + iso
         END DO
      END IF
      u = x/MAX(ri, 1.e-30_dp)
      DO k = 1, layout%atom_count(atom)
         IF (k == layout%self(atom) .OR. layout%cutoff(k, atom) == 0.0_dp) CYCLE
         b = layout%owner(k, atom)
         y = x - layout%offset(:, k, atom)
         rj = NORM2(y)
         v = y/MAX(rj, 1.e-30_dp)
         mu = (ri - rj)*layout%inverse_distance(k, atom)
         CALL pair_switch(mu, s, ds)
         pair = (1.0_dp - layout%cutoff(k, atom)) + layout%cutoff(k, atom)*s
         IF (pair <= 0.0_dp) CYCLE
         ! The fractional taper's affine cell response cancels its center moment. The spherical
         ! taper instead responds through the image offset itself.
         gi = coefficient*(s - 1.0_dp)/pair*layout%cutoff_gradient(:, k, atom)
         datom(:, atom) = datom(:, atom) - gi
         datom(:, b) = datom(:, b) + gi
         IF (layout%spherical_window) THEN
            DO d = 1, 3
               moment(:, d) = moment(:, d) + gi*layout%offset(d, k, atom)
            END DO
            r_cut = NORM2(layout%offset(:, k, atom))
            iso = coefficient*(s - 1.0_dp)/pair*layout%cutoff(k, atom)* &
                  window_radius_log_derivative(layout, r_cut)
            DO d = 1, 3
               moment(d, d) = moment(d, d) + iso
            END DO
         END IF
         factor = coefficient*layout%cutoff(k, atom)*ds/pair*layout%inverse_distance(k, atom)
         e = -layout%offset(:, k, atom)*layout%inverse_distance(k, atom)
         gi = factor*(-u - mu*e)
         gj = factor*(v + mu*e)
         datom(:, atom) = datom(:, atom) + gi
         datom(:, b) = datom(:, b) + gj
         neighbor = center + layout%offset(:, k, atom)
         DO d = 1, 3
            moment(:, d) = moment(:, d) + gi*center(d) + gj*neighbor(d)
         END DO
      END DO
   END SUBROUTINE seed_reverse

END MODULE skala_periodic_partition
