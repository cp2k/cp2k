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
   USE mathconstants,                   ONLY: fourpi,&
                                              pi
   USE mathlib,                         ONLY: det_3x3
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   INTEGER, PARAMETER :: image_shell = 1
   REAL(dp), PARAMETER :: log_threshold = 1.e-200_dp
   TYPE, PUBLIC :: skala_periodic_partition_type
      PRIVATE
      INTEGER :: natom = 0, periodicity(3) = 0, extent(3) = 0
      REAL(dp) :: cell(3, 3) = 0.0_dp, inverse(3, 3) = 0.0_dp, cutoff_radius = 0.0_dp
      REAL(dp) :: condition_bound = 0.0_dp
      REAL(dp) :: radius_strain(3, 3) = 0.0_dp
      LOGICAL :: radius_scales = .FALSE.
      LOGICAL :: per_atom_window = .FALSE.
      REAL(dp), ALLOCATABLE :: atoms(:, :), offset(:, :, :), inverse_distance(:, :)
      REAL(dp), ALLOCATABLE :: outer_radius(:)
      LOGICAL, ALLOCATABLE :: atom_scales(:)
      REAL(dp), ALLOCATABLE :: cutoff(:, :), cutoff_gradient(:, :, :), cutoff_radius_deriv(:, :)
      INTEGER, ALLOCATABLE :: owner(:, :), atom_count(:)
   END TYPE skala_periodic_partition_type

   TYPE, PUBLIC :: skala_partition_workspace_type
      INTEGER, ALLOCATABLE :: owner(:)
      LOGICAL, ALLOCATABLE :: active(:)
      REAL(dp), ALLOCATABLE :: q(:), centers(:, :)
   END TYPE skala_partition_workspace_type

   PUBLIC :: build_periodic_atom_image_layout
   PUBLIC :: periodic_atom_image_partition_from_layout
   PUBLIC :: skala_periodic_window_radius
CONTAINS

! **************************************************************************************************
!> \brief Prepare geometry shared by the points of an atom block.
!> \param atom_coords Base-atom coordinates.
!> \param cell Simulation cell.
!> \param target_atom Reference-cell atom whose weight will be evaluated.
!> \param layout Periodized compact Becke geometry.
!> \param target_image Reference-atom index in the layout.
!> \param cutoff_radius Optional Cartesian support radius in bohr. Held fixed under strain unless
!>        radius_scales is set.
!> \param radius_scales Optional: treat cutoff_radius as a volume-derived radius that scales with
!>        V^(1/3) under strain (basis invariant). Requires cutoff_radius and uses cell%perd only.
!> \param auxiliary_index_periodic Optional: for the isolated (fractional-window) fallback, treat the
!>        auxiliary grid as index-periodic in all directions (a PW representation detail, not
!>        physical periodicity). Must not be combined with cutoff_radius.
!> \param atom_window Optional: use the cell-dependent per-atom Cartesian window
!>        (outer = k Wigner-Seitz radii, k = 2, 3, or 4). Must not be combined with cutoff_radius.
! **************************************************************************************************
   SUBROUTINE build_periodic_atom_image_layout(atom_coords, cell, target_atom, layout, target_image, &
                                               cutoff_radius, radius_scales, auxiliary_index_periodic, &
                                               atom_window)
      REAL(dp), INTENT(IN)                               :: atom_coords(:, :)
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, INTENT(IN)                                :: target_atom
      TYPE(skala_periodic_partition_type), INTENT(OUT)   :: layout
      INTEGER, INTENT(OUT)                               :: target_image
      REAL(dp), INTENT(IN), OPTIONAL                     :: cutoff_radius
      LOGICAL, INTENT(IN), OPTIONAL                      :: radius_scales, auxiliary_index_periodic, &
                                                            atom_window

      INTEGER                                            :: a, b, base(3), extent(3), i, idir, j, k, &
                                                            lower(3), m, n, ncapacity, nneighbor, &
                                                            nper, shift(3), upper(3)
      INTEGER, ALLOCATABLE                               :: order(:)
      LOGICAL                                            :: cartesian_window, scale_this, &
                                                            use_atom_window
      REAL(dp) :: cutoff, delta(3), distance, fractional(3), gradient(3), normal(3), offset(3), &
         scale_radius, spacing, vec1(3), vec2(3), ws_radius

      CPASSERT(ASSOCIATED(cell))
      layout%natom = SIZE(atom_coords, 2)
      CPASSERT(SIZE(atom_coords, 1) == 3 .AND. layout%natom > 0)
      CPASSERT(target_atom >= 1 .AND. target_atom <= layout%natom)
      IF (PRESENT(radius_scales)) THEN
         CPASSERT(PRESENT(cutoff_radius))
      END IF
      use_atom_window = .FALSE.
      IF (PRESENT(atom_window)) use_atom_window = atom_window
      IF (use_atom_window) THEN
         CPASSERT(.NOT. PRESENT(cutoff_radius))
      END IF
      layout%periodicity = cell%perd
      IF (PRESENT(auxiliary_index_periodic)) THEN
         IF (auxiliary_index_periodic) THEN
            CPASSERT(.NOT. PRESENT(cutoff_radius))
            CPASSERT(.NOT. use_atom_window)
            layout%periodicity = 1
         END IF
      END IF
      CPASSERT(ALL(layout%periodicity == 0 .OR. layout%periodicity == 1))
      layout%cell = cell%hmat
      layout%inverse = cell%h_inv
      ALLOCATE (layout%atoms(3, layout%natom))
      layout%atoms(:, :) = atom_coords
      layout%condition_bound = MAX(1.0_dp, SUM(ABS(layout%cell))*SUM(ABS(layout%inverse)))
      extent = (image_shell + 1)*layout%periodicity
      ALLOCATE (layout%atom_count(layout%natom))
      cartesian_window = PRESENT(cutoff_radius) .OR. use_atom_window
      IF (cartesian_window) THEN
         IF (PRESENT(cutoff_radius)) THEN
            CPASSERT(cutoff_radius > 0.0_dp)
            CPASSERT(cutoff_radius < SQRT(HUGE(1.0_dp)))
            layout%cutoff_radius = cutoff_radius
            IF (PRESENT(radius_scales)) layout%radius_scales = radius_scales
         END IF
         IF (use_atom_window .OR. &
             (PRESENT(radius_scales) .AND. layout%radius_scales)) THEN
            layout%radius_strain = 0.0_dp
            CALL periodic_subspace_vectors(cell, nper, vec1, vec2)
            SELECT CASE (nper)
            CASE (3)
               DO idir = 1, 3
                  layout%radius_strain(idir, idir) = 1.0_dp/3.0_dp
               END DO
            CASE (2)
               normal(1) = vec1(2)*vec2(3) - vec1(3)*vec2(2)
               normal(2) = vec1(3)*vec2(1) - vec1(1)*vec2(3)
               normal(3) = vec1(1)*vec2(2) - vec1(2)*vec2(1)
               normal = normal/MAX(NORM2(normal), 1.e-30_dp)
               DO j = 1, 3
                  DO i = 1, 3
                     layout%radius_strain(i, j) = 0.5_dp*(MERGE(1.0_dp, 0.0_dp, i == j) - &
                                                          normal(i)*normal(j))
                  END DO
               END DO
            CASE (1)
               vec1 = vec1/MAX(NORM2(vec1), 1.e-30_dp)
               DO j = 1, 3
                  DO i = 1, 3
                     layout%radius_strain(i, j) = vec1(i)*vec1(j)
                  END DO
               END DO
            END SELECT
         END IF
         IF (use_atom_window) THEN
            layout%per_atom_window = .TRUE.
            ALLOCATE (layout%outer_radius(layout%natom), layout%atom_scales(layout%natom))
            nper = COUNT(layout%periodicity == 1)
            CPASSERT(nper >= 1)
            ws_radius = skala_periodic_ws_radius(cell)
            spacing = 0.0_dp
            SELECT CASE (nper)
            CASE (3)
               spacing = (ABS(det_3x3(layout%cell))/REAL(layout%natom, dp))**(1.0_dp/3.0_dp)
            CASE (2)
               CALL periodic_subspace_vectors(cell, nper, vec1, vec2)
               normal(1) = vec1(2)*vec2(3) - vec1(3)*vec2(2)
               normal(2) = vec1(3)*vec2(1) - vec1(1)*vec2(3)
               normal(3) = vec1(1)*vec2(2) - vec1(2)*vec2(1)
               spacing = SQRT(NORM2(normal)/REAL(layout%natom, dp))
            CASE (1)
               CALL periodic_subspace_vectors(cell, nper, vec1, vec2)
               spacing = NORM2(vec1)/REAL(layout%natom, dp)
            END SELECT
            IF (ws_radius <= 0.94_dp*spacing) THEN
               scale_radius = 4.0_dp*ws_radius
            ELSE IF (ws_radius > 1.44_dp*spacing) THEN
               scale_radius = 2.0_dp*ws_radius
            ELSE
               scale_radius = 3.0_dp*ws_radius
            END IF
            DO a = 1, layout%natom
               layout%outer_radius(a) = scale_radius
               layout%atom_scales(a) = .TRUE.
            END DO
         END IF
         DO a = 1, layout%natom
            ncapacity = 0
            scale_radius = window_radius(layout, a)
            DO b = 1, layout%natom
               fractional = MATMUL(layout%inverse, atom_coords(:, a) - atom_coords(:, b))
               CALL image_bounds_from_matrices(layout%cell, layout%inverse, layout%periodicity, &
                                               fractional, scale_radius, &
                                               lower=lower, upper=upper, &
                                               condition_bound=layout%condition_bound)
               ncapacity = ncapacity + MAX(0, upper(1) - lower(1) + 1)* &
                           MAX(0, upper(2) - lower(2) + 1)*MAX(0, upper(3) - lower(3) + 1)
            END DO
            layout%atom_count(a) = ncapacity
         END DO
         extent = 0
      ELSE
         ncapacity = layout%natom*PRODUCT(2*extent + 1)
         layout%atom_count(:) = ncapacity
      END IF
      layout%extent = extent
      nneighbor = MAXVAL(layout%atom_count)
      ALLOCATE (layout%offset(3, nneighbor, layout%natom), &
                layout%inverse_distance(nneighbor, layout%natom), &
                layout%cutoff(nneighbor, layout%natom), &
                layout%cutoff_gradient(3, nneighbor, layout%natom), &
                layout%cutoff_radius_deriv(nneighbor, layout%natom), &
                layout%owner(nneighbor, layout%natom))
      ALLOCATE (order(nneighbor))
      DO a = 1, layout%natom
         n = 0
         DO b = 1, layout%natom
            delta(:) = atom_coords(:, a) - atom_coords(:, b)
            IF (cartesian_window) THEN
               scale_radius = window_radius(layout, a)
               fractional = MATMUL(layout%inverse, delta)
               CALL image_bounds_from_matrices(layout%cell, layout%inverse, layout%periodicity, &
                                               fractional, scale_radius, &
                                               lower=lower, upper=upper, &
                                               condition_bound=layout%condition_bound)
            ELSE
               base = NINT(MATMUL(layout%inverse, delta))*layout%periodicity
               lower = base - extent
               upper = base + extent
            END IF
            DO k = lower(3), upper(3)
               DO j = lower(2), upper(2)
                  DO i = lower(1), upper(1)
                     shift = [i, j, k]
                     IF (a == b .AND. ALL(shift == 0)) CYCLE
                     offset = atom_coords(:, b) - atom_coords(:, a) + MATMUL(layout%cell, REAL(shift, dp))
                     distance = NORM2(offset)
                     CPASSERT(distance > 1.e-10_dp)
                     CALL compact_window(layout, a, offset, cutoff, gradient)
                     IF (cutoff == 0.0_dp) CYCLE
                     n = n + 1
                     layout%owner(n, a) = b
                     layout%offset(:, n, a) = offset
                     layout%cutoff(n, a) = cutoff
                     layout%cutoff_gradient(:, n, a) = gradient
                     IF (layout%per_atom_window) THEN
                        scale_this = layout%atom_scales(a)
                     ELSE
                        scale_this = layout%radius_scales
                     END IF
                     IF (scale_this) THEN
                        layout%cutoff_radius_deriv(n, a) = &
                           cutoff_window_log_derivative(layout, a, distance)
                     ELSE
                        layout%cutoff_radius_deriv(n, a) = 0.0_dp
                     END IF
                     layout%inverse_distance(n, a) = 1.0_dp/distance
                  END DO
               END DO
            END DO
         END DO
         layout%atom_count(a) = n
         IF (n > 1) THEN
            order(:n) = [(m, m=1, n)]
            order(:n) = [PACK(order(:n), layout%cutoff(:n, a) == 1.0_dp), &
                         PACK(order(:n), layout%cutoff(:n, a) /= 1.0_dp)]
            layout%owner(:n, a) = layout%owner(order(:n), a)
            layout%offset(:, :n, a) = layout%offset(:, order(:n), a)
            layout%cutoff(:n, a) = layout%cutoff(order(:n), a)
            layout%cutoff_gradient(:, :n, a) = layout%cutoff_gradient(:, order(:n), a)
            layout%cutoff_radius_deriv(:n, a) = layout%cutoff_radius_deriv(order(:n), a)
            layout%inverse_distance(:n, a) = layout%inverse_distance(order(:n), a)
         END IF
         DO m = n + 1, nneighbor
            layout%owner(m, a) = 1
            layout%offset(:, m, a) = 0.0_dp
            layout%cutoff(m, a) = 0.0_dp
            layout%cutoff_gradient(:, m, a) = 0.0_dp
            layout%cutoff_radius_deriv(m, a) = 0.0_dp
            layout%inverse_distance(m, a) = 0.0_dp
         END DO
      END DO
      target_image = target_atom
   END SUBROUTINE build_periodic_atom_image_layout

! **************************************************************************************************
!> \brief Evaluate a reference-atom weight and optional base-atom and explicit image-strain responses.
!> \param grid_point Cartesian point held fixed when taking the derivatives.
!> \param layout Precomputed atom-image geometry.
!> \param target_image Reference-atom index returned by the builder.
!> \param weight Normalized reference-image weight.
!> \param dweight_datom Optional base-atom derivative at fixed grid point and cell.
!> \param dweight_dstrain Optional cell response at fixed grid point and base-atom coordinates.
!> \param workspace Optional reusable per-thread scratch space.
! **************************************************************************************************
   SUBROUTINE periodic_atom_image_partition_from_layout(grid_point, layout, target_image, &
                                                        weight, dweight_datom, dweight_dstrain, &
                                                        workspace)
      REAL(dp), INTENT(IN)                               :: grid_point(3)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: target_image
      REAL(dp), INTENT(OUT)                              :: weight
      REAL(dp), INTENT(OUT), OPTIONAL                    :: dweight_datom(:, :), &
                                                            dweight_dstrain(:, :)
      TYPE(skala_partition_workspace_type), &
         INTENT(INOUT), OPTIONAL, TARGET                 :: workspace

      INTEGER                                            :: a, base(3), capacity, extent(3), i, j, &
                                                            k, n, shift(3), TARGET, total
      LOGICAL                                            :: zero
      REAL(dp)                                           :: coefficient, fractional(3), largest, &
                                                            moment(3, 3), scale_radius
      TYPE(skala_partition_workspace_type), &
         ALLOCATABLE, TARGET                             :: local_ws
      TYPE(skala_partition_workspace_type), POINTER      :: ws
      REAL(dp)                                           :: datom(3, layout%natom)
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
      CALL seed_value(layout, target_image, grid_point - layout%atoms(:, target_image), weight, zero, .FALSE., 0.0_dp)
      IF (zero) RETURN
      largest = weight
      NULLIFY (ws)
      IF (PRESENT(workspace)) THEN
         ws => workspace
      ELSE
         ALLOCATE (local_ws)
         ws => local_ws
      END IF
      total = 0
      IF (layout%cutoff_radius > 0.0_dp .OR. layout%per_atom_window) THEN
         DO a = 1, layout%natom
            scale_radius = window_radius(layout, a)
            fractional = MATMUL(layout%inverse, grid_point - layout%atoms(:, a))
            CALL image_bounds_from_matrices(layout%cell, layout%inverse, layout%periodicity, &
                                            fractional, scale_radius, &
                                            lower=image_lower(:, a), upper=image_upper(:, a), &
                                            condition_bound=layout%condition_bound)
            total = total + MAX(0, image_upper(1, a) - image_lower(1, a) + 1)* &
                    MAX(0, image_upper(2, a) - image_lower(2, a) + 1)* &
                    MAX(0, image_upper(3, a) - image_lower(3, a) + 1)
         END DO
      ELSE
         extent = layout%extent
         DO a = 1, layout%natom
            base = NINT(MATMUL(layout%inverse, grid_point - layout%atoms(:, a)))*layout%periodicity
            image_lower(:, a) = base - extent
            image_upper(:, a) = base + extent
            total = total + PRODUCT(2*extent + 1)
         END DO
      END IF
      capacity = 0
      IF (ALLOCATED(ws%owner)) capacity = SIZE(ws%owner)
      IF (capacity < total) THEN
         IF (ALLOCATED(ws%owner)) DEALLOCATE (ws%owner, ws%active, ws%q, ws%centers)
         capacity = MAX(total, 2*capacity)
         ALLOCATE (ws%owner(capacity), ws%active(capacity), ws%q(capacity), &
                   ws%centers(3, capacity))
      END IF
      n = 0
      TARGET = 0
      DO a = 1, layout%natom
         DO k = image_lower(3, a), image_upper(3, a)
            DO j = image_lower(2, a), image_upper(2, a)
               DO i = image_lower(1, a), image_upper(1, a)
                  n = n + 1
                  shift = [i, j, k]
                  ws%owner(n) = a
                  ws%centers(:, n) = layout%atoms(:, a) + MATMUL(layout%cell, REAL(shift, dp))
                  IF (a == target_image .AND. ALL(shift == 0)) THEN
                     TARGET = n
                     ws%q(n) = weight
                     ws%active(n) = .TRUE.
                  ELSE
                     CALL seed_value(layout, a, grid_point - ws%centers(:, n), ws%q(n), zero, .FALSE., largest)
                     ws%active(n) = .NOT. zero
                     largest = MAX(largest, ws%q(n))
                  END IF
               END DO
            END DO
         END DO
      END DO
      CPASSERT(n == total)
      CPASSERT(TARGET > 0)
      IF (largest < log_threshold) THEN
         DO n = 1, total
            ws%q(n) = -HUGE(1.0_dp)
            IF (.NOT. ws%active(n)) CYCLE
            CALL seed_value(layout, ws%owner(n), grid_point - ws%centers(:, n), ws%q(n), zero, .TRUE., 0.0_dp)
         END DO
         ws%q(1:total) = EXP(ws%q(1:total) - MAXVAL(ws%q(1:total)))
      END IF
      CPASSERT(SUM(ws%q(1:total)) > 0.0_dp)
      ws%q(1:total) = ws%q(1:total)/SUM(ws%q(1:total))
      weight = ws%q(TARGET)
      IF (.NOT. PRESENT(dweight_datom)) THEN
         IF (.NOT. PRESENT(workspace)) DEALLOCATE (local_ws)
         RETURN
      END IF
      datom = 0.0_dp
      moment = 0.0_dp
      DO n = 1, total
         coefficient = -weight*ws%q(n)
         IF (n == TARGET) coefficient = coefficient + weight
         IF (coefficient == 0.0_dp) CYCLE
         CALL seed_reverse(layout, ws%owner(n), ws%centers(:, n), grid_point, coefficient, datom, moment)
      END DO
      dweight_datom = datom
      dweight_dstrain = moment
      DO a = 1, layout%natom
         DO j = 1, 3
            dweight_dstrain(:, j) = dweight_dstrain(:, j) - datom(:, a)*layout%atoms(j, a)
         END DO
      END DO
      IF (.NOT. PRESENT(workspace)) DEALLOCATE (local_ws)
   END SUBROUTINE periodic_atom_image_partition_from_layout

! **************************************************************************************************
!> \brief Select the Cartesian compact-window radius (per-atom or global cutoff).
!> \param layout Cell geometry and periodic directions.
!> \param atom Base atom selecting the per-atom window radius.
!> \return Window radius in bohr (zero if the fractional window is used).
! **************************************************************************************************
   PURE FUNCTION window_radius(layout, atom) RESULT(radius)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: atom
      REAL(dp)                                           :: radius

      IF (layout%per_atom_window) THEN
         radius = layout%outer_radius(atom)
      ELSE
         radius = layout%cutoff_radius
      END IF
   END FUNCTION window_radius

! **************************************************************************************************
!> \brief Compact quintic window in fractional or Cartesian coordinates.
!> \param layout Cell geometry and periodic directions.
!> \param atom Base atom selecting the window radius.
!> \param x Cartesian displacement from the window center.
!> \param value Window value.
!> \param gradient Cartesian displacement gradient.
! **************************************************************************************************
   PURE SUBROUTINE compact_window(layout, atom, x, value, gradient)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: atom
      REAL(dp), INTENT(IN)                               :: x(3)
      REAL(dp), INTENT(OUT)                              :: value
      REAL(dp), INTENT(OUT), OPTIONAL                    :: gradient(3)

      INTEGER                                            :: d, j
      LOGICAL                                            :: want_gradient
      REAL(dp)                                           :: dh(3), distance, f(3), h(3), radius, z

      want_gradient = PRESENT(gradient)
      radius = window_radius(layout, atom)
      IF (radius > 0.0_dp) THEN
         distance = NORM2(x)
         z = 2.0_dp*distance/radius - 1.0_dp
         IF (want_gradient) gradient = 0.0_dp
         IF (z >= 1.0_dp) THEN
            value = 0.0_dp
         ELSE IF (z <= 0.0_dp) THEN
            value = 1.0_dp
         ELSE
            value = (1.0_dp - z)**3*(1.0_dp + 3.0_dp*z + 6.0_dp*z**2)
            IF (want_gradient) gradient = -60.0_dp*z**2*(1.0_dp - z)**2*(x/distance)/radius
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
!> \brief Logarithmic radius response of the Cartesian compact window.
!> \param layout Cell geometry and periodic directions.
!> \param atom Base atom selecting the window radius.
!> \param r Cartesian distance from the window center.
!> \return d(log window)/d(log radius).
! **************************************************************************************************
   PURE FUNCTION cutoff_window_log_derivative(layout, atom, r) RESULT(value)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: atom
      REAL(dp), INTENT(IN)                               :: r
      REAL(dp)                                           :: value

      REAL(dp)                                           :: d, q, qp, radius, z

      value = 0.0_dp
      radius = window_radius(layout, atom)
      IF (radius <= 0.0_dp) RETURN
      d = 0.5_dp*radius
      z = 2.0_dp*r/radius - 1.0_dp
      IF (z <= 0.0_dp .OR. z >= 1.0_dp) RETURN
      q = (1.0_dp - z)**3*(1.0_dp + 3.0_dp*z + 6.0_dp*z**2)
      qp = -30.0_dp*z**2*(1.0_dp - z)**2
      value = -qp*r/(d*q)
   END FUNCTION cutoff_window_log_derivative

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
!> \param largest Largest complete seed so far, or zero to disable screening.
! **************************************************************************************************
   PURE SUBROUTINE seed_value(layout, atom, x, q, zero, logarithmic, largest)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: atom
      REAL(dp), INTENT(IN)                               :: x(3)
      REAL(dp), INTENT(OUT)                              :: q
      LOGICAL, INTENT(OUT)                               :: zero
      LOGICAL, INTENT(IN)                                :: logarithmic
      REAL(dp), INTENT(IN)                               :: largest

      INTEGER                                            :: k
      REAL(dp)                                           :: c, mu, ri, rj, s, smallest, threshold

      CALL compact_window(layout, atom, x, c)
      zero = c <= 0.0_dp
      q = 0.0_dp
      IF (zero) RETURN
      q = c
      smallest = c
      threshold = 0.0_dp
      IF (largest >= log_threshold) threshold = largest*EPSILON(1.0_dp)**2
      IF (logarithmic) q = LOG(c)
      ri = NORM2(x)
      DO k = 1, layout%atom_count(atom)
         rj = SQRT(SUM((x - layout%offset(:, k, atom))**2))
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
            smallest = MIN(smallest, s)
            IF (q < threshold*smallest) THEN
               q = 0.0_dp
               zero = .TRUE.
               RETURN
            END IF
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
!> \param moment Accumulated center moment including explicit inverse-cell responses.
! **************************************************************************************************
   SUBROUTINE seed_reverse(layout, atom, center, point, coefficient, datom, moment)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: atom
      REAL(dp), INTENT(IN)                               :: center(3), point(3), coefficient
      REAL(dp), INTENT(INOUT)                            :: datom(:, :), moment(3, 3)

      INTEGER                                            :: b, d, k
      LOGICAL                                            :: scales_this
      REAL(dp)                                           :: c, dc(3), ds, e(3), factor, gi(3), &
                                                            gj(3), iso, mu, neighbor(3), pair, ri, &
                                                            rj, s, u(3), v(3), x(3), y(3)

      x = point - center
      CALL compact_window(layout, atom, x, c, dc)
      IF (c <= 0.0_dp .OR. coefficient == 0.0_dp) RETURN
      gi = -coefficient*dc/c
      datom(:, atom) = datom(:, atom) + gi
      IF (layout%cutoff_radius > 0.0_dp .OR. layout%per_atom_window) THEN
         DO d = 1, 3
            moment(:, d) = moment(:, d) + gi*center(d)
         END DO
      ELSE
         DO d = 1, 3
            moment(:, d) = moment(:, d) + gi*point(d)
         END DO
      END IF
      ri = NORM2(x)
      IF (layout%per_atom_window) THEN
         scales_this = layout%atom_scales(atom)
      ELSE
         scales_this = layout%radius_scales
      END IF
      IF (scales_this) THEN
         iso = coefficient*cutoff_window_log_derivative(layout, atom, ri)
         moment = moment + iso*layout%radius_strain
      END IF
      u = x/MAX(ri, 1.e-30_dp)
      DO k = 1, layout%atom_count(atom)
         b = layout%owner(k, atom)
         y = x - layout%offset(:, k, atom)
         rj = SQRT(SUM(y**2))
         v = y/MAX(rj, 1.e-30_dp)
         mu = (ri - rj)*layout%inverse_distance(k, atom)
         CALL pair_switch(mu, s, ds)
         pair = (1.0_dp - layout%cutoff(k, atom)) + layout%cutoff(k, atom)*s
         IF (pair <= 0.0_dp) CYCLE
         gi = coefficient*(s - 1.0_dp)/pair*layout%cutoff_gradient(:, k, atom)
         datom(:, atom) = datom(:, atom) - gi
         datom(:, b) = datom(:, b) + gi
         IF (layout%cutoff_radius > 0.0_dp .OR. layout%per_atom_window) THEN
            DO d = 1, 3
               moment(:, d) = moment(:, d) + gi*layout%offset(d, k, atom)
            END DO
         END IF
         IF (scales_this) THEN
            iso = coefficient*(s - 1.0_dp)/pair*layout%cutoff(k, atom)* &
                  layout%cutoff_radius_deriv(k, atom)
            moment = moment + iso*layout%radius_strain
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

! **************************************************************************************************
!> \brief Number of periodic directions and the first two periodic cell vectors.
!> \param cell Current cell.
!> \param nper Number of periodic directions (0..3).
!> \param vec1 First periodic cell vector (zero if none).
!> \param vec2 Second periodic cell vector (zero if fewer than two).
! **************************************************************************************************
   PURE SUBROUTINE periodic_subspace_vectors(cell, nper, vec1, vec2)
      TYPE(cell_type), INTENT(IN)                        :: cell
      INTEGER, INTENT(OUT)                               :: nper
      REAL(dp), INTENT(OUT)                              :: vec1(3), vec2(3)

      INTEGER                                            :: i1, i2, idir

      nper = COUNT(cell%perd == 1)
      vec1 = 0.0_dp
      vec2 = 0.0_dp
      i1 = 0
      i2 = 0
      DO idir = 1, 3
         IF (cell%perd(idir) == 1) THEN
            IF (i1 == 0) THEN
               i1 = idir
            ELSE
               i2 = idir
            END IF
         END IF
      END DO
      IF (i1 > 0) vec1 = cell%hmat(:, i1)
      IF (i2 > 0) vec2 = cell%hmat(:, i2)
   END SUBROUTINE periodic_subspace_vectors

! **************************************************************************************************
!> \brief Basis-invariant Cartesian window radius from the periodic-subspace Wigner-Seitz measure.
!> \param cell Current cell.
!> \return Outer compact-window radius in bohr (4 Wigner-Seitz radii in 3D, 3 in 1D and 2D).
! **************************************************************************************************
   PURE FUNCTION skala_periodic_window_radius(cell) RESULT(radius)
      TYPE(cell_type), INTENT(IN)                        :: cell
      REAL(dp)                                           :: radius

      radius = skala_periodic_ws_radius(cell)
      IF (COUNT(cell%perd == 1) == 3) THEN
         radius = 4.0_dp*radius
      ELSE
         radius = 3.0_dp*radius
      END IF
   END FUNCTION skala_periodic_window_radius

! **************************************************************************************************
!> \brief Geometric Wigner-Seitz radius of the periodic subspace.
!> \param cell Current cell.
!> \return Geometric Wigner-Seitz radius in bohr (zero if not periodic).
! **************************************************************************************************
   PURE FUNCTION skala_periodic_ws_radius(cell) RESULT(radius)
      TYPE(cell_type), INTENT(IN)                        :: cell
      REAL(dp)                                           :: radius

      INTEGER                                            :: nper
      REAL(dp)                                           :: normal(3), vec1(3), vec2(3)

      radius = 0.0_dp
      CALL periodic_subspace_vectors(cell, nper, vec1, vec2)
      SELECT CASE (nper)
      CASE (3)
         radius = (3.0_dp*ABS(det_3x3(cell%hmat))/fourpi)**(1.0_dp/3.0_dp)
      CASE (2)
         normal(1) = vec1(2)*vec2(3) - vec1(3)*vec2(2)
         normal(2) = vec1(3)*vec2(1) - vec1(1)*vec2(3)
         normal(3) = vec1(1)*vec2(2) - vec1(2)*vec2(1)
         radius = SQRT(NORM2(normal)/pi)
      CASE (1)
         radius = 0.5_dp*NORM2(vec1)
      END SELECT
   END FUNCTION skala_periodic_ws_radius

END MODULE skala_periodic_partition
