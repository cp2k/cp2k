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
#include "../../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   INTEGER, PARAMETER :: image_shell = 1
   ! Screened evaluation: neighbors per vectorized block, neighbors used to bound a seed, and nearest
   ! images used to discard candidates.
   INTEGER, PARAMETER :: block_size = 64, nbound = 144, nscreen = 16
   ! Edge length of the boxes that hold the candidate lists, relative to the mean radius of the
   ! sphere that holds the nearest nscreen neighbors of an atom.
   REAL(dp), PARAMETER :: box_edge = 0.25_dp
   ! Seeds below this fraction of the largest one are dropped. The derivatives of a seed q scale as
   ! q**(7/8) for small q, so that they are far below the rounding errors, too.
   REAL(dp), PARAMETER :: screening = 1.e-24_dp
   ! The candidate lists are complete for points whose largest seed exceeds this limit. The other
   ! points, far from all atoms, use the general evaluation.
   REAL(dp), PARAMETER :: smallest_seed = 1.e-12_dp
   REAL(dp), PARAMETER :: log_threshold = 1.e-200_dp
   TYPE, PUBLIC :: skala_periodic_partition_type
      PRIVATE
      INTEGER :: natom = 0, periodicity(3) = 0, extent(3) = 0
      REAL(dp) :: cell(3, 3) = 0.0_dp, inverse(3, 3) = 0.0_dp, cutoff_radius = 0.0_dp
      REAL(dp) :: condition_bound = 0.0_dp
      REAL(dp) :: radius_strain(3, 3) = 0.0_dp
      LOGICAL :: radius_scales = .FALSE.
      REAL(dp), ALLOCATABLE :: atoms(:, :), offset(:, :, :), inverse_distance(:, :)
      REAL(dp), ALLOCATABLE :: cutoff(:, :), cutoff_gradient(:, :, :), cutoff_radius_deriv(:, :)
      INTEGER, ALLOCATABLE :: owner(:, :), atom_count(:)
      ! Screened evaluation for three-dimensional periodicity with a Cartesian window: atom images
      ! (atom and cell shift) that can matter in each of the boxes that fill the cell
      LOGICAL :: screened = .FALSE.
      INTEGER :: nbox(3) = 0
      INTEGER, ALLOCATABLE :: box_start(:), box_image(:, :)
   END TYPE skala_periodic_partition_type

   TYPE box_list_type
      INTEGER :: n = 0
      INTEGER, ALLOCATABLE :: box(:, :)
   END TYPE box_list_type

   TYPE, PUBLIC :: skala_partition_workspace_type
      INTEGER, ALLOCATABLE :: owner(:)
      LOGICAL, ALLOCATABLE :: active(:)
      REAL(dp), ALLOCATABLE :: q(:), centers(:, :)
      REAL(dp), ALLOCATABLE :: distance(:), pull(:, :)
   END TYPE skala_partition_workspace_type

   PUBLIC :: build_periodic_atom_image_layout
   PUBLIC :: periodic_atom_image_partition_from_layout
   PUBLIC :: skala_periodic_window_radius
CONTAINS

! **************************************************************************************************
!> \brief Prepare geometry shared by the points of an atom block.
!> \param atom_coords Base-atom coordinates.
!> \param cell Simulation cell.
!> \param target_atom Optional reference-cell atom whose weight will be evaluated.
!> \param layout Periodized compact Becke geometry.
!> \param target_image Optional reference-atom index. Layout indices follow the order of atom_coords.
!> \param cutoff_radius Optional Cartesian support radius in bohr. Held fixed under strain unless
!>        radius_scales is set.
!> \param radius_scales Optional: treat cutoff_radius as a volume-derived radius that scales with
!>        V^(1/3) under strain (basis invariant). Requires cutoff_radius and uses cell%perd only.
!> \param auxiliary_index_periodic Optional: for the isolated (fractional-window) fallback, treat the
!>        auxiliary grid as index-periodic in all directions (a PW representation detail, not
!>        physical periodicity). Must not be combined with cutoff_radius.
! **************************************************************************************************
   SUBROUTINE build_periodic_atom_image_layout(atom_coords, cell, target_atom, layout, target_image, &
                                               cutoff_radius, radius_scales, auxiliary_index_periodic)
      REAL(dp), INTENT(IN)                               :: atom_coords(:, :)
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, INTENT(IN), OPTIONAL                      :: target_atom
      TYPE(skala_periodic_partition_type), INTENT(OUT)   :: layout
      INTEGER, INTENT(OUT), OPTIONAL                     :: target_image
      REAL(dp), INTENT(IN), OPTIONAL                     :: cutoff_radius
      LOGICAL, INTENT(IN), OPTIONAL                      :: radius_scales, auxiliary_index_periodic

      INTEGER                                            :: a, b, base(3), extent(3), i, idir, j, k, &
                                                            lower(3), m, n, ncapacity, nneighbor, &
                                                            nper, shift(3), upper(3)
      INTEGER, ALLOCATABLE                               :: order(:)
      REAL(dp)                                           :: cutoff, delta(3), distance, &
                                                            fractional(3), gradient(3), normal(3), &
                                                            offset(3), vec1(3), vec2(3)

      CPASSERT(ASSOCIATED(cell))
      layout%natom = SIZE(atom_coords, 2)
      CPASSERT(SIZE(atom_coords, 1) == 3 .AND. layout%natom > 0)
      CPASSERT(PRESENT(target_atom) .EQV. PRESENT(target_image))
      IF (PRESENT(target_atom)) THEN
         CPASSERT(target_atom >= 1 .AND. target_atom <= layout%natom)
         target_image = target_atom
      END IF
      IF (PRESENT(radius_scales)) THEN
         CPASSERT(PRESENT(cutoff_radius))
      END IF
      layout%periodicity = cell%perd
      IF (PRESENT(auxiliary_index_periodic)) THEN
         IF (auxiliary_index_periodic) THEN
            CPASSERT(.NOT. PRESENT(cutoff_radius))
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
      IF (PRESENT(cutoff_radius)) THEN
         CPASSERT(cutoff_radius > 0.0_dp)
         CPASSERT(cutoff_radius < SQRT(HUGE(1.0_dp)))
         layout%cutoff_radius = cutoff_radius
         IF (PRESENT(radius_scales)) layout%radius_scales = radius_scales
         IF (layout%radius_scales) THEN
            ! d(log radius)/d(strain): isotropic in the periodic subspace.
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
         DO a = 1, layout%natom
            ncapacity = 0
            DO b = 1, layout%natom
               fractional = MATMUL(layout%inverse, atom_coords(:, a) - atom_coords(:, b))
               CALL image_bounds_from_matrices(layout%cell, layout%inverse, layout%periodicity, &
                                               fractional, cutoff_radius, &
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
      ALLOCATE (layout%offset(nneighbor, 3, layout%natom), &
                layout%inverse_distance(nneighbor, layout%natom), &
                layout%cutoff(nneighbor, layout%natom), &
                layout%cutoff_gradient(nneighbor, 3, layout%natom), &
                layout%cutoff_radius_deriv(nneighbor, layout%natom), &
                layout%owner(nneighbor, layout%natom))
      layout%screened = layout%cutoff_radius > 0.0_dp .AND. ALL(layout%periodicity == 1)
!$OMP PARALLEL DEFAULT(NONE) &
!$OMP PRIVATE(A, b, base, cutoff, delta, distance, fractional, gradient, i, j, k, lower, m, n, offset, &
!$OMP         order, shift, upper) &
!$OMP SHARED(atom_coords, extent, layout, nneighbor)
      ALLOCATE (order(nneighbor))
!$OMP DO SCHEDULE(DYNAMIC)
      DO a = 1, layout%natom
         n = 0
         DO b = 1, layout%natom
            delta(:) = atom_coords(:, a) - atom_coords(:, b)
            IF (layout%cutoff_radius > 0.0_dp) THEN
               fractional = MATMUL(layout%inverse, delta)
               CALL image_bounds_from_matrices(layout%cell, layout%inverse, layout%periodicity, &
                                               fractional, layout%cutoff_radius, &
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
                     CALL compact_window(layout, offset, cutoff, gradient)
                     ! Outside the compact support the pair factor is one with zero derivative.
                     IF (cutoff == 0.0_dp) CYCLE
                     n = n + 1
                     layout%owner(n, a) = b
                     layout%offset(n, :, a) = offset
                     layout%cutoff(n, a) = cutoff
                     layout%cutoff_gradient(n, :, a) = gradient
                     IF (layout%radius_scales) THEN
                        layout%cutoff_radius_deriv(n, a) = &
                           cutoff_window_log_derivative(layout, distance)
                     ELSE
                        layout%cutoff_radius_deriv(n, a) = 0.0_dp
                     END IF
                     layout%inverse_distance(n, a) = 1.0_dp/distance
                  END DO
               END DO
            END DO
         END DO
         layout%atom_count(a) = n
         ! Near neighbors or full-strength switches usually suppress distant images first.
         IF (n > 1) THEN
            IF (layout%screened) THEN
               CALL sort_by_distance(layout%inverse_distance(:n, a), layout%cutoff_radius, order(:n))
            ELSE
               order(:n) = [(m, m=1, n)]
               order(:n) = [PACK(order(:n), layout%cutoff(:n, a) == 1.0_dp), &
                            PACK(order(:n), layout%cutoff(:n, a) /= 1.0_dp)]
            END IF
            layout%owner(:n, a) = layout%owner(order(:n), a)
            layout%offset(:n, :, a) = layout%offset(order(:n), :, a)
            layout%cutoff(:n, a) = layout%cutoff(order(:n), a)
            layout%cutoff_gradient(:n, :, a) = layout%cutoff_gradient(order(:n), :, a)
            layout%cutoff_radius_deriv(:n, a) = layout%cutoff_radius_deriv(order(:n), a)
            layout%inverse_distance(:n, a) = layout%inverse_distance(order(:n), a)
         END IF
         DO m = n + 1, nneighbor
            layout%owner(m, a) = 1
            layout%offset(m, :, a) = 0.0_dp
            layout%cutoff(m, a) = 0.0_dp
            layout%cutoff_gradient(m, :, a) = 0.0_dp
            layout%cutoff_radius_deriv(m, a) = 0.0_dp
            layout%inverse_distance(m, a) = 0.0_dp
         END DO
      END DO
!$OMP END DO
      DEALLOCATE (order)
!$OMP END PARALLEL
      IF (layout%screened) CALL build_box_lists(layout)
   END SUBROUTINE build_periodic_atom_image_layout

! **************************************************************************************************
!> \brief List, for small boxes that fill the cell, the atom images that can have a weight above the
!>        screening threshold anywhere in the box.
!> \param layout Periodized compact Becke geometry with sorted neighbors.
! **************************************************************************************************
   SUBROUTINE build_box_lists(layout)
      TYPE(skala_periodic_partition_type), INTENT(INOUT) :: layout

      INTEGER                                            :: a, i, ibox, j, nboxes
      INTEGER, ALLOCATABLE                               :: next(:)
      REAL(dp)                                           :: edge(3, 3), halfdiag, length
      TYPE(box_list_type)                                :: list(layout%natom)

      length = 0.0_dp
      DO a = 1, layout%natom
         IF (layout%atom_count(a) >= nscreen) THEN
            length = length + 1.0_dp/layout%inverse_distance(nscreen, a)
         ELSE
            length = length + layout%cutoff_radius
         END IF
      END DO
      length = box_edge*length/REAL(layout%natom, dp)

      DO j = 1, 3
         layout%nbox(j) = MAX(1, CEILING(NORM2(layout%cell(:, j))/length))
         edge(:, j) = layout%cell(:, j)/REAL(layout%nbox(j), dp)
      END DO
      halfdiag = 0.0_dp
      DO i = -1, 1, 2
         DO j = -1, 1, 2
            halfdiag = MAX(halfdiag, 0.5_dp*NORM2(edge(:, 1) + REAL(i, dp)*edge(:, 2) + REAL(j, dp)*edge(:, 3)))
         END DO
      END DO
      ! Points on a face may fall into the neighboring box through rounding.
      halfdiag = halfdiag*(1.0_dp + 1.e-6_dp) + 1.e-6_dp
!$OMP PARALLEL DO SCHEDULE(DYNAMIC) DEFAULT(NONE) PRIVATE(A) SHARED(layout, edge, halfdiag, list)
      DO a = 1, layout%natom
         CALL atom_boxes(layout, a, edge, halfdiag, list(a))
      END DO
!$OMP END PARALLEL DO

      ! From the boxes of each atom to the atoms of each box
      nboxes = PRODUCT(layout%nbox)
      ALLOCATE (layout%box_start(nboxes + 1), next(nboxes))
      next = 0
      DO a = 1, layout%natom
         DO i = 1, list(a)%n
            ibox = list(a)%box(1, i)
            next(ibox) = next(ibox) + 1
         END DO
      END DO
      layout%box_start(1) = 1
      DO ibox = 1, nboxes
         layout%box_start(ibox + 1) = layout%box_start(ibox) + next(ibox)
      END DO
      next(:) = layout%box_start(:nboxes)
      ALLOCATE (layout%box_image(4, layout%box_start(nboxes + 1) - 1))
      DO a = 1, layout%natom
         DO i = 1, list(a)%n
            ibox = list(a)%box(1, i)
            layout%box_image(1, next(ibox)) = a
            layout%box_image(2:4, next(ibox)) = list(a)%box(2:4, i)
            next(ibox) = next(ibox) + 1
         END DO
      END DO
   END SUBROUTINE build_box_lists

! **************************************************************************************************
!> \brief Order neighbors by distance: thin shells of equal volume, from the inside to the outside.
!> \param inverse_distance Reciprocal distances.
!> \param cutoff_radius Upper limit of the distances.
!> \param order Indices of the neighbors in the new order.
! **************************************************************************************************
   PURE SUBROUTINE sort_by_distance(inverse_distance, cutoff_radius, order)
      REAL(dp), INTENT(IN)                               :: inverse_distance(:), cutoff_radius
      INTEGER, INTENT(OUT)                               :: order(:)

      INTEGER                                            :: i, n, start(SIZE(order) + 1), &
                                                            shell(SIZE(order))

      n = SIZE(order)
      start = 0
      DO i = 1, n
         shell(i) = MIN(n, 1 + INT(REAL(n, dp)/(inverse_distance(i)*cutoff_radius)**3))
         start(shell(i) + 1) = start(shell(i) + 1) + 1
      END DO
      start(1) = 1
      DO i = 2, n
         start(i) = start(i) + start(i - 1)
      END DO
      DO i = 1, n
         order(start(shell(i))) = i
         start(shell(i)) = start(shell(i)) + 1
      END DO
   END SUBROUTINE sort_by_distance

! **************************************************************************************************
!> \brief List the boxes in which the seed of an atom can matter. The search starts with blocks of
!>        boxes as large as the window and continues with the halves of all blocks where the bound of
!>        the seed reaches the threshold.
!> \param layout Periodized compact Becke geometry with sorted neighbors.
!> \param atom Base atom.
!> \param edge Edge vectors of a box.
!> \param radius Radius of a sphere around a box.
!> \param list Boxes: index in the cell and shift of the atom image as seen from there.
! **************************************************************************************************
   SUBROUTINE atom_boxes(layout, atom, edge, radius, list)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: atom
      REAL(dp), INTENT(IN)                               :: edge(3, 3), radius
      TYPE(box_list_type), INTENT(OUT)                   :: list

      INTEGER                                            :: box(3), d, i, j, k, level, lower(3), n, &
                                                            node(4), upper(3), width
      INTEGER, ALLOCATABLE                               :: stack(:, :), tmp(:, :)
      REAL(dp)                                           :: center, extent, x(3)

      level = 0
      DO WHILE (REAL(2**level, dp)*radius < layout%cutoff_radius)
         level = level + 1
      END DO
      DO d = 1, 3
         center = DOT_PRODUCT(layout%inverse(d, :), layout%atoms(:, atom))
         extent = layout%cutoff_radius*NORM2(layout%inverse(d, :))
         lower(d) = FLOOR((center - extent)*REAL(layout%nbox(d), dp)/REAL(2**level, dp))
         upper(d) = FLOOR((center + extent)*REAL(layout%nbox(d), dp)/REAL(2**level, dp))
      END DO
      ALLOCATE (stack(4, PRODUCT(upper - lower + 1) + 7*level), list%box(4, 1000))
      n = 0
      DO k = lower(3), upper(3)
         DO j = lower(2), upper(2)
            DO i = lower(1), upper(1)
               n = n + 1
               stack(:, n) = [level, i, j, k]
            END DO
         END DO
      END DO
      DO WHILE (n > 0)
         node = stack(:, n)
         n = n - 1
         width = 2**node(1)
         x = MATMUL(edge, (REAL(node(2:4), dp) + 0.5_dp)*REAL(width, dp)) - layout%atoms(:, atom)
         IF (.NOT. seed_matters(layout, atom, x, REAL(width, dp)*radius)) CYCLE
         IF (node(1) > 0) THEN
            DO k = 0, 1
               DO j = 0, 1
                  DO i = 0, 1
                     n = n + 1
                     stack(:, n) = [node(1) - 1, 2*node(2) + i, 2*node(3) + j, 2*node(4) + k]
                  END DO
               END DO
            END DO
         ELSE
            IF (list%n == SIZE(list%box, 2)) THEN
               ALLOCATE (tmp(4, 2*list%n))
               tmp(:, :list%n) = list%box
               CALL MOVE_ALLOC(tmp, list%box)
            END IF
            box = MODULO(node(2:4), layout%nbox)
            list%n = list%n + 1
            list%box(1, list%n) = 1 + box(1) + layout%nbox(1)*(box(2) + layout%nbox(2)*box(3))
            list%box(2:4, list%n) = (box - node(2:4))/layout%nbox
         END IF
      END DO
   END SUBROUTINE atom_boxes

! **************************************************************************************************
!> \brief Whether an upper bound of a seed in a sphere reaches the screening threshold.
!> \param layout Periodized compact Becke geometry with sorted neighbors.
!> \param atom Base atom of the image.
!> \param x Center of the sphere relative to the image.
!> \param radius Radius of the sphere.
!> \return False if the seed and its derivatives are negligible in the sphere.
! **************************************************************************************************
   PURE FUNCTION seed_matters(layout, atom, x, radius) RESULT(matters)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: atom
      REAL(dp), INTENT(IN)                               :: x(3), radius
      LOGICAL                                            :: matters

      INTEGER                                            :: k, kstart, n
      REAL(dp)                                           :: bound, prod, r, z

      r = NORM2(x)
      z = MAX(0.0_dp, 2.0_dp*(r - radius)/layout%cutoff_radius - 1.0_dp)
      matters = z < 1.0_dp
      IF (.NOT. matters) RETURN
      bound = (1.0_dp - z)**3*(1.0_dp + 3.0_dp*z + 6.0_dp*z**2)
      ! All factors are at most one: the nearest neighbors are enough.
      n = MIN(layout%atom_count(atom), nbound)
      kstart = 1
      DO WHILE (kstart <= n)
         k = MIN(MERGE(nscreen, block_size, kstart == 1), n - kstart + 1)
         CALL bound_block(k, x, r, radius, layout%offset(kstart, 1, atom), &
                          layout%offset(kstart, 2, atom), layout%offset(kstart, 3, atom), &
                          layout%inverse_distance(kstart, atom), layout%cutoff(kstart, atom), prod)
         bound = bound*prod
         matters = bound >= screening*smallest_seed
         IF (.NOT. matters) RETURN
         kstart = kstart + k
      END DO
   END FUNCTION seed_matters

! **************************************************************************************************
!> \brief Product of the upper bounds of a block of pair factors for all points of a sphere. The
!>        normalized distance difference mu = (r_i-r_j)/R_ij changes at most by 2*radius/R_ij. Its
!>        gradient is SQRT((1-mu**2)/(r_i*r_j)), so that ASIN(mu) changes at most by
!>        d = radius/SQRT((r_i-radius)*(r_j-radius)), and SIN(ASIN(mu)-d) is bounded from below by
!>        mu - MAX(mu,0)*d**2/2 - SQRT(1-mu**2)*d.
!> \param n Number of neighbors.
!> \param x Center of the sphere relative to the image.
!> \param r Length of x.
!> \param radius Radius of the sphere.
!> \param ox Neighbor offsets, x.
!> \param oy Neighbor offsets, y.
!> \param oz Neighbor offsets, z.
!> \param rinv Reciprocal neighbor distances.
!> \param w Windows of the pairs.
!> \param prod Product of the bounds.
! **************************************************************************************************
   PURE SUBROUTINE bound_block(n, x, r, radius, ox, oy, oz, rinv, w, prod)
      INTEGER, INTENT(IN)                                :: n
      REAL(dp), INTENT(IN)                               :: x(3), r, radius, ox(n), oy(n), oz(n), &
                                                            rinv(n), w(n)
      REAL(dp), INTENT(OUT)                              :: prod

      INTEGER                                            :: k
      REAL(dp)                                           :: d2, mu, mu1, mu2, rj, rmin, s, x1, x2, x3

      x1 = x(1); x2 = x(2); x3 = x(3)
      rmin = MAX(0.0_dp, r - radius)
      prod = 1.0_dp
!$OMP SIMD PRIVATE(d2, mu, mu1, mu2, rj, s) REDUCTION(*:prod)
      DO k = 1, n
         rj = SQRT((x1 - ox(k))**2 + (x2 - oy(k))**2 + (x3 - oz(k))**2)
         mu = (r - rj)*rinv(k)
         d2 = radius**2/MAX(rmin*(rj - radius), 1.e-30_dp)
         mu1 = mu - 0.5_dp*MAX(mu, 0.0_dp)*d2 - SQRT(ABS(1.0_dp - mu**2)*d2)
         mu2 = mu - 2.0_dp*radius*rinv(k)
         s = 0.5_dp*(1.0_dp - MAX(mu1, mu2, -1.0_dp))
         s = s**2*(3.0_dp - 2.0_dp*s)
         s = s**2*(3.0_dp - 2.0_dp*s)
         s = s**2*(3.0_dp - 2.0_dp*s)
         prod = prod*((1.0_dp - w(k)) + w(k)*s)
      END DO
   END SUBROUTINE bound_block

! **************************************************************************************************
!> \brief Product of a block of pair factors. The normalized distance difference is within [-1,1]
!>        up to rounding, which the switch maps to negligible changes.
!> \param n Number of neighbors.
!> \param x Evaluation point relative to the image.
!> \param r Length of x.
!> \param ox Neighbor offsets, x.
!> \param oy Neighbor offsets, y.
!> \param oz Neighbor offsets, z.
!> \param rinv Reciprocal neighbor distances.
!> \param w Windows of the pairs.
!> \param prod Product of the pair factors.
! **************************************************************************************************
   PURE SUBROUTINE product_block(n, x, r, ox, oy, oz, rinv, w, prod)
      INTEGER, INTENT(IN)                                :: n
      REAL(dp), INTENT(IN)                               :: x(3), r, ox(n), oy(n), oz(n), rinv(n), &
                                                            w(n)
      REAL(dp), INTENT(OUT)                              :: prod

      INTEGER                                            :: k
      REAL(dp)                                           :: s, x1, x2, x3

      x1 = x(1); x2 = x(2); x3 = x(3)
      prod = 1.0_dp
!$OMP SIMD PRIVATE(s) REDUCTION(*:prod)
      DO k = 1, n
         s = 0.5_dp*(1.0_dp - (r - SQRT((x1 - ox(k))**2 + (x2 - oy(k))**2 + (x3 - oz(k))**2))*rinv(k))
         s = s**2*(3.0_dp - 2.0_dp*s)
         s = s**2*(3.0_dp - 2.0_dp*s)
         s = s**2*(3.0_dp - 2.0_dp*s)
         prod = prod*((1.0_dp - w(k)) + w(k)*s)
      END DO
   END SUBROUTINE product_block

! **************************************************************************************************
!> \brief Grow the reusable image arrays together, keeping distances only for screening.
!> \param ws Per-thread scratch space.
!> \param n Number of images needed at this point.
!> \param screened Whether the candidate list requires distances.
! **************************************************************************************************
   SUBROUTINE reserve_images(ws, n, screened)
      TYPE(skala_partition_workspace_type), &
         INTENT(INOUT)                                   :: ws
      INTEGER, INTENT(IN)                                :: n
      LOGICAL, INTENT(IN)                                :: screened

      INTEGER                                            :: capacity

      capacity = 0
      IF (ALLOCATED(ws%owner)) capacity = SIZE(ws%owner)
      IF (capacity < n) THEN
         IF (ALLOCATED(ws%owner)) DEALLOCATE (ws%owner, ws%active, ws%q, ws%centers)
         IF (ALLOCATED(ws%distance)) DEALLOCATE (ws%distance)
         capacity = MAX(n, 2*capacity)
         ALLOCATE (ws%owner(capacity), ws%active(capacity), ws%q(capacity), ws%centers(3, capacity))
      END IF
      IF (screened .AND. .NOT. ALLOCATED(ws%distance)) ALLOCATE (ws%distance(capacity))
   END SUBROUTINE reserve_images

! **************************************************************************************************
!> \brief Collect unnormalized seeds from the candidate list of the grid point.
!> \param grid_point Cartesian evaluation point.
!> \param layout Precomputed atom-image geometry with candidate lists.
!> \param target_atom Reference-atom index.
!> \param ws Per-thread scratch space with image owners, centers and seeds.
!> \param n Number of images in the candidate list.
!> \param TARGET Reference-image index, or zero for a negligible weight.
!> \param screened False if the point needs the general evaluation.
! **************************************************************************************************
   SUBROUTINE screened_seeds(grid_point, layout, target_atom, ws, n, TARGET, screened)
      REAL(dp), INTENT(IN)                               :: grid_point(3)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: target_atom
      TYPE(skala_partition_workspace_type), &
         INTENT(INOUT)                                   :: ws
      INTEGER, INTENT(OUT)                               :: n, TARGET
      LOGICAL, INTENT(OUT)                               :: screened

      INTEGER                                            :: base(3), box(3), i, ibox, j, m, &
                                                            near(nscreen), nnear, shift(3)
      REAL(dp)                                           :: bound, fractional(3), largest, near_max, &
                                                            rij, s, x(3)

      fractional = MATMUL(layout%inverse, grid_point)
      base = FLOOR(fractional)
      box = MIN(layout%nbox, 1 + INT((fractional - REAL(base, dp))*REAL(layout%nbox, dp)))
      ibox = box(1) + layout%nbox(1)*(box(2) - 1 + layout%nbox(2)*(box(3) - 1))
      n = layout%box_start(ibox + 1) - layout%box_start(ibox)
      screened = .FALSE.
      TARGET = 0
      IF (n == 0) RETURN
      CALL reserve_images(ws, n, screened=.TRUE.)
      DO i = 1, n
         j = layout%box_start(ibox) + i - 1
         shift = layout%box_image(2:4, j) + base
         ws%owner(i) = layout%box_image(1, j)
         ws%centers(:, i) = layout%atoms(:, ws%owner(i)) + MATMUL(layout%cell, REAL(shift, dp))
         ws%distance(i) = NORM2(grid_point - ws%centers(:, i))
         IF (ws%owner(i) == target_atom .AND. ALL(shift == 0)) TARGET = i
      END DO
      ! Nearest images, in increasing distance
      nnear = 0
      near_max = HUGE(1.0_dp)
      DO i = 1, n
         IF (nnear == nscreen .AND. ws%distance(i) >= near_max) CYCLE
         IF (nnear < nscreen) nnear = nnear + 1
         m = nnear
         DO WHILE (m > 1)
            IF (ws%distance(near(m - 1)) <= ws%distance(i)) EXIT
            near(m) = near(m - 1)
            m = m - 1
         END DO
         near(m) = i
         near_max = ws%distance(near(nnear))
      END DO
      ws%q(1:n) = -1.0_dp
      CALL seed_product(layout, ws%owner(near(1)), grid_point - ws%centers(:, near(1)), &
                        ws%distance(near(1)), 0.0_dp, largest)
      screened = largest >= smallest_seed
      IF (.NOT. screened) RETURN
      ! The seed of the reference image is negligible everywhere in this box.
      IF (TARGET == 0) RETURN
      ws%q(near(1)) = largest
      DO i = 1, n
         IF (ws%q(i) < 0.0_dp) THEN
            ! Bound from the images closest to the point
            bound = 1.0_dp
            DO j = 1, nnear
               IF (near(j) == i) CYCLE
               x = ws%centers(:, near(j)) - ws%centers(:, i)
               rij = SQRT(x(1)**2 + x(2)**2 + x(3)**2)
               IF (2.0_dp*rij > layout%cutoff_radius) CYCLE
               CALL pair_switch((ws%distance(i) - ws%distance(near(j)))/rij, s)
               bound = bound*s
               IF (bound < largest*screening) EXIT
            END DO
            ws%q(i) = 0.0_dp
            IF (bound >= largest*screening) THEN
               CALL seed_product(layout, ws%owner(i), grid_point - ws%centers(:, i), ws%distance(i), &
                                 largest, ws%q(i))
               largest = MAX(largest, ws%q(i))
            END IF
         END IF
         IF (i == TARGET .AND. ws%q(i) == 0.0_dp) THEN
            TARGET = 0
            RETURN
         END IF
      END DO
   END SUBROUTINE screened_seeds

! **************************************************************************************************
!> \brief Seed of one atom image, vectorized over the sorted neighbors.
!> \param layout Periodized compact Becke geometry with sorted neighbors.
!> \param atom Base atom of the image.
!> \param x Evaluation point relative to the image center.
!> \param r Length of x.
!> \param largest Largest seed so far, or zero to disable the screening.
!> \param q Seed, zero if it and its derivatives are negligible.
! **************************************************************************************************
   PURE SUBROUTINE seed_product(layout, atom, x, r, largest, q)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: atom
      REAL(dp), INTENT(IN)                               :: x(3), r, largest
      REAL(dp), INTENT(OUT)                              :: q

      INTEGER                                            :: kstart, n
      REAL(dp)                                           :: prod

      CALL compact_window(layout, x, q)
      IF (q <= 0.0_dp) RETURN
      n = layout%atom_count(atom)
      DO kstart = 1, n, block_size
         CALL product_block(MIN(block_size, n - kstart + 1), x, r, layout%offset(kstart, 1, atom), &
                            layout%offset(kstart, 2, atom), layout%offset(kstart, 3, atom), &
                            layout%inverse_distance(kstart, atom), layout%cutoff(kstart, atom), prod)
         q = q*prod
         IF (q < largest*screening) THEN
            q = 0.0_dp
            RETURN
         END IF
      END DO
   END SUBROUTINE seed_product

! **************************************************************************************************
!> \brief Reverse one log seed into base-atom derivatives and the center moment, vectorized.
!> \param layout Periodized compact Becke geometry with sorted neighbors.
!> \param atom Base atom of the image.
!> \param center Cartesian image center.
!> \param point Cartesian evaluation point.
!> \param coefficient Adjoint of the log seed after normalization.
!> \param pull Scratch space: derivative with respect to each neighbor.
!> \param datom Accumulated base-atom derivatives.
!> \param moment Accumulated center moment.
! **************************************************************************************************
   SUBROUTINE seed_product_reverse(layout, atom, center, point, coefficient, pull, datom, moment)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: atom
      REAL(dp), INTENT(IN)                               :: center(3), point(3), coefficient
      REAL(dp), CONTIGUOUS, INTENT(INOUT)                :: pull(:, :)
      REAL(dp), INTENT(INOUT)                            :: datom(:, :), moment(3, 3)

      INTEGER                                            :: b, d, k, n
      REAL(dp)                                           :: c, dc(3), gi(3), iso, own(3), r, &
                                                            torque(3, 3), u(3), x(3)

      x = point - center
      CALL compact_window(layout, x, c, dc)
      IF (c <= 0.0_dp) RETURN
      r = NORM2(x)
      u = x/MAX(r, 1.e-30_dp)
      n = layout%atom_count(atom)
      CALL reverse_block(n, x, r, u, coefficient, layout%offset(1, 1, atom), layout%offset(1, 2, atom), &
                         layout%offset(1, 3, atom), layout%inverse_distance(1, atom), &
                         layout%cutoff(1, atom), layout%cutoff_gradient(1, 1, atom), &
                         layout%cutoff_gradient(1, 2, atom), layout%cutoff_gradient(1, 3, atom), &
                         layout%cutoff_radius_deriv(1, atom), pull(:, 1), pull(:, 2), pull(:, 3), &
                         own, gi, torque, iso)
      datom(:, atom) = datom(:, atom) + own
      DO k = 1, n
         b = layout%owner(k, atom)
         datom(1, b) = datom(1, b) + pull(k, 1)
         datom(2, b) = datom(2, b) + pull(k, 2)
         datom(3, b) = datom(3, b) + pull(k, 3)
      END DO
      dc = -coefficient*dc/c
      datom(:, atom) = datom(:, atom) + dc
      gi = gi + dc
      DO d = 1, 3
         moment(:, d) = moment(:, d) + gi*center(d) + torque(:, d)
      END DO
      IF (layout%radius_scales) THEN
         iso = iso + coefficient*cutoff_window_log_derivative(layout, r)
         moment = moment + iso*layout%radius_strain
      END IF
   END SUBROUTINE seed_product_reverse

! **************************************************************************************************
!> \brief Derivatives of the logarithm of all pair factors of one image.
!> \param n Number of neighbors.
!> \param x Evaluation point relative to the image.
!> \param r Length of x.
!> \param u Direction of x.
!> \param coefficient Adjoint of the log seed.
!> \param ox Neighbor offsets, x.
!> \param oy Neighbor offsets, y.
!> \param oz Neighbor offsets, z.
!> \param rinv Reciprocal neighbor distances.
!> \param w Windows of the pairs.
!> \param wx Gradient of the windows, x.
!> \param wy Gradient of the windows, y.
!> \param wz Gradient of the windows, z.
!> \param wr Logarithmic radius derivative of the windows.
!> \param fx Derivative with respect to each neighbor, x.
!> \param fy Derivative with respect to each neighbor, y.
!> \param fz Derivative with respect to each neighbor, z.
!> \param own Derivative with respect to the image.
!> \param total Sum of the derivatives with respect to the image and its neighbors.
!> \param torque Moment of the neighbor derivatives about the image.
!> \param iso Radius response.
! **************************************************************************************************
   PURE SUBROUTINE reverse_block(n, x, r, u, coefficient, ox, oy, oz, rinv, w, wx, wy, wz, wr, &
                                 fx, fy, fz, own, total, torque, iso)
      INTEGER, INTENT(IN)                                :: n
      REAL(dp), INTENT(IN)                               :: x(3), r, u(3), coefficient, ox(n), &
                                                            oy(n), oz(n), rinv(n), w(n), wx(n), &
                                                            wy(n), wz(n), wr(n)
      REAL(dp), INTENT(OUT)                              :: fx(n), fy(n), fz(n), own(3), total(3), &
                                                            torque(3, 3), iso

      INTEGER                                            :: k
      REAL(dp)                                           :: a1, a2, a3, ds, factor, m11, m12, m13, &
                                                            m21, m22, m23, m31, m32, m33, mu, &
                                                            pair, rj, rjinv, s, t1, t2, t3, taper, &
                                                            u1, u2, u3, x1, x2, x3, y1, y2, y3

      x1 = x(1); x2 = x(2); x3 = x(3)
      u1 = u(1); u2 = u(2); u3 = u(3)
      a1 = 0.0_dp; a2 = 0.0_dp; a3 = 0.0_dp; t1 = 0.0_dp; t2 = 0.0_dp; t3 = 0.0_dp
      m11 = 0.0_dp; m21 = 0.0_dp; m31 = 0.0_dp; m12 = 0.0_dp; m22 = 0.0_dp; m32 = 0.0_dp
      m13 = 0.0_dp; m23 = 0.0_dp; m33 = 0.0_dp; iso = 0.0_dp
!$OMP SIMD PRIVATE(y1, y2, y3, rj, rjinv, mu, s, ds, pair, taper, factor) &
!$OMP      REDUCTION(+:a1, a2, a3, t1, t2, t3, m11, m21, m31, m12, m22, m32, m13, m23, m33, iso)
      DO k = 1, n
         y1 = x1 - ox(k)
         y2 = x2 - oy(k)
         y3 = x3 - oz(k)
         ! The tiny number only matters for a point on a neighboring nucleus, where the seed vanishes.
         rj = SQRT(y1**2 + y2**2 + y3**2 + 1.e-60_dp)
         rjinv = 1.0_dp/rj
         mu = (r - rj)*rinv(k)
         s = 0.5_dp*(1.0_dp - mu)
         ds = -3.0_dp*s*(1.0_dp - s)
         s = s**2*(3.0_dp - 2.0_dp*s)
         ds = ds*6.0_dp*s*(1.0_dp - s)
         s = s**2*(3.0_dp - 2.0_dp*s)
         ds = ds*6.0_dp*s*(1.0_dp - s)
         s = s**2*(3.0_dp - 2.0_dp*s)
         pair = coefficient/((1.0_dp - w(k)) + w(k)*s)
         taper = (s - 1.0_dp)*pair
         factor = w(k)*ds*pair*rinv(k)
         mu = mu*rinv(k)
         ! Derivative with respect to the neighbor, including the window of the pair
         fx(k) = factor*(y1*rjinv - mu*ox(k)) + taper*wx(k)
         fy(k) = factor*(y2*rjinv - mu*oy(k)) + taper*wy(k)
         fz(k) = factor*(y3*rjinv - mu*oz(k)) + taper*wz(k)
         ! ... with respect to the image and the sum of both
         a1 = a1 - factor*(u1 - mu*ox(k)) - taper*wx(k)
         a2 = a2 - factor*(u2 - mu*oy(k)) - taper*wy(k)
         a3 = a3 - factor*(u3 - mu*oz(k)) - taper*wz(k)
         t1 = t1 + factor*(y1*rjinv - u1)
         t2 = t2 + factor*(y2*rjinv - u2)
         t3 = t3 + factor*(y3*rjinv - u3)
         m11 = m11 + fx(k)*ox(k)
         m21 = m21 + fy(k)*ox(k)
         m31 = m31 + fz(k)*ox(k)
         m12 = m12 + fx(k)*oy(k)
         m22 = m22 + fy(k)*oy(k)
         m32 = m32 + fz(k)*oy(k)
         m13 = m13 + fx(k)*oz(k)
         m23 = m23 + fy(k)*oz(k)
         m33 = m33 + fz(k)*oz(k)
         iso = iso + taper*w(k)*wr(k)
      END DO
      own = [a1, a2, a3]
      total = [t1, t2, t3]
      torque = RESHAPE([m11, m21, m31, m12, m22, m32, m13, m23, m33], [3, 3])
   END SUBROUTINE reverse_block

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

      INTEGER                                            :: a, i, j, n, TARGET
      LOGICAL                                            :: screened
      REAL(dp)                                           :: coefficient, moment(3, 3), total
      TYPE(skala_partition_workspace_type), &
         ALLOCATABLE, TARGET                             :: local_ws
      TYPE(skala_partition_workspace_type), POINTER      :: ws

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
      IF (PRESENT(workspace)) THEN
         ws => workspace
      ELSE
         ALLOCATE (local_ws)
         ws => local_ws
      END IF
      screened = .FALSE.
      IF (layout%screened) CALL screened_seeds(grid_point, layout, target_image, ws, n, TARGET, screened)
      IF (.NOT. screened) CALL general_seeds(grid_point, layout, target_image, ws, n, TARGET)
      IF (TARGET == 0) RETURN

      total = SUM(ws%q(1:n))
      CPASSERT(total > 0.0_dp)
      ws%q(1:n) = ws%q(1:n)/total
      weight = ws%q(TARGET)
      IF (.NOT. PRESENT(dweight_datom)) RETURN

      IF (screened) THEN
         IF (ALLOCATED(ws%pull)) THEN
            IF (SIZE(ws%pull, 1) < SIZE(layout%owner, 1)) DEALLOCATE (ws%pull)
         END IF
         IF (.NOT. ALLOCATED(ws%pull)) ALLOCATE (ws%pull(SIZE(layout%owner, 1), 3))
      END IF
      moment = 0.0_dp
      DO i = 1, n
         coefficient = -weight*ws%q(i)
         IF (i == TARGET) coefficient = coefficient + weight
         IF (coefficient == 0.0_dp) CYCLE
         IF (screened) THEN
            CALL seed_product_reverse(layout, ws%owner(i), ws%centers(:, i), grid_point, coefficient, &
                                      ws%pull, dweight_datom, moment)
         ELSE
            CALL seed_reverse(layout, ws%owner(i), ws%centers(:, i), grid_point, coefficient, dweight_datom, moment)
         END IF
      END DO
      dweight_dstrain = moment
      DO a = 1, layout%natom
         DO j = 1, 3
            dweight_dstrain(:, j) = dweight_dstrain(:, j) - dweight_datom(:, a)*layout%atoms(j, a)
         END DO
      END DO
   END SUBROUTINE periodic_atom_image_partition_from_layout

! **************************************************************************************************
!> \brief Collect unnormalized seeds over the full image range, rescaling tiny products in log space.
!> \param grid_point Cartesian evaluation point.
!> \param layout Precomputed atom-image geometry.
!> \param target_atom Reference-atom index.
!> \param ws Per-thread scratch space with image owners, centers and seeds.
!> \param total Number of images in the full range.
!> \param TARGET Reference-image index, or zero for a vanishing weight.
! **************************************************************************************************
   SUBROUTINE general_seeds(grid_point, layout, target_atom, ws, total, TARGET)
      REAL(dp), INTENT(IN)                               :: grid_point(3)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      INTEGER, INTENT(IN)                                :: target_atom
      TYPE(skala_partition_workspace_type), &
         INTENT(INOUT)                                   :: ws
      INTEGER, INTENT(OUT)                               :: total, TARGET

      INTEGER                                            :: a, base(3), extent(3), i, j, k, n, &
                                                            shift(3)
      LOGICAL                                            :: zero
      REAL(dp)                                           :: fractional(3), largest, target_seed
      INTEGER                                            :: image_upper(3, layout%natom), &
                                                            image_lower(3, layout%natom)

      TARGET = 0
      total = 0
      CALL seed_value(layout, target_atom, grid_point - layout%atoms(:, target_atom), target_seed, zero, .FALSE., 0.0_dp)
      IF (zero) RETURN
      largest = target_seed
      IF (layout%cutoff_radius > 0.0_dp) THEN
         DO a = 1, layout%natom
            fractional = MATMUL(layout%inverse, grid_point - layout%atoms(:, a))
            CALL image_bounds_from_matrices(layout%cell, layout%inverse, layout%periodicity, &
                                            fractional, layout%cutoff_radius, &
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
      CALL reserve_images(ws, total, screened=.FALSE.)
      n = 0
      DO a = 1, layout%natom
         DO k = image_lower(3, a), image_upper(3, a)
            DO j = image_lower(2, a), image_upper(2, a)
               DO i = image_lower(1, a), image_upper(1, a)
                  n = n + 1
                  shift = [i, j, k]
                  ws%owner(n) = a
                  ws%centers(:, n) = layout%atoms(:, a) + MATMUL(layout%cell, REAL(shift, dp))
                  IF (a == target_atom .AND. ALL(shift == 0)) THEN
                     TARGET = n
                     ws%q(n) = target_seed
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
   END SUBROUTINE general_seeds

! **************************************************************************************************
!> \brief Compact quintic window in fractional or Cartesian coordinates.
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
      REAL(dp)                                           :: dh(3), distance, f(3), h(3), z

      want_gradient = PRESENT(gradient)
      IF (layout%cutoff_radius > 0.0_dp) THEN
         distance = NORM2(x)
         z = 2.0_dp*distance/layout%cutoff_radius - 1.0_dp
         IF (want_gradient) gradient = 0.0_dp
         IF (z >= 1.0_dp) THEN
            value = 0.0_dp
         ELSE IF (z <= 0.0_dp) THEN
            value = 1.0_dp
         ELSE
            value = (1.0_dp - z)**3*(1.0_dp + 3.0_dp*z + 6.0_dp*z**2)
            IF (want_gradient) gradient = -60.0_dp*z**2*(1.0_dp - z)**2*(x/distance)/layout%cutoff_radius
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
!> \param r Cartesian distance from the window center.
!> \return d(log window)/d(log radius).
! **************************************************************************************************
   PURE FUNCTION cutoff_window_log_derivative(layout, r) RESULT(value)
      TYPE(skala_periodic_partition_type), INTENT(IN)    :: layout
      REAL(dp), INTENT(IN)                               :: r
      REAL(dp)                                           :: value

      REAL(dp)                                           :: d, q, qp, z

      value = 0.0_dp
      IF (layout%cutoff_radius <= 0.0_dp) RETURN
      d = 0.5_dp*layout%cutoff_radius
      z = 2.0_dp*r/layout%cutoff_radius - 1.0_dp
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

      CALL compact_window(layout, x, c)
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
         rj = SQRT(SUM((x - layout%offset(k, :, atom))**2))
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
            ! All factors are in [0,1]. Bound even the product with one factor
            ! removed, as required for the first derivatives of the seed.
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
      REAL(dp)                                           :: c, dc(3), ds, e(3), factor, gi(3), &
                                                            gj(3), iso, mu, neighbor(3), pair, ri, &
                                                            rj, s, u(3), v(3), x(3), y(3)

      x = point - center
      CALL compact_window(layout, x, c, dc)
      IF (c <= 0.0_dp .OR. coefficient == 0.0_dp) RETURN
      gi = -coefficient*dc/c
      datom(:, atom) = datom(:, atom) + gi
      IF (layout%cutoff_radius > 0.0_dp) THEN
         DO d = 1, 3
            moment(:, d) = moment(:, d) + gi*center(d)
         END DO
      ELSE
         ! Include the explicit inverse-cell response of the fractional window.
         DO d = 1, 3
            moment(:, d) = moment(:, d) + gi*point(d)
         END DO
      END IF
      ri = NORM2(x)
      IF (layout%radius_scales) THEN
         iso = coefficient*cutoff_window_log_derivative(layout, ri)
         moment = moment + iso*layout%radius_strain
      END IF
      u = x/MAX(ri, 1.e-30_dp)
      DO k = 1, layout%atom_count(atom)
         b = layout%owner(k, atom)
         y = x - layout%offset(k, :, atom)
         rj = SQRT(SUM(y**2))
         v = y/MAX(rj, 1.e-30_dp)
         mu = (ri - rj)*layout%inverse_distance(k, atom)
         CALL pair_switch(mu, s, ds)
         pair = (1.0_dp - layout%cutoff(k, atom)) + layout%cutoff(k, atom)*s
         IF (pair <= 0.0_dp) CYCLE
         gi = coefficient*(s - 1.0_dp)/pair*layout%cutoff_gradient(k, :, atom)
         datom(:, atom) = datom(:, atom) - gi
         datom(:, b) = datom(:, b) + gi
         ! Only the fractional taper cancels its center moment under affine strain.
         IF (layout%cutoff_radius > 0.0_dp) THEN
            DO d = 1, 3
               moment(:, d) = moment(:, d) + gi*layout%offset(k, d, atom)
            END DO
         END IF
         IF (layout%radius_scales) THEN
            iso = coefficient*(s - 1.0_dp)/pair*layout%cutoff(k, atom)* &
                  layout%cutoff_radius_deriv(k, atom)
            moment = moment + iso*layout%radius_strain
         END IF
         factor = coefficient*layout%cutoff(k, atom)*ds/pair*layout%inverse_distance(k, atom)
         e = -layout%offset(k, :, atom)*layout%inverse_distance(k, atom)
         gi = factor*(-u - mu*e)
         gj = factor*(v + mu*e)
         datom(:, atom) = datom(:, atom) + gi
         datom(:, b) = datom(:, b) + gj
         neighbor = center + layout%offset(k, :, atom)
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

      INTEGER                                            :: nper
      REAL(dp)                                           :: normal(3), vec1(3), vec2(3)

      radius = 0.0_dp
      CALL periodic_subspace_vectors(cell, nper, vec1, vec2)
      SELECT CASE (nper)
      CASE (3)
         radius = 4.0_dp*(3.0_dp*ABS(det_3x3(cell%hmat))/fourpi)**(1.0_dp/3.0_dp)
      CASE (2)
         normal(1) = vec1(2)*vec2(3) - vec1(3)*vec2(2)
         normal(2) = vec1(3)*vec2(1) - vec1(1)*vec2(3)
         normal(3) = vec1(1)*vec2(2) - vec1(2)*vec2(1)
         radius = 3.0_dp*SQRT(NORM2(normal)/pi)
      CASE (1)
         radius = 3.0_dp*0.5_dp*NORM2(vec1)
      END SELECT
   END FUNCTION skala_periodic_window_radius

END MODULE skala_periodic_partition
