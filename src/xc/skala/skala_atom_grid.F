!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Fixed periodic atom quadrature with independent energy and descriptor domains.
! **************************************************************************************************
MODULE skala_atom_grid
   USE cell_types,                      ONLY: cell_type
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp
   USE lebedev,                         ONLY: get_number_of_lebedev_grid,&
                                              lebedev_grid
   USE mathconstants,                   ONLY: fourpi
   USE message_passing,                 ONLY: mp_comm_type
   USE skala_periodic_partition,        ONLY: build_periodic_atom_image_layout,&
                                              periodic_atom_image_partition_from_layout,&
                                              skala_partition_workspace_type,&
                                              skala_periodic_partition_type,&
                                              skala_periodic_window_radius
#include "../../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'skala_atom_grid'

   PUBLIC :: skala_atom_grid_build, skala_atom_grid_pullback, skala_atom_grid_direction, &
             skala_radial_grid

CONTAINS

! **************************************************************************************************
!> \brief Gauss-Legendre radial rule on [0,infinity), including r^2 dr and a scale in bohr.
!> \param n Number of radial nodes.
!> \param scale Radial scale, in bohr.
!> \param radius Radial nodes, in bohr.
!> \param weights Radial weights including r squared dr, in cubic bohr.
! **************************************************************************************************
   SUBROUTINE skala_radial_grid(n, scale, radius, weights)
      INTEGER, INTENT(IN)                                :: n
      REAL(dp), INTENT(IN)                               :: scale
      REAL(dp), INTENT(OUT)                              :: radius(n), weights(n)

      INTEGER                                            :: i, info
      INTEGER, SAVE                                      :: cached_n = 0
      REAL(dp)                                           :: offdiag(MAX(1, n - 1)), t, &
                                                            work(MAX(1, 2*n - 2))
      REAL(dp), ALLOCATABLE                              :: eigenvectors(:, :)
      REAL(dp), ALLOCATABLE, SAVE                        :: cached_radius(:), cached_weights(:)
      REAL(dp), SAVE                                     :: cached_scale = 0.0_dp

      CPASSERT(n >= 2 .AND. ieee_is_finite(scale) .AND. scale > 0.0_dp)
      ! Geometry derivatives reuse this fixed rule, not atom partitions or model fields.
!$OMP CRITICAL(skala_radial_rule)
      IF (n /= cached_n .OR. scale /= cached_scale) THEN
         ALLOCATE (eigenvectors(n, n))
         ! Golub-Welsch with the Legendre Jacobi matrix. LAPACK supplies the nodes and weights.
         radius = 0.0_dp
         DO i = 1, n - 1
            offdiag(i) = REAL(i, dp)/SQRT(4.0_dp*REAL(i, dp)**2 - 1.0_dp)
         END DO
         CALL DSTEV('V', n, radius, offdiag, eigenvectors, n, work, info)
         CPASSERT(info == 0)
         DO i = 1, n
            t = 0.5_dp*(1.0_dp + radius(i))
            radius(i) = scale*t/(1.0_dp - t)
            weights(i) = eigenvectors(1, i)**2*radius(i)**2*scale/(1.0_dp - t)**2
         END DO
         IF (n /= cached_n) THEN
            IF (ALLOCATED(cached_radius)) DEALLOCATE (cached_radius, cached_weights)
            ALLOCATE (cached_radius(n), cached_weights(n))
         END IF
         cached_radius(:) = radius
         cached_weights(:) = weights
         cached_n = n
         cached_scale = scale
      ELSE
         radius = cached_radius
         weights = cached_weights
      END IF
!$OMP END CRITICAL(skala_radial_rule)
   END SUBROUTINE skala_radial_grid

! **************************************************************************************************
!> \brief Build Gauss-Legendre/Lebedev blocks, owned once across the communicator.
!> \param group Context communicator.
!> \param cell Periodic simulation cell.
!> \param centres Cartesian atom centres, in bohr.
!> \param nradial Number of radial nodes.
!> \param nangular Lebedev point count.
!> \param scale Radial scale, in bohr.
!> \param points Cartesian quadrature points, in bohr.
!> \param energy_weights Energy-partition weights.
!> \param descriptor_weights Nonlocal descriptor-domain weights.
!> \param block_sizes Point count of each local atom block.
!> \param block_centres Cartesian atom-block centres, in bohr.
!> \note Never drop a descriptor-only row.
! **************************************************************************************************
   SUBROUTINE skala_atom_grid_build(group, cell, centres, nradial, nangular, scale, &
                                    points, energy_weights, descriptor_weights, block_sizes, block_centres)
      TYPE(mp_comm_type), INTENT(IN)                     :: group
      TYPE(cell_type), POINTER                           :: cell
      REAL(dp), INTENT(IN)                               :: centres(:, :)
      INTEGER, INTENT(IN)                                :: nradial, nangular
      REAL(dp), INTENT(IN)                               :: scale
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: points(:, :), energy_weights(:), &
                                                            descriptor_weights(:)
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: block_sizes(:)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: block_centres(:, :)

      INTEGER                                            :: a, angular_grid, b, ia, ir, max_rows, &
                                                            na, nb, row, start
      REAL(dp)                                           :: base_weight, offset(3), p
      REAL(dp), ALLOCATABLE                              :: descriptor(:), energy(:), &
                                                            positions(:, :), radial_weights(:), &
                                                            radii(:)
      TYPE(skala_partition_workspace_type)               :: workspace
      TYPE(skala_periodic_partition_type)                :: partition

      CPASSERT(nradial >= 2 .AND. nangular >= 6 .AND. nangular <= 974)
      CPASSERT(scale > 0.0_dp .AND. ieee_is_finite(scale))
      CALL build_periodic_atom_image_layout(centres, cell, layout=partition, &
                                            cutoff_radius=skala_periodic_window_radius(cell), radius_scales=.TRUE.)
      angular_grid = get_number_of_lebedev_grid(n=nangular)
      na = lebedev_grid(angular_grid)%n
      IF (na /= nangular) THEN
         CPABORT("Select an available Lebedev point count for the Skala atom grid")
      END IF
      IF (ANY(lebedev_grid(angular_grid)%w < 0.0_dp)) THEN
         CPABORT("Skala descriptor weights require a positive Lebedev rule")
      END IF
      nb = 0
      DO a = group%mepos + 1, SIZE(centres, 2), group%num_pe
         nb = nb + 1
      END DO
      CPASSERT(REAL(nb, dp)*nradial*na < REAL(HUGE(max_rows), dp))
      max_rows = nb*nradial*na
      ALLOCATE (positions(3, max_rows), energy(max_rows), descriptor(max_rows), block_sizes(nb), block_centres(3, nb))
      ALLOCATE (radii(nradial), radial_weights(nradial))
      CALL skala_radial_grid(nradial, scale, radii, radial_weights)
      row = 0
      b = 0
      DO a = group%mepos + 1, SIZE(centres, 2), group%num_pe
         b = b + 1
         start = row
         block_centres(:, b) = centres(:, a)
         DO ir = 1, nradial
            DO ia = 1, na
               offset = radii(ir)*lebedev_grid(angular_grid)%r(:, ia)
               CALL periodic_atom_image_partition_from_layout(centres(:, a) + offset, partition, a, p, workspace=workspace)
               base_weight = fourpi*radial_weights(ir)*lebedev_grid(angular_grid)%w(ia)
               row = row + 1
               positions(:, row) = centres(:, a) + offset
               energy(row) = base_weight*p
               descriptor(row) = base_weight
            END DO
         END DO
         block_sizes(b) = row - start
         IF (block_sizes(b) == 0) THEN
            CPABORT("Empty Skala atom block. Refine the radial quadrature")
         END IF
      END DO
      ALLOCATE (points(3, row), energy_weights(row), descriptor_weights(row))
      points(:, :) = positions(:, :row)
      energy_weights(:) = energy(:row)
      descriptor_weights(:) = descriptor(:row)
   END SUBROUTINE skala_atom_grid_build

! **************************************************************************************************
!> \brief Differentiate the local atom quadrature at fixed radial scale, angular rule and row topology.
!> \param group Context communicator.
!> \param cell Periodic simulation cell.
!> \param centres Cartesian atom centres, in bohr.
!> \param nradial Number of radial nodes.
!> \param nangular Lebedev point count.
!> \param scale Radial scale, in bohr.
!> \param block_sizes Point count of each local atom block.
!> \param atom_direction Cartesian atom displacement directions.
!> \param lattice_direction Cell-vector directions.
!> \param points Quadrature-point directions, in bohr.
!> \param energy_weights Energy-weight directions.
!> \param descriptor_weights Descriptor-weight directions.
!> \param block_centres Atom-block-centre directions, in bohr.
!> \note Cartesian atom and lattice-column directions are independent and replicated.
!>       Radial offsets do not deform affinely with the cell.
! **************************************************************************************************
   SUBROUTINE skala_atom_grid_direction(group, cell, centres, nradial, nangular, scale, block_sizes, &
                                        atom_direction, lattice_direction, points, energy_weights, &
                                        descriptor_weights, block_centres)
      TYPE(mp_comm_type), INTENT(IN)                     :: group
      TYPE(cell_type), POINTER                           :: cell
      REAL(dp), INTENT(IN)                               :: centres(:, :)
      INTEGER, INTENT(IN)                                :: nradial, nangular
      REAL(dp), INTENT(IN)                               :: scale
      INTEGER, INTENT(IN)                                :: block_sizes(:)
      REAL(dp), INTENT(IN)                               :: atom_direction(:, :), &
                                                            lattice_direction(3, 3)
      REAL(dp), INTENT(OUT)                              :: points(:, :), energy_weights(:), &
                                                            descriptor_weights(:), &
                                                            block_centres(:, :)

      INTEGER                                            :: a, angular_grid, b, ia, ir, row, start
      REAL(dp) :: base_weight, gh(3, 3), offset(3), p, radial_weights(nradial), radii(nradial), &
         strain_direction(3, 3), gr(3, SIZE(centres, 2))
      TYPE(skala_partition_workspace_type)               :: workspace
      TYPE(skala_periodic_partition_type)                :: partition

      CPASSERT(nradial >= 2 .AND. nangular >= 6 .AND. nangular <= 974)
      CPASSERT(ALL(SHAPE(atom_direction) == SHAPE(centres)))
      CPASSERT(ALL(ieee_is_finite(atom_direction)))
      CPASSERT(ALL(ieee_is_finite(lattice_direction)))
      CPASSERT(ALL(SHAPE(points) == [3, SUM(block_sizes)]))
      CPASSERT(ALL(SHAPE(block_centres) == [3, SIZE(block_sizes)]))
      CPASSERT(ALL(block_sizes > 0))
      CPASSERT(SIZE(energy_weights) == SUM(block_sizes))
      CPASSERT(SIZE(descriptor_weights) == SUM(block_sizes))
      CALL build_periodic_atom_image_layout(centres, cell, layout=partition, &
                                            cutoff_radius=skala_periodic_window_radius(cell), radius_scales=.TRUE.)
      angular_grid = get_number_of_lebedev_grid(n=nangular)
      CPASSERT(lebedev_grid(angular_grid)%n == nangular)
      CPASSERT(ALL(lebedev_grid(angular_grid)%w >= 0.0_dp))
      CALL skala_radial_grid(nradial, scale, radii, radial_weights)
      strain_direction = MATMUL(lattice_direction, cell%h_inv)
      points = 0.0_dp
      energy_weights = 0.0_dp
      descriptor_weights = 0.0_dp
      block_centres = 0.0_dp
      row = 0
      b = 0
      DO a = group%mepos + 1, SIZE(centres, 2), group%num_pe
         b = b + 1
         CPASSERT(b <= SIZE(block_sizes))
         start = row
         block_centres(:, b) = atom_direction(:, a)
         DO ir = 1, nradial
            DO ia = 1, nangular
               offset = radii(ir)*lebedev_grid(angular_grid)%r(:, ia)
               row = row + 1
               CPASSERT(row <= SIZE(energy_weights))
               points(:, row) = atom_direction(:, a)
               base_weight = fourpi*radial_weights(ir)*lebedev_grid(angular_grid)%w(ia)
               CALL periodic_atom_image_partition_from_layout(centres(:, a) + offset, partition, a, p, gr, gh, workspace)
               ! The integration point moves with its atom. The shared routine holds it fixed.
               gr(:, a) = gr(:, a) - SUM(gr, DIM=2)
               energy_weights(row) = base_weight*(SUM(gr*atom_direction) + SUM(gh*strain_direction))
            END DO
         END DO
         CPASSERT(row - start == block_sizes(b))
      END DO
      CPASSERT(b == SIZE(block_sizes) .AND. row == SIZE(energy_weights))
      CPASSERT(ALL(ieee_is_finite(points)) .AND. ALL(ieee_is_finite(block_centres)))
      CPASSERT(ALL(ieee_is_finite(energy_weights)))
      CPASSERT(ALL(ieee_is_finite(descriptor_weights)))
   END SUBROUTINE skala_atom_grid_direction

! **************************************************************************************************
!> \brief Return global geometry covectors for the atom grid at fixed radial scale and angular rule.
!> \param group Context communicator.
!> \param cell Periodic simulation cell.
!> \param centres Cartesian atom centres, in bohr.
!> \param nradial Number of radial nodes.
!> \param nangular Lebedev point count.
!> \param scale Radial scale, in bohr.
!> \param block_sizes Point count of each local atom block.
!> \param dpoints Quadrature-point covectors.
!> \param denergy_weights Energy-weight covectors.
!> \param ddescriptor_weights Descriptor-weight covectors.
!> \param dblock_centres Atom-block-centre covectors.
!> \param dcentres Atom-centre covectors.
!> \param dlattice Cell-vector covectors.
!> \note Inputs are local raw covectors, including both independent quadrature weights.
!>       Include the point-position dependence of reconstructed fields in dpoints.
!>       The host adds their explicit atom and cell derivatives separately.
!>       dcentres and dlattice are energy derivatives, not forces or stress. Lattice columns
!>       vary at fixed Cartesian centres, without affine deformation of the radial offsets.
! **************************************************************************************************
   SUBROUTINE skala_atom_grid_pullback(group, cell, centres, nradial, nangular, scale, block_sizes, &
                                       dpoints, denergy_weights, ddescriptor_weights, dblock_centres, dcentres, dlattice)
      TYPE(mp_comm_type), INTENT(IN)                     :: group
      TYPE(cell_type), POINTER                           :: cell
      REAL(dp), INTENT(IN)                               :: centres(:, :)
      INTEGER, INTENT(IN)                                :: nradial, nangular
      REAL(dp), INTENT(IN)                               :: scale
      INTEGER, INTENT(IN)                                :: block_sizes(:)
      REAL(dp), INTENT(IN)                               :: dpoints(:, :), denergy_weights(:), &
                                                            ddescriptor_weights(:), &
                                                            dblock_centres(:, :)
      REAL(dp), INTENT(OUT)                              :: dcentres(:, :), dlattice(3, 3)

      INTEGER                                            :: a, angular_grid, b, ia, ir, row, start
      REAL(dp)                                           :: base_weight, gh(3, 3), offset(3), p, &
                                                            radial_weights(nradial), &
                                                            radii(nradial), gr(3, SIZE(centres, 2))
      TYPE(skala_partition_workspace_type)               :: workspace
      TYPE(skala_periodic_partition_type)                :: partition

      CPASSERT(nradial >= 2 .AND. nangular >= 6 .AND. nangular <= 974)
      CPASSERT(ALL(SHAPE(dcentres) == SHAPE(centres)))
      CPASSERT(ALL(SHAPE(dpoints) == [3, SUM(block_sizes)]))
      CPASSERT(ALL(SHAPE(dblock_centres) == [3, SIZE(block_sizes)]))
      CPASSERT(ALL(block_sizes > 0))
      CPASSERT(SIZE(denergy_weights) == SUM(block_sizes))
      CPASSERT(SIZE(ddescriptor_weights) == SUM(block_sizes))
      CPASSERT(ALL(ieee_is_finite(dpoints)))
      CPASSERT(ALL(ieee_is_finite(dblock_centres)))
      CPASSERT(ALL(ieee_is_finite(denergy_weights)))
      CPASSERT(ALL(ieee_is_finite(ddescriptor_weights)))
      CALL build_periodic_atom_image_layout(centres, cell, layout=partition, &
                                            cutoff_radius=skala_periodic_window_radius(cell), radius_scales=.TRUE.)
      angular_grid = get_number_of_lebedev_grid(n=nangular)
      CPASSERT(lebedev_grid(angular_grid)%n == nangular)
      CPASSERT(ALL(lebedev_grid(angular_grid)%w >= 0.0_dp))
      CALL skala_radial_grid(nradial, scale, radii, radial_weights)
      dcentres = 0.0_dp
      dlattice = 0.0_dp
      row = 0
      b = 0
      DO a = group%mepos + 1, SIZE(centres, 2), group%num_pe
         b = b + 1
         CPASSERT(b <= SIZE(block_sizes))
         start = row
         dcentres(:, a) = dcentres(:, a) + dblock_centres(:, b)
         DO ir = 1, nradial
            DO ia = 1, nangular
               offset = radii(ir)*lebedev_grid(angular_grid)%r(:, ia)
               row = row + 1
               CPASSERT(row <= SIZE(denergy_weights))
               base_weight = fourpi*radial_weights(ir)*lebedev_grid(angular_grid)%w(ia)
               dcentres(:, a) = dcentres(:, a) + dpoints(:, row)
               IF (denergy_weights(row) == 0.0_dp) CYCLE
               CALL periodic_atom_image_partition_from_layout(centres(:, a) + offset, partition, a, p, gr, gh, workspace)
               gr(:, a) = gr(:, a) - SUM(gr, DIM=2)
               base_weight = base_weight*denergy_weights(row)
               dcentres = dcentres + base_weight*gr
               dlattice = dlattice + base_weight*gh
            END DO
         END DO
         CPASSERT(row - start == block_sizes(b))
      END DO
      CPASSERT(b == SIZE(block_sizes) .AND. row == SIZE(denergy_weights))
      ! Convert from strain to independent lattice-column derivatives.
      dlattice = MATMUL(dlattice, TRANSPOSE(cell%h_inv))
      CALL group%sum(dcentres)
      CALL group%sum(dlattice)
      CPASSERT(ALL(ieee_is_finite(dcentres)))
      CPASSERT(ALL(ieee_is_finite(dlattice)))
   END SUBROUTINE skala_atom_grid_pullback
END MODULE skala_atom_grid
