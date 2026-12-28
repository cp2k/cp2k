!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Atomic clusters of the RI-RS grid selection and optimisation: Voronoi cell of an atom,
!>        atoms of a cluster and their grid points.
! **************************************************************************************************
MODULE ri_rs_grid_atomic_clusters
   USE atomic_kind_types,               ONLY: get_atomic_kind
   USE cell_types,                      ONLY: cell_type,&
                                              pbc,&
                                              pbc_stable
   USE kinds,                           ONLY: dp
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: bohr
   USE ri_rs_types,                     ONLY: ri_rs_atomic_grid_type
   USE util,                            ONLY: sort
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_grid_atomic_clusters'

   PUBLIC :: collect_cluster_grid_points, atoms_of_ri_rs_cluster, filter_grid_to_voronoi

   ! Automatic cluster: the centre atom with at least 3 neighbours (if the system has as many) and at
   ! most 8 atoms, because the cost of the grid optimization grows steeply with the atoms per cluster.
   INTEGER, PARAMETER :: min_neighbours_automatic_cluster = 3, max_atoms_automatic_cluster = 8
   ! Two atoms are bonded up to this factor times the sum of their covalent radii.
   REAL(KIND=dp), PARAMETER :: bond_length_per_covalent_radii = 1.3_dp
   ! Atoms up to this factor times the distance of the third nearest atom enter together with it.
   REAL(KIND=dp), PARAMETER :: same_distance_factor = 1.01_dp
   ! Atoms at equal distance |R| (12 in an fcc metal) are ordered by |R| - w e·R with this small weight
   ! w and unit vector e, so that the rounding of the coordinates does not decide which 7 are chosen.
   REAL(KIND=dp), PARAMETER :: direction_weight = 1.0E-4_dp, &
                               ordering_direction(3) = [0.48_dp, 0.60_dp, 0.64_dp]

CONTAINS

! **************************************************************************************************
!> \brief Keep atom-relative points inside the Voronoi volume of one atom.
!> \param points Atom-relative source-grid coordinates; unchanged when mask is present.
!> \param icenter_atom Atom in the reference cell whose Voronoi volume is retained.
!> \param particle_set Atoms in the reference cell.
!> \param cell Simulation cell and periodicity.
!> \param mask Optional membership mask.
! **************************************************************************************************
   SUBROUTINE filter_grid_to_voronoi(points, icenter_atom, particle_set, cell, mask)
      REAL(KIND=dp), ALLOCATABLE, INTENT(INOUT)          :: points(:, :)
      INTEGER, INTENT(IN)                                :: icenter_atom
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(cell_type), POINTER                           :: cell
      LOGICAL, INTENT(OUT), OPTIONAL                     :: mask(:)

      CHARACTER(LEN=*), PARAMETER :: routineN = 'filter_grid_to_voronoi'

      INTEGER                                            :: handle, iimage, ipoint, n_keep
      INTEGER, ALLOCATABLE                               :: atom_indices(:), cell_indices(:, :)
      LOGICAL, ALLOCATABLE                               :: keep(:)
      REAL(KIND=dp)                                      :: displacement(3), distance2, max_radius, &
                                                            tolerance
      REAL(KIND=dp), ALLOCATABLE                         :: centers(:, :), filtered_points(:, :)

      CALL timeset(routineN, handle)

      CPASSERT(SIZE(points, 1) == 3)
      ALLOCATE (keep(SIZE(points, 2)), SOURCE=.TRUE.)
      IF (SIZE(points, 2) > 0) THEN
         max_radius = MAXVAL(NORM2(points, DIM=1))
      ELSE
         max_radius = 0.0_dp
      END IF
      CALL atoms_of_ri_rs_cluster(particle_set, cell, icenter_atom, 2.0_dp*max_radius, &
                                  atom_indices, cell_indices, centers)
      DO iimage = 1, SIZE(atom_indices)
         IF (atom_indices(iimage) == icenter_atom .AND. &
             ALL(cell_indices(:, iimage) == 0)) CYCLE
         displacement(:) = centers(:, iimage) - pbc(particle_set(icenter_atom)%r, cell)
         distance2 = SUM(displacement**2)
         tolerance = 32.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, distance2)
         DO ipoint = 1, SIZE(points, 2)
            IF (.NOT. keep(ipoint)) CYCLE
            ! |r_l-R_B|² - |r_l-R_A|² = |R_B-R_A|² - 2(r_l-R_A)·(R_B-R_A).
            IF (2.0_dp*DOT_PRODUCT(points(:, ipoint), displacement) > distance2 + tolerance) THEN
               keep(ipoint) = .FALSE.
            ELSE IF (atom_indices(iimage) < icenter_atom) THEN
               IF (ABS(2.0_dp*DOT_PRODUCT(points(:, ipoint), displacement) - distance2) <= &
                   tolerance) keep(ipoint) = .FALSE.
            END IF
         END DO
      END DO
      IF (PRESENT(mask)) THEN
         CPASSERT(SIZE(mask) == SIZE(keep))
         mask(:) = keep
         CALL timestop(handle)
         RETURN
      END IF
      n_keep = COUNT(keep)
      ALLOCATE (filtered_points(3, n_keep))
      IF (n_keep > 0) filtered_points(:, :) = RESHAPE(PACK(points, SPREAD(keep, 1, 3)), [3, n_keep])
      CALL MOVE_ALLOC(filtered_points, points)

      CALL timestop(handle)

   END SUBROUTINE filter_grid_to_voronoi

! **************************************************************************************************
!> \brief Form a cluster from atom images inside a sphere about a reference atom: all of them, or, for
!>        the automatic cluster, the bonded and nearest ones.
!>
!> Nonperiodic directions have only the zero translation.
!> Every image is identified by its reference-cell atom and integer cell translation. Thus, the
!> same atom can occur more than once in a small periodic cell. The central atom is returned first.
!> The automatic cluster (negative radius) contains the centre atom A and, in order of distance,
!>   - the atoms B bonded to A: |R_B - R_A| <= 1.3 (r_A + r_B) with the covalent radii r_A, r_B,
!>   - in any case the three nearest atoms and all atoms at the same distance as the third one,
!> until it has 8 atoms.
!> \param particle_set Atoms in the reference cell.
!> \param cell Simulation cell and periodicity.
!> \param icenter_atom Central atom in cell (0,0,0).
!> \param radius Cluster radius; a negative value selects the automatic cluster.
!> \param atom_indices Reference-cell atom index for every image.
!> \param cell_indices Integer cell translation for every image.
!> \param centers Cartesian image centres.
! **************************************************************************************************
   SUBROUTINE atoms_of_ri_rs_cluster(particle_set, cell, icenter_atom, radius, atom_indices, &
                                     cell_indices, centers)
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, INTENT(IN)                                :: icenter_atom
      REAL(KIND=dp), INTENT(IN)                          :: radius
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: atom_indices(:)
      INTEGER, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: cell_indices(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), OPTIONAL  :: centers(:, :)

      INTEGER :: iatom, idim, iimage, image(3), image_max(3), image_min(3), image_shift(3), &
         isorted, ix, iy, iz, max_images, ncluster, nimages
      INTEGER, ALLOCATABLE                               :: atom_work(:), cell_work(:, :), order(:)
      REAL(KIND=dp)                                      :: bond_length, center(3), center_atom(3), &
                                                            cluster_radius, delta(3), &
                                                            distance_third_nearest, radius2, &
                                                            tolerance
      REAL(KIND=dp), ALLOCATABLE                         :: center_work(:, :), distance(:)

      cluster_radius = radius
      IF (radius < 0.0_dp) cluster_radius = search_radius_automatic_cluster(particle_set, cell, icenter_atom)
      center_atom(:) = pbc(particle_set(icenter_atom)%r, cell)
      DO idim = 1, 3
         IF (cell%perd(idim) == 1) THEN
            image_max(idim) = CEILING(cluster_radius*NORM2(cell%h_inv(idim, :))) + 1
         ELSE
            image_max(idim) = 0
         END IF
      END DO
      image_min(:) = -image_max(:)
      max_images = SIZE(particle_set)*PRODUCT(image_max - image_min + 1)
      ALLOCATE (atom_work(max_images), cell_work(3, max_images), center_work(3, max_images))
      radius2 = cluster_radius**2
      tolerance = 64.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, radius2)
      nimages = 1
      atom_work(1) = icenter_atom
      cell_work(:, 1) = 0
      center_work(:, 1) = center_atom
      DO iatom = 1, SIZE(particle_set)
         delta(:) = pbc_stable(particle_set(iatom)%r - particle_set(icenter_atom)%r, cell)
         ! δ_i = r_i^w - r_c^w + H s_i; cell labels remain those of the reference-cell atoms.
         image_shift(:) = NINT(MATMUL(cell%h_inv, delta - (pbc(particle_set(iatom)%r, cell) - center_atom)))
         DO iz = image_min(3), image_max(3)
            DO iy = image_min(2), image_max(2)
               DO ix = image_min(1), image_max(1)
                  image(:) = [ix, iy, iz]
                  IF (iatom == icenter_atom .AND. ALL(image == 0)) CYCLE
                  center(:) = delta + MATMUL(cell%hmat, REAL(image, dp))
                  IF (SUM(center**2) > radius2 + tolerance) CYCLE
                  nimages = nimages + 1
                  atom_work(nimages) = iatom
                  cell_work(:, nimages) = image + image_shift
                  center_work(:, nimages) = center_atom + center
               END DO
            END DO
         END DO
      END DO
      IF (radius < 0.0_dp) THEN
         ALLOCATE (distance(nimages), order(nimages))
         ! Distance to the centre atom with the small term that orders atoms at equal distance
         DO iimage = 1, nimages
            delta(:) = center_work(:, iimage) - center_atom
            distance(iimage) = NORM2(delta) - direction_weight*DOT_PRODUCT(ordering_direction, delta)
         END DO
         CALL sort(distance, nimages, order)
         ! The first entries of the sorted list are the centre atom and its nearest neighbours
         ncluster = MIN(1 + min_neighbours_automatic_cluster, nimages)
         distance_third_nearest = distance(ncluster)
         DO isorted = ncluster + 1, nimages
            IF (ncluster == max_atoms_automatic_cluster) EXIT
            bond_length = maximum_bond_length(particle_set, icenter_atom, atom_work(order(isorted)))
            IF (distance(isorted) <= MAX(same_distance_factor*distance_third_nearest, bond_length)) THEN
               ncluster = ncluster + 1
               order(ncluster) = order(isorted)
            END IF
         END DO
         nimages = ncluster
         atom_work(:nimages) = atom_work(order(:nimages))
         cell_work(:, :nimages) = cell_work(:, order(:nimages))
         center_work(:, :nimages) = center_work(:, order(:nimages))
      END IF
      ALLOCATE (atom_indices(nimages), SOURCE=atom_work(:nimages))
      IF (PRESENT(cell_indices)) ALLOCATE (cell_indices(3, nimages), SOURCE=cell_work(:, :nimages))
      IF (PRESENT(centers)) ALLOCATE (centers(3, nimages), SOURCE=center_work(:, :nimages))
   END SUBROUTINE atoms_of_ri_rs_cluster

! **************************************************************************************************
!> \brief Assemble image grids in coordinates relative to the first cluster centre.
!> \param grids Atomic grids indexed by kind (Lebedev) or by atom (optimized).
!> \param grid_indices Grid index for each image, in cluster order.
!> \param centers Positions of the cluster images.
!> \param points All grid points in cluster order.
! **************************************************************************************************
   SUBROUTINE collect_cluster_grid_points(grids, grid_indices, centers, points)
      TYPE(ri_rs_atomic_grid_type), INTENT(IN)           :: grids(:)
      INTEGER, INTENT(IN)                                :: grid_indices(:)
      REAL(KIND=dp), INTENT(IN)                          :: centers(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT)            :: points(:, :)

      INTEGER                                            :: i, igrid, n, offset

      ALLOCATE (points(3, SUM(grids(grid_indices)%npts)))
      offset = 0
      DO i = 1, SIZE(grid_indices)
         igrid = grid_indices(i)
         n = grids(igrid)%npts
         points(:, offset + 1:offset + n) = grids(igrid)%raw_points + SPREAD(centers(:, i) - centers(:, 1), 2, n)
         offset = offset + n
      END DO
   END SUBROUTINE collect_cluster_grid_points

! **************************************************************************************************
!> \brief Radius of a sphere around atom A that contains all atoms that can enter its automatic
!>        cluster: the larger of the longest possible bond of A and 1.01 times the distance of
!>        the third nearest atom.
!>
!> An upper bound of the third smallest distance is enough. It is taken from one image of every
!> other atom and from the images of A at +a_i, -a_i and 2 a_i for every periodic cell vector a_i.
!> A system with fewer than three such distances has no more atoms; the largest one is used.
!> \param particle_set Atoms in the reference cell.
!> \param cell Simulation cell and periodicity.
!> \param icenter_atom Centre atom A of the cluster.
!> \return Radius of the sphere.
! **************************************************************************************************
   FUNCTION search_radius_automatic_cluster(particle_set, cell, icenter_atom) RESULT(radius)
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, INTENT(IN)                                :: icenter_atom
      REAL(KIND=dp)                                      :: radius

      INTEGER                                            :: iatom, idim, ndistances
      INTEGER, ALLOCATABLE                               :: order(:)
      REAL(KIND=dp)                                      :: cell_vector_length
      REAL(KIND=dp), ALLOCATABLE                         :: distance(:)

      ALLOCATE (distance(SIZE(particle_set) + 9), order(SIZE(particle_set) + 9))
      radius = 0.0_dp
      ndistances = 0
      DO iatom = 1, SIZE(particle_set)
         ! Also for A itself: periodic images of A can be bonded to A
         radius = MAX(radius, maximum_bond_length(particle_set, icenter_atom, iatom))
         IF (iatom == icenter_atom) CYCLE
         ndistances = ndistances + 1
         distance(ndistances) = NORM2(pbc_stable(particle_set(iatom)%r - particle_set(icenter_atom)%r, cell))
         IF (distance(ndistances) <= 0.0_dp) THEN
            CPABORT("Two atoms are at the same position")
         END IF
      END DO
      DO idim = 1, 3
         IF (cell%perd(idim) == 0) CYCLE
         ! Images of A at +a_i, -a_i and 2 a_i: enough for min_neighbours_automatic_cluster = 3
         cell_vector_length = NORM2(cell%hmat(:, idim))
         distance(ndistances + 1:ndistances + 3) = [1.0_dp, 1.0_dp, 2.0_dp]*cell_vector_length
         ndistances = ndistances + 3
      END DO
      IF (ndistances == 0) RETURN
      CALL sort(distance(1:ndistances), ndistances, order(1:ndistances))
      radius = MAX(radius, same_distance_factor*distance(MIN(ndistances, min_neighbours_automatic_cluster)))
   END FUNCTION search_radius_automatic_cluster

! **************************************************************************************************
!> \brief 1.3 (r_A + r_B) with the covalent radii of the atoms A and B
!> \param particle_set Atoms in the reference cell.
!> \param iatom Atom A.
!> \param jatom Atom B.
!> \return Largest distance in bohr at which A and B count as bonded (the tabulated radii are in Å).
! **************************************************************************************************
   FUNCTION maximum_bond_length(particle_set, iatom, jatom) RESULT(bond_length)
      TYPE(particle_type), DIMENSION(:), INTENT(IN)      :: particle_set
      INTEGER, INTENT(IN)                                :: iatom, jatom
      REAL(KIND=dp)                                      :: bond_length

      REAL(KIND=dp)                                      :: radius_i, radius_j

      CALL get_atomic_kind(particle_set(iatom)%atomic_kind, rcov=radius_i)
      CALL get_atomic_kind(particle_set(jatom)%atomic_kind, rcov=radius_j)
      bond_length = bond_length_per_covalent_radii*(radius_i + radius_j)*bohr
   END FUNCTION maximum_bond_length

END MODULE ri_rs_grid_atomic_clusters
