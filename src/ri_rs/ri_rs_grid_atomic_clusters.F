!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Atomic clusters of the RI-RS grid selection and optimisation: Voronoi cell of an atom,
!>        atoms of a cluster and their grid points.
! **************************************************************************************************
MODULE ri_rs_grid_atomic_clusters
   USE cell_types,                      ONLY: cell_type,&
                                              pbc,&
                                              pbc_stable
   USE kinds,                           ONLY: dp
   USE particle_types,                  ONLY: particle_type
   USE ri_rs_types,                     ONLY: ri_rs_atomic_grid_type
   USE util,                            ONLY: sort
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_grid_atomic_clusters'

   PUBLIC :: collect_cluster_grid_points, atoms_of_ri_rs_cluster, filter_grid_to_voronoi

   ! Automatic cluster radius in units of the nearest interatomic distance.
   REAL(KIND=dp), PARAMETER :: cluster_radius_per_nearest = 1.4_dp
   ! Maximum number of atoms, centre atom included, of an automatic cluster beyond the first shell;
   ! equidistant atoms (relative tolerance) form one shell that enters completely or not at all.
   INTEGER, PARAMETER :: max_atoms_automatic_cluster = 8
   REAL(KIND=dp), PARAMETER :: shell_distance_tolerance = 1.0E-3_dp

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
!> \brief Form a cluster from all atom images inside a sphere about a reference atom.
!>
!> Nonperiodic directions have only the zero translation.
!> Every image is identified by its reference-cell atom and integer cell translation. Thus, the
!> same atom can occur more than once in a small periodic cell. The central atom is returned first;
!> the remaining images follow in atom-major, relative-image-minor order.
!> The automatic cluster (negative radius) takes the centre atom, its whole first shell of nearest
!> neighbors, and further whole shells within 1.4 times the nearest-neighbor distance (for atoms
!> other than H measured to the nearest atom other than H) in order of distance as long as the
!> cluster has at most max_atoms_automatic_cluster atoms. With max_atoms > 0, all shells, also the first
!> one, enter only as long as the cluster has at most max_atoms atoms; max_atoms = 1: the centre atom alone.
!> A shell of equidistant images is never split.
!> \param particle_set Atoms in the reference cell.
!> \param cell Simulation cell and periodicity.
!> \param icenter_atom Central atom in cell (0,0,0).
!> \param radius Cluster radius; a negative value selects the automatic cluster.
!> \param atom_indices Reference-cell atom index for every image.
!> \param cell_indices Integer cell translation for every image.
!> \param centers Cartesian image centres.
!> \param effective_radius Resolved nonnegative radius, in internal length units.
!> \param max_atoms Largest number of atoms of the automatic cluster; negative: the default limit.
! **************************************************************************************************
   SUBROUTINE atoms_of_ri_rs_cluster(particle_set, cell, icenter_atom, radius, atom_indices, &
                                     cell_indices, centers, effective_radius, max_atoms)
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, INTENT(IN)                                :: icenter_atom
      REAL(KIND=dp), INTENT(IN)                          :: radius
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: atom_indices(:)
      INTEGER, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: cell_indices(:, :)
      REAL(KIND=dp), ALLOCATABLE, INTENT(OUT), OPTIONAL  :: centers(:, :)
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: effective_radius
      INTEGER, INTENT(IN), OPTIONAL                      :: max_atoms

      INTEGER :: iatom, idim, iimage, image(3), image_max(3), image_min(3), image_shift(3), &
         ishell_first, ishell_last, ix, iy, iz, max_atoms_all_shells, max_images, nimages
      INTEGER, ALLOCATABLE                               :: atom_work(:), cell_work(:, :), order(:)
      LOGICAL, ALLOCATABLE                               :: in_cluster(:)
      REAL(KIND=dp)                                      :: center(3), center_atom(3), &
                                                            cluster_radius, delta(3), radius2, &
                                                            tolerance
      REAL(KIND=dp), ALLOCATABLE                         :: center_work(:, :), distance(:)

      cluster_radius = radius
      IF (radius < 0.0_dp) cluster_radius = automatic_cluster_radius(particle_set, cell, icenter_atom)
      IF (PRESENT(effective_radius)) effective_radius = cluster_radius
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
         ! Sorted distances d_1 = 0 (centre) <= d_2 <= ...; a shell is a run of distances within
         ! the tolerance of its first one. Without max_atoms, the first shell always enters; further shells are
         ! added while the cluster has at most max_atoms_automatic_cluster atoms.
         max_atoms_all_shells = 0
         IF (PRESENT(max_atoms)) max_atoms_all_shells = max_atoms
         ALLOCATE (distance(nimages), order(nimages), in_cluster(nimages))
         DO iimage = 1, nimages
            distance(iimage) = NORM2(center_work(:, iimage) - center_atom)
         END DO
         CALL sort(distance, nimages, order)
         in_cluster(:) = .FALSE.
         in_cluster(order(1)) = .TRUE.
         cluster_radius = 0.0_dp
         ishell_first = 2
         DO WHILE (ishell_first <= nimages)
            ishell_last = ishell_first
            DO WHILE (ishell_last < nimages)
               IF (distance(ishell_last + 1) - distance(ishell_first) > &
                   shell_distance_tolerance*distance(ishell_first)) EXIT
               ishell_last = ishell_last + 1
            END DO
            IF (max_atoms_all_shells > 0) THEN
               IF (ishell_last > max_atoms_all_shells) EXIT
            ELSE
               IF (ishell_first > 2 .AND. ishell_last > max_atoms_automatic_cluster) EXIT
            END IF
            in_cluster(order(ishell_first:ishell_last)) = .TRUE.
            cluster_radius = distance(ishell_last)
            ishell_first = ishell_last + 1
         END DO
         IF (PRESENT(effective_radius)) effective_radius = cluster_radius
         nimages = COUNT(in_cluster)
         atom_work(:nimages) = PACK(atom_work(:SIZE(in_cluster)), in_cluster)
         DO idim = 1, 3
            cell_work(idim, :nimages) = PACK(cell_work(idim, :SIZE(in_cluster)), in_cluster)
            center_work(idim, :nimages) = PACK(center_work(idim, :SIZE(in_cluster)), in_cluster)
         END DO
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
!> \brief Resolve radius_A = 1.4 min_(B,T)!=(A,0) |R_B + T - R_A|, or zero for an isolated atom.
!>        For a centre atom A other than hydrogen, hydrogen atoms B are left out of the minimum
!>        when the system contains another atom that is not hydrogen.
!>
!> A wrapped interatomic displacement or a periodic cell vector supplies an upper bound on the
!> nearest distance. Reciprocal-cell bounds enumerate every image inside that sphere, including
!> for skewed cells. Only the central image is excluded; coincident distinct atoms are invalid.
!> \param particle_set ...
!> \param cell ...
!> \param icenter_atom ...
!> \return ...
! **************************************************************************************************
   FUNCTION automatic_cluster_radius(particle_set, cell, icenter_atom) RESULT(radius)
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, INTENT(IN)                                :: icenter_atom
      REAL(KIND=dp)                                      :: radius

      INTEGER                                            :: iatom, idim, image_max(3), ix, iy, iz
      LOGICAL                                            :: skip_hydrogen
      REAL(KIND=dp)                                      :: delta(3), distance2, nearest2, upper2
      LOGICAL, DIMENSION(SIZE(particle_set))             :: is_hydrogen

      CPASSERT(ASSOCIATED(particle_set))
      CPASSERT(ASSOCIATED(cell))
      CPASSERT(icenter_atom >= 1 .AND. icenter_atom <= SIZE(particle_set))
      IF (SIZE(particle_set) == 1 .AND. ALL(cell%perd == 0)) THEN
         radius = 0.0_dp
         RETURN
      END IF
      ! The radius is 1.4 times the distance to the nearest atom, so the cluster holds the direct
      ! neighbours. A centre atom other than H measures this distance to the nearest atom other than H:
      ! a surface Si atom with H at 1.48 Angstrom would otherwise get a radius of 2.07 Angstrom, a
      ! cluster of its H atoms only, and lose its Si neighbours at 2.35 Angstrom (G0W0 gap of Si45H56
      ! 351 meV off). H atoms keep the distance to their bonding partner.
      DO iatom = 1, SIZE(particle_set)
         is_hydrogen(iatom) = TRIM(particle_set(iatom)%atomic_kind%element_symbol) == "H"
      END DO
      skip_hydrogen = .NOT. is_hydrogen(icenter_atom) .AND. (ANY(cell%perd == 1) .OR. COUNT(.NOT. is_hydrogen) > 1)
      upper2 = HUGE(1.0_dp)
      DO idim = 1, 3
         IF (cell%perd(idim) == 1) upper2 = MIN(upper2, SUM(cell%hmat(:, idim)**2))
      END DO
      DO iatom = 1, SIZE(particle_set)
         IF (iatom == icenter_atom) CYCLE
         IF (skip_hydrogen .AND. is_hydrogen(iatom)) CYCLE
         delta = pbc_stable(particle_set(iatom)%r - particle_set(icenter_atom)%r, cell)
         upper2 = MIN(upper2, SUM(delta**2))
      END DO
      DO idim = 1, 3
         image_max(idim) = 0
         IF (cell%perd(idim) == 1) THEN
            image_max(idim) = CEILING(SQRT(upper2)*NORM2(cell%h_inv(idim, :))) + 1
         END IF
      END DO
      nearest2 = upper2
      DO iatom = 1, SIZE(particle_set)
         IF (skip_hydrogen .AND. is_hydrogen(iatom)) CYCLE
         delta = pbc_stable(particle_set(iatom)%r - particle_set(icenter_atom)%r, cell)
         DO iz = -image_max(3), image_max(3)
            DO iy = -image_max(2), image_max(2)
               DO ix = -image_max(1), image_max(1)
                  IF (iatom == icenter_atom .AND. ix == 0 .AND. iy == 0 .AND. iz == 0) CYCLE
                  distance2 = SUM((delta + MATMUL(cell%hmat, REAL([ix, iy, iz], dp)))**2)
                  nearest2 = MIN(nearest2, distance2)
               END DO
            END DO
         END DO
      END DO
      IF (nearest2 <= 0.0_dp) THEN
         CPABORT("Automatic RI-RS cluster radius requires distinct atomic positions")
      END IF
      radius = cluster_radius_per_nearest*SQRT(nearest2)
   END FUNCTION automatic_cluster_radius

END MODULE ri_rs_grid_atomic_clusters
