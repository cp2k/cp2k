!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Main setup file for RI-RS grids {r_l}.
!> \par History
!>      09.2026 created
! **************************************************************************************************
MODULE ri_rs_grid_setup
   USE auto_ri_types,                   ONLY: auto_ri_type
   USE bibliography,                    ONLY: Tyagi2026b,&
                                              cite_reference
   USE cell_types,                      ONLY: pbc
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE particle_types,                  ONLY: particle_type
   USE ri_rs_grid_optimization,         ONLY: optimize_ri_rs_grid
   USE ri_rs_grid_read_from_file,       ONLY: read_ri_rs_grid_from_file
   USE ri_rs_types,                     ONLY: ri_rs_env
   USE util,                            ONLY: sort
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: setup_ri_rs_grid

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_grid_setup'

CONTAINS

! **************************************************************************************************
!> \brief Get the RI-RS grid points {r_l} (ri_rs%grid_points), either by on-the-fly optimization
!>        or by reading pretabulated atomic grids.
!> \param ri_rs RI-RS settings, cell, atoms and the data of
!>        ri_rs_set_basis_and_parallel_environment; the grid on exit
!> \param auto_ri AUTO_RI basis, used by the optimization of the grid
! **************************************************************************************************
   SUBROUTINE setup_ri_rs_grid(ri_rs, auto_ri)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs
      TYPE(auto_ri_type), INTENT(IN)                     :: auto_ri

      ! every RI-RS method (GW, static COHSEX, RPA, HFX, RT-BSE) builds its grid here
      CALL cite_reference(Tyagi2026b)

      CPASSERT(ASSOCIATED(ri_rs%basis_set_AO))

      IF (ri_rs%use_grid_of_first_geometry) THEN

         ! RI_RS_RPA, later geometries of an MD or optimisation: atomic_grids of the first geometry
         IF (ri_rs%unit_nr > 0) WRITE (ri_rs%unit_nr, '(T2,A)') &
            'RI-RS grid: grid of the first geometry, fixed relative to the atoms'

      ELSE IF (ri_rs%grid_opt%enabled) THEN

         ! Initialize Lebedev grids for every element from CP2K routines and then
         ! optimize the coordinates of these grid points to minimize the RIRS error
         !
         ! [(μν|P) - Σ_l ϕ_μ(r_l) ϕ_ν(r_l) Z_lP^(A)]²
         !
         CALL optimize_ri_rs_grid(ri_rs, auto_ri)

      ELSE

         ! Read pretabulated atom-relative RI-RS grids from the data files
         CALL read_ri_rs_grid_from_file(ri_rs)

      END IF

      ! Move atom-relative grids to their atomic centres and collect the global grid.
      CALL assemble_ri_rs_grid_points(ri_rs)

   END SUBROUTINE setup_ri_rs_grid

! **************************************************************************************************
!> \brief Assemble the global RI-RS grid in spatial atom order from atom-relative grids, and store
!>        for every grid point its atom, its offset from the atom and its index in input atom order
!>        (ri_rs%grid_point_atom, grid_point_offset, grid_point_input_order).
!>        The Cartesian grid points r_l go to ri_rs%grid_points, indexed (direction, l).
!> \param ri_rs RI-RS environment with the atom-relative grids
! **************************************************************************************************
   SUBROUTINE assemble_ri_rs_grid_points(ri_rs)
      TYPE(ri_rs_env), INTENT(INOUT), TARGET             :: ri_rs

      CHARACTER(LEN=*), PARAMETER :: routineN = 'assemble_ri_rs_grid_points'

      INTEGER                                            :: atom_grid_end, atom_grid_start, &
                                                            first_in_input_order, handle, iatom, &
                                                            igrid_point, ilayout, natom
      INTEGER, ALLOCATABLE                               :: atom_grid_offsets(:), atom_order(:)
      REAL(KIND=dp)                                      :: atom_center(3)

      CALL timeset(routineN, handle)

      CPASSERT(ALLOCATED(ri_rs%atomic_grids))
      natom = ri_rs%n_atom
      CALL spatial_atom_order(ri_rs%particle_set, atom_order)

      ALLOCATE (ri_rs%grid_atom_boundaries(natom + 1), atom_grid_offsets(natom))
      ri_rs%n_grid_points = 0
      DO ilayout = 1, natom
         iatom = atom_order(ilayout)
         atom_grid_offsets(iatom) = ri_rs%n_grid_points + 1
         ri_rs%grid_atom_boundaries(ilayout) = ri_rs%n_grid_points + 1
         ri_rs%n_grid_points = ri_rs%n_grid_points + &
                               ri_rs%atomic_grids(iatom)%npts
      END DO
      ri_rs%grid_atom_boundaries(natom + 1) = ri_rs%n_grid_points + 1
      IF (ALLOCATED(ri_rs%grid_atom_order)) DEALLOCATE (ri_rs%grid_atom_order)
      ALLOCATE (ri_rs%grid_atom_order, SOURCE=atom_order)

      IF (ri_rs%unit_nr > 0 .AND. .NOT. ri_rs%grid_opt%enabled) THEN
         WRITE (ri_rs%unit_nr, FMT="(T2,A,T69,I12)") &
            'Total grid points used for RI-RS:', ri_rs%n_grid_points
         WRITE (ri_rs%unit_nr, "(A)") ' '
      END IF

      IF (ALLOCATED(ri_rs%grid_points)) DEALLOCATE (ri_rs%grid_points)
      ALLOCATE (ri_rs%grid_points(3, ri_rs%n_grid_points))
      IF (ALLOCATED(ri_rs%grid_point_atom)) DEALLOCATE (ri_rs%grid_point_atom)
      IF (ALLOCATED(ri_rs%grid_point_offset)) DEALLOCATE (ri_rs%grid_point_offset)
      IF (ALLOCATED(ri_rs%grid_point_input_order)) THEN
         DEALLOCATE (ri_rs%grid_point_input_order)
      END IF
      ALLOCATE (ri_rs%grid_point_atom(ri_rs%n_grid_points), &
                ri_rs%grid_point_offset(3, ri_rs%n_grid_points), &
                ri_rs%grid_point_input_order(ri_rs%n_grid_points))
      first_in_input_order = 1
      DO iatom = 1, natom
         DO igrid_point = 1, ri_rs%atomic_grids(iatom)%npts
            ri_rs%grid_point_input_order(atom_grid_offsets(iatom) + igrid_point - 1) = &
               first_in_input_order + igrid_point - 1
         END DO
         first_in_input_order = first_in_input_order + ri_rs%atomic_grids(iatom)%npts
      END DO
      !$OMP PARALLEL DO DEFAULT(NONE) &
      !$OMP SHARED(atom_grid_offsets, ri_rs, natom) &
      !$OMP PRIVATE(iatom, igrid_point, atom_center, atom_grid_start, atom_grid_end) &
      !$OMP SCHEDULE(DYNAMIC, 1)
      DO iatom = 1, natom
         atom_center(:) = ri_rs%particle_set(iatom)%r(:)
         atom_grid_start = atom_grid_offsets(iatom)
         atom_grid_end = atom_grid_start + ri_rs%atomic_grids(iatom)%npts - 1
         ri_rs%grid_point_atom(atom_grid_start:atom_grid_end) = iatom
         ri_rs%grid_point_offset(:, atom_grid_start:atom_grid_end) = &
            ri_rs%atomic_grids(iatom)%raw_points

         ri_rs%grid_points(1, atom_grid_start:atom_grid_end) = &
            ri_rs%atomic_grids(iatom)%raw_points(1, :) + atom_center(1)
         ri_rs%grid_points(2, atom_grid_start:atom_grid_end) = &
            ri_rs%atomic_grids(iatom)%raw_points(2, :) + atom_center(2)
         ri_rs%grid_points(3, atom_grid_start:atom_grid_end) = &
            ri_rs%atomic_grids(iatom)%raw_points(3, :) + atom_center(3)
         DO igrid_point = atom_grid_start, atom_grid_end
            ri_rs%grid_points(:, igrid_point) = &
               pbc(ri_rs%grid_points(:, igrid_point), ri_rs%cell)
         END DO
      END DO
      !$OMP END PARALLEL DO

      CALL timestop(handle)

   END SUBROUTINE assemble_ri_rs_grid_points

! **************************************************************************************************
!> \brief Order atoms by a three-dimensional Morton code so consecutive grid runs remain local.
!> \param particle_set ...
!> \param order ...
! **************************************************************************************************
   SUBROUTINE spatial_atom_order(particle_set, order)
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: order

      CHARACTER(LEN=*), PARAMETER :: routineN = 'spatial_atom_order'
      INTEGER, PARAMETER                                 :: nbits = 21

      INTEGER                                            :: handle, iatom, idimension, natom
      INTEGER(KIND=int_8)                                :: cmax, integer_coordinate(3), m1, m2, m3
      INTEGER(KIND=int_8), ALLOCATABLE                   :: morton_code(:)
      REAL(KIND=dp)                                      :: hi(3), lo(3), span(3)

      CALL timeset(routineN, handle)

      natom = SIZE(particle_set)
      ALLOCATE (order(natom), morton_code(natom))
      cmax = ISHFT(1_int_8, nbits) - 1_int_8

      lo(:) = HUGE(1.0_dp)
      hi(:) = -HUGE(1.0_dp)
      DO iatom = 1, natom
         DO idimension = 1, 3
            lo(idimension) = MIN(lo(idimension), particle_set(iatom)%r(idimension))
            hi(idimension) = MAX(hi(idimension), particle_set(iatom)%r(idimension))
         END DO
      END DO
      span(:) = hi(:) - lo(:)
      DO idimension = 1, 3
         IF (span(idimension) <= 0.0_dp) span(idimension) = 1.0_dp
      END DO

      DO iatom = 1, natom
         DO idimension = 1, 3
            integer_coordinate(idimension) = &
               INT(((particle_set(iatom)%r(idimension) - lo(idimension))/span(idimension))* &
                   REAL(cmax, dp), int_8)
            integer_coordinate(idimension) = &
               MIN(cmax, MAX(0_int_8, integer_coordinate(idimension)))
         END DO
         CALL morton_split3(integer_coordinate(1), m1)
         CALL morton_split3(integer_coordinate(2), m2)
         CALL morton_split3(integer_coordinate(3), m3)
         morton_code(iatom) = IOR(IOR(m1, ISHFT(m2, 1)), ISHFT(m3, 2))
      END DO

      CALL sort(morton_code, natom, order)
      DEALLOCATE (morton_code)

      CALL timestop(handle)

   END SUBROUTINE spatial_atom_order

! **************************************************************************************************
!> \brief Spread the low 21 bits of an integer over every third bit of a Morton code.
!> \param input_integer ...
!> \param spread_integer ...
! **************************************************************************************************
   SUBROUTINE morton_split3(input_integer, spread_integer)
      INTEGER(KIND=int_8), INTENT(IN)                    :: input_integer
      INTEGER(KIND=int_8), INTENT(OUT)                   :: spread_integer

      spread_integer = IAND(input_integer, INT(z'1FFFFF', int_8))
      spread_integer = IAND(IOR(spread_integer, ISHFT(spread_integer, 32)), &
                            INT(z'1F00000000FFFF', int_8))
      spread_integer = IAND(IOR(spread_integer, ISHFT(spread_integer, 16)), &
                            INT(z'1F0000FF0000FF', int_8))
      spread_integer = IAND(IOR(spread_integer, ISHFT(spread_integer, 8)), &
                            INT(z'100F00F00F00F00F', int_8))
      spread_integer = IAND(IOR(spread_integer, ISHFT(spread_integer, 4)), &
                            INT(z'10C30C30C30C30C3', int_8))
      spread_integer = IAND(IOR(spread_integer, ISHFT(spread_integer, 2)), &
                            INT(z'1249249249249249', int_8))
   END SUBROUTINE morton_split3

END MODULE ri_rs_grid_setup
