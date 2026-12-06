!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Integration grid, AO images and radial tables for the periodic RI-RS integrals d_lP(R).
!> \author Jan Wilhelm
! **************************************************************************************************
MODULE ri_rs_kp_types
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE kinds,                           ONLY: dp
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ri_rs_kp_types'

   PUBLIC :: analytic_pair_type, ao_image_type, block_class_cache_type, l_block_partition_type, &
             radial_interpolation_type, space_group_type, &
             uniform_settings_type

   TYPE uniform_settings_type
      REAL(dp)                          :: accuracy = 0.0_dp, &
                                           spacing = 0.0_dp, padding = 0.0_dp, &
                                           l_block_edge = 0.0_dp
      INTEGER                           :: counts(3) = 0, subdivisions(3) = 0
      REAL(dp)                          :: lower(3) = 0.0_dp, &
                                           origin(3) = 0.0_dp, &
                                           step(3, 3) = 0.0_dp, &
                                           weight = 0.0_dp
   END TYPE uniform_settings_type

   TYPE l_block_partition_type
      INTEGER                           :: nblocks = 0
      INTEGER, ALLOCATABLE              :: first(:), indices(:)
      REAL(dp), ALLOCATABLE             :: lower(:, :), upper(:, :)
   END TYPE l_block_partition_type

   ! Values of atom-centred functions at r - R_A - hT on the points of one class of cell-aligned
   ! quadrature blocks: the RI potentials V_P (with point bounds) or the AO values phi_mu. A block
   ! shifted by the lattice vector hT' gives the same values at U = T - T', so all lattice copies
   ! of the class share them. Slots are indexed by (U, A).
   TYPE block_class_cache_type
      INTEGER                           :: block_class = -1, n_slots = 0, n_used = 0
      INTEGER, ALLOCATABLE              :: keys(:, :), slot(:, :, :, :)
      LOGICAL, ALLOCATABLE              :: evaluated(:, :)
      REAL(dp), ALLOCATABLE             :: point_bound(:, :), values(:, :, :)
   END TYPE block_class_cache_type

   TYPE ao_image_type
      TYPE(gto_basis_set_type), POINTER :: basis => NULL()
      ! Atom A and cell R of the image, centred at R_A + hR.
      INTEGER                           :: atom = 0, cell(3) = 0
      REAL(dp)                          :: center(3) = 0.0_dp
      REAL(dp)                          :: bound = 0.0_dp, decay = 0.0_dp
      REAL(dp), ALLOCATABLE             :: primary(:, :)
      INTEGER, ALLOCATABLE              :: primary_l(:)
      REAL(dp), ALLOCATABLE             :: envelope_exponents(:), &
                                           radial_envelope(:, :)
   END TYPE ao_image_type

   ! Unique AO pair (a 0, b S') of the analytic d_lP: segments, i.e. image cells R with points r_l
   ! shared by the images (a, R) and (b, R+S'), their rows, screening data
   ! (bounding spheres, largest AO values, bound weights, primitive-pair envelopes) and the
   ! candidate integral blocks (c, T') of this rank, block_list(1:4, i) = (c, T'). seg_n_rows is the number
   ! of shared grid rows of each segment.
   TYPE analytic_pair_type
      INTEGER                           :: atom_a = 0, atom_b = 0, cell(3) = 0, &
                                           n_a = 0, n_b = 0, n_seg = 0, n_block = 0
      REAL(dp)                          :: fac = 0.0_dp
      INTEGER, ALLOCATABLE              :: block_list(:, :), seg_cell(:, :), seg_image(:, :), seg_n_rows(:)
      REAL(dp), ALLOCATABLE             :: amax_a(:, :), amax_b(:, :), pair_envelope(:, :), seg_amax(:), &
                                           seg_center(:, :), seg_radius(:), seg_weight(:)
   END TYPE analytic_pair_type

   ! Space group of the crystal for the analytic d_lP. Operation g maps atom a to atom
   ! atom_map(a, g) in cell atom_cell(:, a, g), lattice vectors with the integer matrix
   ! frac_rot(:, :, g) and the real solid harmonics of angular momentum l with sph_rot(:, :, l, g).
   ! is_pure_translation(g): frac_rot(:, :, g) is the unit matrix, the functions keep their orientation.
   ! A block (a 0, b S'|c T') is coded as one integer; cell components lie in [-cell_range, cell_range].
   TYPE space_group_type
      INTEGER                           :: n_op = 0, n_atom = 0, cell_range = 0, identity = 0
      INTEGER, ALLOCATABLE              :: atom_map(:, :), atom_cell(:, :, :), frac_rot(:, :, :)
      LOGICAL, ALLOCATABLE              :: is_pure_translation(:)
      REAL(dp), ALLOCATABLE             :: sph_rot(:, :, :, :)
   END TYPE space_group_type

   ! Per-atom interpolation tables for the erfc kernel.
   TYPE radial_interpolation_type
      REAL(dp), ALLOCATABLE             :: short_abscissae(:)
      REAL(dp), ALLOCATABLE             :: coefficients(:, :), &
                                           series(:, :, :), &
                                           short_series(:, :, :), &
                                           short_moments(:, :, :, :)
      ! Radial value and derivative, indexed (2, primitive/angular channel,
      ! squared-radius index).
      REAL(dp), ALLOCATABLE             :: mesh_moments(:, :, :)
      INTEGER, ALLOCATABLE              :: mesh_first(:, :), &
                                           spherical_mesh_first(:, :)
      ! An optional exact factorization of primitive Cartesian rows through
      ! spherical RI functions.
      REAL(dp), ALLOCATABLE             :: spherical_selection(:, :), &
                                           spherical_angular(:, :, :, :), &
                                           spherical_primitive(:, :, :)
      LOGICAL                           :: spherical_factorized = .FALSE.
      REAL(dp)                          :: mesh_spacing = 0.0_dp, &
                                           mesh_offset = 0.0_dp, &
                                           mesh_exponent = 0.0_dp
      REAL(dp)                          :: attenuation = 0.0_dp
      ! Bound on all |V_P(r)| of the atom on radial intervals, indexed from r = 0.
      REAL(dp), ALLOCATABLE             :: short_bounds(:)
   END TYPE radial_interpolation_type

END MODULE ri_rs_kp_types
