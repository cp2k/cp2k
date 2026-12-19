!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

PROGRAM skala_periodic_partition_unittest
   USE cell_types,                      ONLY: cell_type
   USE kinds,                           ONLY: dp
   USE libcp2k,                         ONLY: cp2k_finalize,&
                                              cp2k_init
   USE mathconstants,                   ONLY: fourpi,&
                                              pi
   USE mathlib,                         ONLY: det_3x3,&
                                              inv_3x3
   USE skala_periodic_partition,        ONLY: atom_window_multiplier,&
                                              build_periodic_atom_image_layout,&
                                              periodic_atom_image_partition_from_layout,&
                                              skala_periodic_partition_type

   IMPLICIT NONE
   TYPE(cell_type), POINTER :: cell, perturbed, basis_cell
   TYPE(skala_periodic_partition_type) :: layout, ref_layout
   REAL(dp) :: atoms(3, 2), trial(3, 2), hmat(3, 3), hmat_big(3, 3), point(3), shifted(3)
   REAL(dp) :: atoms_n(3, 13), datom_aw(3, 13), datom_ref(3, 13), dstrain_aw(3, 3), dstrain_ref(3, 3)
   REAL(dp) :: value, ref_value, plus, minus, direct, total, datom(3, 2), dstrain(3, 3), mu
   REAL(dp) :: unity_error, derivative_error, translation_error, invariance_error, atom_window_error
   REAL(dp), ALLOCATABLE :: cutoff_radius
   REAL(dp), PARAMETER :: h = 2.e-6_dp
   INTEGER :: mask, periodicity(3), a, d, j, k, l, TARGET, sample, variant, unimodular(3, 3, 4), natoms

   CALL cp2k_init()
   ALLOCATE (cell, perturbed, basis_cell)
   hmat = RESHAPE([4.0_dp, 0.1_dp, 0.2_dp, 0.7_dp, 5.0_dp, 0.3_dp, -0.2_dp, 0.4_dp, 6.0_dp], [3, 3])
   atoms(:, 1) = [0.2_dp, 0.3_dp, -0.1_dp]
   atoms(:, 2) = [1.8_dp, 2.2_dp, 1.3_dp]
   unity_error = 0.0_dp
   derivative_error = 0.0_dp
   translation_error = 0.0_dp
   invariance_error = 0.0_dp
   unimodular(:, :, 1) = RESHAPE([1, 0, 0, 0, 1, 1, 0, 0, 1], [3, 3])
   unimodular(:, :, 2) = RESHAPE([1, 0, 0, 1, 1, 0, 0, 0, 1], [3, 3])
   unimodular(:, :, 3) = RESHAPE([1, 1, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   unimodular(:, :, 4) = RESHAPE([-1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   DO mask = 0, 8
      IF (ALLOCATED(cutoff_radius)) DEALLOCATE (cutoff_radius)
      periodicity = [MERGE(1, 0, BTEST(mask, 0)), MERGE(1, 0, BTEST(mask, 1)), MERGE(1, 0, BTEST(mask, 2))]
      IF (mask == 8) THEN
         ! Also differentiate the fixed Cartesian support used by augmented GAPW_XC.
         periodicity = 1
         cutoff_radius = 8.5_dp
      END IF
      cell%hmat = hmat
      cell%h_inv = inv_3x3(hmat)
      cell%perd = periodicity
      perturbed%perd = periodicity
      CALL build_periodic_atom_image_layout(atoms, cell, 1, layout, TARGET, cutoff_radius)
      DO sample = 1, 3
         point = [1.1_dp, 1.3_dp, 1.7_dp]
         IF (sample == 2) point = MATMUL(hmat, [0.5_dp, 0.2_dp, 0.1_dp])
         IF (sample == 3) point = MATMUL(hmat, [1.5_dp, 0.2_dp, 0.1_dp]) + atoms(:, 1)
         CALL periodic_atom_image_partition_from_layout(point, layout, TARGET, value, datom, dstrain)
         CALL periodic_atom_image_partition(point, atoms, cell, 1, direct)
         IF (ABS(direct - value) > 2.e-14_dp) ERROR STOP 'Cached partition changed the value'
         IF (mask == 0) THEN
            mu = (NORM2(point - atoms(:, 1)) - NORM2(point - atoms(:, 2)))/NORM2(atoms(:, 1) - atoms(:, 2))
            DO j = 1, 3
               mu = 1.5_dp*mu - 0.5_dp*mu**3
            END DO
            IF (ABS(value - 0.5_dp*(1.0_dp - mu)) > 2.e-14_dp) ERROR STOP 'Nonperiodic Becke weight changed'
            IF (MAXVAL(ABS(dstrain)) > 2.e-14_dp) ERROR STOP 'Molecular partition has an image-strain response'
         END IF
         total = 0.0_dp
         DO a = 1, 2
            DO l = -3*periodicity(3), 3*periodicity(3)
               DO k = -3*periodicity(2), 3*periodicity(2)
                  DO j = -3*periodicity(1), 3*periodicity(1)
                     shifted = point - MATMUL(hmat, REAL([j, k, l], dp))
                     CALL periodic_atom_image_partition(shifted, atoms, cell, a, direct)
                     total = total + direct
                  END DO
               END DO
            END DO
         END DO
         unity_error = MAX(unity_error, ABS(total - 1.0_dp))
         trial = atoms
         trial(:, 2) = atoms(:, 2) + MATMUL(hmat, REAL([1, -1, 2]*periodicity, dp))
         CALL periodic_atom_image_partition(point, trial, cell, 1, direct)
         translation_error = MAX(translation_error, ABS(direct - value))
         DO a = 1, 2
            DO d = 1, 3
               trial = atoms
               trial(d, a) = atoms(d, a) + h
               CALL periodic_atom_image_partition(point, trial, cell, 1, plus)
               trial(d, a) = atoms(d, a) - h
               CALL periodic_atom_image_partition(point, trial, cell, 1, minus)
               derivative_error = MAX(derivative_error, ABS((plus - minus)/(2*h) - datom(d, a)))
            END DO
         END DO
         DO d = 1, 3
            DO j = 1, 3
               perturbed%hmat = hmat
               perturbed%hmat(d, :) = hmat(d, :) + h*hmat(j, :)
               perturbed%h_inv = inv_3x3(perturbed%hmat)
               CALL periodic_atom_image_partition(point, atoms, perturbed, 1, plus)
               perturbed%hmat(d, :) = hmat(d, :) - h*hmat(j, :)
               perturbed%h_inv = inv_3x3(perturbed%hmat)
               CALL periodic_atom_image_partition(point, atoms, perturbed, 1, minus)
               derivative_error = MAX(derivative_error, ABS((plus - minus)/(2*h) - dstrain(d, j)))
            END DO
         END DO
      END DO
   END DO
   ! Basis invariance of the Cartesian window for 3D, slab and wire periodicity.
   cutoff_radius = 8.5_dp
   DO mask = 0, 2
      SELECT CASE (mask)
      CASE (0)
         periodicity = [1, 1, 1]
      CASE (1)
         periodicity = [1, 1, 0]
      CASE (2)
         periodicity = [1, 0, 0]
      END SELECT
      cell%perd = periodicity
      basis_cell%perd = periodicity
      DO sample = 1, 3
         point = [1.1_dp, 1.3_dp, 1.7_dp]
         IF (sample == 2) point = MATMUL(hmat, [0.5_dp, 0.2_dp, 0.1_dp])
         IF (sample == 3) point = MATMUL(hmat, [1.5_dp, 0.2_dp, 0.1_dp]) + atoms(:, 1)
         cell%hmat = hmat
         cell%h_inv = inv_3x3(hmat)
         CALL periodic_atom_image_partition(point, atoms, cell, 1, direct)
         DO variant = 1, 4
            IF (mask == 0 .AND. variant == 4) CYCLE
            IF (mask == 1 .AND. variant == 1) CYCLE
            IF (mask == 2 .AND. variant /= 4) CYCLE
            basis_cell%hmat = MATMUL(hmat, REAL(unimodular(:, :, variant), dp))
            basis_cell%h_inv = inv_3x3(basis_cell%hmat)
            CALL periodic_atom_image_partition(point, atoms, basis_cell, 1, plus)
            invariance_error = MAX(invariance_error, ABS(plus - direct))
         END DO
      END DO
   END DO
   ! Atom-count dependent window: must match the explicit tier radius and response.
   atom_window_error = 0.0_dp
   DO mask = 0, 2
      SELECT CASE (mask)
      CASE (0)
         periodicity = [1, 1, 1]
      CASE (1)
         periodicity = [1, 1, 0]
      CASE (2)
         periodicity = [1, 0, 0]
      END SELECT
      cell%hmat = hmat
      cell%h_inv = inv_3x3(hmat)
      cell%perd = periodicity
      DO natoms = 1, 13
         CALL make_atom_grid(natoms, hmat, atoms_n)
         CALL build_periodic_atom_image_layout(atoms_n(:, 1:natoms), cell, 1, layout, TARGET, &
                                               atom_window=.TRUE.)
         CALL build_periodic_atom_image_layout(atoms_n(:, 1:natoms), cell, 1, ref_layout, TARGET, &
                                               cutoff_radius=expected_atom_window_radius(cell, natoms), &
                                               radius_scales=.TRUE.)
         point = [1.1_dp, 1.3_dp, 1.7_dp]
         CALL periodic_atom_image_partition_from_layout(point, layout, TARGET, value, &
                                                        datom_aw(:, 1:natoms), dstrain_aw)
         CALL periodic_atom_image_partition_from_layout(point, ref_layout, TARGET, ref_value, &
                                                        datom_ref(:, 1:natoms), dstrain_ref)
         atom_window_error = MAX(atom_window_error, ABS(value - ref_value))
         atom_window_error = MAX(atom_window_error, &
                                 MAXVAL(ABS(datom_aw(:, 1:natoms) - datom_ref(:, 1:natoms))))
         atom_window_error = MAX(atom_window_error, MAXVAL(ABS(dstrain_aw - dstrain_ref)))
      END DO
   END DO
   ! Exercise the 3R and 2R tiers on enlarged cells.
   DO variant = 1, 2
      IF (variant == 1) THEN
         hmat_big = 5.0_dp*hmat
      ELSE
         hmat_big = 7.0_dp*hmat
      END IF
      cell%hmat = hmat_big
      cell%h_inv = inv_3x3(hmat_big)
      cell%perd = 1
      DO natoms = 1, 12
         IF (natoms /= 1 .AND. natoms /= 4 .AND. natoms /= 8 .AND. natoms /= 12) CYCLE
         CALL make_atom_grid(natoms, hmat_big, atoms_n)
         CALL build_periodic_atom_image_layout(atoms_n(:, 1:natoms), cell, 1, layout, TARGET, &
                                               atom_window=.TRUE.)
         CALL build_periodic_atom_image_layout(atoms_n(:, 1:natoms), cell, 1, ref_layout, TARGET, &
                                               cutoff_radius=expected_atom_window_radius(cell, natoms), &
                                               radius_scales=.TRUE.)
         point = MATMUL(hmat_big, [0.5_dp, 0.2_dp, 0.1_dp])
         CALL periodic_atom_image_partition_from_layout(point, layout, TARGET, value, &
                                                        datom_aw(:, 1:natoms), dstrain_aw)
         CALL periodic_atom_image_partition_from_layout(point, ref_layout, TARGET, ref_value, &
                                                        datom_ref(:, 1:natoms), dstrain_ref)
         atom_window_error = MAX(atom_window_error, ABS(value - ref_value))
         atom_window_error = MAX(atom_window_error, &
                                 MAXVAL(ABS(datom_aw(:, 1:natoms) - datom_ref(:, 1:natoms))))
         atom_window_error = MAX(atom_window_error, MAXVAL(ABS(dstrain_aw - dstrain_ref)))
      END DO
   END DO
   WRITE (*, '(A,ES16.7)') 'PERIODIC PARTITION UNITY ERROR ', unity_error
   WRITE (*, '(A,ES16.7)') 'PERIODIC PARTITION TRANSLATION ERROR ', translation_error
   WRITE (*, '(A,ES16.7)') 'PERIODIC PARTITION ATOM/STRAIN ERROR ', derivative_error
   WRITE (*, '(A,ES16.7)') 'PERIODIC PARTITION BASIS INVARIANCE ERROR ', invariance_error
   WRITE (*, '(A,ES16.7)') 'PERIODIC PARTITION ATOM-WINDOW ERROR ', atom_window_error
   IF (unity_error > 2.e-13_dp) ERROR STOP 'Periodic atom-image weights do not sum to one'
   IF (translation_error > 2.e-13_dp) ERROR STOP 'Moving an atom by a lattice vector changed its image family'
   IF (derivative_error > 3.e-8_dp) ERROR STOP 'Periodic partition derivatives fail finite differences'
   IF (invariance_error > 2.e-13_dp) ERROR STOP 'Periodic partition is not invariant under a basis change'
   IF (atom_window_error > 1.e-12_dp) ERROR STOP 'Atom-count window does not match the expected tier radius'
   DEALLOCATE (cell, perturbed, basis_cell, cutoff_radius)
   CALL cp2k_finalize()
CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param grid_point ...
!> \param atom_coords ...
!> \param cell ...
!> \param target_atom ...
!> \param weight ...
! **************************************************************************************************
   SUBROUTINE periodic_atom_image_partition(grid_point, atom_coords, cell, target_atom, weight)
      REAL(dp), INTENT(IN)                               :: grid_point(3), atom_coords(:, :)
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, INTENT(IN)                                :: target_atom
      REAL(dp), INTENT(OUT)                              :: weight

      INTEGER                                            :: target
      TYPE(skala_periodic_partition_type)                :: layout

      CALL build_periodic_atom_image_layout(atom_coords, cell, target_atom, layout, TARGET, cutoff_radius)
      CALL periodic_atom_image_partition_from_layout(grid_point, layout, TARGET, weight)
   END SUBROUTINE periodic_atom_image_partition

! **************************************************************************************************
!> \brief ...
!> \param natoms ...
!> \param hmat ...
!> \param atom_coords ...
! **************************************************************************************************
   SUBROUTINE make_atom_grid(natoms, hmat, atom_coords)
      INTEGER, INTENT(IN)                                :: natoms
      REAL(dp), INTENT(IN)                               :: hmat(3, 3)
      REAL(dp), INTENT(OUT)                              :: atom_coords(3, 13)

      INTEGER                                            :: a, ix, iy, iz
      REAL(dp)                                           :: fractional(3)

      DO a = 1, natoms
         ix = MOD(a - 1, 3)
         iy = MOD((a - 1)/3, 3)
         iz = (a - 1)/9
         fractional = [REAL(ix, dp) + 0.5_dp, REAL(iy, dp) + 0.5_dp, REAL(iz, dp) + 0.5_dp]/ &
                      [3.0_dp, 3.0_dp, 2.0_dp]
         atom_coords(:, a) = MATMUL(hmat, fractional)
      END DO
   END SUBROUTINE make_atom_grid

! **************************************************************************************************
!> \brief ...
!> \param cell ...
!> \param natoms ...
!> \return ...
! **************************************************************************************************
   FUNCTION expected_atom_window_radius(cell, natoms) RESULT(radius)
      TYPE(cell_type), POINTER                           :: cell
      INTEGER, INTENT(IN)                                :: natoms
      REAL(dp)                                           :: radius

      INTEGER                                            :: i1, i2, idir, nper
      REAL(dp)                                           :: normal(3), vec1(3), vec2(3), ws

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
      SELECT CASE (nper)
      CASE (3)
         ws = (3.0_dp*ABS(det_3x3(cell%hmat))/fourpi)**(1.0_dp/3.0_dp)
      CASE (2)
         normal(1) = vec1(2)*vec2(3) - vec1(3)*vec2(2)
         normal(2) = vec1(3)*vec2(1) - vec1(1)*vec2(3)
         normal(3) = vec1(1)*vec2(2) - vec1(2)*vec2(1)
         ws = SQRT(NORM2(normal)/pi)
      CASE (1)
         ws = 0.5_dp*NORM2(vec1)
      END SELECT
      radius = REAL(atom_window_multiplier(natoms), dp)*ws
   END FUNCTION expected_atom_window_radius

END PROGRAM skala_periodic_partition_unittest
