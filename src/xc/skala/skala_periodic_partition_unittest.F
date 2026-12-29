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
   USE mathlib,                         ONLY: inv_3x3
   USE skala_periodic_partition,        ONLY: build_periodic_atom_image_layout,&
                                              periodic_atom_image_partition_from_layout,&
                                              skala_partition_workspace_type,&
                                              skala_periodic_partition_type,&
                                              skala_periodic_window_radius

   IMPLICIT NONE
   TYPE(cell_type), POINTER :: cell, perturbed, basis_cell
   TYPE(skala_periodic_partition_type) :: layout
   TYPE(skala_partition_workspace_type) :: ws
   REAL(dp) :: atoms(3, 2), trial(3, 2), crowd(3, 12), hmat(3, 3), point(3), shifted(3)
   REAL(dp) :: value, plus, minus, direct, total, datom(3, 2), dstrain(3, 3), mu
   REAL(dp) :: unity_error, derivative_error, translation_error, invariance_error
   REAL(dp), ALLOCATABLE :: cutoff_radius
   REAL(dp), PARAMETER :: h = 2.e-6_dp
   INTEGER :: mask, periodicity(3), a, d, j, k, l, TARGET, sample, variant, unimodular(3, 3, 4)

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
         CALL periodic_atom_image_partition_from_layout(point, layout, TARGET, value, datom, dstrain, workspace=ws)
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
   ! Lists of the relevant images: the weights still sum to one in a crowded cell and next to a large
   ! void, where all seeds are tiny and the general evaluation takes over.
   DO variant = 1, 2
      cell%hmat = 0.8_dp*hmat
      DO a = 1, SIZE(crowd, 2)
         crowd(:, a) = MATMUL(cell%hmat, MODULO(REAL(a, dp)*[0.8191725_dp, 0.6710436_dp, 0.5497005_dp], 1.0_dp))
      END DO
      IF (variant == 2) cell%hmat(:, 3) = 10.0_dp*cell%hmat(:, 3)
      cell%h_inv = inv_3x3(cell%hmat)
      cell%perd = 1
      CALL build_periodic_atom_image_layout(crowd, cell, 1, layout, TARGET, skala_periodic_window_radius(cell))
      DO sample = 1, 10
         point = MATMUL(cell%hmat, MODULO(REAL(sample, dp)*[0.5497005_dp, 0.8191725_dp, 0.6710436_dp], 1.0_dp))
         total = 0.0_dp
         DO a = 1, SIZE(crowd, 2)
            DO l = -2, 2
               DO k = -3, 3
                  DO j = -3, 3
                     shifted = point - MATMUL(cell%hmat, REAL([j, k, l], dp))
                     CALL periodic_atom_image_partition_from_layout(shifted, layout, a, direct, workspace=ws)
                     total = total + direct
                  END DO
               END DO
            END DO
         END DO
         unity_error = MAX(unity_error, ABS(total - 1.0_dp))
      END DO
   END DO
   WRITE (*, '(A,ES16.7)') 'PERIODIC PARTITION UNITY ERROR ', unity_error
   WRITE (*, '(A,ES16.7)') 'PERIODIC PARTITION TRANSLATION ERROR ', translation_error
   WRITE (*, '(A,ES16.7)') 'PERIODIC PARTITION ATOM/STRAIN ERROR ', derivative_error
   WRITE (*, '(A,ES16.7)') 'PERIODIC PARTITION BASIS INVARIANCE ERROR ', invariance_error
   IF (unity_error > 2.e-13_dp) ERROR STOP 'Periodic atom-image weights do not sum to one'
   IF (translation_error > 2.e-13_dp) ERROR STOP 'Moving an atom by a lattice vector changed its image family'
   IF (derivative_error > 3.e-8_dp) ERROR STOP 'Periodic partition derivatives fail finite differences'
   IF (invariance_error > 2.e-13_dp) ERROR STOP 'Periodic partition is not invariant under a basis change'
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

END PROGRAM skala_periodic_partition_unittest
