!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
PROGRAM kpsym_unittest
   USE cp_log_handling,                 ONLY: cp_logger_get_default_io_unit
   USE cryssym,                         ONLY: crys_sym_gen,&
                                              crys_sym_grid_compatible,&
                                              crys_sym_grid_type,&
                                              csym_type,&
                                              kpoint_gen,&
                                              release_csym_type
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_star_create,&
                                              kpoint_star_density,&
                                              kpoint_star_operator,&
                                              kpoint_star_symmetrize_guess
   USE kpoint_types,                    ONLY: kpoint_star_type,&
                                              kpoint_sym_create,&
                                              kpoint_sym_type,&
                                              kpoint_type
   USE libcp2k,                         ONLY: cp2k_finalize,&
                                              cp2k_init
   USE mathconstants,                   ONLY: twopi
   USE mathlib,                         ONLY: det_3x3
   USE physcon,                         ONLY: bohr
   USE qs_kpoint_density_state,         ONLY: kpoint_density_metric_transport
   USE spglib_f08,                      ONLY: spg_get_major_version

   IMPLICIT NONE
   REAL(dp), PARAMETER :: ice_ix(3, 36) = RESHAPE([ &
                                                  -0.006830_dp, 0.340009_dp, 0.190161_dp, &
                                                  0.113981_dp, 0.164412_dp, 0.283330_dp, &
                                                  0.309270_dp, 0.370346_dp, 0.106284_dp, &
                                                  0.159991_dp, 0.493170_dp, 0.440161_dp, &
                                                  0.335588_dp, 0.613981_dp, 0.533330_dp, &
                                                  0.129654_dp, 0.809270_dp, 0.356284_dp, &
                                                  0.840009_dp, 0.506830_dp, -0.059839_dp, &
                                                  0.664412_dp, 0.386019_dp, 0.033330_dp, &
                                                  0.870346_dp, 0.190730_dp, 0.856284_dp, &
                                                  0.506830_dp, 0.840009_dp, 1.059839_dp, &
                                                  0.386019_dp, 0.664412_dp, 0.966670_dp, &
                                                  0.190730_dp, 0.870346_dp, 0.143716_dp, &
                                                  0.493170_dp, 0.159991_dp, 0.559839_dp, &
                                                  0.613981_dp, 0.335588_dp, 0.466670_dp, &
                                                  0.809270_dp, 0.129654_dp, 0.643716_dp, &
                                                  0.370346_dp, 0.309270_dp, -0.106284_dp, &
                                                  0.659991_dp, 1.006830_dp, 0.309839_dp, &
                                                  0.835588_dp, 0.886019_dp, 0.216670_dp, &
                                                  0.629654_dp, 0.690730_dp, 0.393716_dp, &
                                                  1.006830_dp, 0.659991_dp, 0.690161_dp, &
                                                  0.886019_dp, 0.835588_dp, 0.783330_dp, &
                                                  0.690730_dp, 0.629654_dp, 0.606284_dp, &
                                                  0.340009_dp, -0.006830_dp, 0.809839_dp, &
                                                  0.164412_dp, 0.113981_dp, 0.716670_dp, &
                                                  0.114088_dp, 0.310030_dp, 0.267366_dp, &
                                                  0.189970_dp, 0.614088_dp, 0.517366_dp, &
                                                  0.810030_dp, 0.385912_dp, 0.017365_dp, &
                                                  0.385912_dp, 0.810030_dp, 0.982634_dp, &
                                                  0.614088_dp, 0.189970_dp, 0.482634_dp, &
                                                  0.689970_dp, 0.885912_dp, 0.232634_dp, &
                                                  0.885912_dp, 0.689970_dp, 0.767366_dp, &
                                                  0.310030_dp, 0.114088_dp, 0.732634_dp, &
                                                  0.404256_dp, 0.404256_dp, 0.000000_dp, &
                                                  0.095744_dp, 0.904256_dp, 0.250000_dp, &
                                                  0.904256_dp, 0.095744_dp, 0.750000_dp, &
                                                  0.595744_dp, 0.595744_dp, 0.500000_dp], [3, 36])
   REAL(dp) :: cell(3, 3), coords(3, 36), shifted(3, 36)
   INTEGER :: i, io_unit
   INTEGER :: types(36)

   CALL cp2k_init()
   CALL check_metric_transport()
   CALL check_star_adjoint()
   CALL check_grid_operations()
   io_unit = cp_logger_get_default_io_unit()
   cell = 0.0_dp
   cell(1, 1) = 6.784903_dp*bohr
   cell(2, 2) = 6.784903_dp*bohr
   cell(3, 3) = 6.807916_dp*bohr
   types(:24) = 1
   types(25:) = 2
   coords = ice_ix

   ! Rounded coordinates put seven operations within a few ulps of the boundary.
   CALL check_mesh(coords, cell, 1.0e-6_dp, 6, .FALSE., .TRUE.)
   CALL check_mesh(coords, cell, 1.0e-7_dp, 14, .FALSE., .TRUE.)
   shifted = coords + SPREAD([0.137_dp, -0.231_dp, 0.319_dp], 2, 36)
   CALL check_mesh(shifted, cell, 1.0e-6_dp, 6, .FALSE., .TRUE.)
   CALL check_mesh(coords, 1.3_dp*cell, 1.0e-6_dp, 6, .FALSE., .TRUE.)
   DO i = 1, 24
      shifted(:, i) = coords(:, 25 - i)
   END DO
   DO i = 25, 36
      shifted(:, i) = coords(:, 61 - i)
   END DO
   CALL check_mesh(shifted, cell, 1.0e-6_dp, 6, .FALSE., .TRUE.)

   ! Genuine tolerance-induced nonclosure must still trigger the orbit guard.
   coords = ice_ix
   coords(3, 27) = coords(3, 27) + 1.0e-6_dp
   coords(3, 33) = coords(3, 33) + 0.75e-6_dp
   coords(3, 36) = coords(3, 36) - 0.75e-6_dp
   CALL check_mesh(coords, cell, 1.0e-6_dp, 14, .TRUE., .FALSE.)
   IF (io_unit > 0) WRITE (io_unit, *) "K290 tolerance-boundary and orbit-guard tests passed"
   ! The proper cubic group contains 24 rotations. Its Cartesian half-turn subgroup has four.
   cell = 0.0_dp
   DO i = 1, 3
      cell(i, i) = 7.0_dp
   END DO
   DO i = 0, MERGE(2, 0, spg_get_major_version() > 0)
      CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), cell, 1.e-8_dp, 4, .FALSE., .TRUE., &
                      proper=.TRUE., operations=24, backend=i)
      CALL check_mesh(RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), cell, 1.e-8_dp, 8, .FALSE., .TRUE., &
                      half_turns=.TRUE., operations=4, backend=i)
      CALL check_shifted_mesh(cell, i)
   END DO
   CALL cp2k_finalize()

CONTAINS

! **************************************************************************************************
!> \brief Check covariance of every real and reciprocal quadrature.
! **************************************************************************************************
   SUBROUTINE check_grid_operations()
      INTEGER                                            :: axis
      REAL(dp)                                           :: rotation(3, 3), translation(3)

      rotation = 0.0_dp
      DO axis = 1, 3
         rotation(axis, axis) = 1.0_dp
      END DO
      translation = [0.5_dp, 0.0_dp, 0.0_dp]
      IF (.NOT. crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([4, 4, 4], .FALSE.)])) THEN
         ERROR STOP 'Grid-compatible fractional translation rejected'
      END IF
      IF (crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([3, 4, 4], .FALSE.)])) THEN
         ERROR STOP 'Grid-incompatible fractional translation retained'
      END IF
      IF (crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([4, 4, 4], .FALSE.), &
                                                           crys_sym_grid_type([3, 4, 4], .FALSE.)])) THEN
         ERROR STOP 'Incompatible secondary integration grid ignored'
      END IF
      translation = [1.0_dp, -2.0_dp, 3.0_dp]
      rotation(1, 1) = 0.0_dp
      rotation(2, 2) = 0.0_dp
      rotation(1, 2) = 1.0_dp
      rotation(2, 1) = 1.0_dp
      IF (.NOT. crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([4, 4, 6], .FALSE.)])) THEN
         ERROR STOP 'Grid-compatible axis exchange rejected'
      END IF
      IF (crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([4, 6, 6], .FALSE.)])) THEN
         ERROR STOP 'Grid-incompatible axis exchange retained'
      END IF
      ! A hexagonal rotation maps real grid points, while shearing the Fourier box.
      rotation = RESHAPE([0.0_dp, 1.0_dp, 0.0_dp, -1.0_dp, 1.0_dp, 0.0_dp, &
                          0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      translation = 0.0_dp
      IF (.NOT. crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([20, 20, 40], .TRUE.)])) THEN
         ERROR STOP 'Spherical cutoff rejected a valid hexagonal rotation'
      END IF
      IF (crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([20, 20, 40], .FALSE.)])) THEN
         ERROR STOP 'Fourier box retained a hexagonal rotation which changes the cutoff'
      END IF
      IF (crys_sym_grid_compatible(rotation, translation, [crys_sym_grid_type([20, 20, 40], .TRUE., .TRUE.)])) THEN
         ERROR STOP 'Hexagonal shear retained despite the tensor interpolation stencil'
      END IF
   END SUBROUTINE check_grid_operations

! **************************************************************************************************
!> \brief Check native symmetry phases, nonorthogonal AO rotations and the weighted trace adjoint.
!>        Include atom permutation, time reversal, unequal and zero representative weights,
!>        unused little-group metadata, and independence from legacy SCF phase calibration.
! **************************************************************************************************
   SUBROUTINE check_star_adjoint()
      COMPLEX(dp) :: action(6, 6), coefficients(6, 2, 2), density(6, 6, 2), expected(6, 2), &
         operators(6, 6, 4), reference(6, 6, 2)
      COMPLEX(dp), ALLOCATABLE                           :: expanded(:, :, :), reduced(:, :, :)
      INTEGER                                            :: a, i, ik, j, link, pass, row, source, &
                                                            TARGET
      REAL(dp)                                           :: angle, lhs, rhs
      TYPE(kpoint_star_type)                             :: map
      TYPE(kpoint_sym_type), POINTER                     :: sym
      TYPE(kpoint_type), POINTER                         :: kpoint

      ALLOCATE (kpoint)
      kpoint%nkp = 2
      ALLOCATE (kpoint%xkp(3, 2), kpoint%wkp(2), kpoint%kp_sym(2), kpoint%atype(2), &
                kpoint%ibrot(2), kpoint%kind_rotmat(2, 1))
      kpoint%xkp(:, 1) = [0.13_dp, 0.21_dp, 0.07_dp]
      kpoint%xkp(:, 2) = [0.31_dp, 0.17_dp, 0.11_dp]
      kpoint%atype = 1
      kpoint%ibrot = [1, 2]
      DO i = 1, 2
         ALLOCATE (kpoint%kind_rotmat(i, 1)%rmat(3, 3))
         CALL kpoint_sym_create(kpoint%kp_sym(i)%kpoint_sym)
      END DO
      kpoint%kind_rotmat(1, 1)%rmat = 0.0_dp
      DO i = 1, 3
         kpoint%kind_rotmat(1, 1)%rmat(i, i) = 1.0_dp
      END DO
      ! A Cartesian rotation has a nonorthogonal representation in a scaled AO basis.
      kpoint%kind_rotmat(2, 1)%rmat = RESHAPE([0.0_dp, 0.5_dp, 0.0_dp, &
                                               -2.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      sym => kpoint%kp_sym(1)%kpoint_sym
      sym%apply_symmetry = .TRUE.
      sym%nwght = 3
      sym%nwred = 4
      ALLOCATE (sym%rot(3, 3, 4), sym%rotp(4), sym%f0(2, 4), sym%fcell(3, 2, 4), sym%fcell_gauge(3, 2, 4), &
                sym%phase_mode(4), sym%xkp(3, 4))
      DO i = 1, 4
         sym%rot(:, :, i) = kpoint%kind_rotmat(1, 1)%rmat
         sym%f0(:, i) = [1, 2]
         sym%xkp(:, i) = kpoint%xkp(:, 1)
      END DO
      sym%rot(:, :, 2) = RESHAPE([0.0_dp, 1.0_dp, 0.0_dp, &
                                  -1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [3, 3])
      sym%rot(:, :, 3) = sym%rot(:, :, 2)
      sym%rotp = [1, 2, -2, 1]
      sym%f0(:, 2) = [2, 1]
      sym%f0(:, 3) = [2, 1]
      sym%fcell_gauge = 0
      sym%fcell = 0
      sym%fcell(:, 1, 2) = [1, 0, 0]
      sym%fcell(:, 2, 2) = [0, -1, 1]
      sym%fcell(:, :, 3) = sym%fcell(:, :, 2)
      sym%phase_mode = [1, 1, 2, 1]
      sym%xkp(:, 2) = [-0.21_dp, 0.13_dp, 0.07_dp]
      sym%xkp(:, 3) = -sym%xkp(:, 2)
      DO ik = 1, 2
         DO j = 1, 2
            DO i = 1, 6
               coefficients(i, j, ik) = CMPLX(SIN(0.17_dp*REAL(i + 2*j + 3*ik, dp)), &
                                              COS(0.23_dp*REAL(2*i - j + 4*ik, dp)), dp)
            END DO
         END DO
         density(:, :, ik) = MATMUL(coefficients(:, :, ik), CONJG(TRANSPOSE(coefficients(:, :, ik))))
      END DO
      DO link = 1, 4
         DO j = 1, 6
            DO i = 1, 6
               operators(i, j, link) = CMPLX(SIN(0.19_dp*REAL(i + 2*j + link, dp)), &
                                             COS(0.29_dp*REAL(2*i - j + 3*link, dp)), dp)
            END DO
         END DO
         operators(:, :, link) = 0.5_dp*(operators(:, :, link) + CONJG(TRANSPOSE(operators(:, :, link))))
      END DO
      DO pass = 1, 2
         kpoint%wkp = [0.37_dp, 0.63_dp]
         sym%phase_mode = 0
         IF (pass == 2) kpoint%wkp = [0.0_dp, 1.0_dp]
         IF (pass == 2) sym%phase_mode = [1, 2, 1, 2]
         CALL kpoint_star_create(kpoint, [3, 3], map)
         IF (SIZE(map%weights) /= 4 .OR. ANY(map%representative /= [1, 1, 1, 2])) THEN
            ERROR STOP 'Little-group metadata added spurious density contributions'
         END IF
         CALL kpoint_star_density(map, density, expanded)
         DO link = 1, 4
            ik = map%representative(link)
            expected = coefficients(:, :, ik)
            IF (link == 2 .OR. link == 3) THEN
               ! Apply the atom permutation, AO rotation and Bloch phase to the factors directly.
               action = CMPLX(0.0_dp, 0.0_dp, dp)
               DO a = 1, 2
                  source = 3*(a - 1) + 1
                  TARGET = 3*(sym%f0(a, link) - 1) + 1
                  angle = -twopi*DOT_PRODUCT(sym%xkp(:, link), REAL(sym%fcell(:, a, link), dp))
                  DO row = 1, 3
                     action(TARGET + row - 1, source:source + 2) = &
                        CMPLX(COS(angle), SIN(angle), dp)*kpoint%kind_rotmat(2, 1)%rmat(row, :)
                  END DO
               END DO
               IF (link == 3) expected = CONJG(expected)
               expected = MATMUL(action, expected)
            END IF
            IF (.NOT. MAXVAL(ABS(expanded(:, :, link) - MATMUL(expected, CONJG(TRANSPOSE(expected))))) <= 1.e-12_dp) THEN
               ERROR STOP 'Native density symmetry differs from transformed orbital factors'
            END IF
         END DO
         CALL kpoint_star_operator(map, operators, reduced)
         lhs = 0.0_dp
         rhs = 0.0_dp
         DO link = 1, 4
            lhs = lhs + map%weights(link)*REAL(SUM(CONJG(operators(:, :, link))*expanded(:, :, link)), dp)
         END DO
         DO ik = 1, 2
            rhs = rhs + kpoint%wkp(ik)*REAL(SUM(CONJG(reduced(:, :, ik))*density(:, :, ik)), dp)
         END DO
         IF (.NOT. ABS(lhs - rhs) <= 1.e-12_dp*MAX(1.0_dp, ABS(lhs), ABS(rhs))) THEN
            ERROR STOP 'Weighted k-point symmetry is not paired with its operator adjoint'
         END IF
         IF (pass == 1) reference = reduced
         IF (pass == 2) THEN
            IF (.NOT. MAXVAL(ABS(reduced - reference)) <= 1.e-13_dp) THEN
               ERROR STOP 'Zero representative weight changed an unweighted symmetry operator'
            END IF
         END IF
      END DO
      ! The fourth operation fixes k modulo a reciprocal lattice vector and conjugates H.
      ! The two other arms of the star do not belong to this average.
      sym%rotp(4) = -1
      sym%xkp(1, 4) = kpoint%xkp(1, 1) + 1.0_dp
      CALL kpoint_star_symmetrize_guess(map, 1, reduced(:, :, 1))
      IF (MAXVAL(ABS(reduced(:, :, 1) - REAL(reference(:, :, 1), dp))) > 1.e-12_dp) THEN
         ERROR STOP 'The initial Hamiltonian does not respect the little group'
      END IF
      map = kpoint_star_type()
      DEALLOCATE (sym%rot, sym%rotp, sym%f0, sym%fcell, sym%fcell_gauge, sym%phase_mode, sym%xkp)
      DO i = 1, 2
         DEALLOCATE (kpoint%kp_sym(i)%kpoint_sym, kpoint%kind_rotmat(i, 1)%rmat)
      END DO
      DEALLOCATE (kpoint%xkp, kpoint%wkp, kpoint%kp_sym, kpoint%atype, kpoint%ibrot, kpoint%kind_rotmat)
      DEALLOCATE (kpoint)
   END SUBROUTINE check_star_adjoint

! **************************************************************************************************
!> \brief Restart transport must preserve a common spatial action and nonorthogonal AO gauges.
! **************************************************************************************************
   SUBROUTINE check_metric_transport()
      COMPLEX(dp) :: basis(2, 2), current(2, 2), expected(2, 2), inverse(2, 2), previous(2, 2), &
         rotation(2, 2), scaled_current(2, 2), scaled_previous(2, 2)
      COMPLEX(dp), ALLOCATABLE                           :: transport(:, :)
      INTEGER                                            :: info

      previous = CMPLX(RESHAPE([2.0_dp, 0.4_dp, 0.4_dp, 2.0_dp], [2, 2]), 0.0_dp, dp)
      current = CMPLX(RESHAPE([1.4_dp, 0.6_dp, 0.6_dp, 1.4_dp], [2, 2]), 0.0_dp, dp)
      rotation = CMPLX(RESHAPE([0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp], [2, 2]), 0.0_dp, dp)
      expected(1, 1) = 0.5_dp*(SQRT(1.2_dp) + SQRT(2.0_dp))
      expected(1, 2) = 0.5_dp*(SQRT(1.2_dp) - SQRT(2.0_dp))
      expected(2, 1) = expected(1, 2)
      expected(2, 2) = expected(1, 1)
      CALL kpoint_density_metric_transport(previous, current, transport, info)
      IF (info /= 0) ERROR STOP 'Positive restart metric pair rejected'
      IF (MAXVAL(ABS(transport - expected)) > 1.e-12_dp) ERROR STOP 'Incorrect relative metric square root'
      IF (MAXVAL(ABS(MATMUL(CONJG(TRANSPOSE(transport)), MATMUL(current, transport)) - previous)) > 1.e-12_dp) THEN
         ERROR STOP 'Restart transport changed the charge metric'
      END IF
      IF (MAXVAL(ABS(MATMUL(transport, rotation) - MATMUL(rotation, transport))) > 1.e-12_dp) THEN
         ERROR STOP 'Restart transport broke a common spatial symmetry'
      END IF
      ! A complex nonunitary AO change makes both the relative root and spatial action non-Hermitian.
      basis = CMPLX(0.0_dp, 0.0_dp, dp)
      basis(1, 1) = 1.2_dp
      basis(2, 2) = 0.7_dp
      basis(1, 2) = CMPLX(0.0_dp, 0.2_dp, dp)
      inverse = CMPLX(0.0_dp, 0.0_dp, dp)
      inverse(1, 1) = 1.0_dp/1.2_dp
      inverse(2, 2) = 1.0_dp/0.7_dp
      inverse(1, 2) = -basis(1, 2)/(1.2_dp*0.7_dp)
      scaled_previous = MATMUL(CONJG(TRANSPOSE(basis)), MATMUL(previous, basis))
      scaled_current = MATMUL(CONJG(TRANSPOSE(basis)), MATMUL(current, basis))
      CALL kpoint_density_metric_transport(scaled_previous, scaled_current, transport, info)
      IF (info /= 0) ERROR STOP 'Nonorthogonal AO metric pair rejected'
      IF (MAXVAL(ABS(transport - MATMUL(inverse, MATMUL(expected, basis)))) > 1.e-12_dp) THEN
         ERROR STOP 'Restart transport depends on the AO coordinate frame'
      END IF
      CALL kpoint_density_metric_transport(previous, previous, transport, info)
      IF (info /= 0) ERROR STOP 'Unchanged restart metric rejected'
      transport(1, 1) = transport(1, 1) - 1.0_dp
      transport(2, 2) = transport(2, 2) - 1.0_dp
      IF (MAXVAL(ABS(transport)) > 1.e-12_dp) ERROR STOP 'Unchanged metric moved the restart state'
      previous(1, 1) = -1.0_dp
      CALL kpoint_density_metric_transport(previous, current, transport, info)
      IF (info == 0) ERROR STOP 'Nonpositive restart metric accepted'
   END SUBROUTINE check_metric_transport

! **************************************************************************************************
!> \brief Check mesh reduction and atomic operation consistency without an SCF calculation.
!> \param x fractional atomic coordinates
!> \param h cell matrix in bohr
!> \param delta K290 symmetry tolerance
!> \param expected expected irreducible k-point count
!> \param fallback expected inversion fallback
!> \param closed whether to check closure of the retained atomic operations
!> \param proper ...
!> \param half_turns ...
!> \param operations ...
!> \param backend ...
! **************************************************************************************************
   SUBROUTINE check_mesh(x, h, delta, expected, fallback, closed, proper, half_turns, operations, backend)
      REAL(dp), INTENT(IN)                               :: x(:, :), h(3, 3), delta
      INTEGER, INTENT(IN)                                :: expected
      LOGICAL, INTENT(IN)                                :: fallback, closed
      LOGICAL, INTENT(IN), OPTIONAL                      :: proper, half_turns
      INTEGER, INTENT(IN), OPTIONAL                      :: operations, backend

      INTEGER                                            :: a, i, j, k, method
      LOGICAL                                            :: found
      REAL(dp)                                           :: product(3, 3)
      TYPE(csym_type)                                    :: csym

      method = 0
      IF (PRESENT(backend)) method = backend
      CALL crys_sym_gen(csym, x, types(:SIZE(x, 2)), h, delta=delta, use_spglib=method > 0)
      CALL kpoint_gen(csym, [3, 3, 3], symm=.TRUE., shift=[0.0_dp, 0.0_dp, 0.0_dp], &
                      proper_rotations_only=proper, cartesian_half_turns=half_turns, &
                      use_spglib_reduction=method > 0, use_spglib_backend=method == 2)
      IF (PRESENT(operations)) THEN
         IF (csym%nrtot /= operations) ERROR STOP "Incorrect spatial subgroup size"
         DO k = 1, csym%nrtot
            IF (det_3x3(csym%rt(:, :, k)) <= 0.0_dp) ERROR STOP "Improper rotation retained"
         END DO
      END IF
      IF (csym%nkpoint /= expected) ERROR STOP "Incorrect irreducible mesh size"
      IF (csym%inversion_only .NEQV. fallback) ERROR STOP "Incorrect orbit-guard decision"
      IF (ABS(SUM(csym%wkpoint) - 27.0_dp) > 1.0e-12_dp) ERROR STOP "Incorrect weight sum"
      IF (ANY(csym%kplink <= 0)) ERROR STOP "Incomplete mesh mapping"
      DO k = 1, csym%nrtot
         DO a = 1, SIZE(x, 2)
            IF (COUNT(csym%f0(:, k) == a) /= 1) ERROR STOP "Nonbijective atom mapping"
         END DO
         IF (ANY(types(csym%f0(:, k)) /= types(:SIZE(x, 2)))) ERROR STOP "Atom types not preserved"
      END DO
      IF (closed) THEN
         DO i = 1, csym%nrtot
            DO j = 1, csym%nrtot
               product = MATMUL(csym%rt(:, :, i), csym%rt(:, :, j))
               found = .FALSE.
               DO k = 1, csym%nrtot
                  IF (MAXVAL(ABS(product - csym%rt(:, :, k))) > 1.0e-12_dp) CYCLE
                  IF (ANY(csym%f0(csym%f0(:, j), i) /= csym%f0(:, k))) CYCLE
                  found = .TRUE.
               END DO
               IF (.NOT. found) ERROR STOP "Operation group not closed"
            END DO
         END DO
      END IF
      CALL release_csym_type(csym)
   END SUBROUTINE check_mesh

! **************************************************************************************************
!> \brief Swapping x and y maps (1/3,0,z) to (0,1/3,z), but fails at (0,1/9,z).
!> \param h cubic cell
!> \param backend K290, mixed or Spglib
! **************************************************************************************************
   SUBROUTINE check_shifted_mesh(h, backend)
      REAL(dp), INTENT(IN)                               :: h(3, 3)
      INTEGER, INTENT(IN)                                :: backend

      INTEGER                                            :: i
      TYPE(csym_type)                                    :: csym

      CALL crys_sym_gen(csym, RESHAPE([0.0_dp, 0.0_dp, 0.0_dp], [3, 1]), [1], h, delta=1.e-8_dp, &
                        use_spglib=backend > 0)
      CALL kpoint_gen(csym, [3, 9, 1], symm=.TRUE., shift=[0.0_dp, 0.0_dp, 0.125_dp], &
                      use_spglib_reduction=backend > 0, use_spglib_backend=backend == 2)
      IF (csym%nkpoint /= 10 .OR. SUM(csym%wkpoint) /= 27.0_dp) ERROR STOP "Incorrect shifted mesh reduction"
      ! Only diagonal sign changes survive. The z shift fixes the time-reversal sign.
      DO i = 1, csym%nrtot
         IF (ABS(csym%rt(1, 1, i)) < 0.5_dp .OR. ABS(csym%rt(2, 2, i)) < 0.5_dp) THEN
            IF (ANY(csym%mesh_op(:, i))) ERROR STOP "Axis exchange on anisotropic mesh"
         ELSE
            IF (ANY(csym%mesh_op(:, i) .NEQV. [csym%rt(3, 3, i) > 0, csym%rt(3, 3, i) < 0])) THEN
               ERROR STOP "Incorrect time reversal on shifted mesh"
            END IF
         END IF
      END DO
      CALL release_csym_type(csym)
   END SUBROUTINE check_shifted_mesh
END PROGRAM kpsym_unittest
