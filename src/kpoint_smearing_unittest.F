!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

PROGRAM kpoint_smearing_unittest
   USE bibliography,                    ONLY: add_all_references
   USE input_constants,                 ONLY: smear_fermi_dirac,&
                                              smear_gaussian,&
                                              smear_mp,&
                                              smear_mv
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_smearing_edge_status
   USE reference_manager,               ONLY: remove_all_references
   USE scf_control_types,               ONLY: smear_type
   USE smearing_utils,                  ONLY: Smearkp,&
                                              smearing_response_weight,&
                                              smearing_separate_spin,&
                                              smearing_spin_targets

   IMPLICIT NONE

   LOGICAL                                            :: first_fractional, has_weight, last_occupied
   LOGICAL, DIMENSION(2)                              :: last_occupied_spin
   REAL(KIND=dp), DIMENSION(2)                        :: weight
   REAL(KIND=dp), DIMENSION(3, 2, 2)                  :: occupation
   TYPE(smear_type)                                   :: smear

   CALL add_all_references()
   smear%do_smear = .TRUE.
   smear%eps_fermi_dirac = 1.0E-5_dp
   occupation = 0.0_dp
   occupation(1, :, :) = 1.0_dp
   weight = [1.0_dp, 0.0_dp]

   occupation(1, 2, 1) = 0.5_dp
   occupation(3, 2, 2) = 0.5_dp
   CALL kpoint_smearing_edge_status(occupation, weight, smear, 2, has_weight, &
                                    first_fractional, last_occupied, last_occupied_spin)
   IF (.NOT. has_weight) ERROR STOP "Positive K-point weight was not detected"
   IF (first_fractional) ERROR STOP "Zero-weight first-band occupation was included"
   IF (last_occupied) ERROR STOP "Zero-weight last-band occupation was included"
   IF (ANY(last_occupied_spin)) ERROR STOP "Zero-weight spin edge was included"

   weight(2) = 0.25_dp
   CALL kpoint_smearing_edge_status(occupation, weight, smear, 2, has_weight, &
                                    first_fractional, last_occupied, last_occupied_spin)
   IF (.NOT. first_fractional) ERROR STOP "Fractional first band was not detected"
   IF (.NOT. last_occupied) ERROR STOP "Occupied last band was not detected"
   IF (last_occupied_spin(1)) ERROR STOP "Wrong occupied spin edge was reported"
   IF (.NOT. last_occupied_spin(2)) ERROR STOP "Occupied spin edge was not reported"

   occupation = 0.0_dp
   occupation(1, :, 1) = 2.0_dp
   CALL kpoint_smearing_edge_status(occupation(:, :, 1:1), weight, smear, 1, has_weight, &
                                    first_fractional, last_occupied)
   IF (first_fractional) ERROR STOP "Restricted full occupation was classified as fractional"

   weight = 0.0_dp
   CALL kpoint_smearing_edge_status(occupation, weight, smear, 2, has_weight, &
                                    first_fractional, last_occupied, last_occupied_spin)
   IF (has_weight .OR. first_fractional .OR. last_occupied) THEN
      ERROR STOP "Zero-weight K-point set produced an edge status"
   END IF

   smear%do_smear = .FALSE.
   weight = 1.0_dp
   CALL kpoint_smearing_edge_status(occupation, weight, smear, 2, has_weight, &
                                    first_fractional, last_occupied, last_occupied_spin)
   IF (has_weight .OR. first_fractional .OR. last_occupied) THEN
      ERROR STOP "Disabled smearing produced an edge status"
   END IF

   CALL test_zero_weight_fermi_level()
   CALL test_empty_spin()
   CALL test_fixed_n_smearing_response()
   CALL test_fixed_spin_populations()
   CALL test_particle_count_precision()
   CALL remove_all_references()

CONTAINS

! **************************************************************************************************
!> \brief Both Fermi-level solvers must resolve the prescribed particle count near roundoff.
! **************************************************************************************************
   SUBROUTINE test_particle_count_precision()
      REAL(KIND=dp), PARAMETER :: particle_targets(2) = [2.3_dp, 6.0_dp], sigma = 0.1_dp

      INTEGER                                            :: itarget
      REAL(KIND=dp)                                      :: eigenvalue(3, 2, 2), kTS, mu, nel, &
                                                            occupation(3, 2, 2), tolerance, &
                                                            weight(2)

      weight = [0.37_dp, 0.63_dp]
      eigenvalue(:, 1, 1) = [-0.3_dp, 0.1_dp, 0.5_dp]
      eigenvalue(:, 2, 1) = [-0.2_dp, 0.2_dp, 0.6_dp]
      eigenvalue(:, :, 2) = eigenvalue(:, :, 1) + 0.071_dp
      DO itarget = 1, SIZE(particle_targets)
         nel = particle_targets(itarget)
         tolerance = 64.0_dp*EPSILON(1.0_dp)*nel
         CALL Smearkp(occupation(:, :, 1:1), mu, kTS, eigenvalue(:, :, 1:1), nel, weight, sigma, &
                      2.0_dp, smear_fermi_dirac)
         IF (ABS(SUM(weight*SUM(occupation(:, :, 1), DIM=1)) - nel) > tolerance) THEN
            ERROR STOP "Single-channel Fermi solver left a resolvable particle-count error"
         END IF
         CALL Smearkp(occupation, mu, kTS, eigenvalue, nel, weight, sigma, 1.0_dp, smear_fermi_dirac)
         IF (ABS(SUM(SPREAD(weight, 2, 2)*SUM(occupation, DIM=1)) - nel) > tolerance) THEN
            ERROR STOP "Shared-spin Fermi solver left a resolvable particle-count error"
         END IF
      END DO
   END SUBROUTINE test_particle_count_precision

! **************************************************************************************************
!> \brief Band points sample occupations at the integration mesh's chemical potential.
! **************************************************************************************************
   SUBROUTINE test_zero_weight_fermi_level()
      REAL(dp), PARAMETER :: tolerance = 8.0_dp*EPSILON(1.0_dp), &
         weights(3) = [0.37_dp, 0.63_dp, 0.0_dp]

      INTEGER                                            :: i, method
      REAL(dp)                                           :: energies(3, 3, 2), kts, kts_ref, mu, &
                                                            mu_ref, occ(3, 3, 2), ref(3, 2, 2), &
                                                            sigma

      energies(:, 1, 1) = [-0.3_dp, 0.1_dp, 0.5_dp]
      energies(:, 2, 1) = [-0.2_dp, 0.2_dp, 0.6_dp]
      energies(:, 3, 1) = [-100.0_dp, 0.0_dp, 500.0_dp]
      energies(:, :, 2) = energies(:, :, 1) + 0.071_dp
      DO i = 1, 2
         sigma = MERGE(0.0_dp, 0.1_dp, i == 1)
         method = MERGE(smear_gaussian, smear_fermi_dirac, i == 1)
         CALL Smearkp(ref(:, :, 1:1), mu_ref, kts_ref, energies(:, :2, 1:1), 2.0_dp, weights(:2), sigma, 2.0_dp, method)
         CALL Smearkp(occ(:, :, 1:1), mu, kts, energies(:, :, 1:1), 2.0_dp, weights, sigma, 2.0_dp, method)
         IF (ABS(mu - mu_ref) > tolerance .OR. ABS(kts - kts_ref) > tolerance .OR. &
             MAXVAL(ABS(occ(:, :2, 1) - ref(:, :, 1))) > tolerance) THEN
            ERROR STOP "A zero-weight band point changed the single-channel Fermi solution"
         END IF
         IF (occ(1, 3, 1) /= 2.0_dp .OR. ABS(occ(3, 3, 1)) > tolerance) THEN
            ERROR STOP "The zero-weight band point did not sample the Fermi occupations"
         END IF
         CALL Smearkp(ref, mu_ref, kts_ref, energies(:, :2, :), 2.0_dp, weights(:2), sigma, 1.0_dp, method)
         CALL Smearkp(occ, mu, kts, energies, 2.0_dp, weights, sigma, 1.0_dp, method)
         IF (ABS(mu - mu_ref) > tolerance .OR. ABS(kts - kts_ref) > tolerance .OR. &
             MAXVAL(ABS(occ(:, :2, :) - ref)) > tolerance) THEN
            ERROR STOP "A zero-weight band point changed the shared-spin Fermi solution"
         END IF
      END DO
   END SUBROUTINE test_zero_weight_fermi_level

! **************************************************************************************************
!> \brief Check fractional, zero, integer-preserving, and unconstrained spin targets.
! **************************************************************************************************
   SUBROUTINE test_fixed_spin_populations()
      REAL(KIND=dp), DIMENSION(2)                        :: targets

      IF (smearing_separate_spin(-100.0_dp)) ERROR STOP "Unconstrained spin was fixed"
      IF (.NOT. smearing_separate_spin(-1.0_dp)) ERROR STOP "Integer spin populations were released"
      IF (.NOT. smearing_separate_spin(0.0_dp)) ERROR STOP "Zero magnetization was not constrained"
      IF (.NOT. smearing_separate_spin(0.5_dp)) ERROR STOP "Fractional magnetization was not constrained"
      targets(:) = smearing_spin_targets([3, 1], -1.0_dp)
      IF (MAXVAL(ABS(targets - [3.0_dp, 1.0_dp])) > 1.0E-14_dp) THEN
         ERROR STOP "Integer spin targets changed"
      END IF
      targets(:) = smearing_spin_targets([3, 1], 0.0_dp)
      IF (MAXVAL(ABS(targets - 2.0_dp)) > 1.0E-14_dp) ERROR STOP "Zero-moment targets are wrong"
      targets(:) = smearing_spin_targets([3, 1], 0.5_dp)
      IF (MAXVAL(ABS(targets - [2.25_dp, 1.75_dp])) > 1.0E-14_dp) THEN
         ERROR STOP "Fractional spin targets were rounded"
      END IF
   END SUBROUTINE test_fixed_spin_populations

! **************************************************************************************************
!> \brief An empty spin channel must remain empty at every k point.
! **************************************************************************************************
   SUBROUTINE test_empty_spin()
      INTEGER                                            :: imethod, method
      INTEGER, DIMENSION(5)                              :: methods
      REAL(KIND=dp)                                      :: kTS, mu, sigma
      REAL(KIND=dp), DIMENSION(2)                        :: weight
      REAL(KIND=dp), DIMENSION(3, 2)                     :: eigenvalue
      REAL(KIND=dp), DIMENSION(3, 2, 2)                  :: spin_eigenvalue, spin_occupation

      methods = [smear_gaussian, smear_fermi_dirac, smear_gaussian, smear_mp, smear_mv]
      weight = [0.3_dp, 0.7_dp]
      eigenvalue(:, 1) = [-0.3_dp, 0.1_dp, 0.5_dp]
      eigenvalue(:, 2) = [-0.2_dp, 0.2_dp, 0.6_dp]
      spin_eigenvalue(:, :, 1) = eigenvalue
      spin_eigenvalue(:, :, 2) = eigenvalue + 0.05_dp
      DO imethod = 1, SIZE(methods)
         method = methods(imethod)
         sigma = MERGE(0.0_dp, 0.1_dp, imethod == 1)
         CALL Smearkp(spin_occupation(:, :, 1:1), mu, kTS, spin_eigenvalue(:, :, 1:1), 0.0_dp, &
                      weight, sigma, 1.0_dp, method)
         IF (ANY(spin_occupation(:, :, 1) /= 0.0_dp) .OR. kTS /= 0.0_dp .OR. &
             mu >= MINVAL(eigenvalue)) THEN
            ERROR STOP "Empty k-point spin channel acquired an occupation"
         END IF
         CALL Smearkp(spin_occupation, mu, kTS, spin_eigenvalue, 0.0_dp, weight, sigma, 1.0_dp, &
                      method)
         IF (ANY(spin_occupation /= 0.0_dp) .OR. kTS /= 0.0_dp .OR. mu >= MINVAL(spin_eigenvalue)) THEN
            ERROR STOP "Empty k-point system acquired a spin occupation"
         END IF
      END DO
   END SUBROUTINE test_empty_spin

! **************************************************************************************************
!> \brief Check the fixed-N occupation response for every supported K-point smearing method.
! **************************************************************************************************
   SUBROUTINE test_fixed_n_smearing_response()
      INTEGER, PARAMETER                                 :: nkpoint = 2, nstate = 5
      REAL(KIND=dp), PARAMETER                           :: fd_step = 1.0E-6_dp, maxocc = 2.0_dp, &
                                                            sigma = 0.15_dp, TARGET = 4.3_dp

      INTEGER                                            :: ikpoint, imethod
      INTEGER, DIMENSION(4)                              :: methods
      REAL(KIND=dp)                                      :: error, kTS, mu, response_sum
      REAL(KIND=dp), DIMENSION(nkpoint)                  :: kpoint_weight
      REAL(KIND=dp), DIMENSION(nstate*nkpoint)           :: fd_response, flat_direction, &
                                                            flat_response, predicted_response
      REAL(KIND=dp), DIMENSION(nstate, nkpoint)          :: direction, response
      REAL(KIND=dp), DIMENSION(nstate, nkpoint, 1)       :: eigenvalue, eigenvalue_minus, &
                                                            eigenvalue_plus, occupation, &
                                                            occupation_minus, occupation_plus

      methods(:) = [smear_fermi_dirac, smear_gaussian, smear_mp, smear_mv]
      kpoint_weight(:) = [0.4_dp, 0.6_dp]
      eigenvalue(:, 1, 1) = [-0.38_dp, -0.14_dp, 0.02_dp, 0.23_dp, 0.52_dp]
      eigenvalue(:, 2, 1) = [-0.31_dp, -0.08_dp, 0.07_dp, 0.28_dp, 0.61_dp]
      direction(:, 1) = [0.13_dp, -0.07_dp, 0.11_dp, -0.04_dp, 0.09_dp]
      direction(:, 2) = [-0.08_dp, 0.05_dp, -0.12_dp, 0.06_dp, -0.03_dp]
      flat_direction(:) = RESHAPE(direction, [nstate*nkpoint])

      DO imethod = 1, SIZE(methods)
         CALL Smearkp(occupation, mu, kTS, eigenvalue, TARGET, kpoint_weight, sigma, maxocc, &
                      methods(imethod))
         DO ikpoint = 1, nkpoint
            CALL smearing_response_weight( &
               response(:, ikpoint), occupation(:, ikpoint, 1), eigenvalue(:, ikpoint, 1), mu, &
               sigma, &
               maxocc, nstate, methods(imethod))
            response(:, ikpoint) = kpoint_weight(ikpoint)*response(:, ikpoint)
         END DO
         response_sum = SUM(response)
         IF (ABS(response_sum) <= EPSILON(response_sum)) THEN
            ERROR STOP "Singular fixed-N smearing response in unit test"
         END IF
         IF ((methods(imethod) == smear_mp .OR. methods(imethod) == smear_mv) .AND. &
             .NOT. ANY(response < 0.0_dp)) THEN
            ERROR STOP "Signed smearing-response branch was not exercised"
         END IF
         flat_response = RESHAPE(response, [nstate*nkpoint])

         eigenvalue_plus(:, :, 1) = eigenvalue(:, :, 1) + fd_step*direction
         eigenvalue_minus(:, :, 1) = eigenvalue(:, :, 1) - fd_step*direction
         CALL Smearkp(occupation_plus, mu, kTS, eigenvalue_plus, TARGET, kpoint_weight, sigma, &
                      maxocc, methods(imethod))
         CALL Smearkp(occupation_minus, mu, kTS, eigenvalue_minus, TARGET, kpoint_weight, sigma, &
                      maxocc, methods(imethod))
         DO ikpoint = 1, nkpoint
            fd_response((ikpoint - 1)*nstate + 1:ikpoint*nstate) = &
               kpoint_weight(ikpoint)*(occupation_plus(:, ikpoint, 1) - &
                                       occupation_minus(:, ikpoint, 1))/(2.0_dp*fd_step)
         END DO
         predicted_response = -flat_response* &
                              (flat_direction - DOT_PRODUCT(flat_response, flat_direction)/response_sum)
         error = MAXVAL(ABS(fd_response - predicted_response))
         error = MAX(error, ABS(SUM(fd_response)))
         ! A common energy shift leaves fixed-N occupations unchanged.
         CALL Smearkp(occupation_plus, mu, kTS, eigenvalue + 0.37_dp, TARGET, kpoint_weight, &
                      sigma, maxocc, methods(imethod))
         error = MAX(error, MAXVAL(ABS(occupation_plus - occupation)))
         IF (error > 2.0E-6_dp) ERROR STOP "Fixed-N smearing response finite difference failed"
      END DO

   END SUBROUTINE test_fixed_n_smearing_response

END PROGRAM kpoint_smearing_unittest
