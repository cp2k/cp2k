!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Reconstruct the frozen-core kinetic density and its smooth PAW counterpart.
! **************************************************************************************************
MODULE paw_core_kinetic
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: fourpi
   USE periodic_table,                  ONLY: get_ptable_info
   USE splines,                         ONLY: spline3ders
   USE upf_types,                       ONLY: atom_upfpot_type,&
                                              upf_radial_weights
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: paw_core_tau, paw_core_kinetic_build_ae

CONTAINS

! **************************************************************************************************
!> \brief Use the same smooth core table in the periodic field and the PS one-center subtraction.
!> \param pot Scalar PAW dataset.
!> \param kinetic Spin-summed AE and smoothed kinetic densities on the original mesh.
! **************************************************************************************************
   SUBROUTINE paw_core_tau(pot, kinetic)
      TYPE(atom_upfpot_type), INTENT(IN)                 :: pot
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: kinetic(:, :)

      CHARACTER(LEN=256)                                 :: reason
      INTEGER                                            :: cutoff, i, nr
      LOGICAL                                            :: available
      REAL(dp)                                           :: blend, u
      REAL(dp), ALLOCATABLE                              :: ae(:)

      CALL paw_core_kinetic_build_ae(pot, ae, available, reason)
      IF (.NOT. available) THEN
         CPABORT(TRIM(reason))
      END IF
      nr = SIZE(ae)
      ALLOCATE (kinetic(nr, 2))
      kinetic(:, 1) = ae
      kinetic(:, 2) = ae
      IF (ALL(ae == 0.0_dp)) THEN
         IF (ALLOCATED(pot%rho_nlcc)) THEN
            IF (ANY(pot%rho_nlcc /= 0.0_dp)) THEN
               CPABORT("Nonzero pseudo core in a core-free PAW dataset")
            END IF
         END IF
         RETURN
      END IF
      cutoff = pot%paw%cutoff_index
      IF (cutoff < 2 .OR. cutoff > nr - 2) THEN
         CPABORT("Invalid PAW smoothing radius for the core kinetic density")
      END IF
      ! Blend a Gaussian into the AE samples with two continuous derivatives at the matching radius.
      DO i = 1, cutoff - 1
         u = (pot%r(i)/pot%r(cutoff))**2
         blend = u**3*(10.0_dp - 15.0_dp*u + 6.0_dp*u**2)
         kinetic(i, 2) = (1.0_dp - blend)*ae(cutoff)*EXP(1.0_dp - u) + blend*ae(i)
      END DO
      u = (pot%r(nr - 1) - pot%r(nr - 2))/(pot%r(nr) - pot%r(nr - 2))
      kinetic(nr - 1, 2) = ae(nr - 1)*(1.0_dp - u)**3*(1.0_dp + 3.0_dp*u + 6.0_dp*u**2)
      kinetic(nr, 2) = 0.0_dp
   END SUBROUTINE paw_core_tau

! **************************************************************************************************
!> \brief Determine the occupied closed shells from the original frozen-core charge.
!> \param pot Scalar UPF dataset.
!> \param tau_ae Kinetic density on the radial mesh. The zero-radius sample has zero weight.
!> \param available Whether a unique set of occupied shells was found.
!> \param failure_reason Description of missing or inconsistent data.
!> \param occupations Occupations of the original closed shells in file order.
! **************************************************************************************************
   SUBROUTINE paw_core_kinetic_build_ae(pot, tau_ae, available, failure_reason, occupations)
      TYPE(atom_upfpot_type), INTENT(IN)                 :: pot
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: tau_ae(:)
      LOGICAL, INTENT(OUT)                               :: available
      CHARACTER(LEN=*), INTENT(OUT)                      :: failure_reason
      INTEGER, ALLOCATABLE, INTENT(OUT), OPTIONAL        :: occupations(:)

      ! Original SSSP tables have maxima 1.45e-5 (norm), 3.45e-5 (charge),
      ! 1.34e-7 (q maximum) and 7.96e-8 (q radial L1). These are independent
      ! original-tabulation consistency checks, not decimal-rounding estimates.
      REAL(dp), PARAMETER :: norm_tolerance = 1.e-4_dp, charge_tolerance = 1.e-4_dp, &
                             maximum_tolerance = 1.e-6_dp, radial_tolerance = 1.e-6_dp

      INTEGER                                            :: first, i, j, l, matches, ncore, norb, nr, &
                                                            nuclear_charge, number_of_candidates, &
                                                            normalized_candidates
      INTEGER, ALLOCATABLE                               :: chosen(:), closed(:), selected(:), &
                                                            remaining(:)
      LOGICAL                                            :: found, maximum_passed, radial_passed
      REAL(dp)                                           :: charge, core_count, peak, radial_scale
      REAL(dp), ALLOCATABLE                              :: derivative(:), norm(:), q_core(:), &
                                                            q_orbital(:, :), radial(:), weights(:)

      available = .FALSE.
      failure_reason = 'AE core tau requires scalar PAW cache'
      IF (.NOT. pot%is_paw .OR. pot%has_so) RETURN
      IF (.NOT. ALLOCATED(pot%paw)) RETURN
      failure_reason = 'Missing AE core density or radial mesh'
      IF (.NOT. ALLOCATED(pot%r) .OR. .NOT. ALLOCATED(pot%rab)) RETURN
      IF (.NOT. ALLOCATED(pot%paw%rho_core)) RETURN
      nr = SIZE(pot%r)
      failure_reason = 'Invalid AE core density or radial mesh'
      IF (nr < 3) RETURN
      IF (SIZE(pot%rab) /= nr .OR. SIZE(pot%paw%rho_core) /= nr) RETURN
      IF (.NOT. ALL(ieee_is_finite(pot%r)) .OR. .NOT. ALL(ieee_is_finite(pot%rab))) RETURN
      IF (.NOT. ALL(ieee_is_finite(pot%paw%rho_core))) RETURN
      IF (ANY(pot%r < 0.0_dp) .OR. ANY(pot%rab <= 0.0_dp) .OR. ANY(pot%paw%rho_core < 0.0_dp)) RETURN
      IF (ANY(pot%r(2:) <= pot%r(:nr - 1))) RETURN
      failure_reason = 'Invalid PAW core electron count'
      CALL get_ptable_info(ADJUSTL(pot%symbol), number=nuclear_charge, found=found)
      IF (.NOT. found) RETURN
      IF (nuclear_charge < 1 .OR. .NOT. ieee_is_finite(pot%zion)) RETURN
      core_count = REAL(nuclear_charge, dp) - pot%zion
      IF (core_count < 0.0_dp .OR. core_count > REAL(nuclear_charge, dp)) RETURN
      ncore = NINT(core_count)
      IF (ABS(core_count - REAL(ncore, dp)) > 64.0_dp*EPSILON(1.0_dp)*REAL(nuclear_charge, dp)) RETURN

      IF (ncore == 0) THEN
         failure_reason = 'Nonzero AE core in a core-free PAW dataset'
         IF (ANY(pot%paw%rho_core /= 0.0_dp)) RETURN
         ALLOCATE (tau_ae(nr), SOURCE=0.0_dp)
         IF (PRESENT(occupations)) ALLOCATE (occupations(0))
         available = .TRUE.
         failure_reason = ''
         RETURN
      END IF

      ALLOCATE (weights, SOURCE=upf_radial_weights(pot))
      ALLOCATE (q_core, SOURCE=fourpi*pot%r**2*pot%paw%rho_core)
      charge = SUM(weights*q_core)
      failure_reason = 'AE core charge does not match Z minus Z_valence'
      IF (.NOT. ieee_is_finite(charge)) RETURN
      IF (ABS(charge - REAL(ncore, dp)) > charge_tolerance) RETURN
      failure_reason = 'Missing GIPAW core orbital table'
      IF (.NOT. ALLOCATED(pot%paw%gipaw_core_orbitals)) RETURN
      ASSOCIATE (orbitals => pot%paw%gipaw_core_orbitals)
         IF (.NOT. ALLOCATED(orbitals%wfc) .OR. .NOT. ALLOCATED(orbitals%indices)) RETURN
         IF (.NOT. ALLOCATED(orbitals%principal_quantum_numbers) .OR. .NOT. ALLOCATED(orbitals%angular_momenta)) RETURN
         norb = SIZE(orbitals%wfc, 2)
         failure_reason = 'Invalid GIPAW core orbital table'
         IF (SIZE(orbitals%wfc, 1) /= nr .OR. SIZE(orbitals%indices) /= norb) RETURN
         IF (SIZE(orbitals%principal_quantum_numbers) /= norb .OR. SIZE(orbitals%angular_momenta) /= norb) RETURN
         IF (.NOT. ALL(ieee_is_finite(orbitals%wfc))) RETURN
         IF (ANY(orbitals%angular_momenta < 0)) RETURN
         IF (ANY(orbitals%principal_quantum_numbers <= orbitals%angular_momenta)) RETURN
         DO i = 1, norb
            IF (orbitals%indices(i) /= i) RETURN
         END DO
         ALLOCATE (closed(norb), selected(norb), chosen(norb), remaining(norb + 1), &
                   norm(norb), q_orbital(nr, norb))
         DO i = 1, norb
            l = orbitals%angular_momenta(i)
            ! A shell larger than this entire core cannot be selected. Capping
            ! its count also avoids integer overflow for invalid large l metadata.
            closed(i) = ncore + 1
            IF (l <= (ncore - 2)/4) closed(i) = 2*(2*l + 1)
            norm(i) = SUM(weights*orbitals%wfc(:, i)**2)
            q_orbital(:, i) = REAL(closed(i), dp)*orbitals%wfc(:, i)**2
         END DO
      END ASSOCIATE
      failure_reason = 'Nonfinite GIPAW core orbital norm'
      IF (.NOT. ALL(ieee_is_finite(norm)) .OR. .NOT. ALL(ieee_is_finite(q_orbital))) RETURN
      remaining(norb + 1) = 0
      DO i = norb, 1, -1
         remaining(i) = MIN(ncore, remaining(i + 1) + MIN(ncore, closed(i)))
      END DO
      failure_reason = 'Incomplete GIPAW core set: insufficient closed-shell electrons'
      IF (remaining(1) < ncore) RETURN
      selected(:) = 0
      chosen(:) = 0
      matches = 0
      number_of_candidates = 0
      normalized_candidates = 0
      maximum_passed = .FALSE.
      radial_passed = .FALSE.
      peak = MAXVAL(q_core)
      radial_scale = SUM(weights*ABS(q_core))
      CALL visit_core_subset(1, 0)
      IF (matches == 0) THEN
         IF (number_of_candidates == 0) THEN
            failure_reason = 'No closed-shell GIPAW subset matches the core electron count'
         ELSE IF (normalized_candidates == 0) THEN
            failure_reason = 'GIPAW core orbital normalization check failed'
         ELSE IF (.NOT. maximum_passed) THEN
            failure_reason = 'GIPAW core radial q maximum check failed'
         ELSE IF (.NOT. radial_passed) THEN
            failure_reason = 'GIPAW core radial q L1 check failed'
         ELSE
            failure_reason = 'No GIPAW core subset passes both radial q checks'
         END IF
         RETURN
      END IF
      failure_reason = 'Ambiguous GIPAW closed-core assignment'
      IF (matches > 1) RETURN

      first = 1
      IF (pot%r(1) == 0.0_dp) first = 2
      failure_reason = 'AE core tau requires at least four positive radial samples'
      IF (nr - first + 1 < 4) RETURN
      ALLOCATE (tau_ae(nr), SOURCE=0.0_dp)
      ALLOCATE (radial(nr - first + 1), derivative(nr - first + 1))
      DO i = 1, norb
         IF (chosen(i) == 0) CYCLE
         radial(:) = pot%paw%gipaw_core_orbitals%wfc(first:, i)/pot%r(first:)
         CALL spline3ders(pot%r(first:), radial, pot%r(first:), dynew=derivative)
         j = SIZE(radial)
         DO WHILE (j > 2)
            IF (ANY(radial(j - 1:j) /= 0.0_dp)) EXIT
            j = j - 1
         END DO
         IF (radial(j) == 0.0_dp) derivative(j:) = 0.0_dp
         l = pot%paw%gipaw_core_orbitals%angular_momenta(i)
         tau_ae(first:) = tau_ae(first:) + 0.5_dp*REAL(chosen(i), dp)/fourpi* &
                          (derivative**2 + REAL(l, dp)*(REAL(l, dp) + 1.0_dp)*(radial/pot%r(first:))**2)
      END DO
      failure_reason = 'Nonfinite reconstructed AE core tau'
      IF (.NOT. ALL(ieee_is_finite(tau_ae))) THEN
         DEALLOCATE (tau_ae)
         RETURN
      END IF
      IF (PRESENT(occupations)) CALL MOVE_ALLOC(chosen, occupations)
      available = .TRUE.
      failure_reason = ''

   CONTAINS

! **************************************************************************************************
!> \brief Find the unique shell subset consistent with charge and radial density.
!> \param index Next shell to consider.
!> \param electrons Electron count of the current subset.
! **************************************************************************************************
      RECURSIVE SUBROUTINE visit_core_subset(index, electrons)
         INTEGER, INTENT(IN)                                :: index, electrons

         REAL(dp)                                           :: delta(nr), maximum_error, radial_error

         IF (matches > 1 .OR. electrons > ncore) RETURN
         IF (electrons + remaining(index) < ncore) RETURN
         IF (index <= norb) THEN
            selected(index) = 0
            CALL visit_core_subset(index + 1, electrons)
            selected(index) = closed(index)
            CALL visit_core_subset(index + 1, electrons + closed(index))
            selected(index) = 0
            RETURN
         END IF
         number_of_candidates = number_of_candidates + 1
         IF (ANY(ABS(norm - 1.0_dp) > norm_tolerance .AND. selected > 0)) RETURN
         normalized_candidates = normalized_candidates + 1
         delta = -q_core
         DO j = 1, norb
            IF (selected(j) > 0) delta = delta + q_orbital(:, j)
         END DO
         maximum_error = MAXVAL(ABS(delta))/peak
         radial_error = SUM(weights*ABS(delta))/radial_scale
         maximum_passed = maximum_passed .OR. maximum_error <= maximum_tolerance
         radial_passed = radial_passed .OR. radial_error <= radial_tolerance
         IF (maximum_error > maximum_tolerance .OR. radial_error > radial_tolerance) RETURN
         matches = matches + 1
         chosen(:) = selected
      END SUBROUTINE visit_core_subset

   END SUBROUTINE paw_core_kinetic_build_ae

END MODULE paw_core_kinetic
