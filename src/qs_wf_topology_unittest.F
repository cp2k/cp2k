!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

PROGRAM qs_wf_topology_unittest
   USE iso_fortran_env,                 ONLY: output_unit
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: pi
   USE orbital_pointers,                ONLY: deallocate_orbital_pointers,&
                                              init_orbital_pointers
   USE qs_wf_topology_curvature,        ONLY: curvature_density,&
                                              link_plaquette
   USE qs_wf_topology_snapshot,         ONLY: check_snapshot,&
                                              snapshot_overlap,&
                                              snapshot_type
   USE qs_wf_topology_symmetry,         ONLY: character_multiplicities,&
                                              inversion_representation
   USE qs_wf_topology_tqc,              ONLY: inversion_ebr_signature,&
                                              inversion_indicators
   USE qs_wf_topology_wilson,           ONLY: chern_from_wcc,&
                                              wcc_distance,&
                                              wilson_spectrum,&
                                              wilson_step,&
                                              z2_from_wcc

   IMPLICIT NONE
   REAL(KIND=dp), PARAMETER :: tol = 1.e-10_dp, reference_tol = 1.e-12_dp
   COMPLEX(KIND=dp), PARAMETER :: ii = CMPLX(0.0_dp, 1.0_dp, dp)
   COMPLEX(KIND=dp), PARAMETER :: identity(2, 2) = RESHAPE([1.0_dp, 0.0_dp, 0.0_dp, 1.0_dp], [2, 2])

   CALL check_bhz()
   CALL check_wilson_phases()
   CALL check_inversion()
   CALL check_ebr()
   CALL check_curvature()
   CALL check_snapshot_overlap()
   WRITE (output_unit, '(A)') 'Topology unit tests passed.'

CONTAINS

! **************************************************************************************************
!> \brief A nontrivial BHZ half-surface in a k-dependent occupied-space gauge.
! **************************************************************************************************
   SUBROUTINE check_bhz()
      INTEGER, PARAMETER                                 :: nline = 17, npoint = 17

      COMPLEX(dp)                                        :: gauge(2, 2), overlap(2, 2), &
                                                            PRODUCT(2, 2), states(4, 2, npoint)
      INTEGER                                            :: i, invariant, j, line, status
      REAL(dp)                                           :: angle, berry, kx, ky, min_sv, &
                                                            wcc(2, nline)

      DO line = 1, nline
         ky = pi*REAL(line - 1, dp)/REAL(nline - 1, dp)
         DO i = 1, npoint
            kx = 2*pi*REAL(i - 1, dp)/REAL(npoint, dp)
            CALL occupied_states(kx, ky, states(:, :, i))
            angle = 0.6_dp*SIN(kx + ky)
            gauge = COS(angle)*identity
            gauge(1, 2) = ii*SIN(angle)
            gauge(2, 1) = gauge(1, 2)
            states(:, :, i) = MATMUL(states(:, :, i), gauge)
         END DO
         product = identity
         DO i = 1, npoint
            j = MOD(i, npoint) + 1
            overlap = MATMUL(CONJG(TRANSPOSE(states(:, :, i))), states(:, :, j))
            CALL wilson_step(product, overlap, min_sv, status, tol)
            IF (status /= 0) ERROR STOP 'BHZ overlap failed'
         END DO
         CALL wilson_spectrum(product, wcc(:, line), berry, status)
         IF (status /= 0) ERROR STOP 'BHZ spectrum failed'
      END DO
      CALL z2_from_wcc(wcc, invariant, status, tol)
      IF (status /= 0 .OR. invariant /= 1) ERROR STOP 'Incorrect BHZ Z2 invariant'
   END SUBROUTINE check_bhz

! **************************************************************************************************
!> \brief Occupied states of the lattice BHZ Hamiltonian with mass -1.
!> \param kx First reduced angle
!> \param ky Second reduced angle
!> \param states Two occupied eigenvectors
! **************************************************************************************************
   SUBROUTINE occupied_states(kx, ky, states)
      REAL(KIND=dp), INTENT(IN)                          :: kx, ky
      COMPLEX(KIND=dp), INTENT(OUT)                      :: states(4, 2)

      COMPLEX(KIND=dp)                                   :: h(4, 4), work(16)
      INTEGER                                            :: status
      REAL(KIND=dp)                                      :: d, eigenvalues(4), rwork(10)

      d = -1.0_dp + COS(kx) + COS(ky)
      h(:, :) = 0.0_dp
      h(1, 1) = d
      h(2, 2) = -d
      h(1, 2) = CMPLX(SIN(kx), -SIN(ky), dp)
      h(2, 1) = CONJG(h(1, 2))
      h(3, 3) = d
      h(4, 4) = -d
      h(3, 4) = CMPLX(-SIN(kx), -SIN(ky), dp)
      h(4, 3) = CONJG(h(3, 4))
      CALL zheev('V', 'U', 4, h, 4, eigenvalues, work, SIZE(work), rwork, status)
      IF (status /= 0) ERROR STOP "BHZ diagonalization failed"
      states(:, :) = h(:, 1:2)
   END SUBROUTINE occupied_states

! **************************************************************************************************
!> \brief Polar spectrum and a known determinant winding across the WCC seam.
! **************************************************************************************************
   SUBROUTINE check_wilson_phases()
      COMPLEX(dp)                                        :: overlap(2, 2), PRODUCT(2, 2)
      INTEGER                                            :: i, invariant, status
      REAL(dp)                                           :: berry, min_sv, surface(1, 11), wcc(2), &
                                                            winding

      product = identity
      overlap = 0.0_dp
      CALL wilson_step(product, overlap, min_sv, status, tol)
      IF (status /= -2) ERROR STOP 'Singular overlap accepted'
      overlap(1, 1) = 0.8_dp*EXP(ii*0.2_dp*pi)
      overlap(2, 2) = 0.6_dp*EXP(ii*0.6_dp*pi)
      CALL wilson_step(product, overlap, min_sv, status, tol)
      IF (status /= 0 .OR. ABS(min_sv - 0.6_dp) > tol) ERROR STOP 'Incorrect minimum singular value'
      CALL wilson_spectrum(product, wcc, berry, status)
      IF (status /= 0 .OR. wcc_distance(wcc, [0.1_dp, 0.3_dp]) > tol .OR. &
          ABS(berry - 0.8_dp*pi) > tol) ERROR STOP 'Incorrect analytic Wilson spectrum'

      surface(1, :) = [(MODULO(0.55_dp + 0.1_dp*i, 1.0_dp), i=0, 10)]
      CALL chern_from_wcc(surface, invariant, winding, status, tol)
      IF (status /= 0 .OR. invariant /= 1 .OR. ABS(winding - 1) > tol) ERROR STOP 'Incorrect Chern winding'
      CALL chern_from_wcc(surface(:, 11:1:-1), invariant, winding, status, tol)
      IF (status /= 0 .OR. invariant /= -1) ERROR STOP 'Incorrect reversed Chern winding'
      CALL chern_from_wcc(surface(:, :10), invariant, winding, status, tol)
      IF (status /= -2) ERROR STOP 'Unclosed Chern surface accepted'
   END SUBROUTINE check_wilson_phases

! **************************************************************************************************
!> \brief Independent character multiplicities and metric-dependent inversion parity.
! **************************************************************************************************
   SUBROUTINE check_inversion()
      COMPLEX(dp)                                        :: coeff(4, 4), metric(2, 2), phase(2), &
                                                            table(6, 3)
      INTEGER                                            :: counts(2), multiplicities(3), status
      REAL(dp)                                           :: energy_error, error

      table(:, 1) = CMPLX([1, 1, 1, 1, 1, 1], 0, dp)
      table(:, 2) = CMPLX([1, 1, 1, -1, -1, -1], 0, dp)
      table(:, 3) = CMPLX([2, -1, -1, 0, 0, 0], 0, dp)
      CALL character_multiplicities(table(:, 1) + 2*table(:, 3), table, multiplicities, tol, status)
      IF (status /= 0 .OR. ANY(multiplicities /= [1, 0, 2])) ERROR STOP 'C3v decomposition failed'

      metric = 0.0_dp
      metric(1, 1) = 2.0_dp
      metric(2, 2) = 0.5_dp
      coeff = 0.0_dp
      coeff(:2, 1) = [CMPLX(0.5_dp, 0.0_dp, dp), ii]
      coeff(:2, 2) = [0.5_dp*ii, CMPLX(1.0_dp, 0.0_dp, dp)]
      coeff(3, 3) = SQRT(0.5_dp)
      coeff(4, 4) = SQRT(2.0_dp)
      phase = CMPLX([1, -1], 0, dp)
      CALL inversion_representation(metric, coeff, [1, 2], phase, [0.0_dp, 0.0_dp, 0.0_dp, 0.0_dp], .TRUE., &
                                    1.e-9_dp, 1.e-9_dp, counts, error, energy_error, status)
      IF (status /= 0 .OR. ANY(counts /= [2, 2])) ERROR STOP 'Metric/spinor parity failed'

      metric = 0.2_dp
      metric(1, 1) = 1.0_dp
      metric(2, 2) = 1.0_dp
      coeff(:2, 1) = 1.0_dp/SQRT(2.4_dp)
      phase = -1.0_dp
      CALL inversion_representation(metric, coeff(:2, :1), [2, 1], phase, [0.0_dp], .FALSE., &
                                    1.e-9_dp, 1.e-9_dp, counts, error, energy_error, status)
      IF (status /= 0 .OR. ANY(counts /= [0, 1])) ERROR STOP 'Zone-boundary inversion phase failed'
   END SUBROUTINE check_inversion

! **************************************************************************************************
!> \brief Atomic, stably obstructed and signed-only inversion signatures.
! **************************************************************************************************
   SUBROUTINE check_ebr()
      INTEGER                                            :: ebr(2, 8), odd(8), status, strong, &
                                                            weak(3), z4
      LOGICAL                                            :: nonnegative_atomic, signed_atomic

      ! A local odd pair at the origin and an even pair at a_x/2.
      odd = [1, 2, 1, 2, 1, 2, 1, 2]
      CALL inversion_ebr_signature(odd, 2, signed_atomic, nonnegative_atomic, ebr, status)
      IF (status /= 0 .OR. .NOT. signed_atomic .OR. .NOT. nonnegative_atomic) ERROR STOP 'Atomic EBR failed'
      IF (ebr(2, 1) /= 1 .OR. ebr(1, 2) /= 1 .OR. SUM(ebr) /= 2) ERROR STOP 'Incorrect EBR coefficients'

      odd = 0
      odd(6) = 1
      CALL inversion_indicators(odd, 1, 3, strong, weak, z4, status)
      IF (status /= 0 .OR. strong /= 1 .OR. ANY(weak /= [1, 0, 1]) .OR. z4 /= 1) ERROR STOP 'Incorrect indicators'
      CALL inversion_ebr_signature(odd, 1, signed_atomic, nonnegative_atomic, ebr, status)
      IF (status /= 0 .OR. signed_atomic .OR. nonnegative_atomic) ERROR STOP 'Stable obstruction missed'

      odd = 0
      odd(1) = 4
      CALL inversion_ebr_signature(odd, 4, signed_atomic, nonnegative_atomic, ebr, status)
      IF (status /= 0 .OR. .NOT. signed_atomic .OR. nonnegative_atomic) ERROR STOP 'Signed-only EBR missed'
   END SUBROUTINE check_ebr

! **************************************************************************************************
!> \brief Analytic C1 and all three C2 pairings of noncommuting 2x2 plaquettes.
! **************************************************************************************************
   SUBROUTINE check_curvature()
      INTEGER, PARAMETER                                 :: axis(6) = [1, 2, 3, 3, 2, 1]
      REAL(dp), PARAMETER :: angle(6) = [0.20_dp, 0.30_dp, -0.23_dp, 0.37_dp, -0.42_dp, 0.11_dp], &
         offset = 0.07_dp

      COMPLEX(dp)                                        :: diagonal(2, 2), p(2, 2, 6), &
                                                            rotation(2, 2), spin(2, 2, 3)
      INTEGER                                            :: i, status
      REAL(dp)                                           :: expected, maximum, value

      spin(:, :, 1) = RESHAPE([0.0_dp, 1.0_dp, 1.0_dp, 0.0_dp], [2, 2])
      spin(:, :, 2) = ii*RESHAPE([0.0_dp, 1.0_dp, -1.0_dp, 0.0_dp], [2, 2])
      spin(:, :, 3) = RESHAPE([1.0_dp, 0.0_dp, 0.0_dp, -1.0_dp], [2, 2])
      DO i = 2, 6
         p(:, :, i) = COS(angle(i))*identity + ii*SIN(angle(i))*spin(:, :, axis(i))
      END DO
      ! The oriented product rotates sigma_z into sigma_x. The common phase cancels in the C2 trace.
      rotation = RESHAPE([1.0_dp, 1.0_dp, -1.0_dp, 1.0_dp], [2, 2])/SQRT(2.0_dp)
      diagonal = 0.0_dp
      diagonal(1, 1) = EXP(ii*(offset + angle(1)))
      diagonal(2, 2) = EXP(ii*(offset - angle(1)))
      CALL link_plaquette(rotation, diagonal, rotation, identity, p(:, :, 1))
      CALL curvature_density(p(:, :, 1:1), 2, pi/2, value, maximum, status)
      IF (status /= 0 .OR. ABS(value + offset/pi) > reference_tol) ERROR STOP 'Incorrect determinant C1 phase'
      expected = (angle(1)*angle(6) - angle(2)*angle(5) + angle(3)*angle(4))/(2*pi*pi)
      CALL curvature_density(p, 4, pi/2, value, maximum, status)
      IF (status /= 0 .OR. ABS(value - expected) > reference_tol) ERROR STOP 'Incorrect non-Abelian C2 pairing'
      CALL curvature_density(p, 4, 0.1_dp, value, maximum, status)
      IF (status /= -3) ERROR STOP 'Unresolved C2 phase accepted'
   END SUBROUTINE check_curvature

! **************************************************************************************************
!> \brief Analytic moving-Gaussian overlap, normalization and directed adjoint.
! **************************************************************************************************
   SUBROUTINE check_snapshot_overlap()

      COMPLEX(KIND=dp)                                   :: m(1, 1), phase, reverse(1, 1)
      INTEGER                                            :: i
      REAL(KIND=dp)                                      :: gap, metric
      TYPE(snapshot_type)                                :: a, b

      CALL init_orbital_pointers(1)
      a%nao = 1
      a%rank = 1
      a%nspin = 1
      a%channel = 1
      DO i = 1, 3
         a%cell(i, i) = 20.0_dp
         a%inverse(i, i) = 0.05_dp
      END DO
      ALLOCATE (a%atoms(1), a%bands(1), a%energies(2), a%coefficients(1, 1))
      a%bands(1) = 1
      a%energies(:) = [-1.0_dp, 1.0_dp]
      a%coefficients(:, :) = 1.0_dp
      a%atoms(1)%kind = 1
      a%atoms(1)%count = 1
      ALLOCATE (a%atoms(1)%shells(1))
      ASSOCIATE (s => a%atoms(1)%shells(1))
         s%first = 1
         s%count = 1
         s%radius = 5.0_dp
         ALLOCATE (s%exponent(1), s%radii(1), s%contraction(1, 1))
         s%exponent(1) = 1.0_dp
         s%radii(1) = 5.0_dp
         s%contraction(1, 1) = (2.0_dp/pi)**0.75_dp
      END ASSOCIATE
      CALL check_snapshot(a, reference_tol, reference_tol, metric, gap)
      IF (metric > reference_tol .OR. ABS(gap - 2.0_dp) > reference_tol) ERROR STOP 'Incorrect snapshot metric or gap'
      b = a
      b%atoms(1)%center(1) = 0.7_dp
      b%atoms(1)%shells(1)%center(1) = 0.7_dp
      phase = EXP(CMPLX(0.0_dp, 0.3_dp, dp))
      b%coefficients(:, :) = phase
      CALL snapshot_overlap(a, b, a%k, b%k, m)
      IF (ABS(m(1, 1) - phase*EXP(-0.7_dp**2/2.0_dp)) > reference_tol) ERROR STOP 'Moving Gaussian overlap failed'
      CALL snapshot_overlap(b, a, b%k, a%k, reverse)
      IF (ABS(m(1, 1) - CONJG(reverse(1, 1))) > reference_tol) ERROR STOP 'Directed overlap adjoint failed'

      CALL deallocate_orbital_pointers()
   END SUBROUTINE check_snapshot_overlap

END PROGRAM qs_wf_topology_unittest
