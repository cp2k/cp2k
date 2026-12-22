!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

PROGRAM semilocal_ecp_unittest
   USE ai_overlap, ONLY: overlap
   USE ai_overlap_ppl, ONLY: ecploc_integral
   USE basis_set_types, ONLY: gto_basis_set_type
   USE external_potential_types, ONLY: sgp_potential_type
   USE ieee_arithmetic, ONLY: ieee_is_finite
   USE kinds, ONLY: dp
   USE libcp2k, ONLY: cp2k_finalize, &
                      cp2k_init
   USE mathconstants, ONLY: pi
   USE orbital_pointers, ONLY: init_orbital_pointers, &
                               ncoset
   USE relativistic_ecp, ONLY: ecp_rel_channel, &
                               ecp_relativistic_block
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
   USE semilocal_ecp, ONLY: ecp_packet, ecp_prefer_device, ecp_prepare_device, ecp_submit, ecp_finish
#endif
   USE semilocal_ecp, ONLY: &
      ecp_cache, ecp_center, ecp_collect, ecp_compress, ecp_evaluate, ecp_init, ecp_plan, &
      ecp_rule_cache, ecp_store_projection, ecp_work

   IMPLICIT NONE
   INTEGER, PARAMETER :: degree = 5, np = 2
   ! Largest accepted deviation of the semilocal ECP integrals from the two-centre
   ! overlaps. The last case, with the potential exponents 1.0e-5 and 1.0e6, loses
   ! digits by cancellation and reaches 3e-12 to 1.3e-11, depending on the compiler.
   REAL(dp), PARAMETER :: overlap_tolerance = 1.0e-11_dp, &
                          overlap_tolerance_wide_potential_exponents = 1.0e-10_dp
   REAL(dp), PARAMETER :: zero(3) = 0.0_dp
   TYPE(ecp_plan), TARGET :: plan
   TYPE(ecp_center) :: center
   INTEGER, PARAMETER :: home(3) = 0
   REAL(dp), POINTER :: h(:, :), reverse(:, :), density(:, :)
   TYPE(sgp_potential_type), TARGET :: pot
   TYPE(gto_basis_set_type), TARGET :: basis
   TYPE(ecp_work) :: worker
   INTEGER :: i, j, ld
   REAL(dp) :: rab(3), error, atom_energy, tolerance
   REAL(dp), ALLOCATABLE :: reference(:, :), sab(:, :), work(:, :, :)

   CALL cp2k_init()
   CALL init_orbital_pointers(degree + 1)
   CALL check_local_powers()
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
   CALL check_dispatch()
#endif
   CALL check_orders()

   ! All angular channels have the same radial potential. With A at the ECP
   ! centre the projector sum is the identity on the bra, even for the raised
   ! shells needed for forces. Absorb each radial Gaussian into the bra and
   ! compare with ordinary two-centre overlaps, independent of the quadrature.
   ALLOCATE (pot%nrpot(15, 0:10), pot%apot(15, 0:10), pot%bpot(15, 0:10))
   pot%nrpot = 0
   pot%apot = 0.0_dp
   pot%bpot = 0.0_dp
   pot%ecp_semi_local = .TRUE.
   pot%ppl_radius = 100.0_dp
   pot%sl_lmax = degree
   pot%npot = 2
   pot%nrpot = 2
   pot%apot(1, :) = 1.0_dp
   pot%apot(2, :) = -2.0_dp
   pot%bpot(1, :) = 0.4_dp
   pot%bpot(2, :) = 6.0_dp
   CALL ecp_init(plan, pot, degree + 1)
   IF (.NOT. plan%ready) ERROR STOP "Semilocal ECP plan unavailable"

   basis%nset = 1
   ALLOCATE (basis%lmax(1), basis%npgf(1), basis%zet(np, 1), basis%pgf_radius(np, 1))
   basis%lmax = degree
   basis%npgf = np
   basis%zet(:, 1) = [0.25_dp, 12.0_dp]
   basis%pgf_radius = 100.0_dp
   ld = np*ncoset(degree)
   ALLOCATE (reference(ld, ld), sab(ld, ld), work(ld, ld, 1))
   ALLOCATE (basis%first_sgf(1, 1), basis%nsgf_set(1), basis%set_radius(1), basis%sphi(ld, ld))
   basis%first_sgf = 1
   basis%nsgf_set = ld
   basis%set_radius = 100.0_dp
   basis%sphi = 0.0_dp
   DO i = 1, ld
      basis%sphi(i, i) = 1.0_dp
   END DO
   ALLOCATE (h(ld, ld), reverse(ld, ld), density(ld, ld))
   density = 0.0_dp
   density(1, 1) = 0.5_dp
   DO i = 0, 4
      tolerance = overlap_tolerance
      rab = i*[0.75_dp, -0.5_dp, 0.25_dp]
      IF (i == 3) THEN
         basis%zet(:, 1) = [1.0e-5_dp, 1.0e6_dp]
         rab = [0.002_dp, -0.001_dp, 0.0005_dp]
      ELSE IF (i == 4) THEN
         pot%bpot(1, :) = 1.0e-5_dp
         pot%bpot(2, :) = 1.0e6_dp
         basis%zet(:, 1) = [0.25_dp, 4.0_dp]
         CALL ecp_init(plan, pot, degree + 1, 1.0e-15_dp)
         tolerance = overlap_tolerance_wide_potential_exponents
      END IF
      center = ecp_center()
      h = 0.0_dp
      reverse = 0.0_dp
      CALL ecp_collect(center, 1, [1, 2], home, home, zero, -rab, NORM2(rab), basis, basis, h, density)
      CALL ecp_collect(center, 1, [2, 3], home, home, -rab, zero, NORM2(rab), basis, basis, reverse, density)
      CALL ecp_evaluate(center, plan, pot, .TRUE., atom_energy, worker)
      IF (center%count /= 3) ERROR STOP "Shared ECP neighbour not reused"
      reference = 0.0_dp
      DO j = 1, pot%npot(0)
         sab = 0.0_dp
         CALL overlap(degree, 0, np, basis%pgf_radius(:, 1), basis%zet(:, 1) + pot%bpot(j, 0), &
                      degree, 0, np, basis%pgf_radius(:, 1), basis%zet(:, 1), &
                      rab, NORM2(rab), sab, 0, .FALSE., work, ld)
         reference(:, :) = reference + pot%apot(j, 0)*sab
      END DO
      IF (.NOT. ALL(ieee_is_finite(h))) ERROR STOP "Non-finite semilocal ECP integral"
      error = MAXVAL(ABS(h - reference)/MAX(1.0_dp, ABS(reference)))
      WRITE (*, '(A,ES12.4)') "Semilocal ECP overlap error: ", error
      IF (error > tolerance) ERROR STOP "Semilocal ECP overlap mismatch"
      IF (.NOT. ALL(ieee_is_finite(reverse))) ERROR STOP "Non-finite swapped ECP integral"
      error = MAXVAL(ABS(TRANSPOSE(reverse) - reference)/MAX(1.0_dp, ABS(reference)))
      IF (error > tolerance) ERROR STOP "Semilocal ECP transpose mismatch"
      IF (ABS(atom_energy - 2*reference(1, 1)) > 1.0e-11_dp) ERROR STOP "Semilocal ECP density mismatch"
      IF (MAXVAL(ABS(center%sites(2)%gradient - 4*basis%zet(1, 1)*reference(1, 2:4))) > 1.0e-11_dp) THEN
         ERROR STOP "Semilocal ECP adjoint mismatch"
      END IF
   END DO
   center = ecp_center()
   h = 0.0_dp
   pot%bpot(1, :) = 0.4_dp
   pot%bpot(2, :) = 6.0_dp
   CALL ecp_init(plan, pot, degree + 1)
   CALL ecp_collect(center, 1, [1, 2], home, home, zero, [90.0_dp, 0.0_dp, 0.0_dp], 90.0_dp, basis, basis, h, density)
   CALL ecp_evaluate(center, plan, pot, .FALSE., atom_energy, worker)
   IF (ANY(h /= 0.0_dp)) ERROR STOP "Screened ECP block is not zero"
   DEALLOCATE (basis%lmax, basis%npgf, basis%zet, basis%pgf_radius)
   DEALLOCATE (basis%first_sgf, basis%nsgf_set, basis%set_radius, basis%sphi)
   DEALLOCATE (reference, sab, work, h, reverse, density)
   CALL check_response()
   CALL cp2k_finalize()

CONTAINS

! **************************************************************************************************
!> \brief Integrate r**(n-2) between two concentric s primitives.
! **************************************************************************************************
   SUBROUTINE check_local_powers()
      INTEGER                                            :: n
      REAL(dp)                                           :: block(1, 1), exact, order, &
                                                            scratch(1, 1, 1)

      DO n = 5, 8
         block = 0.0_dp
         CALL ecploc_integral(0, 0, 1, [10.0_dp], [0.2_dp], 0, 0, 1, [10.0_dp], [0.6_dp], &
                              1, [0.7_dp], [n], RESHAPE([1.0_dp], [1, 1]), 10.0_dp, &
                              zero, 0.0_dp, zero, 0.0_dp, zero, 0.0_dp, block, scratch)
         order = (n + 1)*0.5_dp
         exact = 2*pi*GAMMA(order)/1.5_dp**order
         IF (.NOT. (ABS(block(1, 1) - exact) < 1.e-12_dp)) ERROR STOP "Local ECP power mismatch"
      END DO
   END SUBROUTINE check_local_powers

! **************************************************************************************************
!> \brief Cover the former combined degree limit, an empty channel and an inert zero placeholder.
! **************************************************************************************************
   SUBROUTINE check_orders()
      USE upf_projector_integrals, ONLY: projector_angular_factors
      REAL(dp)                                           :: norm
      REAL(dp), ALLOCATABLE                              :: angular(:, :, :), shift(:, :)
      TYPE(ecp_plan)                                     :: high
      TYPE(sgp_potential_type)                           :: test

      ALLOCATE (test%nrpot(2, 0:10), test%apot(2, 0:10), test%bpot(2, 0:10))
      test%nrpot = 0
      test%apot = 0.0_dp
      test%bpot = 0.0_dp
      test%ecp_semi_local = .TRUE.
      test%sl_lmax = 10
      test%npot(10) = 2
      CALL ecp_init(high, test, 6)
      IF (high%ready) ERROR STOP "Empty ECP should have no semilocal work"
      test%apot(1, 10) = 1.0_dp
      test%bpot(1, 10) = 0.4_dp
      CALL ecp_init(high, test, 6)
      IF (.NOT. high%ready) ERROR STOP "High-order ECP plan unavailable"
      CALL projector_angular_factors(high%angular, 6, [1.0_dp, 2.0_dp, 3.0_dp], angular, shift)
      norm = SUM(angular(1, 101:121, 10)**2)
      IF (ABS(norm - 21.0_dp/(4*pi)) > 1.e-13_dp) ERROR STOP "High harmonic addition theorem"
      IF (.NOT. ALL(ieee_is_finite(angular)) .OR. MAXVAL(ABS(angular(:, :, 16))) == 0.0_dp) ERROR STOP "Missing l=16 terms"
   END SUBROUTINE check_orders

#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
! **************************************************************************************************
!> \brief Check the collective crossover without requiring a GPU or allocating dense matrices.
! **************************************************************************************************
   SUBROUTINE check_dispatch()
      INTEGER                                            :: c
      TYPE(ecp_center)                                   :: centers(3)
      TYPE(ecp_plan)                                     :: plans(2)
      TYPE(gto_basis_set_type), TARGET                   :: orbital

      ! Two equal tasks, each with 16 channels and 256 columns. The empty
      ! third centre has no kind, as on ranks owning only a subset of pairs.
      orbital%nsgf = 128
      plans(1)%angular%nproj = 16
      plans(2)%angular%nproj = 36
      DO c = 1, 2
         centers(c)%kind = 1
         centers(c)%count = 2
         centers(c)%npair = 1
         ALLOCATE (centers(c)%sites(2))
         centers(c)%sites(1)%basis => orbital
         centers(c)%sites(2)%basis => orbital
      END DO
      IF (.NOT. ecp_prefer_device(centers, plans, 1)) ERROR STOP "Missed aggregate ECP work at crossover"
      IF (ecp_prefer_device(centers, plans, 2)) ERROR STOP "Ignored ECP thread parallelism"
      centers(2)%kind = 2
      IF (.NOT. ecp_prefer_device(centers, plans, 8)) ERROR STOP "Missed indivisible ECP centre"
   END SUBROUTINE check_dispatch
#endif

   ! One unchanged and one reflected centre have identical product dimensions.
   ! Compare both with independent single-centre evaluations to catch stale
   ! angular projections in the cache.
! **************************************************************************************************
!> \brief Compare two cached centres to independent single-centre evaluations.
!> \param r Orbital centre displacements from the ECP.
! **************************************************************************************************
   SUBROUTINE check_cache(r)
      REAL(dp), INTENT(IN)                               :: r(3, 2)

      INTEGER                                            :: a, c, pass
      REAL(dp)                                           :: e0, energies(2), x(3, 2)
      REAL(dp), POINTER                                  :: mat(:, :)
      REAL(dp), TARGET                                   :: blocks(2, 2, 2)
      TYPE(ecp_cache), TARGET                            :: cache(2)
      TYPE(ecp_center), TARGET                           :: centers(2)
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      TYPE(ecp_packet), TARGET                           :: packets(2)
#endif

      DO pass = 1, 2
         blocks = 0.0_dp
         DO c = 1, 2
            centers(c) = ecp_center()
            x = r
            IF (pass == 2 .AND. c == 2) x = -r
            mat => blocks(:, :, c)
            CALL ecp_collect(centers(c), 1, [1, 2], home, home, x(:, 1), x(:, 2), &
                             NORM2(x(:, 1) - x(:, 2)), basis, basis, mat, density)
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
            IF (plan%use_device) THEN
               CALL ecp_prepare_device(centers(c), plan, pot, pass == 2, packets(c), cache(c))
               CYCLE
            END IF
#endif
            CALL ecp_evaluate(centers(c), plan, pot, pass == 2, energies(c), worker, cache(c))
         END DO
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
         IF (plan%use_device) THEN
            CALL ecp_submit(packets)
            IF (.NOT. ALL(packets%queued)) ERROR STOP "Unexpected ECP batch fallback"
            DO c = 1, 2
               CALL ecp_finish(centers(c), plan, pot, pass == 2, energies(c), worker, packets(c))
            END DO
         END IF
#endif
         IF (pass == 1) THEN
            DO c = 1, 2
               CALL ecp_store_projection(cache(c), centers(c))
            END DO
         END IF
      END DO
      DO c = 1, 2
         x = MERGE(r, -r, c == 1)
         center = ecp_center()
         h = 0.0_dp
         CALL ecp_collect(center, 1, [1, 2], home, home, x(:, 1), x(:, 2), &
                          NORM2(x(:, 1) - x(:, 2)), basis, basis, h, density)
         CALL ecp_evaluate(center, plan, pot, .TRUE., e0, worker)
         IF (.NOT. ALL(ieee_is_finite(blocks(:, :, c))) .OR. MAXVAL(ABS(h - blocks(:, :, c))) > 1.e-11_dp .OR. &
             ABS(e0 - energies(c)) > 1.e-11_dp) ERROR STOP "ECP cached matrix mismatch"
         DO a = 1, 2
            IF (.NOT. ALL(ieee_is_finite(centers(c)%sites(a)%gradient)) .OR. &
                MAXVAL(ABS(center%sites(a)%gradient - centers(c)%sites(a)%gradient)) > 1.e-11_dp) THEN
               ERROR STOP "ECP cached gradient mismatch"
            END IF
         END DO
      END DO
   END SUBROUTINE check_cache

! **************************************************************************************************
!> \brief Check forces and shear with finite differences of off-centre s/p shells.
! **************************************************************************************************
   SUBROUTINE check_response()
      REAL(dp), PARAMETER                                :: step = 2.0e-5_dp

      INTEGER                                            :: component, side, sign_
      REAL(dp) :: block0(2, 2), delta(2, 2), direction(3, 2), displaced(3, 2), e(-1:1), e0, &
         expected, grad(3, 2), gradient0(3, 2), r(3, 2), residual
      REAL(dp), POINTER                                  :: hx(:, :), hy(:, :), hz(:, :)
      TYPE(ecp_rule_cache)                               :: rule

      pot%sl_lmax = 1
      pot%apot(1, 1) = -0.75_dp
      pot%nrpot(2, 0) = 0
      CALL ecp_init(plan, pot, 2)
      basis%nset = 1
      ALLOCATE (basis%lmax(1), basis%npgf(1), basis%zet(2, 1), basis%pgf_radius(2, 1))
      ALLOCATE (basis%first_sgf(1, 1), basis%nsgf_set(1), basis%set_radius(1), basis%sphi(8, 2))
      basis%lmax = 1
      basis%nsgf = 2
      basis%npgf = 2
      basis%zet(:, 1) = [0.35_dp, 3.2_dp]
      basis%pgf_radius = 20.0_dp
      basis%first_sgf = 1
      basis%nsgf_set = 2
      basis%set_radius = 20.0_dp
      basis%sphi = 0.0_dp
      basis%sphi(1:5:4, 1) = [0.9_dp, -0.5_dp]
      basis%sphi(2:6:4, 2) = [0.5_dp, 0.6_dp]
      ALLOCATE (h(2, 2), density(2, 2))
      density = RESHAPE([0.6_dp, 0.1_dp, -0.3_dp, 0.4_dp], [2, 2])
      r(:, 1) = [-0.4_dp, 0.3_dp, 0.1_dp]
      r(:, 2) = [0.5_dp, -0.2_dp, 0.8_dp]
      CALL check_cache(r)
      ! Compare signed channels and all Cartesian derivatives to the
      ! original grid before differentiating the compressed rule itself.
      block0 = h
      DO side = 1, 2
         gradient0(:, side) = center%sites(side)%gradient
      END DO
      ! Narrow blocks favour diagonal weights. Changing the work profile
      ! must allow the same potential to switch to dense channel products.
      CALL ecp_compress(plan, pot, MAXVAL(basis%zet), 1.e8_dp, columns=1.e6_dp, cache=rule)
      IF (.NOT. ALLOCATED(plan%nodes) .OR. ALLOCATED(plan%channels)) ERROR STOP "Expected diagonal ECP rule"
      CALL check_cache(r)
      IF (MAXVAL(ABS(h - block0)) > 1.e-11_dp) ERROR STOP "Diagonal ECP block mismatch"
      CALL ecp_compress(plan, pot, MAXVAL(basis%zet), 1.e8_dp, columns=1.e3_dp, cache=rule)
      IF (.NOT. ALLOCATED(plan%channels)) ERROR STOP "Expected dense ECP channels"
      ! A new force plan can reuse the rule prepared for the matrix.
      CALL ecp_init(plan, pot, 2)
      CALL ecp_compress(plan, pot, MAXVAL(basis%zet), 1.e8_dp, columns=1.e3_dp, cache=rule)
      IF (.NOT. ALLOCATED(plan%nodes)) ERROR STOP "No compressed ECP grid"
      IF (.NOT. ALLOCATED(plan%channels)) ERROR STOP "No channel compression"
      IF (ANY(plan%nodes(2:) <= plan%nodes(:SIZE(plan%nodes) - 1))) ERROR STOP "Unsorted radial pivots"
      CALL check_cache(r)
      IF (MAXVAL(ABS(h - block0)) > 1.e-11_dp) ERROR STOP "Compressed ECP block mismatch"
      DO side = 1, 2
         IF (MAXVAL(ABS(center%sites(side)%gradient - gradient0(:, side))) > 1.e-11_dp) THEN
            ERROR STOP "Compressed ECP gradient mismatch"
         END IF
      END DO
      residual = 0.0_dp
      ALLOCATE (hx(2, 2), hy(2, 2), hz(2, 2))
      DO component = 1, 7
         direction = 0.0_dp
         IF (component <= 6) THEN
            side = (component - 1)/3 + 1
            direction(MOD(component - 1, 3) + 1, side) = 1.0_dp
         ELSE
            direction(1, :) = r(3, :)
         END IF
         center = ecp_center()
         hx = 0.0_dp
         hy = 0.0_dp
         hz = 0.0_dp
         CALL ecp_collect(center, 1, [1, 2], home, home, r(:, 1), r(:, 2), NORM2(r(:, 1) - r(:, 2)), basis, basis, &
                          hx, density, hy, hz, -direction(:, 1), -direction(:, 2))
         CALL ecp_evaluate(center, plan, pot, .FALSE., e0, worker)
         delta = 0.0_dp
         DO sign_ = -1, 1
            IF (sign_ == 0 .AND. component > 1) CYCLE
            displaced = r + sign_*step*direction
            ! Recreate the plan as in successive MD steps, retaining only the radial rule.
            CALL ecp_init(plan, pot, 2)
            CALL ecp_compress(plan, pot, MAXVAL(basis%zet), 1.e8_dp, columns=1.e3_dp, cache=rule)
            center = ecp_center()
            h = 0.0_dp
            CALL ecp_collect(center, 1, [1, 2], home, home, displaced(:, 1), displaced(:, 2), &
                             NORM2(displaced(:, 1) - displaced(:, 2)), basis, basis, h, density)
            CALL ecp_evaluate(center, plan, pot, sign_ == 0, e(sign_), worker)
            delta = delta + sign_*h
            IF (sign_ == 0) THEN
               grad(:, 1) = center%sites(1)%gradient
               grad(:, 2) = center%sites(2)%gradient
            END IF
         END DO
         IF (.NOT. ALL(ieee_is_finite(e)) .OR. .NOT. ALL(ieee_is_finite(grad))) ERROR STOP "Non-finite response"
         residual = MAX(residual, ABS((e(1) - e(-1))/(2*step) + SUM(direction*grad)))
         residual = MAX(residual, MAXVAL(ABS(delta/(2*step) - hx - hy - hz)))
      END DO
      DEALLOCATE (hx, hy, hz)
      WRITE (*, '(A,ES12.4)') "Semilocal ECP response error: ", residual
      IF (residual > 5.0e-9_dp) ERROR STOP "Semilocal ECP force or shear response mismatch"
      ! Same quadrature and dimensions, but opposite signed potential.
      pot%apot = -pot%apot
      CALL ecp_compress(plan, pot, MAXVAL(basis%zet), 1.e8_dp, columns=1.e3_dp, cache=rule)
      CALL check_cache(r)
      IF (MAXVAL(ABS(h + block0)) > 1.e-11_dp) ERROR STOP "Stale ECP rule after changing weights"
      pot%apot = -pot%apot
      CALL ecp_compress(plan, pot, MAXVAL(basis%zet), 0.0_dp)
      IF (ALLOCATED(plan%nodes) .OR. ALLOCATED(plan%metric) .OR. ALLOCATED(plan%channels)) THEN
         ERROR STOP "Stale radial pivots after fallback"
      END IF
      CALL check_relativistic(r)
      ! The two p projections cancel r**(-2) in the radial measure.
      pot%npot = 0
      pot%npot(1) = 1
      pot%nrpot(1, 1) = -2
      pot%apot(1, 1) = 1.0_dp
      basis%sphi(2:6:4, 2) = [1.0_dp, 0.0_dp]
      CALL ecp_init(plan, pot, 2)
      center = ecp_center()
      h = 0.0_dp
      CALL ecp_collect(center, 1, [1, 2], home, home, zero, zero, 0.0_dp, basis, basis, h, density)
      CALL ecp_evaluate(center, plan, pot, .FALSE., e0, worker)
      expected = (2*pi/3)*SQRT(pi/(2*basis%zet(1, 1) + pot%bpot(1, 1)))
      IF (ABS(h(2, 2) - expected) > 1.e-11_dp) ERROR STOP "Integrable negative radial power"
      DEALLOCATE (basis%lmax, basis%npgf, basis%zet, basis%pgf_radius)
      DEALLOCATE (basis%first_sgf, basis%nsgf_set, basis%set_radius, basis%sphi)
      DEALLOCATE (h, density)
   END SUBROUTINE check_response

! **************************************************************************************************
!> \brief Check Hermiticity, exchange and both centre derivatives of spin-orbit and outer-core terms.
!> \param r Displacements from the orbital centres to the potential.
! **************************************************************************************************
   SUBROUTINE check_relativistic(r)
      REAL(dp), INTENT(IN)                               :: r(3, 2)

      REAL(dp), PARAMETER                                :: step = 1.e-5_dp

      INTEGER                                            :: axis, d, side, sign_
      REAL(dp)                                           :: err, mat(2, 2, 0:3, 0:6), &
                                                            tmp(2, 2, 0:3, 0:0), v(2, 2, 0:3), &
                                                            x(3, 2)
      TYPE(ecp_rel_channel)                              :: channel(3)

      ALLOCATE (channel(1)%power, SOURCE=[1, 2])
      ALLOCATE (channel(1)%beta, SOURCE=[1.2_dp, 0.3_dp])
      ALLOCATE (channel(1)%c, SOURCE=[1.0_dp, -0.4_dp])
      channel(2) = channel(1)
      channel(2)%twice_j = 3
      ALLOCATE (channel(2)%alpha, SOURCE=[0.3_dp, 1.3_dp])
      ALLOCATE (channel(2)%coeff, SOURCE=[0.4_dp, 0.7_dp])
      channel(3) = channel(1)
      channel(3)%twice_j = 3
      ALLOCATE (channel(3)%alpha, SOURCE=[0.9_dp])
      ALLOCATE (channel(3)%coeff, SOURCE=[0.6_dp])
      channel(3)%c(:) = -channel(3)%c
      CALL ecp_relativistic_block(1, channel, basis, basis, r(:, 1), r(:, 2), mat)
      IF (.NOT. ALL(ieee_is_finite(mat))) ERROR STOP "Invalid GRPP"
      CALL ecp_relativistic_block(1, channel, basis, basis, r(:, 2), r(:, 1), tmp)
      err = 0.0_dp
      DO axis = 0, 3
         IF (MAXVAL(ABS(mat(:, :, axis, 0))) < 1.e-8_dp) ERROR STOP "Missing GRPP term"
         err = MAX(err, MAXVAL(ABS(mat(:, :, axis, 0) - MERGE(1, -1, axis == 0)*TRANSPOSE(tmp(:, :, axis, 0)))))
      END DO
      DO d = 1, 6
         side = (d - 1)/3 + 1
         axis = MOD(d - 1, 3) + 1
         v = 0.0_dp
         DO sign_ = -1, 1, 2
            x = r
            x(axis, side) = x(axis, side) - sign_*step
            CALL ecp_relativistic_block(1, channel, basis, basis, x(:, 1), x(:, 2), tmp)
            v = v + sign_*tmp(:, :, :, 0)
         END DO
         err = MAX(err, MAXVAL(ABS(mat(:, :, :, d) - v/(2*step))))
      END DO
      WRITE (*, '(A,ES12.4)') "Relativistic ECP exchange and derivative error: ", err
      IF (err > 5.e-9_dp) ERROR STOP "Relativistic ECP derivative mismatch"
   END SUBROUTINE check_relativistic
END PROGRAM semilocal_ecp_unittest
