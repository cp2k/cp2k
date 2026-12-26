!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Half-numerical overlaps with the original UPF radial projectors.
!>        Cartesian polynomials and angular products are integrated analytically.
!>        Only a radial quadrature remains; no fit or rotation of projector identities
!>        is performed. The UPF reader preserves the tabulated beta amplitude and
!>        includes the Ry-to-Hartree factor in the coupling matrix D.
! **************************************************************************************************
MODULE upf_projector_integrals
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
   USE ecp_gpu, ONLY: cp2k_upf_moments
#endif
   USE ai_cartesian_operators, ONLY: cartesian_ladder, &
                                     cartesian_ladder_map, &
                                     cartesian_translate
   USE gaunt_coefficients, ONLY: real_gaunt_coefficients
   USE kinds, ONLY: dp
   USE mathconstants, ONLY: fourpi, &
                            maxfac
   USE mathlib, ONLY: binomial
   USE orbital_pointers, ONLY: coset, indco, &
                               init_orbital_pointers, &
                               nco, &
                               ncoset
   USE orbital_transformation_matrices, ONLY: init_spherical_harmonics, &
                                              orbtramat
   USE spherical_harmonics, ONLY: y_lm
   USE upf_types, ONLY: atom_upfpot_type, &
                        upf_radial_weights
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'upf_projector_integrals'

   TYPE upf_projector_type
      INTEGER :: degree = -1, lmax = -1, harmonic_max = -1, nproj = 0
      REAL(KIND=dp) :: radius = 0.0_dp
      INTEGER, ALLOCATABLE :: radial_index(:), angular_index(:), lbeta(:)
      REAL(KIND=dp), ALLOCATABLE :: r(:), weighted_beta(:, :), d(:, :), gaunt(:, :, :)
      REAL(dp), ALLOCATABLE :: d_so(:, :, :)
   END TYPE upf_projector_type

   PUBLIC :: upf_projector_type, upf_projector_init, upf_projector_overlap
   PUBLIC :: upf_projector_bloch_overlap, projector_angular_factors, angular_operators
   PUBLIC :: upf_projector_angular_init, upf_projector_product_gaunt

   PUBLIC :: bessel_sequence

CONTAINS

! **************************************************************************************************
!> \brief Evaluate exp(-t) times all modified spherical Bessel functions through lmax.
!>        Use a positive series where upward recurrence suffers from cancellation.
!> \param t Nonnegative argument.
!> \param f Scaled values.
! **************************************************************************************************
   PURE SUBROUTINE bessel_sequence(t, f)
      REAL(dp), INTENT(IN)                               :: t
      REAL(dp), INTENT(OUT)                              :: f(0:)

      INTEGER                                            :: k, l, n
      REAL(dp)                                           :: ex, invt, seed, term

      ! n*(n+1)/(2*t) measures the first relative correction in the large-t expansion.
      ! Avoid upward cancellation below t=6. Above 600, use recurrence before exp(-t) underflows.
      n = UBOUND(f, 1)
      IF (t == 0.0_dp) THEN
         f = 0.0_dp
         f(0) = 1.0_dp
      ELSE IF (t < MIN(600.0_dp, MAX(6.0_dp, 0.5_dp*n*(n + 1)))) THEN
         seed = EXP(-t)
         ! Adjacent series terms differ by (2*n+2*k+1)/t. Recover
         ! both highest orders from one sum, then recur down without
         ! cancellation. The leading seed exp(-t)*t**n/(2*n+1)!! becomes
         ! tiny near zero. Use separate series below 1e-10 through order 24,
         ! and switch earlier (1e-4) at higher orders to protect the seed.
         IF (n >= 2 .AND. t >= MERGE(1.e-10_dp, 1.e-4_dp, n <= 24)) THEN
            DO l = 0, n - 1
               seed = seed*t/(2*l + 3)
            END DO
            term = seed
            f(n) = seed
            f(n - 1) = seed*(2*n + 1)
            k = 0
            DO WHILE (term > EPSILON(t)*f(n))
               k = k + 1
               term = term*(t*t)/REAL(2*k*(2*n + 2*k + 1), dp)
               f(n) = f(n) + term
               f(n - 1) = f(n - 1) + term*(2*n + 2*k + 1)
            END DO
            invt = 1.0_dp/t
            f(n - 1) = f(n - 1)*invt
            DO l = n - 1, 1, -1
               f(l - 1) = f(l + 1) + (2*l + 1)*invt*f(l)
            END DO
            RETURN
         END IF
         DO l = 0, n
            term = seed
            f(l) = seed
            k = 0
            DO WHILE (term > EPSILON(t)*f(l))
               k = k + 1
               term = term*(t*t)/REAL(2*k*(2*l + 2*k + 1), dp)
               f(l) = f(l) + term
            END DO
            seed = seed*t/(2*l + 3)
         END DO
      ELSE
         invt = 1.0_dp/t
         ex = EXP(-2*t)
         f(0) = 0.5_dp*(1.0_dp - ex)*invt
         IF (n > 0) f(1) = (0.5_dp*(1.0_dp + ex) - f(0))*invt
         DO l = 1, n - 1
            f(l + 1) = f(l - 1) - (2*l + 1)*invt*f(l)
         END DO
      END IF
   END SUBROUTINE bessel_sequence

! **************************************************************************************************
!> \brief Contract atom-local hard projectors with native Gaussian AOs and explicit Bloch images.
!>        Only the original radial quadrature is numerical. Gaussian Cartesian integrals and
!>        AO-center derivatives use the existing UPF integrator, without a uniform-grid solve.
!> \param basis Native contracted ORB basis and unchanged primitive normalization.
!> \param hard Atom-local transformed projectors, including enough derivative degree.
!> \param center Home projector center.
!> \param ao_center Home Gaussian center.
!> \param cell Cartesian lattice vectors.
!> \param images Fixed integer Gaussian images.
!> \param reduced_k Bloch vector, with phase exp(i*2*pi*k.image).
!> \param overlaps Hard projector bras against Gaussian AO columns, without occupations.
!> \param response Optional joint first response.
!> \param center_response Optional projector-center displacement.
!> \param ao_response Optional Gaussian-center displacement.
!> \param cell_response Optional lattice displacement.
!> \param reduced_k_response Optional reduced Bloch-vector displacement.
!> \param kinetic Optional projector overlaps with the Gaussian kinetic operator.
!> \param kinetic_response Optional joint first response of the kinetic overlaps.
!> \param gradient Optional Cartesian derivatives with respect to the AO center at fixed Bloch phase.
! **************************************************************************************************
   SUBROUTINE upf_projector_bloch_overlap(basis, hard, center, ao_center, cell, images, reduced_k, overlaps, &
                                          response, center_response, ao_response, cell_response, reduced_k_response, &
                                          kinetic, kinetic_response, gradient)
      USE basis_set_types, ONLY: gto_basis_set_type
      USE mathconstants, ONLY: twopi
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      TYPE(upf_projector_type), INTENT(IN)               :: hard
      REAL(dp), INTENT(IN)                               :: center(3), ao_center(3), cell(3, 3)
      INTEGER, INTENT(IN)                                :: images(:, :)
      REAL(dp), INTENT(IN)                               :: reduced_k(3)
      COMPLEX(dp), INTENT(OUT)                           :: overlaps(:, :)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: center_response(3), ao_response(3), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(3)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: kinetic(:, :), kinetic_response(:, :), &
                                                            gradient(:, :, :)

      COMPLEX(dp)                                        :: phase, phase_response
      INTEGER                                            :: axis, derivative_index, first, image, &
                                                            iset, last, nder, np, nshell, powers(3)
      LOGICAL                                            :: moving
      REAL(dp)                                           :: direction(3), displacement(3), dk(3), &
                                                            shift(3)
      REAL(dp), ALLOCATABLE                              :: contracted(:, :), derivative(:, :), &
                                                            integrals(:, :, :)

      CPASSERT(SIZE(images, 1) == 3)
      CPASSERT(ALL(SHAPE(overlaps) == [hard%nproj, basis%nsgf]))
      IF (PRESENT(response)) THEN
         CPASSERT(ALL(SHAPE(response) == SHAPE(overlaps)))
         response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      IF (PRESENT(gradient)) THEN
         CPASSERT(ALL(SHAPE(gradient) == [hard%nproj, basis%nsgf, 3]))
         gradient = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      IF (PRESENT(kinetic)) THEN
         CPASSERT(ALL(SHAPE(kinetic) == SHAPE(overlaps)))
         kinetic = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      IF (PRESENT(kinetic_response)) THEN
         CPASSERT(PRESENT(kinetic))
         CPASSERT(ALL(SHAPE(kinetic_response) == SHAPE(overlaps)))
         kinetic_response = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      overlaps = CMPLX(0.0_dp, 0.0_dp, dp)
      dk = 0.0_dp
      IF (PRESENT(reduced_k_response)) dk = reduced_k_response
      DO image = 1, SIZE(images, 2)
         shift = MATMUL(cell, REAL(images(:, image), dp))
         displacement = center - ao_center - shift
         direction = 0.0_dp
         IF (PRESENT(ao_response)) direction = direction + ao_response
         IF (PRESENT(center_response)) direction = direction - center_response
         IF (PRESENT(cell_response)) direction = direction + MATMUL(cell_response, REAL(images(:, image), dp))
         phase = EXP(CMPLX(0.0_dp, twopi*DOT_PRODUCT(reduced_k, REAL(images(:, image), dp)), dp))
         phase_response = CMPLX(0.0_dp, twopi*DOT_PRODUCT(dk, REAL(images(:, image), dp)), dp)*phase
         ! With no relative motion the directional response only differentiates the Bloch phase.
         moving = ANY(direction /= 0.0_dp)
         nder = 0
         IF (PRESENT(gradient) .OR. (PRESENT(response) .AND. moving)) nder = 1
         IF (PRESENT(kinetic)) nder = 2
         IF (PRESENT(kinetic_response) .AND. moving) nder = 3
         DO iset = 1, basis%nset
            ! Twice the native Gaussian radius retains a margin beyond the native tail threshold.
            IF (NORM2(displacement) > 2.0_dp*basis%set_radius(iset) + hard%radius) CYCLE
            nshell = basis%nshell(iset)
            first = MINVAL(basis%first_sgf(:nshell, iset))
            last = MAXVAL(basis%last_sgf(:nshell, iset))
            np = basis%npgf(iset)*ncoset(basis%lmax(iset))
            ALLOCATE (integrals(np, hard%nproj, ncoset(nder)), contracted(last - first + 1, hard%nproj))
            CALL upf_projector_overlap(hard, basis%lmax(iset), basis%zet(:basis%npgf(iset), iset), &
                                       displacement, nder, integrals)
            contracted(:, :) = MATMUL(TRANSPOSE(basis%sphi(:np, first:last)), integrals(:, :, 1))
            overlaps(:, first:last) = overlaps(:, first:last) + phase*TRANSPOSE(contracted)
            IF (PRESENT(gradient)) THEN
               DO axis = 1, 3
                  gradient(:, first:last, axis) = gradient(:, first:last, axis) + phase* &
                                                TRANSPOSE(MATMUL(TRANSPOSE(basis%sphi(:np, first:last)), integrals(:, :, axis + 1)))
               END DO
            END IF
            IF (PRESENT(response)) response(:, first:last) = response(:, first:last) + phase_response*TRANSPOSE(contracted)
            IF (PRESENT(response) .AND. moving) THEN
               ALLOCATE (derivative(last - first + 1, hard%nproj))
               derivative = 0.0_dp
               DO axis = 1, 3
                  IF (direction(axis) == 0.0_dp) CYCLE
                  derivative(:, :) = derivative + direction(axis)* &
                                     MATMUL(TRANSPOSE(basis%sphi(:np, first:last)), integrals(:, :, axis + 1))
               END DO
               response(:, first:last) = response(:, first:last) + phase*TRANSPOSE(derivative)
               DEALLOCATE (derivative)
            END IF
            IF (PRESENT(kinetic)) THEN
               contracted = 0.0_dp
               DO axis = 1, 3
                  powers = 0
                  powers(axis) = 2
                  derivative_index = coset(powers(1), powers(2), powers(3))
                  contracted(:, :) = contracted - 0.5_dp* &
                                     MATMUL(TRANSPOSE(basis%sphi(:np, first:last)), integrals(:, :, derivative_index))
               END DO
               kinetic(:, first:last) = kinetic(:, first:last) + phase*TRANSPOSE(contracted)
               IF (PRESENT(kinetic_response)) THEN
                  kinetic_response(:, first:last) = kinetic_response(:, first:last) + phase_response*TRANSPOSE(contracted)
               END IF
               IF (PRESENT(kinetic_response) .AND. moving) THEN
                  ALLOCATE (derivative(last - first + 1, hard%nproj))
                  derivative = 0.0_dp
                  DO axis = 1, 3
                     DO derivative_index = 1, 3
                        IF (direction(derivative_index) == 0.0_dp) CYCLE
                        powers = 0
                        powers(axis) = 2
                        powers(derivative_index) = powers(derivative_index) + 1
                        derivative(:, :) = derivative - 0.5_dp*direction(derivative_index)* &
                                           MATMUL(TRANSPOSE(basis%sphi(:np, first:last)), &
                                                  integrals(:, :, coset(powers(1), powers(2), powers(3))))
                     END DO
                  END DO
                  kinetic_response(:, first:last) = kinetic_response(:, first:last) + phase*TRANSPOSE(derivative)
                  DEALLOCATE (derivative)
               END IF
            END IF
            DEALLOCATE (integrals, contracted)
         END DO
      END DO
   END SUBROUTINE upf_projector_bloch_overlap

! **************************************************************************************************
!> \brief Prepare immutable radial and angular data outside parallel regions.
!> \param pot Original UPF data, including beta(r), not r*beta(r).
!> \param degree Largest Cartesian degree needed (AO degree + derivatives/moments).
!> \param projectors Prepared data; reinitializing also releases the previous allocation.
! **************************************************************************************************
   SUBROUTINE upf_projector_init(pot, degree, projectors)
      TYPE(atom_upfpot_type), INTENT(IN)                 :: pot
      INTEGER, INTENT(IN)                                :: degree
      TYPE(upf_projector_type), INTENT(OUT)              :: projectors

      INTEGER                                            :: i, j, n, p, q
      REAL(dp), ALLOCATABLE                              :: weights(:)

      CPASSERT(degree >= 0)
      IF (pot%has_so .AND. (pot%is_ultrasoft .OR. pot%is_paw .OR. .NOT. ALLOCATED(pot%dion_so))) THEN
         CPABORT("Spin-orbit UPF requires NC data with j projectors")
      END IF
      CPASSERT(pot%number_of_proj > 0)
      CALL upf_projector_angular_init(pot%lbeta, degree, projectors)

      n = SIZE(pot%r)
      CPASSERT(n >= 3)
      CPASSERT(SIZE(pot%rab) == n)
      CPASSERT(SIZE(pot%beta, 1) == n)
      CPASSERT(SIZE(pot%beta, 2) == pot%number_of_proj)
      CPASSERT(ALL(pot%r(2:) > pot%r(:n - 1)))
      CPASSERT(ALL(pot%rab > 0.0_dp))
      ALLOCATE (projectors%r(n))
      projectors%r(:) = pot%r
      ALLOCATE (weights(n))
      weights(:) = upf_radial_weights(pot)*pot%r**2
      ALLOCATE (projectors%weighted_beta(n, pot%number_of_proj))
      DO i = 1, pot%number_of_proj
         projectors%weighted_beta(:, i) = weights*pot%beta(:, i)
         DO j = n, 1, -1
            IF (pot%beta(j, i) /= 0.0_dp) THEN
               projectors%radius = MAX(projectors%radius, pot%r(j))
               EXIT
            END IF
         END DO
      END DO

      ALLOCATE (projectors%d(projectors%nproj, projectors%nproj))
      projectors%d = 0.0_dp
      DO p = 1, projectors%nproj
         DO q = 1, projectors%nproj
            i = projectors%radial_index(p)
            j = projectors%radial_index(q)
            IF (projectors%angular_index(p) == projectors%angular_index(q)) THEN
               projectors%d(p, q) = pot%dion(i, j)
            ELSE IF (pot%lbeta(i) /= pot%lbeta(j)) THEN
               CPASSERT(ABS(pot%dion(i, j)) < 1.e-12_dp)
            END IF
         END DO
      END DO

      IF (pot%has_so) CALL upf_spin_orbit_init(pot, projectors)
   END SUBROUTINE upf_projector_init

! **************************************************************************************************
!> \brief Imaginary part of -i r cross grad on real solid harmonics, in CP2K magnetic order.
!> \param l Angular degree.
!> \param op Identity and three real antisymmetric generators.
! **************************************************************************************************
   SUBROUTINE angular_operators(l, op)
      INTEGER, INTENT(IN)                                :: l
      REAL(dp), INTENT(OUT)                              :: op(:, :, 0:)

      INTEGER                                            :: axis, i, j, k, p(3), q(3), s, t
      REAL(dp)                                           :: rotated(2*l + 1, nco(l))

      op = 0.0_dp
      DO i = 1, 2*l + 1
         op(i, i, 0) = 1.0_dp
      END DO
      DO axis = 1, 3
         j = MOD(axis, 3) + 1
         k = MOD(axis + 1, 3) + 1
         rotated = 0.0_dp
         DO s = 1, nco(l)
            p = indco(:, ncoset(l - 1) + s)
            IF (p(j) > 0) THEN
               q = p
               q(j) = q(j) - 1
               q(k) = q(k) + 1
               t = coset(q(1), q(2), q(3)) - ncoset(l - 1)
               rotated(:, t) = rotated(:, t) + p(j)*orbtramat(l)%slm(:, s)
            END IF
            IF (p(k) > 0) THEN
               q = p
               q(k) = q(k) - 1
               q(j) = q(j) + 1
               t = coset(q(1), q(2), q(3)) - ncoset(l - 1)
               rotated(:, t) = rotated(:, t) - p(k)*orbtramat(l)%slm(:, s)
            END IF
         END DO
         op(:, :, axis) = MATMUL(orbtramat(l)%slm_inv, TRANSPOSE(rotated))
         op(:, :, axis) = 0.5_dp*(op(:, :, axis) - TRANSPOSE(op(:, :, axis)))
      END DO
   END SUBROUTINE angular_operators

! **************************************************************************************************
!> \brief Expand the radial L.S coupling in the real harmonic basis used for UPF overlaps.
!> \param pot NC dataset with j-resolved coupling.
!> \param projectors Scalar and spin-orbit couplings in identical projector order.
! **************************************************************************************************
   SUBROUTINE upf_spin_orbit_init(pot, projectors)
      TYPE(atom_upfpot_type), INTENT(IN)                 :: pot
      TYPE(upf_projector_type), INTENT(INOUT)            :: projectors

      INTEGER                                            :: first, i, j, l, last, nm, offset
      REAL(dp), ALLOCATABLE                              :: op(:, :, :)

      ALLOCATE (projectors%d_so(projectors%nproj, projectors%nproj, 3), SOURCE=0.0_dp)
      DO l = 1, projectors%lmax
         IF (.NOT. ANY(pot%lbeta == l)) CYCLE
         nm = 2*l + 1
         ALLOCATE (op(nm, nm, 0:3))
         CALL angular_operators(l, op)
         first = 1
         DO i = 1, pot%number_of_proj
            last = first + 2*pot%lbeta(i)
            IF (pot%lbeta(i) == l) THEN
               offset = 1
               DO j = 1, pot%number_of_proj
                  ! The spinor builder expects -Im(L) and applies the spin 1/2.
                  IF (pot%lbeta(j) == l) THEN
                     projectors%d_so(first:last, offset:offset + nm - 1, :) = -pot%dion_so(i, j)*op(:, :, 1:3)
                  END IF
                  offset = offset + 2*pot%lbeta(j) + 1
               END DO
            END IF
            first = last + 1
         END DO
         DEALLOCATE (op)
      END DO
   END SUBROUTINE upf_spin_orbit_init

! **************************************************************************************************
!> \brief Prepare only the native real-harmonic mapping and angular product coefficients.
!>        This also supports occupied core orbitals without manufacturing radial projectors.
!> \param lbeta Radial-channel angular momenta, in the requested original channel order.
!> \param degree Largest Cartesian degree; at least max(lbeta) for harmonic products.
!> \param projectors Angular cache; radial and coupling arrays remain unallocated.
! **************************************************************************************************
   SUBROUTINE upf_projector_angular_init(lbeta, degree, projectors)
      INTEGER, INTENT(IN)                                :: lbeta(:), degree
      TYPE(upf_projector_type), INTENT(OUT)              :: projectors

      INTEGER, PARAMETER                                 :: xyz(3) = [4, 2, 3]

      INTEGER                                            :: axis, i, j, k, l, m, n, nh, p, &
                                                            powers(3), previous, s
      INTEGER, POINTER                                   :: count_(:, :), source(:, :, :)
      REAL(dp), POINTER                                  :: factor(:, :, :)

      CPASSERT(degree >= 0 .AND. SIZE(lbeta) > 0)
      CPASSERT(ALL(lbeta >= 0))
      projectors%degree = degree
      projectors%lmax = MAXVAL(lbeta)
      projectors%harmonic_max = degree + projectors%lmax
      ! Only the projector transformation needs (2*l)!; the product
      ! harmonics are generated by normalized recurrence, not factorials.
      CPASSERT(projectors%lmax <= maxfac/2 .AND. degree <= maxfac)
      CALL init_orbital_pointers(projectors%harmonic_max)
      CALL init_spherical_harmonics(projectors%lmax, -1)
      ALLOCATE (projectors%lbeta, SOURCE=lbeta)
      projectors%nproj = SUM(2*lbeta + 1)
      ALLOCATE (projectors%radial_index(projectors%nproj), projectors%angular_index(projectors%nproj))
      p = 0
      DO i = 1, SIZE(lbeta)
         l = lbeta(i)
         DO m = 1, 2*l + 1
            p = p + 1
            projectors%radial_index(p) = i
            projectors%angular_index(p) = l*l + m
         END DO
      END DO
      ! G(s,lm,lambda*nu) = integral Omega**s Y_lm(Omega) Y_lambda,nu(Omega).
      ALLOCATE (projectors%gaunt(ncoset(degree), (projectors%lmax + 1)**2, &
                                 (projectors%harmonic_max + 1)**2))
      projectors%gaunt = 0.0_dp
      DO p = 1, projectors%nproj
         i = projectors%angular_index(p)
         projectors%gaunt(1, i, i) = 1.0_dp
      END DO
      IF (degree == 0) RETURN

      ! Multiplication by a direction cosine couples only l to l+/-1,
      ! with at most two magnetic partners each. Build the angular moments
      ! recursively rather than subtracting large Cartesian expansions.
      nh = projectors%harmonic_max
      CALL real_gaunt_coefficients(factor, nh, 1, nh, source, count_)
      factor = SQRT(fourpi/3.0_dp)*factor
      DO s = 2, ncoset(degree)
         powers = indco(:, s)
         k = SUM(powers)
         axis = MAXLOC(powers, DIM=1)
         powers(axis) = powers(axis) - 1
         previous = coset(powers(1), powers(2), powers(3))
         axis = xyz(axis)
         DO i = 1, (k + projectors%lmax + 1)**2
            DO n = 1, count_(i, axis)
               j = source(i, axis, n)
               projectors%gaunt(s, :, i) = projectors%gaunt(s, :, i) + factor(i, axis, j)*projectors%gaunt(previous, :, j)
            END DO
         END DO
      END DO
      DEALLOCATE (factor, source, count_)
   END SUBROUTINE upf_projector_angular_init

! **************************************************************************************************
!> \brief Angular product coefficients for two native real-harmonic projectors.
!> \param projectors Prepared projectors with Cartesian degree at least their largest l.
!> \param gaunt Integral of Y_p Y_q Y_LM, in magnetic-projector order.
! **************************************************************************************************
   SUBROUTINE upf_projector_product_gaunt(projectors, gaunt)
      TYPE(upf_projector_type), INTENT(IN)               :: projectors
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: gaunt(:, :, :)

      INTEGER                                            :: l, m, nlm, p, q, s

      CPASSERT(projectors%degree >= projectors%lmax)
      nlm = (2*projectors%lmax + 1)**2
      ALLOCATE (gaunt(projectors%nproj, projectors%nproj, nlm))
      gaunt = 0.0_dp
      DO q = 1, projectors%nproj
         l = projectors%lbeta(projectors%radial_index(q))
         m = projectors%angular_index(q) - l*l
         DO p = 1, projectors%nproj
            DO s = 1, nco(l)
               gaunt(p, q, :) = gaunt(p, q, :) + orbtramat(l)%slm(m, s)* &
                                projectors%gaunt(ncoset(l - 1) + s, projectors%angular_index(p), :nlm)
            END DO
         END DO
      END DO
   END SUBROUTINE upf_projector_product_gaunt

! **************************************************************************************************
!> \brief Normalized real harmonics in CP2K order, including on the polar axis.
!> \param u Unit direction.
!> \param nh Highest product degree.
!> \param y Real harmonics indexed by l*l+l+1+m.
! **************************************************************************************************
   PURE SUBROUTINE real_harmonics(u, nh, y)
      REAL(dp), INTENT(IN)                               :: u(3)
      INTEGER, INTENT(IN)                                :: nh
      REAL(dp), INTENT(OUT)                              :: y(:)

      COMPLEX(dp)                                        :: phase, xy
      INTEGER                                            :: i, l, m
      REAL(dp)                                           :: a, b, cur, diagonal, prev, val

      xy = CMPLX(u(1), u(2), dp)
      phase = CMPLX(1.0_dp, 0.0_dp, dp)
      diagonal = 1.0_dp/SQRT(fourpi)
      DO m = 0, nh
         IF (m > 0) THEN
            phase = phase*xy
            diagonal = diagonal*SQRT(REAL(2*m + 1, dp)/(2*m))
            IF (m == 1) diagonal = diagonal*SQRT(2.0_dp)
         END IF
         prev = 0.0_dp
         cur = diagonal
         DO l = m, nh
            i = l*l + l + 1
            y(i + m) = cur*REAL(phase, dp)
            IF (m > 0) y(i - m) = cur*AIMAG(phase)
            IF (l == nh) EXIT
            a = SQRT(REAL((2*l + 3)*(2*l + 1), dp)/((l + 1)**2 - m*m))
            b = SQRT(REAL(l*l - m*m, dp)/MAX(1, 4*l*l - 1))
            val = a*(u(3)*cur - b*prev)
            prev = cur
            cur = val
         END DO
      END DO
   END SUBROUTINE real_harmonics

! **************************************************************************************************
!> \brief Angular projection of Cartesian monomials and translation to the
!>        basis centre, common to UPF projectors and semilocal ECPs.
!> \param projectors Precomputed angular products.
!> \param degree Maximum Cartesian degree including derivatives.
!> \param rac Projector centre minus basis centre.
!> \param angular Coefficients of the modified spherical Bessel functions.
!> \param shift Optional translation matrix cached for semilocal ECP contractions.
! **************************************************************************************************
   SUBROUTINE projector_angular_factors(projectors, degree, rac, angular, shift)
      TYPE(upf_projector_type), INTENT(IN)               :: projectors
      INTEGER, INTENT(IN)                                :: degree
      REAL(dp), INTENT(IN)                               :: rac(3)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: angular(:, :, :)
      REAL(dp), ALLOCATABLE, INTENT(OUT), OPTIONAL       :: shift(:, :)

      INTEGER                                            :: a(3), axis, b(3), i, lambda, nc, nh, s, t
      REAL(dp)                                           :: direction(3), distance, factor
      REAL(dp), ALLOCATABLE                              :: harmonics(:)

      CPASSERT(degree <= projectors%degree)
      nc = ncoset(degree)
      nh = degree + projectors%lmax
      ALLOCATE (harmonics((nh + 1)**2))
      distance = NORM2(rac)
      direction = [0.0_dp, 0.0_dp, 1.0_dp]
      IF (distance > 0.0_dp) direction = -rac/distance
      IF (nh <= maxfac/2) THEN
         BLOCK
            INTEGER :: l, m
            DO l = 0, nh
               DO m = -l, l
                  i = l*l + l + 1 + m
                  CALL y_lm(RESHAPE(direction, [3, 1]), harmonics(i:i), l, m)
               END DO
            END DO
         END BLOCK
      ELSE
         CALL real_harmonics(direction, nh, harmonics)
      END IF
      ALLOCATE (angular(nc, (projectors%lmax + 1)**2, 0:nh))
      DO lambda = 0, nh
         DO i = 1, SIZE(angular, 2)
            angular(:, i, lambda) = MATMUL( &
                                    projectors%gaunt(:nc, i, lambda*lambda + 1:(lambda + 1)**2), &
                                    harmonics(lambda*lambda + 1:(lambda + 1)**2))
         END DO
      END DO

      IF (.NOT. PRESENT(shift)) RETURN
      ALLOCATE (shift(nc, nc))
      shift = 0.0_dp
      DO t = 1, nc
         a = indco(:, t)
         DO s = 1, nc
            b = indco(:, s)
            IF (ANY(b > a)) CYCLE
            factor = 1.0_dp
            DO axis = 1, 3
               factor = factor*binomial(a(axis), b(axis))*rac(axis)**(a(axis) - b(axis))
            END DO
            shift(t, s) = factor
         END DO
      END DO
   END SUBROUTINE projector_angular_factors

! **************************************************************************************************
!> \brief Evaluate <Cartesian Gaussian|beta_i Y_lm> and AO-center derivatives.
!> \param projectors Immutable prepared data.
!> \param la Largest AO Cartesian degree (all degrees 0..la are returned).
!> \param zeta Primitive Gaussian exponents.
!> \param rac Projector center minus AO center, as in ai_overlap.
!> \param nder Maximum derivative degree, or moment degree in moment mode.
!> \param integrals Primitive-major AO order, original radial/m order, coset derivative order.
!> \param moment_origin Optional AO center minus moment reference; requests moments
!>        instead of derivatives, in the same coset ordering including the overlap.
!> \param use_device Request GPU radial moments when supported.
! **************************************************************************************************
   SUBROUTINE upf_projector_overlap(projectors, la, zeta, rac, nder, integrals, moment_origin, use_device)
      TYPE(upf_projector_type), INTENT(IN)               :: projectors
      INTEGER, INTENT(IN)                                :: la
      REAL(KIND=dp), INTENT(IN)                          :: zeta(:), rac(3)
      INTEGER, INTENT(IN)                                :: nder
      REAL(KIND=dp), INTENT(OUT)                         :: integrals(:, :, :)
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: moment_origin(3)
      LOGICAL, INTENT(IN), OPTIONAL                      :: use_device

      INTEGER                                            :: axis, degree, i, ip, j, k, lambda, &
                                                            na, nb, nc, nh, nr, offset, p, s
      LOGICAL                                            :: derivative, on_device, translate
      REAL(KIND=dp)                                      :: alpha, distance, origin(3)
      INTEGER, ALLOCATABLE                               :: ladder_map(:, :, :)
      REAL(KIND=dp), ALLOCATABLE                         :: device_moments(:, :, :, :)
      REAL(KIND=dp), ALLOCATABLE :: angular(:, :, :), bessel(:), centered(:, :), radial(:, :, :), &
                                    radial_power(:), scratch(:, :, :)

      degree = la + nder
      CPASSERT(la >= 0 .AND. nder >= 0)
      CPASSERT(degree <= projectors%degree)
      CPASSERT(ALL(zeta > 0.0_dp))
      CPASSERT(SIZE(integrals, 1) == SIZE(zeta)*ncoset(la))
      CPASSERT(SIZE(integrals, 2) == projectors%nproj)
      CPASSERT(SIZE(integrals, 3) == ncoset(nder))
      na = ncoset(la)
      nc = ncoset(degree)
      nh = degree + projectors%lmax
      nr = SIZE(projectors%r)
      nb = SIZE(projectors%weighted_beta, 2)
      distance = NORM2(rac)
      CALL projector_angular_factors(projectors, degree, rac, angular)
      translate = degree > 0 .AND. ANY(ABS(rac) > 0.0_dp)
      IF (translate .OR. nder > 0) THEN
         ALLOCATE (ladder_map(4, nc, 3))
         DO axis = 1, 3
            CALL cartesian_ladder_map(degree, 0, axis, ladder_map(:, :, axis))
         END DO
      END IF
      on_device = .FALSE.
#if !defined(__NO_OFFLOAD_ECP) && (defined(__OFFLOAD_CUDA) || defined(__OFFLOAD_HIP))
      IF (PRESENT(use_device)) THEN
         IF (use_device) THEN
            ALLOCATE (device_moments(0:degree, nb, 0:nh, SIZE(zeta)))
            on_device = cp2k_upf_moments(nr, nb, SIZE(zeta), degree, nh, distance, projectors%r, projectors%weighted_beta, &
                                         zeta, device_moments) /= 0
         END IF
      END IF
#else
      MARK_USED(use_device)
#endif
      ALLOCATE (radial(0:degree, nb, 0:nh))
      IF (.NOT. on_device) ALLOCATE (radial_power(0:degree), bessel(0:nh))
      ALLOCATE (centered(nc, projectors%nproj))
      derivative = .NOT. PRESENT(moment_origin)
      origin = 0.0_dp
      IF (PRESENT(moment_origin)) origin = moment_origin
      IF (nder > 0) ALLOCATE (scratch(ncoset(degree - 1), projectors%nproj, nder - 1))
      DO ip = 1, SIZE(zeta)
         alpha = zeta(ip)
         IF (on_device) THEN
            radial(:, :, :) = device_moments(:, :, :, ip)
         ELSE
            radial = 0.0_dp
            DO i = 1, nr
               radial_power(0) = EXP(-alpha*(projectors%r(i) - distance)**2)
               IF (radial_power(0) == 0.0_dp) CYCLE
               CALL bessel_sequence(2.0_dp*alpha*projectors%r(i)*distance, bessel)
               DO k = 1, degree
                  radial_power(k) = radial_power(k - 1)*projectors%r(i)
               END DO
               DO lambda = 0, nh
                  DO j = 1, nb
                     radial(:, j, lambda) = radial(:, j, lambda) + &
                                            radial_power*(bessel(lambda)*projectors%weighted_beta(i, j))
                  END DO
               END DO
            END DO
         END IF
         DO p = 1, projectors%nproj
            i = projectors%radial_index(p)
            j = projectors%angular_index(p)
            DO s = 1, nc
               k = SUM(indco(:, s))
               centered(s, p) = fourpi*DOT_PRODUCT(angular(s, j, :), radial(k, i, :))
            END DO
         END DO
         IF (translate) THEN
            DO axis = 1, 3
               CALL cartesian_translate(centered, degree, ladder_map(:, :, axis), rac(axis), .FALSE.)
            END DO
         END IF
         offset = (ip - 1)*na
         integrals(offset + 1:offset + na, :, 1) = centered(:na, :)
         IF (nder > 0) CALL store_components(centered, [0, 0, 0], 0, 1)
      END DO

   CONTAINS

! **************************************************************************************************
!> \brief Apply each Cartesian component once, in nondecreasing axis order.
!> \param source integrals including the raised functions at this order
!> \param powers derivative or moment powers of the source
!> \param order total degree of powers
!> \param first_axis first axis that can extend this component
! **************************************************************************************************
      RECURSIVE SUBROUTINE store_components(source, powers, order, first_axis)
         REAL(KIND=dp), INTENT(IN)                          :: source(:, :)
         INTEGER, INTENT(IN)                                :: powers(3), order, first_axis

         INTEGER                                            :: axis, component, next_order, &
                                                               next_powers(3), nrows

         next_order = order + 1
         nrows = ncoset(degree - next_order)
         DO axis = first_axis, 3
            next_powers = powers
            next_powers(axis) = next_powers(axis) + 1
            component = coset(next_powers(1), next_powers(2), next_powers(3))
            IF (next_order == nder) THEN
               CALL cartesian_ladder(source, integrals(offset + 1:offset + na, :, component), &
                                     ladder_map(:, :na, axis), derivative, alpha, origin(axis), .FALSE.)
            ELSE
               CALL cartesian_ladder(source, scratch(:nrows, :, next_order), ladder_map(:, :nrows, axis), &
                                     derivative, alpha, origin(axis), .FALSE.)
               integrals(offset + 1:offset + na, :, component) = scratch(:na, :, next_order)
               CALL store_components(scratch(:nrows, :, next_order), next_powers, next_order, axis)
            END IF
         END DO
      END SUBROUTINE store_components

   END SUBROUTINE upf_projector_overlap

END MODULE upf_projector_integrals
