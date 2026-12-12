!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Full Klopman-Ohno Ewald summation for native xTB.
!>        For harmonic shell hardness h, gamma = 1/r + R - (a_i+a_j)^2 S3/8,
!>        a_i=1/h_i. R decays as r^-5; S3 is the generalized Ewald sum of r^-3.
!>        Uses the finite-part convention of tblite. The residual is summed in a sphere
!>        with a smooth cutoff so that its energy and derivatives are periodic.
!>        See J. Chem. Theory Comput. 2025, 21, 1615-1625, doi:10.1021/acs.jctc.4c01234.
!>        The ordinary 1/r contribution is supplied by the existing SPME path.
! **************************************************************************************************
MODULE xtb_ewald
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: euler,&
                                              pi
   USE mathlib,                         ONLY: expint,&
                                              pswitch

!$ USE OMP_LIB, ONLY: omp_get_max_threads, omp_get_num_threads, omp_get_thread_num
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'xtb_ewald'
   REAL(dp), PARAMETER :: ko_switch = 40.0_dp, ko_cutoff = ko_switch + 1.0_dp
   REAL(dp), PARAMETER :: s3_constant = 0.5_dp*(LOG(pi) - 2.0_dp + euler + 2.0_dp*LOG(2.0_dp))

!> One row of the symmetric atom-pair kernel, with only active shell columns.
   TYPE real_row_type
      INTEGER :: iat = 0, npair = 0
      REAL(dp), ALLOCATABLE :: block(:, :)
   END TYPE real_row_type

!> Geometry cache owned by a QS environment, never shared between force evaluations.
!> Distribute unordered atom pairs by cyclic rows and reciprocal inversion pairs by vector index.
!> Derivative tensors and the N_atom x N_G phase matrix are deliberately not cached.
   TYPE xtb_ewald_type
      INTEGER :: rank = -1, nproc = 0
      REAL(dp) :: alpha = -1.0_dp, volume = 0.0_dp, k0 = 0.0_dp
      REAL(dp) :: h(3, 3) = 0.0_dp
      INTEGER, ALLOCATABLE :: nshell(:)
      REAL(dp), ALLOCATABLE :: input_xyz(:, :), xyz(:, :), hardness(:, :)
      REAL(dp), ALLOCATABLE :: strans(:, :), dtrans(:, :)
      REAL(dp), ALLOCATABLE :: vec(:, :), weight(:), strain(:, :, :)
      TYPE(real_row_type), ALLOCATABLE :: rows(:)
   END TYPE xtb_ewald_type

   PUBLIC :: xtb_ewald_type, update_xtb_ewald, apply_xtb_ewald, release_xtb_ewald

CONTAINS

! **************************************************************************************************
!> \brief Release all geometry-dependent data; also used on QS environment reuse.
!> \param cache ...
! **************************************************************************************************
   SUBROUTINE release_xtb_ewald(cache)
      TYPE(xtb_ewald_type), INTENT(INOUT)                :: cache

      IF (ALLOCATED(cache%xyz)) THEN
         DEALLOCATE (cache%input_xyz, cache%xyz, cache%hardness, cache%nshell, cache%rows)
         DEALLOCATE (cache%strans, cache%dtrans, cache%vec, cache%weight, cache%strain)
      END IF
      cache%rank = -1
      cache%nproc = 0
      cache%alpha = -1.0_dp
   END SUBROUTINE release_xtb_ewald

! **************************************************************************************************
!> \brief Rebuild on changes in geometry, hardness, splitting parameter or MPI partition.
!> \param cache ...
!> \param h Cell vectors in columns
!> \param h_inv Inverse cell matrix
!> \param xyz Cartesian coordinates in the input images, shape (3,natom)
!> \param hardness Shell Hubbard parameters, shape (natom,maxshell)
!> \param nshell Number of active shells per atom
!> \param alpha Ewald splitting parameter
!> \param rank Zero-based rank within the QS communicator
!> \param nproc Number of ranks within the QS communicator
! **************************************************************************************************
   SUBROUTINE update_xtb_ewald(cache, h, h_inv, xyz, hardness, nshell, alpha, rank, nproc)
      TYPE(xtb_ewald_type), INTENT(INOUT)                :: cache
      REAL(dp), INTENT(IN)                               :: h(3, 3), h_inv(3, 3), xyz(:, :), &
                                                            hardness(:, :)
      INTEGER, INTENT(IN)                                :: nshell(:)
      REAL(dp), INTENT(IN)                               :: alpha
      INTEGER, INTENT(IN)                                :: rank, nproc

      INTEGER                                            :: b, c, handle, iat, ig, iloc, ipair, jat, &
                                                            jg, ms, nat, ncol, ng, nj, nr
      REAL(dp)                                           :: cutoff, g2, pref, rec(3, 3), &
                                                            rec_inv(3, 3), volume, w, x
      REAL(dp), ALLOCATABLE                              :: trans(:, :)

      CALL timeset('update_xtb_ewald', handle)
      CPASSERT(alpha > 0.0_dp .AND. nproc > 0 .AND. rank >= 0 .AND. rank < nproc)
      nat = SIZE(nshell)
      ms = SIZE(hardness, 2)
      CPASSERT(SIZE(xyz, 1) == 3 .AND. SIZE(xyz, 2) == nat .AND. SIZE(hardness, 1) == nat)
      CPASSERT(ALL(nshell >= 0) .AND. ALL(nshell <= ms))
      IF (ALLOCATED(cache%xyz)) THEN
         IF (SIZE(cache%xyz, 2) == nat .AND. SIZE(cache%hardness, 2) == ms) THEN
            IF (ALL(cache%h == h) .AND. cache%alpha == alpha .AND. &
                cache%rank == rank .AND. cache%nproc == nproc) THEN
               IF (ALL(cache%input_xyz == xyz) .AND. ALL(cache%hardness == hardness) .AND. &
                   ALL(cache%nshell == nshell)) THEN
                  CALL timestop(handle)
                  RETURN
               END IF
            END IF
         END IF
         CALL release_xtb_ewald(cache)
      END IF
      volume = ABS(h(1, 1)*(h(2, 2)*h(3, 3) - h(2, 3)*h(3, 2)) &
                   - h(1, 2)*(h(2, 1)*h(3, 3) - h(2, 3)*h(3, 1)) &
                   + h(1, 3)*(h(2, 1)*h(3, 2) - h(2, 2)*h(3, 1)))
      CPASSERT(volume > 0.0_dp)
      nr = MAX(0, (nat + nproc - 1 - rank)/nproc)
      ALLOCATE (cache%input_xyz(3, nat), cache%xyz(3, nat), cache%hardness(nat, ms), cache%nshell(nat), cache%rows(nr))
      cache%input_xyz(:, :) = xyz
      DO iat = 1, nat
         cache%xyz(:, iat) = xyz(:, iat) - MATMUL(h, ANINT(MATMUL(h_inv, xyz(:, iat))))
      END DO
      cache%hardness(:, :) = hardness
      cache%nshell(:) = nshell
      cache%h(:, :) = h
      cache%alpha = alpha
      cache%volume = volume
      cache%rank = rank
      cache%nproc = nproc
      cache%k0 = 4.0_dp*pi/volume*(LOG(alpha/SQRT(pi)) + s3_constant)
      ! Wrapped pair displacements span at most one cell in each fractional direction.
      ! The translation boxes therefore include every image inside the respective sphere.
      CALL lattice_box(h, h_inv, ko_cutoff, cache%strans)
      cutoff = SQRT(-LOG(EPSILON(1.0_dp)))/alpha
      CALL lattice_box(h, h_inv, cutoff, cache%dtrans)
      rec(:, :) = 2.0_dp*pi*TRANSPOSE(h_inv)
      rec_inv(:, :) = TRANSPOSE(h)/(2.0_dp*pi)
      cutoff = 2.0_dp*alpha*SQRT(-LOG(EPSILON(1.0_dp)) + MAX(0.0_dp, LOG(2.0_dp*pi/volume)))
      CALL lattice_box(rec, rec_inv, cutoff, trans, half_space=.TRUE.)
      ! Skip the origin and include the equal contribution from -G in both weights.
      ng = MAX(0, (SIZE(trans, 2) - 1 + nproc - 1 - rank)/nproc)
      ALLOCATE (cache%vec(3, ng), cache%weight(ng), cache%strain(3, 3, ng))
      pref = 8.0_dp*pi/volume
      DO ig = 1, ng
         jg = 2 + rank + (ig - 1)*nproc
         cache%vec(:, ig) = trans(:, jg)
         g2 = SUM(cache%vec(:, ig)**2)
         x = g2/(4.0_dp*alpha**2)
         cache%weight(ig) = 0.5_dp*pref*expint(1, x)
         w = pref*EXP(-x)/g2
         DO c = 1, 3
            DO b = 1, 3
               cache%strain(b, c, ig) = w*cache%vec(b, ig)*cache%vec(c, ig)
            END DO
            cache%strain(c, c, ig) = cache%strain(c, c, ig) - cache%weight(ig)
         END DO
      END DO
      DEALLOCATE (trans)
      ! Each atom owns itself and the next half of the ring. For even nat the first
      ! half of the atoms also owns its opposite pair. Each rank gets comparable rows.
      !$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC) &
      !$OMP SHARED(cache, nr, nat, rank, nproc, nshell) PRIVATE(iloc, iat, ipair, jat, nj, ncol)
      DO iloc = 1, nr
         iat = rank + 1 + (iloc - 1)*nproc
         cache%rows(iloc)%iat = iat
         cache%rows(iloc)%npair = 1 + (nat - 1)/2
         IF (MOD(nat, 2) == 0 .AND. iat <= nat/2) cache%rows(iloc)%npair = cache%rows(iloc)%npair + 1
         ncol = 0
         DO ipair = 0, cache%rows(iloc)%npair - 1
            jat = 1 + MOD(iat - 1 + ipair, nat)
            ncol = ncol + nshell(jat)
         END DO
         ALLOCATE (cache%rows(iloc)%block(nshell(iat), ncol))
         IF (nshell(iat) > 0) THEN
            ncol = 0
            DO ipair = 0, cache%rows(iloc)%npair - 1
               jat = 1 + MOD(iat - 1 + ipair, nat)
               nj = nshell(jat)
               IF (nj == 0) CYCLE
               CALL ko_real_pair(cache, iat, jat, block=cache%rows(iloc)%block(:, ncol + 1:ncol + nj))
               ncol = ncol + nj
            END DO
         END IF
      END DO
      !$OMP END PARALLEL DO
      CALL timestop(handle)
   END SUBROUTINE update_xtb_ewald

! **************************************************************************************************
!> \brief Apply the local Ewald kernel to one or two sets of shell charges.
!> \param cache ...
!> \param charges Shell charges, shape (natom,maxshell)
!> \param gchrg Potential and, if extent 3 is 4, minus its Cartesian derivatives
!> \param sigma Optional local strain derivative of the energy of the first charge set
!> \param charges2 Second charge set for the response force
!> \param gchrg2 Potential and negative derivatives for the second charge set
! **************************************************************************************************
   SUBROUTINE apply_xtb_ewald(cache, charges, gchrg, sigma, charges2, gchrg2)
      TYPE(xtb_ewald_type), INTENT(IN)                   :: cache
      REAL(dp), CONTIGUOUS, INTENT(IN), TARGET           :: charges(:, :)
      REAL(dp), CONTIGUOUS, INTENT(INOUT), TARGET        :: gchrg(:, :, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: sigma(3, 3)
      REAL(dp), INTENT(IN), OPTIONAL                     :: charges2(:, :)
      REAL(dp), INTENT(INOUT), OPTIONAL                  :: gchrg2(:, :, :)

      INTEGER                                            :: handle, ms, nat, nc
      REAL(dp), CONTIGUOUS, POINTER                      :: q(:, :, :), v(:, :, :, :)

      CALL timeset('apply_xtb_ewald', handle)
      nat = SIZE(charges, 1)
      ms = SIZE(charges, 2)
      nc = SIZE(gchrg, 3)
      CPASSERT(nc == 1 .OR. nc == 4)
      CPASSERT(.NOT. PRESENT(sigma) .OR. nc == 4)
      CPASSERT(PRESENT(charges2) .EQV. PRESENT(gchrg2))
      IF (PRESENT(charges2)) THEN
         CPASSERT(ALL(SHAPE(charges2) == SHAPE(charges)) .AND. ALL(SHAPE(gchrg2) == SHAPE(gchrg)))
         ALLOCATE (q(nat, ms, 2), v(SIZE(gchrg, 1), SIZE(gchrg, 2), nc, 2))
         q(:, :, 1) = charges
         q(:, :, 2) = charges2
         v(:, :, :, 1) = gchrg
         v(:, :, :, 2) = gchrg2
      ELSE
         q(1:nat, 1:ms, 1:1) => charges
         v(1:SIZE(gchrg, 1), 1:SIZE(gchrg, 2), 1:nc, 1:1) => gchrg
      END IF
      CALL apply_real(cache, q, v, sigma)
      CALL apply_reciprocal(cache, q, v, sigma)
      IF (PRESENT(charges2)) THEN
         gchrg(:, :, :) = v(:, :, :, 1)
         gchrg2(:, :, :) = v(:, :, :, 2)
         DEALLOCATE (q, v)
      END IF
      CALL timestop(handle)
   END SUBROUTINE apply_xtb_ewald

! **************************************************************************************************
!> \brief Contract each local pair with all charge sets, using opposite gradients on its two atoms.
!> \param cache ...
!> \param q Shell charges for each right-hand side
!> \param v Potential and negative Cartesian derivatives
!> \param sigma Optional local strain derivative for the first charge set
! **************************************************************************************************
   SUBROUTINE apply_real(cache, q, v, sigma)
      TYPE(xtb_ewald_type), INTENT(IN)                   :: cache
      REAL(dp), INTENT(IN)                               :: q(:, :, :)
      REAL(dp), INTENT(INOUT)                            :: v(:, :, :, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: sigma(3, 3)

      INTEGER                                            :: iat, iloc, ipair, iq, ish, ithread, jat, &
                                                            jsh, nat, ncol, nj, nt
      LOGICAL                                            :: deriv, stress
      REAL(dp)                                           :: coeff, gamma, qi, qj, sig(3, 3)
      REAL(dp), ALLOCATABLE                              :: other(:, :, :, :, :)
      REAL(dp) :: ds(3, 3, SIZE(q, 2), SIZE(q, 2)), dg(3, SIZE(q, 2), SIZE(q, 2))

      nat = SIZE(q, 1)
      deriv = SIZE(v, 3) == 4
      stress = PRESENT(sigma)
      sig(:, :) = 0.0_dp
      ! Row owners update v(i) directly. Reduce the transposed contributions to the other ends.
      IF (SIZE(cache%rows) == 0) THEN
         IF (stress) sigma(:, :) = sig
         RETURN
      END IF
      !$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(MIN(omp_get_max_threads(), SIZE(cache%rows))) &
      !$OMP SHARED(cache, q, v, nat, deriv, stress, other, sig, nt) &
      !$OMP PRIVATE(iloc, iat, ipair, jat, nj, ncol, iq, ish, jsh, qi, qj, gamma, coeff, dg, ds, ithread)
      !$OMP SINGLE
      nt = 1
!$    nt = omp_get_num_threads()
      ALLOCATE (other(nat, SIZE(v, 2), SIZE(v, 3), SIZE(q, 3), nt))
      !$OMP END SINGLE
      ithread = 1
!$    ithread = 1 + omp_get_thread_num()
      other(:, :, :, :, ithread) = 0.0_dp
      !$OMP DO SCHEDULE(STATIC) REDUCTION(+:sig)
      DO iloc = 1, SIZE(cache%rows)
         iat = cache%rows(iloc)%iat
         IF (cache%nshell(iat) == 0) CYCLE
         ncol = 0
         DO ipair = 0, cache%rows(iloc)%npair - 1
            jat = 1 + MOD(iat - 1 + ipair, nat)
            nj = cache%nshell(jat)
            IF (nj == 0) CYCLE
            IF (stress) THEN
               CALL ko_real_pair(cache, iat, jat, dg=dg, ds=ds)
            ELSE IF (deriv .AND. iat /= jat) THEN
               CALL ko_real_pair(cache, iat, jat, dg=dg)
            END IF
            DO jsh = 1, nj
               DO ish = 1, cache%nshell(iat)
                  gamma = cache%rows(iloc)%block(ish, ncol + jsh)
                  DO iq = 1, SIZE(q, 3)
                     qi = q(iat, ish, iq)
                     qj = q(jat, jsh, iq)
                     v(iat, ish, 1, iq) = v(iat, ish, 1, iq) + gamma*qj
                     IF (iat == jat) CYCLE
                     other(jat, jsh, 1, iq, ithread) = other(jat, jsh, 1, iq, ithread) + gamma*qi
                     IF (deriv) THEN
                        v(iat, ish, 2:4, iq) = v(iat, ish, 2:4, iq) - dg(:, ish, jsh)*qj
                        other(jat, jsh, 2:4, iq, ithread) = other(jat, jsh, 2:4, iq, ithread) + dg(:, ish, jsh)*qi
                     END IF
                  END DO
                  IF (stress) THEN
                     coeff = q(iat, ish, 1)*q(jat, jsh, 1)
                     IF (iat == jat) coeff = 0.5_dp*coeff
                     sig(:, :) = sig + coeff*ds(:, :, ish, jsh)
                  END IF
               END DO
            END DO
            ncol = ncol + nj
         END DO
      END DO
      !$OMP END DO
      !$OMP DO SCHEDULE(STATIC)
      DO iat = 1, nat
         DO ithread = 1, nt
            v(iat, :, :, :) = v(iat, :, :, :) + other(iat, :, :, :, ithread)
         END DO
      END DO
      !$OMP END DO
      !$OMP END PARALLEL
      IF (stress) sigma(:, :) = sig
   END SUBROUTINE apply_real

! **************************************************************************************************
!> \brief Contract the three harmonic-hardness moments in reciprocal space.
!> \param cache ...
!> \param q Shell charges for each right-hand side
!> \param v Potential and negative Cartesian derivatives
!> \param sigma Optional local strain derivative for the first charge set
! **************************************************************************************************
   SUBROUTINE apply_reciprocal(cache, q, v, sigma)
      TYPE(xtb_ewald_type), INTENT(IN)                   :: cache
      REAL(dp), INTENT(IN)                               :: q(:, :, :)
      REAL(dp), INTENT(INOUT)                            :: v(:, :, :, :)
      REAL(dp), INTENT(INOUT), OPTIONAL                  :: sigma(3, 3)

      INTEGER                                            :: b, iat, ig, iq, ish, ithread, nat, nc, &
                                                            ng, nq, nt
      LOGICAL                                            :: deriv, stress
      REAL(dp)                                           :: a, coeff, ct, dv(3), field(3, 4), &
                                                            sig(3, 3), st, theta, total(3)
      REAL(dp), ALLOCATABLE                              :: moment(:, :, :), partial(:, :, :, :, :), &
                                                            phase(:, :)
      REAL(dp)                                           :: ss(3, SIZE(q, 3)), sc(3, SIZE(q, 3))

      nat = SIZE(q, 1)
      nq = SIZE(q, 3)
      nc = SIZE(v, 3)
      ng = SIZE(cache%weight)
      IF (ng == 0 .AND. cache%rank /= 0) RETURN
      deriv = nc == 4
      stress = PRESENT(sigma)
      ALLOCATE (moment(3, nq, nat))
      moment(:, :, :) = 0.0_dp
      DO iat = 1, nat
         DO ish = 1, cache%nshell(iat)
            a = 1.0_dp/cache%hardness(iat, ish)
            DO iq = 1, nq
               moment(1, iq, iat) = moment(1, iq, iat) + q(iat, ish, iq)
               moment(2, iq, iat) = moment(2, iq, iat) + q(iat, ish, iq)*a
               moment(3, iq, iat) = moment(3, iq, iat) + q(iat, ish, iq)*a*a
            END DO
         END DO
      END DO
      sig(:, :) = 0.0_dp
      ! Each thread forms a structure factor and back-projects it with the same phases.
      ! The field is accumulated locally over G; combine threads only after the whole sum.
      !$OMP PARALLEL DEFAULT(NONE) NUM_THREADS(MAX(1, MIN(omp_get_max_threads(), ng))) &
      !$OMP SHARED(cache, moment, v, nat, ng, nq, nc, deriv, stress, sig, partial, nt) &
      !$OMP PRIVATE(ithread, ig, iat, theta, ct, st, phase, sc, ss, coeff, iq, field, dv, b, ish, A)
      !$OMP SINGLE
      nt = 1
!$    nt = omp_get_num_threads()
      ALLOCATE (partial(3, nc, nq, nat, nt))
      !$OMP END SINGLE
      ithread = 1
!$    ithread = 1 + omp_get_thread_num()
      ALLOCATE (phase(2, nat))
      partial(:, :, :, :, ithread) = 0.0_dp
      !$OMP DO SCHEDULE(STATIC) REDUCTION(+:sig)
      DO ig = 1, ng
         sc(:, :) = 0.0_dp
         ss(:, :) = 0.0_dp
         DO iat = 1, nat
            theta = DOT_PRODUCT(cache%xyz(:, iat), cache%vec(:, ig))
            ct = COS(theta)
            st = SIN(theta)
            phase(:, iat) = [ct, st]
            sc(:, :) = sc + ct*moment(:, :, iat)
            ss(:, :) = ss + st*moment(:, :, iat)
         END DO
         IF (stress) THEN
            coeff = -(sc(1, 1)*sc(3, 1) + ss(1, 1)*ss(3, 1) + sc(2, 1)**2 + ss(2, 1)**2)/8.0_dp
            sig(:, :) = sig + coeff*cache%strain(:, :, ig)
         END IF
         sc(:, :) = cache%weight(ig)*sc
         ss(:, :) = cache%weight(ig)*ss
         DO iat = 1, nat
            ct = phase(1, iat)
            st = phase(2, iat)
            DO iq = 1, nq
               partial(:, 1, iq, iat, ithread) = partial(:, 1, iq, iat, ithread) + ct*sc(:, iq) + st*ss(:, iq)
               IF (deriv) THEN
                  ! Components 2:4 store the negative Cartesian gradient of the potential.
                  dv(:) = st*sc(:, iq) - ct*ss(:, iq)
                  DO b = 1, 3
                     partial(:, b + 1, iq, iat, ithread) = partial(:, b + 1, iq, iat, ithread) + cache%vec(b, ig)*dv
                  END DO
               END IF
            END DO
         END DO
      END DO
      !$OMP END DO
      DEALLOCATE (phase)
      !$OMP DO SCHEDULE(STATIC)
      DO iat = 1, nat
         DO iq = 1, nq
            field(:, 1:nc) = SUM(partial(:, :, iq, iat, :), DIM=3)
            DO ish = 1, cache%nshell(iat)
               a = 1.0_dp/cache%hardness(iat, ish)
               DO b = 1, nc
                  v(iat, ish, b, iq) = v(iat, ish, b, iq) - (a*a*field(1, b) + 2.0_dp*a*field(2, b) + field(3, b))/8.0_dp
               END DO
            END DO
         END DO
      END DO
      !$OMP END DO
      !$OMP END PARALLEL
      ! G=0 contributes even for a neutral cell: sum(q/h) need not vanish.
      IF (cache%rank == 0) THEN
         DO iq = 1, nq
            total(:) = SUM(moment(:, iq, :), DIM=2)
            DO iat = 1, nat
               DO ish = 1, cache%nshell(iat)
                  a = 1.0_dp/cache%hardness(iat, ish)
                  v(iat, ish, 1, iq) = v(iat, ish, 1, iq) &
                                       - cache%k0*(a*a*total(1) + 2.0_dp*a*total(2) + total(3))/8.0_dp
               END DO
            END DO
            IF (stress .AND. iq == 1) THEN
               coeff = cache%k0*(total(1)*total(3) + total(2)**2)/8.0_dp
               DO b = 1, 3
                  sig(b, b) = sig(b, b) + coeff
               END DO
            END IF
         END DO
      END IF
      IF (stress) sigma(:, :) = sigma + sig
   END SUBROUTINE apply_reciprocal

! **************************************************************************************************
!> \brief Real-space residual and screened r^-3 term for a single atom pair.
!> \param cache ...
!> \param iat ...
!> \param jat ...
!> \param block ...
!> \param dg Cartesian derivative with respect to r_i-r_j
!> \param ds Strain derivative at fixed alpha (including self images)
! **************************************************************************************************
   SUBROUTINE ko_real_pair(cache, iat, jat, block, dg, ds)
      TYPE(xtb_ewald_type), INTENT(IN)                   :: cache
      INTEGER, INTENT(IN)                                :: iat, jat
      REAL(dp), INTENT(OUT), OPTIONAL                    :: block(:, :), dg(:, :, :), ds(:, :, :, :)

      INTEGER                                            :: b, c, ish, it, jsh
      LOGICAL                                            :: deriv, stress
      REAL(dp)                                           :: alpha, dg3(3), ds3(3, 3), dsw, dval, ef, &
                                                            ex, gam2, invr, invsqrtpi, r(3), r2, &
                                                            rij(3), rr, s, s3, sw, val, x

      deriv = PRESENT(dg)
      stress = PRESENT(ds)
      IF (deriv) dg(:, :, :) = 0.0_dp
      IF (stress) ds(:, :, :, :) = 0.0_dp
      rij(:) = cache%xyz(:, iat) - cache%xyz(:, jat)
      alpha = cache%alpha
      invsqrtpi = 1.0_dp/SQRT(pi)
      val = 0.0_dp
      s3 = 0.0_dp
      dg3(:) = 0.0_dp
      ds3(:, :) = 0.0_dp
      DO it = 1, SIZE(cache%dtrans, 2)
         r(:) = rij + cache%dtrans(:, it)
         r2 = SUM(r*r)
         IF (r2 < 1.0e-20_dp) CYCLE
         rr = SQRT(r2)
         ex = EXP(-alpha**2*r2)*invsqrtpi
         ef = ERFC(alpha*rr)
         IF (PRESENT(block)) s3 = s3 + ef/(r2*rr) + 2.0_dp*alpha*ex/r2
         IF (deriv .OR. stress) THEN
            dval = -3.0_dp*ef/(r2*r2*rr) - 6.0_dp*alpha*ex/r2**2 - 4.0_dp*alpha**3*ex/r2
            dg3(:) = dg3(:) + dval*r
            IF (stress) THEN
               DO c = 1, 3
                  ds3(:, c) = ds3(:, c) + dval*r*r(c)
               END DO
            END IF
         END IF
      END DO
      IF (PRESENT(block) .AND. iat == jat) s3 = s3 - 4.0_dp*alpha**3*invsqrtpi/3.0_dp
      DO jsh = 1, cache%nshell(jat)
         DO ish = 1, cache%nshell(iat)
            gam2 = (0.5_dp/cache%hardness(iat, ish) + 0.5_dp/cache%hardness(jat, jsh))**2
            IF (PRESENT(block)) THEN
               block(ish, jsh) = -0.5_dp*gam2*s3
               IF (iat == jat) block(ish, jsh) = block(ish, jsh) + 1.0_dp/SQRT(gam2)
            END IF
            IF (deriv) dg(:, ish, jsh) = -0.5_dp*gam2*dg3
            IF (stress) ds(:, :, ish, jsh) = -0.5_dp*gam2*ds3
            DO it = 1, SIZE(cache%strans, 2)
               r(:) = rij + cache%strans(:, it)
               r2 = SUM(r*r)
               IF (r2 < 1.0e-20_dp .OR. r2 >= ko_cutoff**2) CYCLE
               rr = SQRT(r2)
               invr = 1.0_dp/rr
               x = gam2/r2
               s = SQRT(1.0_dp + x)
               ! Stable forms of (1+x)^(-1/2)-1+x/2 and its radial derivative.
               IF (PRESENT(block) .OR. rr > ko_switch) val = invr*x*x*(s + 2.0_dp)/(2.0_dp*s*(s + 1.0_dp)**2)
               sw = 1.0_dp
               IF (rr > ko_switch) sw = pswitch(rr, ko_switch, ko_cutoff, 0)
               IF (PRESENT(block)) block(ish, jsh) = block(ish, jsh) + sw*val
               IF (deriv .OR. stress) THEN
                  dval = -invr**3*x*x*(3.0_dp*s**3 + 6.0_dp*s*s + 4.0_dp*s + 2.0_dp) &
                         /(2.0_dp*s**3*(s + 1.0_dp)**2)
                  IF (rr > ko_switch) THEN
                     dsw = pswitch(rr, ko_switch, ko_cutoff, 1)
                     dval = sw*dval + dsw*invr*val
                  END IF
                  IF (deriv) dg(:, ish, jsh) = dg(:, ish, jsh) + dval*r
                  IF (stress) THEN
                     DO b = 1, 3
                        ds(:, b, ish, jsh) = ds(:, b, ish, jsh) + dval*r*r(b)
                     END DO
                  END IF
               END IF
            END DO
         END DO
      END DO
   END SUBROUTINE ko_real_pair

! **************************************************************************************************
!> \brief Symmetric lattice translation box with reciprocal-plane bounds, origin first.
!> \param h ...
!> \param h_inv ...
!> \param cutoff ...
!> \param trans ...
!> \param half_space Keep the origin and one of each inversion pair
! **************************************************************************************************
   SUBROUTINE lattice_box(h, h_inv, cutoff, trans, half_space)
      REAL(dp), INTENT(IN)                               :: h(3, 3), h_inv(3, 3), cutoff
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: trans(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: half_space

      INTEGER                                            :: b, i, j, k, n, rep(3)

      DO b = 1, 3
         rep(b) = CEILING(cutoff*SQRT(SUM(h_inv(b, :)**2)))
      END DO
      n = PRODUCT(2*rep + 1)
      IF (PRESENT(half_space)) THEN
         IF (half_space) n = 1 + n/2
      END IF
      ALLOCATE (trans(3, n))
      trans(:, 1) = 0.0_dp
      n = 1
      DO k = -rep(3), rep(3)
         DO j = -rep(2), rep(2)
            DO i = -rep(1), rep(1)
               ! In lexicographic order the first half of the nonzero triples contains one of each +/- pair.
               IF (n == SIZE(trans, 2)) RETURN
               IF (i == 0 .AND. j == 0 .AND. k == 0) CYCLE
               n = n + 1
               trans(:, n) = h(:, 1)*i + h(:, 2)*j + h(:, 3)*k
            END DO
         END DO
      END DO
   END SUBROUTINE lattice_box

END MODULE xtb_ewald
