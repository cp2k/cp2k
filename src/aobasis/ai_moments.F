!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Calculation of the moment integrals over Cartesian Gaussian-type
!>      functions.
!> \par Literature
!>      S. Obara and A. Saika, J. Chem. Phys. 84, 3963 (1986)
!> \par History
!>      none
!> \author J. Hutter (16.02.2005)
! **************************************************************************************************
MODULE ai_moments

! ax,ay,az  : Angular momentum index numbers of orbital a.
! bx,by,bz  : Angular momentum index numbers of orbital b.
! coset     : Cartesian orbital set pointer.
! dab       : Distance between the atomic centers a and b.
! l{a,b}    : Angular momentum quantum number of shell a or b.
! l{a,b}_max: Maximum angular momentum quantum number of shell a or b.
! l{a,b}_min: Minimum angular momentum quantum number of shell a or b.
! rac       : Distance vector between the atomic center a and reference point c.
! rbc       : Distance vector between the atomic center b and reference point c.
! rpgf{a,b} : Radius of the primitive Gaussian-type function a or b.
! zet{a,b}  : Exponents of the Gaussian-type functions a or b.
! zetp      : Reciprocal of the sum of the exponents of orbital a and b.

   USE ai_cartesian_operators,          ONLY: apply_cartesian_1d,&
                                              apply_cartesian_operator_pair,&
                                              cartesian_ladder,&
                                              cartesian_ladder_map,&
                                              cartesian_polynomial_1d
   USE ai_os_rr,                        ONLY: os_rr_ovlp
   USE ai_overlap,                      ONLY: overlap_ab
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: pi
   USE orbital_pointers,                ONLY: coset,&
                                              indco,&
                                              ncoset
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ai_moments'

   PUBLIC :: expikr, moment, diff_momop, contract_expikr, contract_shell_pair, dipole_force

CONTAINS

! **************************************************************************************************
!> \brief Contract complex primitive integrals into real cosine and sine AO blocks.
!> \param cos_block ...
!> \param sin_block ...
!> \param iatom ...
!> \param ncoa ...
!> \param nsgfa ...
!> \param sgfa ...
!> \param sphi_a ...
!> \param ldsa ...
!> \param jatom ...
!> \param ncob ...
!> \param nsgfb ...
!> \param sgfb ...
!> \param sphi_b ...
!> \param ldsb ...
!> \param expab complex primitive plane-wave integrals
!> \param work ...
!> \param ldwork ...
!> \param ordered retain the ordered atom pair instead of mapping to an upper block
! **************************************************************************************************
   SUBROUTINE contract_expikr(cos_block, sin_block, &
                              iatom, ncoa, nsgfa, sgfa, sphi_a, ldsa, &
                              jatom, ncob, nsgfb, sgfb, sphi_b, ldsb, &
                              expab, work, ldwork, ordered)

      REAL(dp), DIMENSION(:, :), POINTER                 :: cos_block, sin_block
      INTEGER, INTENT(IN)                                :: iatom, ncoa, nsgfa, sgfa
      REAL(dp), DIMENSION(:, :), INTENT(IN)              :: sphi_a
      INTEGER, INTENT(IN)                                :: ldsa, jatom, ncob, nsgfb, sgfb
      REAL(dp), DIMENSION(:, :), INTENT(IN)              :: sphi_b
      INTEGER, INTENT(IN)                                :: ldsb
      COMPLEX(dp), DIMENSION(:, :), INTENT(IN)           :: expab
      REAL(dp), DIMENSION(:, :)                          :: work
      INTEGER, INTENT(IN)                                :: ldwork
      LOGICAL, INTENT(IN), OPTIONAL                      :: ordered

      LOGICAL                                            :: direct_block
      REAL(dp), ALLOCATABLE                              :: primitive(:, :)

      direct_block = iatom <= jatom
      IF (PRESENT(ordered)) direct_block = direct_block .OR. ordered

      CPASSERT(ldsa == SIZE(sphi_a, 1) .AND. ldsb == SIZE(sphi_b, 1))
      CPASSERT(ldwork == SIZE(work, 1))
      ALLOCATE (primitive(ncoa, ncob))
      #:for component in ['cos', 'sin']
         #:if component == 'cos'
            primitive(:, :) = REAL(expab(1:ncoa, 1:ncob), KIND=dp)
         #:else
            primitive(:, :) = AIMAG(expab(1:ncoa, 1:ncob))
         #:endif
         CALL contract_shell_pair(primitive, sphi_a, sphi_b, ncoa, ncob, nsgfa, nsgfb, sgfa, sgfb, &
                                  work, ${component}$_block,.NOT. direct_block, 1.0_dp)
      #:endfor

   END SUBROUTINE contract_expikr

! **************************************************************************************************
!> \brief Accumulate a contracted primitive shell pair in a dense AO block.
!> \param primitive Primitive integral matrix, with its full leading dimension.
!> \param sphi_a Left contraction coefficients.
!> \param sphi_b Right contraction coefficients.
!> \param ncoa Number of primitive functions on the left.
!> \param ncob Number of primitive functions on the right.
!> \param nsgfa Number of contracted functions on the left.
!> \param nsgfb Number of contracted functions on the right.
!> \param sgfa First contracted function on the left.
!> \param sgfb First contracted function on the right.
!> \param work Scratch for the right contraction.
!> \param block Full destination block, with its original leading dimension.
!> \param transposed Write in the opposite shell order.
!> \param scale Scale of the contribution, including the sign of a transposed antisymmetric block.
! **************************************************************************************************
   SUBROUTINE contract_shell_pair(primitive, sphi_a, sphi_b, ncoa, ncob, nsgfa, nsgfb, sgfa, sgfb, &
                                  work, block, transposed, scale)
      REAL(dp), DIMENSION(:, :), INTENT(IN)              :: primitive, sphi_a, sphi_b
      INTEGER, INTENT(IN)                                :: ncoa, ncob, nsgfa, nsgfb, sgfa, sgfb
      REAL(dp), DIMENSION(:, :), INTENT(INOUT)           :: work, block
      LOGICAL, INTENT(IN)                                :: transposed
      REAL(dp), INTENT(IN)                               :: scale

      CALL dgemm("N", "N", ncoa, nsgfb, ncob, 1.0_dp, primitive(1, 1), SIZE(primitive, 1), &
                 sphi_b(1, sgfb), SIZE(sphi_b, 1), 0.0_dp, work(1, 1), SIZE(work, 1))
      IF (transposed) THEN
         CALL dgemm("T", "N", nsgfb, nsgfa, ncoa, scale, work(1, 1), SIZE(work, 1), &
                    sphi_a(1, sgfa), SIZE(sphi_a, 1), 1.0_dp, block(sgfb, sgfa), SIZE(block, 1))
      ELSE
         CALL dgemm("T", "N", nsgfa, nsgfb, ncoa, scale, sphi_a(1, sgfa), SIZE(sphi_a, 1), &
                    work(1, 1), SIZE(work, 1), 1.0_dp, block(sgfa, sgfb), SIZE(block, 1))
      END IF
   END SUBROUTINE contract_shell_pair

! **************************************************************************************************
!> \brief Evaluate primitive exp(i k.r) integrals through the complex overlap recurrence.
!> \param la_max_set highest bra shell
!> \param npgfa number of bra primitives
!> \param zeta bra Gaussian exponents
!> \param rpgfa bra primitive radii
!> \param la_min_set lowest bra shell
!> \param lb_max highest ket shell
!> \param npgfb number of ket primitives
!> \param zetb ket Gaussian exponents
!> \param rpgfb ket primitive radii
!> \param lb_min lowest ket shell
!> \param rac bra-center coordinates relative to the phase origin
!> \param rbc ket-center coordinates relative to the phase origin
!> \param kvec plane-wave vector
!> \param expab primitive integrals in the full Cartesian layout, zero below the requested shells
!> \param dexpab optional bra-center derivatives with the plane-wave operator held fixed
!> \param dexpba optional ket-center derivatives in the same bra/ket layout
!> \param momentab optional coordinate-weighted integrals relative to the phase origin
!>        Derivative and moment outputs cover the full Cartesian range.
! **************************************************************************************************
   SUBROUTINE expikr(la_max_set, npgfa, zeta, rpgfa, la_min_set, &
                     lb_max, npgfb, zetb, rpgfb, lb_min, rac, rbc, kvec, expab, dexpab, dexpba, momentab)
      INTEGER, INTENT(IN)                                :: la_max_set, npgfa
      REAL(KIND=dp), INTENT(IN)                          :: zeta(:), rpgfa(:)
      INTEGER, INTENT(IN)                                :: la_min_set, lb_max, npgfb
      REAL(KIND=dp), INTENT(IN)                          :: zetb(:), rpgfb(:)
      INTEGER, INTENT(IN)                                :: lb_min
      REAL(KIND=dp), INTENT(IN)                          :: rac(3), rbc(3), kvec(3)
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: expab(:, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL, TARGET  :: dexpab(:, :, :), dexpba(:, :, :), &
                                                            momentab(:, :, :)

      COMPLEX(KIND=dp)                                   :: common, prefactor, zrap(3), zrbp(3)
      COMPLEX(KIND=dp), ALLOCATABLE                      :: opr_rr(:, :, :), rr(:, :, :)
      COMPLEX(KIND=dp), POINTER                          :: bra_values(:, :, :), opr_values(:, :, :)
      INTEGER                                            :: avec(3), bvec(3), coa, cob, ia, ib, &
                                                            idir, ipgf, jdir, jpgf, kdir, ldrr, &
                                                            lma, lmb, ma, mb, na, nb, op
      LOGICAL                                            :: bra_from_ket, derivative, right
      REAL(KIND=dp)                                      :: dab, exponent, f0, f1, f2, k2, kdp, &
                                                            origin(3), rab(3), rab2, zet, zetp

      rab = rbc - rac
      dab = NORM2(rab)
      rab2 = SUM(rab**2)
      k2 = SUM(kvec**2)
      bra_from_ket = PRESENT(dexpab) .AND. PRESENT(dexpba)
      lma = la_max_set
      lmb = lb_max
      IF ((PRESENT(dexpab) .AND. .NOT. bra_from_ket) .OR. PRESENT(momentab)) lma = lma + 1
      IF (PRESENT(dexpba)) lmb = lmb + 1
      ldrr = MAX(lma, lmb) + 1
      ALLOCATE (rr(0:ldrr - 1, 0:ldrr - 1, 3))
      IF (PRESENT(dexpab) .OR. PRESENT(dexpba) .OR. PRESENT(momentab)) THEN
         ALLOCATE (opr_rr(0:la_max_set, 0:lb_max, 3))
      END IF

      na = ncoset(la_max_set)
      nb = ncoset(lb_max)
      expab(1:na*npgfa, 1:nb*npgfb) = 0.0_dp
      IF (PRESENT(dexpab)) dexpab(1:na*npgfa, 1:nb*npgfb, 1:3) = 0.0_dp
      IF (PRESENT(dexpba)) dexpba(1:na*npgfa, 1:nb*npgfb, 1:3) = 0.0_dp
      IF (PRESENT(momentab)) momentab(1:na*npgfa, 1:nb*npgfb, 1:3) = 0.0_dp

      DO ipgf = 1, npgfa
         ma = (ipgf - 1)*na
         DO jpgf = 1, npgfb
            IF (rpgfa(ipgf) + rpgfb(jpgf) < dab) CYCLE
            mb = (jpgf - 1)*nb
            zet = zeta(ipgf) + zetb(jpgf)
            zetp = 1.0_dp/zet
            f0 = (pi*zetp)**1.5_dp
            f1 = zetb(jpgf)*zetp
            f2 = 0.5_dp*zetp
            kdp = zetp*DOT_PRODUCT(kvec, zeta(ipgf)*rac + zetb(jpgf)*rbc)
            prefactor = f0*EXP(CMPLX(-zeta(ipgf)*f1*rab2 - 0.25_dp*k2*zetp, kdp, KIND=dp))

            ! The normalized 1D tables carry no three-dimensional prefactor.
            zrap = CMPLX(f1*rab, f2*kvec, KIND=dp)
            zrbp = zrap - rab
            CALL os_rr_ovlp(zrap, lma, zrbp, lmb, zet, ldrr, rr)
            DO cob = ncoset(lb_min - 1) + 1, nb
               bvec = indco(:, cob)
               DO coa = ncoset(la_min_set - 1) + 1, na
                  avec = indco(:, coa)
                  expab(ma + coa, mb + cob) = prefactor*rr(avec(1), bvec(1), 1)* &
                                              rr(avec(2), bvec(2), 2)*rr(avec(3), bvec(3), 3)
               END DO
            END DO

            DO op = 1, 3
               NULLIFY (bra_values)
               SELECT CASE (op)
               CASE (1)
                  IF (.NOT. PRESENT(dexpab) .OR. bra_from_ket) CYCLE
                  opr_values => dexpab
                  exponent = zeta(ipgf)
               CASE (2)
                  IF (.NOT. PRESENT(dexpba)) CYCLE
                  opr_values => dexpba
                  ! Keep absent optional array descriptors out of the vectorized loop (ifort).
                  IF (bra_from_ket) bra_values => dexpab
                  exponent = zetb(jpgf)
               CASE (3)
                  IF (.NOT. PRESENT(momentab)) CYCLE
                  opr_values => momentab
                  exponent = 0.0_dp
               END SELECT
               right = op == 2
               derivative = op /= 3
               origin = 0.0_dp
               IF (.NOT. derivative) origin = rac
               CALL apply_cartesian_1d(rr, opr_rr, la_max_set, lb_max, right, derivative, exponent, origin)
               DO cob = 1, nb
                  bvec = indco(:, cob)
                  ib = mb + cob
                  DO coa = 1, na
                     avec = indco(:, coa)
                     ia = ma + coa
                     DO idir = 1, 3
                        jdir = MOD(idir, 3) + 1
                        kdir = MOD(idir + 1, 3) + 1
                        common = prefactor*rr(avec(jdir), bvec(jdir), jdir)*rr(avec(kdir), bvec(kdir), kdir)
                        opr_values(ia, ib, idir) = common*opr_rr(avec(idir), bvec(idir), idir)
                        IF (ASSOCIATED(bra_values)) THEN
                           ! A common shift of the two Gaussian centers changes only the plane-wave phase.
                           ! Use the full Cartesian table because expab is restricted to the requested shells.
                           bra_values(ia, ib, idir) = common*(CMPLX(0.0_dp, kvec(idir), KIND=dp)* &
                                                              rr(avec(idir), bvec(idir), idir) - &
                                                              opr_rr(avec(idir), bvec(idir), idir))
                        END IF
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE expikr

! **************************************************************************************************
!> \brief ...
!> \param la_max ...
!> \param npgfa ...
!> \param zeta ...
!> \param rpgfa ...
!> \param la_min ...
!> \param lb_max ...
!> \param npgfb ...
!> \param zetb ...
!> \param rpgfb ...
!> \param lc_max ...
!> \param rac ...
!> \param rbc ...
!> \param mab ...
!> \param overlap optional zeroth moment in primitive-major cumulative Cartesian order;
!>        entries outside the requested row and column ranges are untouched
! **************************************************************************************************
   SUBROUTINE moment(la_max, npgfa, zeta, rpgfa, la_min, &
                     lb_max, npgfb, zetb, rpgfb, lc_max, rac, rbc, mab, overlap)
      INTEGER, INTENT(IN)                                :: la_max, npgfa
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zeta, rpgfa
      INTEGER, INTENT(IN)                                :: la_min, lb_max, npgfb
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zetb, rpgfb
      INTEGER, INTENT(IN)                                :: lc_max
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rac, rbc
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT)   :: mab
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT), &
         OPTIONAL                                        :: overlap

      INTEGER                                            :: ax, ay, az, bx, by, bz, coa, cob, i, ia, &
                                                            ib, imom, ipgf, jpgf, ldrr, lx, ly, &
                                                            lz, ma, mb, powers(0:lc_max)
      REAL(KIND=dp)                                      :: a, b, dab, f0, rab(3), rab2, rap(3), &
                                                            rbp(3), zet
      REAL(KIND=dp), ALLOCATABLE                         :: polynomial(:, :, :, :), rr(:, :, :)

      MARK_USED(la_min)
      rab = rbc - rac
      dab = NORM2(rab)
      rab2 = dab**2
      ldrr = MAX(la_max + lc_max, lb_max) + 1
      ALLOCATE (rr(0:ldrr - 1, 0:ldrr - 1, 3), polynomial(0:la_max, 0:lb_max, 0:lc_max, 3))
      powers = [(i, i=0, lc_max)]
      mab(:npgfa*ncoset(la_max), :npgfb*ncoset(lb_max), :ncoset(lc_max) - 1) = 0.0_dp
      IF (PRESENT(overlap)) overlap(:npgfa*ncoset(la_max), :npgfb*ncoset(lb_max)) = 0.0_dp
      DO ipgf = 1, npgfa
         ma = (ipgf - 1)*ncoset(la_max)
         DO jpgf = 1, npgfb
            IF (rpgfa(ipgf) + rpgfb(jpgf) < dab) CYCLE
            mb = (jpgf - 1)*ncoset(lb_max)
            a = zeta(ipgf)
            b = zetb(jpgf)
            zet = a + b
            rap = b*rab/zet
            rbp = -a*rab/zet
            f0 = (pi/zet)**1.5_dp*EXP(-a*b*rab2/zet)
            CALL os_rr_ovlp(rap, la_max + lc_max, rbp, lb_max, zet, ldrr, rr)
            CALL cartesian_polynomial_1d(rr, polynomial, la_max, lb_max, powers, rac)

            DO cob = 1, ncoset(lb_max)
               bx = indco(1, cob)
               by = indco(2, cob)
               bz = indco(3, cob)
               ib = mb + cob
               DO coa = 1, ncoset(la_max)
                  ax = indco(1, coa)
                  ay = indco(2, coa)
                  az = indco(3, coa)
                  ia = ma + coa
                  IF (PRESENT(overlap)) THEN
                     overlap(ia, ib) = f0*polynomial(ax, bx, 0, 1)* &
                                       polynomial(ay, by, 0, 2)*polynomial(az, bz, 0, 3)
                  END IF
                  ! Preserve the coset ordering and omission of the zeroth moment.
                  DO imom = 1, ncoset(lc_max) - 1
                     lx = indco(1, imom + 1)
                     ly = indco(2, imom + 1)
                     lz = indco(3, imom + 1)
                     mab(ia, ib, imom) = f0*polynomial(ax, bx, lx, 1)* &
                                         polynomial(ay, by, ly, 2)*polynomial(az, bz, lz, 3)
                  END DO
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE moment

! **************************************************************************************************
!> \brief Weighted center derivatives of Cartesian moments about a fixed origin.
!> Translating both centers differentiates the monomial, so the left derivative
!> is its lower-order moment minus the right derivative.
!> \param la_max maximum left angular momentum
!> \param npgfa number of left primitives
!> \param lb_max maximum right angular momentum
!> \param npgfb number of right primitives
!> \param zetb right Gaussian exponents
!> \param order maximum moment order
!> \param mab moments of the raised shells, in cumulative Cartesian order
!> \param weights_a left center displacement by axis
!> \param weights_b right center displacement by axis
!> \param difmab weighted derivative matrices
!> \param overlap raised-shell zeroth moment, required for nonzero left weights
! **************************************************************************************************
   SUBROUTINE diff_momop(la_max, npgfa, lb_max, npgfb, zetb, order, mab, weights_a, weights_b, difmab, overlap)
      INTEGER, INTENT(IN)                                :: la_max, npgfa, lb_max, npgfb, order
      REAL(dp), INTENT(IN)                               :: zetb(:), mab(:, :, :), weights_a(3), weights_b(3)
      REAL(dp), INTENT(OUT)                              :: difmab(:, :, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: overlap(:, :)

      INTEGER                                            :: ia, ib, imom, ipgf, irow, it, jcol, jpgf, lower, &
                                                            na, nb, nda, ndb, powers(3), power
      INTEGER                                            :: map(4, ncoset(lb_max))
      REAL(dp)                                           :: coefficient, ket_weight

      na = ncoset(la_max)
      nb = ncoset(lb_max)
      nda = ncoset(la_max + 1)
      ndb = ncoset(lb_max + 1)
      IF (ANY(ABS(weights_a) > 0.0_dp)) THEN
         CPASSERT(PRESENT(overlap))
      END IF
      DO it = 1, 3
         ket_weight = weights_b(it) - weights_a(it)
         IF (ABS(ket_weight) > 0.0_dp) CALL cartesian_ladder_map(lb_max, 0, it, map)
         DO imom = 1, ncoset(order) - 1
            powers = indco(:, imom + 1)
            power = powers(it)
            coefficient = weights_a(it)*REAL(power, dp)
            powers(it) = MAX(0, power - 1)
            lower = coset(powers(1), powers(2), powers(3)) - 1
            DO jpgf = 0, npgfb - 1
               ib = jpgf*nb
               jcol = jpgf*ndb
               DO ipgf = 0, npgfa - 1
                  ia = ipgf*na
                  irow = ipgf*nda
                  ASSOCIATE (out => difmab(ia + 1:ia + na, ib + 1:ib + nb, imom, it))
                     IF (ABS(ket_weight) > 0.0_dp) THEN
                        CALL cartesian_ladder(mab(irow + 1:irow + na, jcol + 1:jcol + ndb, imom), &
                                              out, map, .TRUE., zetb(jpgf + 1), 0.0_dp, .TRUE.)
                        out = ket_weight*out
                     ELSE
                        out = 0.0_dp
                     END IF
                     IF (ABS(coefficient) > 0.0_dp) THEN
                        IF (lower == 0) THEN
                           out = out + coefficient*overlap(irow + 1:irow + na, jcol + 1:jcol + nb)
                        ELSE
                           out = out + coefficient*mab(irow + 1:irow + na, jcol + 1:jcol + nb, lower)
                        END IF
                     END IF
                  END ASSOCIATE
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE diff_momop

! **************************************************************************************************
!> \brief This returns the derivative of the dipole integrals [a|x|b], with respect
!>       to the position of the primitive on the left and right, i.e.
!>       [da/dR_ai|\mu|b] =  2*zeta*[a+1i|\mu|b] - Ni(a)[a-1i|\mu|b]
!> \param la_max ...
!> \param npgfa ...
!> \param zeta ...
!> \param rpgfa ...
!> \param la_min ...
!> \param lb_max ...
!> \param npgfb ...
!> \param zetb ...
!> \param rpgfb ...
!> \param lb_min ...
!> \param order ...
!> \param rac ...
!> \param rbc ...
!> \param pab ...
!> \param forcea ...
!> \param forceb ...
!> \note
! **************************************************************************************************
   SUBROUTINE dipole_force(la_max, npgfa, zeta, rpgfa, la_min, &
                           lb_max, npgfb, zetb, rpgfb, lb_min, &
                           order, rac, rbc, pab, forcea, forceb)

      INTEGER, INTENT(IN)                                :: la_max, npgfa
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zeta, rpgfa
      INTEGER, INTENT(IN)                                :: la_min, lb_max, npgfb
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zetb, rpgfb
      INTEGER, INTENT(IN)                                :: lb_min, order
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rac, rbc
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: pab
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT), &
         TARGET                                          :: forcea, forceb

      INTEGER, PARAMETER :: &
         components(2, 9) = RESHAPE([1, 1, 2, 1, 3, 1, 1, 2, 2, 2, 3, 2, 1, 3, 2, 3, 3, 3], [2, 9])

      INTEGER :: axis, first_a, first_b, icomp, ipgf, jpgf, ma, mb, ncol, nrow, side, &
                 map_b(4, ncoset(lb_max) - ncoset(lb_min - 1), 3), &
                 map_a(4, ncoset(la_max) - ncoset(la_min - 1), 3)
      REAL(KIND=dp) :: distance, origin(3, 2), rab(3), rr_work(3*(MAX(la_max, lb_max) + 2)**2)
      REAL(KIND=dp), ALLOCATABLE                         :: derivatives(:, :, :), source(:, :), &
                                                            work(:, :)
      REAL(KIND=dp), POINTER                             :: forces(:, :)

      CPASSERT(order == 1)
      MARK_USED(order)
      first_a = ncoset(la_min - 1) + 1
      first_b = ncoset(lb_min - 1) + 1
      nrow = ncoset(la_max) - first_a + 1
      ncol = ncoset(lb_max) - first_b + 1
      ALLOCATE (source(ncoset(la_max + 1), ncoset(lb_max + 1)), work(ncoset(la_max + 1), ncoset(lb_max + 1)), &
                derivatives(nrow, ncol, 9))
      DO axis = 1, 3
         CALL cartesian_ladder_map(la_max, la_min, axis, map_a(:, :, axis), source_lmin=0)
         CALL cartesian_ladder_map(lb_max, lb_min, axis, map_b(:, :, axis), source_lmin=0)
      END DO
      origin = 0.0_dp
      rab = rbc - rac
      distance = NORM2(rab)
      DO ipgf = 1, npgfa
         ma = (ipgf - 1)*ncoset(la_max)
         DO jpgf = 1, npgfb
            IF (rpgfa(ipgf) + rpgfb(jpgf) < distance) CYCLE
            mb = (jpgf - 1)*ncoset(lb_max)
            CALL overlap_ab(la_max + 1, 0, 1, rpgfa(ipgf:ipgf), zeta(ipgf:ipgf), &
                            lb_max + 1, 0, 1, rpgfb(jpgf:jpgf), zetb(jpgf:jpgf), rab, &
                            sab=source, rr_work=rr_work)
            ! Multiply by the coordinate on the side opposite the differentiated Gaussian.
            DO side = 1, 2
               IF (side == 1) THEN
                  forces => forcea
                  origin(:, 1) = rbc
                  CALL apply_cartesian_operator_pair(source, derivatives, map_b, map_a, components, &
                                                     [.FALSE., .TRUE.], [0.0_dp, zeta(ipgf)], &
                                                     [.TRUE., .FALSE.], work(:, 1:ncol), origin)
               ELSE
                  forces => forceb
                  origin(:, 1) = rac
                  CALL apply_cartesian_operator_pair(source, derivatives, map_a, map_b, components, &
                                                     [.FALSE., .TRUE.], [0.0_dp, zetb(jpgf)], &
                                                     [.FALSE., .TRUE.], work(1:nrow, :), origin)
               END IF
               DO icomp = 1, 9
                  forces(components(1, icomp), components(2, icomp)) = &
                     forces(components(1, icomp), components(2, icomp)) + &
                     SUM(pab(ma + first_a:ma + ncoset(la_max), mb + first_b:mb + ncoset(lb_max))*derivatives(:, :, icomp))
               END DO
            END DO
         END DO
      END DO

   END SUBROUTINE dipole_force

END MODULE ai_moments
