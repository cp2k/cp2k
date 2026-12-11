!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Calculation of the overlap integrals over Cartesian Gaussian-type
!>      functions.
!> \par Literature
!>      S. Obara and A. Saika, J. Chem. Phys. 84, 3963 (1986)
!> \par History
!>      - Derivatives added (02.05.2002,MK)
!>      - New OS routine with simpler logic (11.07.2014, JGH)
!> \author Matthias Krack (08.10.1999)
! **************************************************************************************************
MODULE ai_overlap
   USE ai_cartesian_operators,          ONLY: apply_cartesian_1d,&
                                              apply_cartesian_operator_pair,&
                                              cartesian_ladder,&
                                              cartesian_ladder_map
   USE ai_os_rr,                        ONLY: os_rr_ovlp,&
                                              os_rr_ovlp_1d
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: pi,&
                                              twopi
   USE orbital_pointers,                ONLY: coset,&
                                              indco,&
                                              nco,&
                                              ncoset,&
                                              nso
   USE orbital_transformation_matrices, ONLY: orbtramat
#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ai_overlap'

! *** Public subroutines ***
   PUBLIC :: overlap, overlap_ab, overlap_aab, overlap_abb, overlap_ab_periodic

CONTAINS

! **************************************************************************************************
!> \brief   Purpose: Calculation of the two-center overlap integrals [a|b] over
!>          Cartesian Gaussian-type functions.
!> \param la_max_set Max L on center A
!> \param la_min_set Min L on center A
!> \param npgfa      Number of primitives on center A
!> \param rpgfa      Range of functions on A, used for screening
!> \param zeta       Exponents on center A
!> \param lb_max_set Max L on center B
!> \param lb_min_set Min L on center B
!> \param npgfb      Number of primitives on center B
!> \param rpgfb      Range of functions on B, used for screening
!> \param zetb       Exponents on center B
!> \param rab        Distance vector A-B
!> \param dab        Distance A-B
!> \param sab        Final Integrals, basic and derivatives
!> \param da_max_set Some additional derivative information
!> \param return_derivatives   Return integral derivatives
!> \param s          Work space
!> \param lds        Leading dimension of s
!> \date    19.09.2000
!> \author  MK
!> \version 1.0
! **************************************************************************************************
   SUBROUTINE overlap(la_max_set, la_min_set, npgfa, rpgfa, zeta, &
                      lb_max_set, lb_min_set, npgfb, rpgfb, zetb, &
                      rab, dab, sab, da_max_set, return_derivatives, s, lds)
      INTEGER, INTENT(IN)                                :: la_max_set, la_min_set, npgfa
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rpgfa, zeta
      INTEGER, INTENT(IN)                                :: lb_max_set, lb_min_set, npgfb
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rpgfb, zetb
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rab
      REAL(KIND=dp), INTENT(IN)                          :: dab
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: sab
      INTEGER, INTENT(IN)                                :: da_max_set
      LOGICAL, INTENT(IN)                                :: return_derivatives
      INTEGER, INTENT(IN)                                :: lds
      REAL(KIND=dp), DIMENSION(lds, lds, *), &
         INTENT(INOUT)                                   :: s

      INTEGER :: ax, axis, ay, az, bx, by, bz, cda, coa, cob, da, da_max, first, first_b, i, ipgf, &
                 j, jk, jpgf, jstart, k, la_max, la_start, last, last_b, lb_max, lb_start, ldrr, na, nb, &
                 parent, power(3)
      INTEGER, ALLOCATABLE                               :: derivative_map(:, :, :)
      REAL(KIND=dp)                                      :: f0, zetp
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: rr
      REAL(KIND=dp), DIMENSION(3)                        :: rap, rbp

      da_max = da_max_set
      la_max = la_max_set + da_max_set

      lb_max = lb_max_set
      ldrr = MAX(la_max, lb_max) + 1
      ALLOCATE (rr(0:ldrr - 1, 0:ldrr - 1, 3))
      IF (da_max > 0) THEN
         ALLOCATE (derivative_map(4, ncoset(la_max - 1), 3))
         DO axis = 1, 3
            CALL cartesian_ladder_map(la_max - 1, 0, axis, derivative_map(:, :, axis))
         END DO
      END IF

!   *** Loop over all pairs of primitive Gaussian-type functions ***

      na = 0
      DO ipgf = 1, npgfa

         nb = 0

         DO jpgf = 1, npgfb

!       *** Screening ***

            IF (rpgfa(ipgf) + rpgfb(jpgf) < dab) THEN
               DO j = nb + 1, nb + ncoset(lb_max_set)
                  DO i = na + 1, na + ncoset(la_max_set)
                     sab(i, j) = 0.0_dp
                  END DO
               END DO
               IF (return_derivatives) THEN
                  DO k = 2, ncoset(da_max_set)
                     jstart = (k - 1)*SIZE(sab, 1)
                     DO j = jstart + nb + 1, jstart + nb + ncoset(lb_max_set)
                        DO i = na + 1, na + ncoset(la_max_set)
                           sab(i, j) = 0.0_dp
                        END DO
                     END DO
                  END DO
               END IF
               nb = nb + ncoset(lb_max_set)
               CYCLE
            END IF

!       *** Calculate some prefactors ***

            zetp = 1.0_dp/(zeta(ipgf) + zetb(jpgf))

            f0 = SQRT((pi*zetp)**3)*EXP(-zeta(ipgf)*zetb(jpgf)*zetp*dab*dab)
            rap(:) = zetb(jpgf)*zetp*rab(:)
            rbp(:) = -zeta(ipgf)*zetp*rab(:)

            CALL os_rr_ovlp(rap, la_max, rbp, lb_max, 1.0_dp/zetp, ldrr, rr)

            DO cob = 1, ncoset(lb_max)
               bx = indco(1, cob)
               by = indco(2, cob)
               bz = indco(3, cob)
               DO coa = 1, ncoset(la_max)
                  ax = indco(1, coa)
                  ay = indco(2, coa)
                  az = indco(3, coa)
                  s(coa, cob, 1) = f0*rr(ax, bx, 1)*rr(ay, by, 2)*rr(az, bz, 3)
               END DO
            END DO

!       *** Store the primitive overlap integrals ***

            DO j = 1, ncoset(lb_max_set)
               DO i = 1, ncoset(la_max_set)
                  sab(na + i, nb + j) = s(i, j, 1)
               END DO
            END DO

!       *** Calculate the requested derivatives with respect  ***
!       *** to the nuclear coordinates of the atomic center a ***

            IF (return_derivatives) THEN
               la_start = 0
               lb_start = 0
            ELSE
               la_start = la_min_set
               lb_start = lb_min_set
            END IF

            first_b = ncoset(lb_start - 1) + 1
            last_b = ncoset(lb_max_set)
            DO da = 1, da_max
               ! Intermediate shells must cover lowering in the remaining derivative steps.
               first = ncoset(MAX(0, la_start - da_max + da) - 1) + 1
               last = ncoset(la_max - da)
               DO cda = ncoset(da - 1) + 1, ncoset(da)
                  power = indco(:, cda)
                  axis = 3
                  IF (power(3) == 0) axis = 2
                  IF (power(axis) == 0) axis = 1
                  power(axis) = power(axis) - 1
                  parent = coset(power(1), power(2), power(3))
                  CALL cartesian_ladder(s(:, first_b:last_b, parent), s(first:last, first_b:last_b, cda), &
                                        derivative_map(:, first:last, axis), .TRUE., zeta(ipgf), 0.0_dp, .FALSE.)
               END DO
            END DO

!       *** Return all the calculated derivatives of the ***
!       *** primitive overlap integrals, if requested    ***

            IF (return_derivatives) THEN
               DO k = 2, ncoset(da_max_set)
                  jstart = (k - 1)*SIZE(sab, 1)
                  DO j = 1, ncoset(lb_max_set)
                     jk = jstart + j
                     DO i = 1, ncoset(la_max_set)
                        sab(na + i, nb + jk) = s(i, j, k)
                     END DO
                  END DO
               END DO
            END IF

            nb = nb + ncoset(lb_max_set)

         END DO

         na = na + ncoset(la_max_set)
      END DO

      DEALLOCATE (rr)

   END SUBROUTINE overlap

! **************************************************************************************************
!> \brief   Calculation of the two-center overlap integrals [a|b] over
!>          Cartesian Gaussian-type functions. First and second derivatives
!> \param la_max     Max L on center A
!> \param la_min     Min L on center A
!> \param npgfa      Number of primitives on center A
!> \param rpgfa      Range of functions on A, used for screening
!> \param zeta       Exponents on center A
!> \param lb_max     Max L on center B
!> \param lb_min     Min L on center B
!> \param npgfb      Number of primitives on center B
!> \param rpgfb      Range of functions on B, used for screening
!> \param zetb       Exponents on center B
!> \param rab        Distance vector A-B
!> \param sab        Final overlap integrals
!> \param dab        First derivative overlap integrals
!> \param ddab       Second derivative overlap integrals ordered xx, xy, xz, yy, yz, zz
!> \param rr_work    Optional caller-provided one-dimensional overlap recurrence workspace
!> \date    01.07.2014
!> \author  JGH
! **************************************************************************************************
   SUBROUTINE overlap_ab(la_max, la_min, npgfa, rpgfa, zeta, &
                         lb_max, lb_min, npgfb, rpgfb, zetb, &
                         rab, sab, dab, ddab, rr_work)
      INTEGER, INTENT(IN)                                :: la_max, la_min, npgfa
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rpgfa, zeta
      INTEGER, INTENT(IN)                                :: lb_max, lb_min, npgfb
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rpgfb, zetb
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rab
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT), &
         OPTIONAL                                        :: sab
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: dab, ddab
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: rr_work

      INTEGER, PARAMETER :: component(2, 1) = RESHAPE([1, 1], [2, 1]), &
                            pairs(2, 6) = RESHAPE([1, 1, 1, 2, 1, 3, 2, 2, 2, 3, 3, 3], [2, 6])

      INTEGER :: avec(3), bvec(3), coa, cob, ia, ib, icomp, idir, ipgf, jdir, jpgf, kdir, ldrr, &
                 lma, lmb, ma, mb, na, nb, ofa, ofb, map_b(4, lb_max + 1, 1), map_a(4, la_max + 1, 1)
      REAL(KIND=dp)                                      :: a, b, f0, factor(3), rab2, sval(3), tab, &
                                                            xhi, zet
      REAL(KIND=dp), ALLOCATABLE                         :: drr_a(:, :, :), drr_ab(:, :, :)
      REAL(KIND=dp), DIMENSION(3)                        :: rap, rbp
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: rr

      ! Distance of the centers a and b

      rab2 = rab(1)*rab(1) + rab(2)*rab(2) + rab(3)*rab(3)
      tab = SQRT(rab2)

      ! Maximum l for auxiliary integrals
      CPASSERT(PRESENT(sab) .OR. PRESENT(dab) .OR. PRESENT(ddab))
      IF (PRESENT(sab)) THEN
         lma = la_max
         lmb = lb_max
      END IF
      IF (PRESENT(dab)) THEN
         lma = la_max + 1
         lmb = lb_max
      END IF
      IF (PRESENT(ddab)) THEN
         lma = la_max + 1
         lmb = lb_max + 1
      END IF
      ldrr = MAX(lma, lmb) + 1

      ! Allocate or attach the workspace for auxiliary integrals
      NULLIFY (rr)
      IF (PRESENT(rr_work)) THEN
         CPASSERT(SIZE(rr_work) >= ldrr*ldrr*3)
         rr(0:ldrr - 1, 0:ldrr - 1, 1:3) => rr_work(1:ldrr*ldrr*3)
      ELSE
         ALLOCATE (rr(0:ldrr - 1, 0:ldrr - 1, 3))
      END IF

      IF (PRESENT(dab) .OR. PRESENT(ddab)) ALLOCATE (drr_a(0:ldrr - 1, 0:ldrr - 1, 3))
      IF (PRESENT(ddab)) THEN
         ALLOCATE (drr_ab(0:ldrr - 1, 0:ldrr - 1, 3))
         CALL cartesian_ladder_map(la_max, 0, 0, map_a(:, :, 1))
         CALL cartesian_ladder_map(lb_max, 0, 0, map_b(:, :, 1))
      END IF

      ! Number of integrals, check size of arrays
      ofa = ncoset(la_min - 1)
      ofb = ncoset(lb_min - 1)
      na = ncoset(la_max) - ofa
      nb = ncoset(lb_max) - ofb
      IF (PRESENT(sab)) THEN
         CPASSERT((SIZE(sab, 1) >= na*npgfa))
         CPASSERT((SIZE(sab, 2) >= nb*npgfb))
      END IF
      IF (PRESENT(dab)) THEN
         CPASSERT((SIZE(dab, 1) >= na*npgfa))
         CPASSERT((SIZE(dab, 2) >= nb*npgfb))
         CPASSERT((SIZE(dab, 3) >= 3))
      END IF
      IF (PRESENT(ddab)) THEN
         CPASSERT((SIZE(ddab, 1) >= na*npgfa))
         CPASSERT((SIZE(ddab, 2) >= nb*npgfb))
         CPASSERT((SIZE(ddab, 3) >= 6))
      END IF

      ! Loops over all pairs of primitive Gaussian-type functions
      ma = 0
      DO ipgf = 1, npgfa
         mb = 0
         DO jpgf = 1, npgfb
            ! Distance Screening
            IF (rpgfa(ipgf) + rpgfb(jpgf) < tab) THEN
               IF (PRESENT(sab)) sab(ma + 1:ma + na, mb + 1:mb + nb) = 0.0_dp
               IF (PRESENT(dab)) dab(ma + 1:ma + na, mb + 1:mb + nb, 1:3) = 0.0_dp
               IF (PRESENT(ddab)) ddab(ma + 1:ma + na, mb + 1:mb + nb, 1:6) = 0.0_dp
               mb = mb + nb
               CYCLE
            END IF

            ! Calculate some prefactors
            a = zeta(ipgf)
            b = zetb(jpgf)
            zet = a + b
            xhi = a*b/zet
            rap = b*rab/zet
            rbp = -a*rab/zet

            ! [s|s] integral
            f0 = (pi/zet)**(1.5_dp)*EXP(-xhi*rab2)

            ! Calculate the recurrence relation
            CALL os_rr_ovlp(rap, lma, rbp, lmb, zet, ldrr, rr)
            IF (PRESENT(ddab)) THEN
               DO idir = 1, 3
                  CALL apply_cartesian_operator_pair(rr(:, :, idir), drr_ab(0:la_max, 0:lb_max, idir:idir), &
                                                     map_a, map_b, component, [.TRUE., .TRUE.], [a, b], &
                                                     [.FALSE., .TRUE.], drr_a(0:la_max, 0:lmb, idir))
               END DO
            ELSE IF (PRESENT(dab)) THEN
               CALL apply_cartesian_1d(rr, drr_a, la_max, lmb, .FALSE., .TRUE., a, [0.0_dp, 0.0_dp, 0.0_dp])
            END IF

            DO cob = ofb + 1, ncoset(lb_max)
               bvec = indco(:, cob)
               ib = mb + cob - ofb
               DO coa = ofa + 1, ncoset(la_max)
                  avec = indco(:, coa)
                  ia = ma + coa - ofa
                  sval = [(rr(avec(idir), bvec(idir), idir), idir=1, 3)]
                  ! integrals
                  IF (PRESENT(sab)) THEN
                     sab(ia, ib) = f0*sval(1)*sval(2)*sval(3)
                  END IF
                  ! first derivatives
                  IF (PRESENT(dab)) THEN
                     DO idir = 1, 3
                        jdir = MOD(idir, 3) + 1
                        kdir = MOD(idir + 1, 3) + 1
                        dab(ia, ib, idir) = f0*drr_a(avec(idir), bvec(idir), idir)*sval(jdir)*sval(kdir)
                     END DO
                  END IF
                  ! Translational invariance gives D_B S = -D_A S and D_A D_A S = -D_A D_B S.
                  IF (PRESENT(ddab)) THEN
                     DO icomp = 1, 6
                        idir = pairs(1, icomp)
                        jdir = pairs(2, icomp)
                        factor = sval
                        IF (idir == jdir) THEN
                           factor(idir) = -drr_ab(avec(idir), bvec(idir), idir)
                        ELSE
                           factor(idir) = drr_a(avec(idir), bvec(idir), idir)
                           factor(jdir) = drr_a(avec(jdir), bvec(jdir), jdir)
                        END IF
                        ddab(ia, ib, icomp) = f0*factor(1)*factor(2)*factor(3)
                     END DO
                  END IF
                  !
               END DO
            END DO

            mb = mb + nb
         END DO
         ma = ma + na
      END DO

      IF (.NOT. PRESENT(rr_work)) DEALLOCATE (rr)
      NULLIFY (rr)

   END SUBROUTINE overlap_ab

   #:def pair_overlap_tables(need_grad)
      BLOCK
         INTEGER :: axis, i, j
         REAL(KIND=dp) :: a_fraction, b_fraction, f0, inv_zet, mu, prefactor, rap(3), rbp(3), shift, weight, zet

         zet = a + b
         inv_zet = 1.0_dp/zet
         a_fraction = a*inv_zet
         b_fraction = b*inv_zet
         rap = b_fraction*rab
         rbp = -a_fraction*rab
         mu = a*b_fraction
         prefactor = pi*inv_zet
         f0 = prefactor*SQRT(prefactor)*EXP(-mu*rab2)
         DO axis = 1, 3
            CALL os_rr_ovlp_1d(rap(axis), lma, rbp(axis), lmb, zet, rr(:, :, axis))
         END DO
         IF (${need_grad}$) THEN
            ! Differentiate the Gaussian prefactor and the normalized moments
            ! with respect to A. Differentiating a moment only lowers its degree.
            DO axis = 1, 3
               shift = 2.0_dp*mu*rab(axis)
               drr(0, 0, axis) = shift
               DO i = 1, lma
                  drr(i, 0, axis) = shift*rr(i, 0, axis) - b_fraction*REAL(i, dp)*rr(i - 1, 0, axis)
               END DO
               DO j = 1, lmb
                  weight = a_fraction*REAL(j, dp)
                  drr(0, j, axis) = shift*rr(0, j, axis) + weight*rr(0, j - 1, axis)
                  DO i = 1, lma
                     drr(i, j, axis) = shift*rr(i, j, axis) + weight*rr(i, j - 1, axis) &
                                       - b_fraction*REAL(i, dp)*rr(i - 1, j, axis)
                  END DO
               END DO
            END DO
            drr(:, :, 1) = f0*drr(:, :, 1)
         END IF
         ! Attach the Gaussian prefactor to the first factor of the Cartesian product.
         rr(:, :, 1) = f0*rr(:, :, 1)
      END BLOCK
   #:enddef

! **************************************************************************************************
!> \brief   Calculation of the two-center overlap integrals [aa|b] over
!>          Cartesian Gaussian-type functions.
!> \param la1_max    Max L on center A (basis 1)
!> \param la1_min    Min L on center A (basis 1)
!> \param npgfa1     Number of primitives on center A (basis 1)
!> \param rpgfa1     Range of functions on A, used for screening (basis 1)
!> \param zeta1      Exponents on center A (basis 1)
!> \param la2_max    Max L on center A (basis 2)
!> \param la2_min    Min L on center A (basis 2)
!> \param npgfa2     Number of primitives on center A (basis 2)
!> \param rpgfa2     Range of functions on A, used for screening (basis 2)
!> \param zeta2      Exponents on center A (basis 2)
!> \param lb_max     Max L on center B
!> \param lb_min     Min L on center B
!> \param npgfb      Number of primitives on center B
!> \param rpgfb      Range of functions on B, used for screening
!> \param zetb       Exponents on center B
!> \param rab        Displacement from center A to center B
!> \param saab       Final overlap integrals
!> \param daab       First derivatives with respect to the shared center of both A functions
!> \param saba       Final overlap integrals; different order
!> \param daba       Same shared-center derivatives as daab, with A-B-A output ordering
!> \date    01.07.2014
!> \author  JGH
! **************************************************************************************************
   SUBROUTINE overlap_aab(la1_max, la1_min, npgfa1, rpgfa1, zeta1, &
                          la2_max, la2_min, npgfa2, rpgfa2, zeta2, &
                          lb_max, lb_min, npgfb, rpgfb, zetb, &
                          rab, saab, daab, saba, daba)
      INTEGER, INTENT(IN)                                :: la1_max, la1_min, npgfa1
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rpgfa1, zeta1
      INTEGER, INTENT(IN)                                :: la2_max, la2_min, npgfa2
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rpgfa2, zeta2
      INTEGER, INTENT(IN)                                :: lb_max, lb_min, npgfb
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rpgfb, zetb
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rab
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: saab
      REAL(KIND=dp), DIMENSION(:, :, :, :), &
         INTENT(INOUT), OPTIONAL                         :: daab
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: saba
      REAL(KIND=dp), DIMENSION(:, :, :, :), &
         INTENT(INOUT), OPTIONAL                         :: daba

      INTEGER                                            :: coa1, coa2, cob, i1pgf, i2pgf, ia1, ia2, &
                                                            ib, jpgf, lma, lmb, ma1, ma2, &
                                                            mb, na1, na2, nb, ofa1, ofa2, ofb
      INTEGER, DIMENSION(3)                              :: a2vec, avec, bvec
      REAL(KIND=dp)                                      :: a, b, dum(3), rab2, rpgfa, tab, value
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: drr, rr

      ! Distance of the centers a and b

      rab2 = rab(1)*rab(1) + rab(2)*rab(2) + rab(3)*rab(3)
      tab = SQRT(rab2)

      ! Maximum l for auxiliary integrals
      CPASSERT(PRESENT(saab) .OR. PRESENT(daab) .OR. PRESENT(saba) .OR. PRESENT(daba))
      lma = la1_max + la2_max
      lmb = lb_max

      ! Allocate space for auxiliary integrals
      ALLOCATE (rr(0:lma, 0:lmb, 3))
      IF (PRESENT(daab) .OR. PRESENT(daba)) ALLOCATE (drr(0:lma, 0:lmb, 3))

      ! Number of integrals, check size of arrays
      ofa1 = ncoset(la1_min - 1)
      ofa2 = ncoset(la2_min - 1)
      ofb = ncoset(lb_min - 1)
      na1 = ncoset(la1_max) - ofa1
      na2 = ncoset(la2_max) - ofa2
      nb = ncoset(lb_max) - ofb
      IF (PRESENT(saab)) THEN
         CPASSERT((SIZE(saab, 1) >= na1*npgfa1))
         CPASSERT((SIZE(saab, 2) >= na2*npgfa2))
         CPASSERT((SIZE(saab, 3) >= nb*npgfb))
      END IF
      IF (PRESENT(daab)) THEN
         CPASSERT((SIZE(daab, 1) >= na1*npgfa1))
         CPASSERT((SIZE(daab, 2) >= na2*npgfa2))
         CPASSERT((SIZE(daab, 3) >= nb*npgfb))
         CPASSERT((SIZE(daab, 4) >= 3))
      END IF
      IF (PRESENT(saba)) THEN
         CPASSERT((SIZE(saba, 1) >= na1*npgfa1))
         CPASSERT((SIZE(saba, 2) >= nb*npgfb))
         CPASSERT((SIZE(saba, 3) >= na2*npgfa2))
      END IF
      IF (PRESENT(daba)) THEN
         CPASSERT((SIZE(daba, 1) >= na1*npgfa1))
         CPASSERT((SIZE(daba, 2) >= nb*npgfb))
         CPASSERT((SIZE(daba, 3) >= na2*npgfa2))
         CPASSERT((SIZE(daba, 4) >= 3))
      END IF

      ! Loops over all primitive Gaussian-type functions
      ma1 = 0
      DO i1pgf = 1, npgfa1
         ma2 = 0
         DO i2pgf = 1, npgfa2
            rpgfa = MIN(rpgfa1(i1pgf), rpgfa2(i2pgf))
            a = zeta1(i1pgf) + zeta2(i2pgf)
            mb = 0
            DO jpgf = 1, npgfb
               ! Distance Screening
               IF (rpgfa + rpgfb(jpgf) < tab) THEN
                  IF (PRESENT(saab)) saab(ma1 + 1:ma1 + na1, ma2 + 1:ma2 + na2, mb + 1:mb + nb) = 0.0_dp
                  IF (PRESENT(daab)) daab(ma1 + 1:ma1 + na1, ma2 + 1:ma2 + na2, mb + 1:mb + nb, 1:3) = 0.0_dp
                  IF (PRESENT(saba)) saba(ma1 + 1:ma1 + na1, mb + 1:mb + nb, ma2 + 1:ma2 + na2) = 0.0_dp
                  IF (PRESENT(daba)) daba(ma1 + 1:ma1 + na1, mb + 1:mb + nb, ma2 + 1:ma2 + na2, 1:3) = 0.0_dp
                  mb = mb + nb
                  CYCLE
               END IF

               b = zetb(jpgf)
               $:pair_overlap_tables("PRESENT(daab) .OR. PRESENT(daba)")

               DO cob = ofb + 1, ncoset(lb_max)
                  bvec = indco(:, cob)
                  ib = mb + cob - ofb
                  DO coa2 = ofa2 + 1, ncoset(la2_max)
                     a2vec = indco(:, coa2)
                     ia2 = ma2 + coa2 - ofa2
                     DO coa1 = ofa1 + 1, ncoset(la1_max)
                        avec = indco(:, coa1) + a2vec
                        ia1 = ma1 + coa1 - ofa1
                        ! integrals
                        IF (PRESENT(saab) .OR. PRESENT(saba)) THEN
                           value = rr(avec(1), bvec(1), 1)*rr(avec(2), bvec(2), 2)*rr(avec(3), bvec(3), 3)
                           IF (PRESENT(saab)) saab(ia1, ia2, ib) = value
                           IF (PRESENT(saba)) saba(ia1, ib, ia2) = value
                        END IF
                        ! first derivatives
                        IF (PRESENT(daab) .OR. PRESENT(daba)) THEN
                           dum(1) = drr(avec(1), bvec(1), 1)*rr(avec(2), bvec(2), 2)*rr(avec(3), bvec(3), 3)
                           dum(2) = rr(avec(1), bvec(1), 1)*drr(avec(2), bvec(2), 2)*rr(avec(3), bvec(3), 3)
                           dum(3) = rr(avec(1), bvec(1), 1)*rr(avec(2), bvec(2), 2)*drr(avec(3), bvec(3), 3)
                           IF (PRESENT(daab)) daab(ia1, ia2, ib, 1:3) = dum
                           IF (PRESENT(daba)) daba(ia1, ib, ia2, 1:3) = dum
                        END IF
                     END DO
                  END DO
               END DO

               mb = mb + nb
            END DO
            ma2 = ma2 + na2
         END DO
         ma1 = ma1 + na1
      END DO

      DEALLOCATE (rr)

   END SUBROUTINE overlap_aab

! **************************************************************************************************
!> \brief   Calculation of the two-center overlap integrals [a|bb] over
!>          Cartesian Gaussian-type functions.
!> \param la_max     Max L on center A
!> \param la_min     Min L on center A
!> \param npgfa      Number of primitives on center A
!> \param rpgfa      Range of functions on A, used for screening
!> \param zeta       Exponents on center A
!> \param lb1_max    Max L on center B (basis 1)
!> \param lb1_min    Min L on center B (basis 1)
!> \param npgfb1     Number of primitives on center B (basis 1)
!> \param rpgfb1     Range of functions on B, used for screening (basis 1)
!> \param zetb1      Exponents on center B (basis 1)
!> \param lb2_max    Max L on center B (basis 2)
!> \param lb2_min    Min L on center B (basis 2)
!> \param npgfb2     Number of primitives on center B (basis 2)
!> \param rpgfb2     Range of functions on B, used for screening (basis 2)
!> \param zetb2      Exponents on center B (basis 2)
!> \param rab        Displacement from center A to center B
!> \param sabb       Final overlap integrals
!> \param dabb       First derivatives with respect to center A
!> \date    01.07.2014
!> \author  JGH
! **************************************************************************************************
   SUBROUTINE overlap_abb(la_max, la_min, npgfa, rpgfa, zeta, &
                          lb1_max, lb1_min, npgfb1, rpgfb1, zetb1, &
                          lb2_max, lb2_min, npgfb2, rpgfb2, zetb2, &
                          rab, sabb, dabb)
      INTEGER, INTENT(IN)                                :: la_max, la_min, npgfa
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rpgfa, zeta
      INTEGER, INTENT(IN)                                :: lb1_max, lb1_min, npgfb1
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rpgfb1, zetb1
      INTEGER, INTENT(IN)                                :: lb2_max, lb2_min, npgfb2
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rpgfb2, zetb2
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rab
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: sabb
      REAL(KIND=dp), DIMENSION(:, :, :, :), &
         INTENT(INOUT), OPTIONAL                         :: dabb

      INTEGER                                            :: coa, cob1, cob2, ia, ib1, ib2, ipgf, &
                                                            j1pgf, j2pgf, lma, lmb, ma, mb1, &
                                                            mb2, na, nb1, nb2, ofa, ofb1, ofb2
      INTEGER, DIMENSION(3)                              :: avec, b2vec, bvec
      REAL(KIND=dp)                                      :: a, b, rab2, rpgfb, tab
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: drr, rr

      ! Distance of the centers a and b

      rab2 = rab(1)*rab(1) + rab(2)*rab(2) + rab(3)*rab(3)
      tab = SQRT(rab2)

      ! Maximum l for auxiliary integrals
      CPASSERT(PRESENT(sabb) .OR. PRESENT(dabb))
      lma = la_max
      lmb = lb1_max + lb2_max

      ! Allocate space for auxiliary integrals
      ALLOCATE (rr(0:lma, 0:lmb, 3))
      IF (PRESENT(dabb)) ALLOCATE (drr(0:lma, 0:lmb, 3))

      ! Number of integrals, check size of arrays
      ofa = ncoset(la_min - 1)
      ofb1 = ncoset(lb1_min - 1)
      ofb2 = ncoset(lb2_min - 1)
      na = ncoset(la_max) - ofa
      nb1 = ncoset(lb1_max) - ofb1
      nb2 = ncoset(lb2_max) - ofb2
      IF (PRESENT(sabb)) THEN
         CPASSERT((SIZE(sabb, 1) >= na*npgfa))
         CPASSERT((SIZE(sabb, 2) >= nb1*npgfb1))
         CPASSERT((SIZE(sabb, 3) >= nb2*npgfb2))
      END IF
      IF (PRESENT(dabb)) THEN
         CPASSERT((SIZE(dabb, 1) >= na*npgfa))
         CPASSERT((SIZE(dabb, 2) >= nb1*npgfb1))
         CPASSERT((SIZE(dabb, 3) >= nb2*npgfb2))
         CPASSERT((SIZE(dabb, 4) >= 3))
      END IF

      ! Loops over all pairs of primitive Gaussian-type functions
      ma = 0
      DO ipgf = 1, npgfa
         a = zeta(ipgf)
         mb1 = 0
         DO j1pgf = 1, npgfb1
            mb2 = 0
            DO j2pgf = 1, npgfb2
               ! Distance Screening
               rpgfb = MIN(rpgfb1(j1pgf), rpgfb2(j2pgf))
               IF (rpgfa(ipgf) + rpgfb < tab) THEN
                  IF (PRESENT(sabb)) sabb(ma + 1:ma + na, mb1 + 1:mb1 + nb1, mb2 + 1:mb2 + nb2) = 0.0_dp
                  IF (PRESENT(dabb)) dabb(ma + 1:ma + na, mb1 + 1:mb1 + nb1, mb2 + 1:mb2 + nb2, 1:3) = 0.0_dp
                  mb2 = mb2 + nb2
                  CYCLE
               END IF

               b = zetb1(j1pgf) + zetb2(j2pgf)
               $:pair_overlap_tables("PRESENT(dabb)")

               DO cob2 = ofb2 + 1, ncoset(lb2_max)
                  b2vec = indco(:, cob2)
                  ib2 = mb2 + cob2 - ofb2
                  DO cob1 = ofb1 + 1, ncoset(lb1_max)
                     bvec = indco(:, cob1) + b2vec
                     ib1 = mb1 + cob1 - ofb1
                     DO coa = ofa + 1, ncoset(la_max)
                        avec = indco(:, coa)
                        ia = ma + coa - ofa
                        ! integrals
                        IF (PRESENT(sabb)) THEN
                           sabb(ia, ib1, ib2) = rr(avec(1), bvec(1), 1)*rr(avec(2), bvec(2), 2)*rr(avec(3), bvec(3), 3)
                        END IF
                        ! first derivatives
                        IF (PRESENT(dabb)) THEN
                           dabb(ia, ib1, ib2, 1) = drr(avec(1), bvec(1), 1)*rr(avec(2), bvec(2), 2)*rr(avec(3), bvec(3), 3)
                           dabb(ia, ib1, ib2, 2) = rr(avec(1), bvec(1), 1)*drr(avec(2), bvec(2), 2)*rr(avec(3), bvec(3), 3)
                           dabb(ia, ib1, ib2, 3) = rr(avec(1), bvec(1), 1)*rr(avec(2), bvec(2), 2)*drr(avec(3), bvec(3), 3)
                        END IF
                     END DO
                  END DO
               END DO

               mb2 = mb2 + nb2
            END DO
            mb1 = mb1 + nb1
         END DO
         ma = ma + na
      END DO

      DEALLOCATE (rr)

   END SUBROUTINE overlap_abb

! **************************************************************************************************
!> \brief Spherical Gaussian overlap on a cubic lattice, summed over a finite
!>        cube of images in real space or evaluated on the reciprocal lattice.
!> \param la Angular momentum on center A
!> \param zeta Exponent on center A
!> \param lb Angular momentum on center B
!> \param zetb Exponent on center B
!> \param alat Lattice constant
!> \param imax Image range on each axis (0 for the central cell, 1 for the
!>             adjacent cells, larger values select the reciprocal sum)
!> \param sab Spherical overlap block
! **************************************************************************************************
   SUBROUTINE overlap_ab_periodic(la, zeta, lb, zetb, alat, imax, sab)
      INTEGER, INTENT(IN)                                :: la
      REAL(KIND=dp), INTENT(IN)                          :: zeta
      INTEGER, INTENT(IN)                                :: lb
      REAL(KIND=dp), INTENT(IN)                          :: zetb, alat
      INTEGER, INTENT(IN)                                :: imax
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: sab

      INTEGER, PARAMETER                                 :: max_reciprocal_l = 3

      INTEGER                                            :: a(3), b(3), i, ia, ib, j, n, na, nb, nmax
      REAL(KIND=dp) :: ca(0:max_reciprocal_l), cab(nco(la), nco(lb)), cb(0:max_reciprocal_l), &
                       decay, g, ga, gb, mu, norm, r, tab(0:la, 0:lb), weight, work(nco(la), nso(lb)), zet

      IF (imax <= 1) THEN
         BLOCK
            REAL(KIND=dp) :: rr(0:la, 0:lb)

            zet = zeta + zetb
            mu = zeta*zetb/zet
            norm = SQRT(pi/zet)
            CALL os_rr_ovlp_1d(0.0_dp, la, 0.0_dp, lb, zet, rr)
            tab = norm*rr
            DO n = 1, imax
               r = alat*REAL(n, dp)
               CALL os_rr_ovlp_1d(zetb*r/zet, la, -zeta*r/zet, lb, zet, rr)
               weight = 2.0_dp*norm*EXP(-mu*r*r)
               ! The moments at -r differ by (-1)**(i+j).
               DO j = 0, lb
                  DO i = MODULO(j, 2), la, 2
                     tab(i, j) = tab(i, j) + weight*rr(i, j)
                  END DO
               END DO
            END DO
         END BLOCK
      ELSE
         IF (MAX(la, lb) > max_reciprocal_l) THEN
            CPABORT("l value too high")
         END IF
         nmax = NINT(1.81_dp*alat*SQRT(MIN(zeta, zetb)) + 1.0_dp)
         ga = 0.5_dp/zeta
         gb = 0.5_dp/zetb
         norm = SQRT(pi/zeta)*SQRT(pi/zetb)
         decay = 0.5_dp*(ga + gb)
         tab = 0.0_dp
         DO n = 0, nmax
            g = (twopi/alat)*REAL(n, dp)
            weight = EXP(-decay*g*g)
            IF (n > 0) weight = 2.0_dp*weight
            ! Remove i**l from the one-dimensional Fourier moments.
            ca(0) = 1.0_dp
            cb(0) = 1.0_dp
            IF (la > 0) ca(1) = ga*g
            IF (lb > 0) cb(1) = gb*g
            DO i = 1, la - 1
               ca(i + 1) = ga*(g*ca(i) - REAL(i, dp)*ca(i - 1))
            END DO
            DO j = 1, lb - 1
               cb(j + 1) = gb*(g*cb(j) - REAL(j, dp)*cb(j - 1))
            END DO
            ! Only even total degree survives the +/-G sum. Conjugating A
            ! leaves the real phase i**(j-i).
            DO j = 0, lb
               DO i = MODULO(j, 2), la, 2
                  r = MERGE(weight, -weight, MODULO(j - i, 4) == 0)
                  tab(i, j) = tab(i, j) + r*ca(i)*cb(j)
               END DO
            END DO
         END DO
         tab = norm*tab
      END IF

      ! The same one-dimensional sum applies to each axis of the cube.
      na = ncoset(la - 1)
      nb = ncoset(lb - 1)
      DO ib = 1, nco(lb)
         b = indco(:, nb + ib)
         DO ia = 1, nco(la)
            a = indco(:, na + ia)
            cab(ia, ib) = tab(a(1), b(1))*tab(a(2), b(2))*tab(a(3), b(3))
         END DO
      END DO

      work = MATMUL(cab, TRANSPOSE(orbtramat(lb)%c2s))
      sab(1:nso(la), 1:nso(lb)) = MATMUL(orbtramat(la)%c2s, work)
      IF (imax > 1) sab(1:nso(la), 1:nso(lb)) = sab(1:nso(la), 1:nso(lb))/alat**3

   END SUBROUTINE overlap_ab_periodic

END MODULE ai_overlap
