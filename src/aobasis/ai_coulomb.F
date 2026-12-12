!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Calculation of Coulomb integrals over Cartesian Gaussian-type functions
!>      (electron repulsion integrals, ERIs).
!> \par Literature
!>      S. Obara and A. Saika, J. Chem. Phys. 84, 3963 (1986)
!> \par History
!>      none
!> \par Parameters
!>       - ax,ay,az    : Angular momentum index numbers of orbital a.
!>       - bx,by,bz    : Angular momentum index numbers of orbital b.
!>       - cx,cy,cz    : Angular momentum index numbers of orbital c.
!>       - coset       : Cartesian orbital set pointer.
!>       - dab         : Distance between the atomic centers a and b.
!>       - dac         : Distance between the atomic centers a and c.
!>       - dbc         : Distance between the atomic centers b and c.
!>       - gccc        : Prefactor of the primitive Gaussian function c.
!>       - l{a,b,c}    : Angular momentum quantum number of shell a, b or c.
!>       - l{a,b,c}_max: Maximum angular momentum quantum number of shell a, b or c.
!>       - l{a,b,c}_min: Minimum angular momentum quantum number of shell a, b or c.
!>       - ncoset      : Number of orbitals in a Cartesian orbital set.
!>       - npgf{a,b}   : Degree of contraction of shell a or b.
!>       - rab         : Distance vector between the atomic centers a and b.
!>       - rab2        : Square of the distance between the atomic centers a and b.
!>       - rac         : Distance vector between the atomic centers a and c.
!>       - rac2        : Square of the distance between the atomic centers a and c.
!>       - rbc         : Distance vector between the atomic centers b and c.
!>       - rbc2        : Square of the distance between the atomic centers b and c.
!>       - rpgf{a,b,c} : Radius of the primitive Gaussian-type function a, b or c.
!>       - zet{a,b,c}  : Exponents of the Gaussian-type functions a, b or c.
!>       - zetp        : Reciprocal of the sum of the exponents of orbital a and b.
!>       - zetw        : Reciprocal of the sum of the exponents of orbital a, b and c.
!> \author Matthias Krack (22.08.2000)
! **************************************************************************************************
MODULE ai_coulomb

   USE ai_operators_r12,                ONLY: operator2_recurrence
   USE ai_os_rr,                        ONLY: os_rr_coulomb3
   USE gamma,                           ONLY: fgamma => fgamma_0
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: pi
   USE orbital_pointers,                ONLY: ncoset
#include "../base/base_uses.f90"

   IMPLICIT NONE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ai_coulomb'
   PRIVATE

   ! *** Public subroutines ***

   PUBLIC :: coulomb2, coulomb3

CONTAINS

! **************************************************************************************************
!> \brief   Calculation of the primitive two-center Coulomb integrals over
!>          Cartesian Gaussian-type functions.
!> \param la_max ...
!> \param npgfa ...
!> \param zeta ...
!> \param rpgfa ...
!> \param la_min ...
!> \param lc_max ...
!> \param npgfc ...
!> \param zetc ...
!> \param rpgfc ...
!> \param lc_min ...
!> \param rac ...
!> \param rac2 ...
!> \param vac ...
!> \param v ...
!> \param f ...
!> \param screening optional primitive-pair screening switch
!> \date    05.12.2000
!> \author  Matthias Krack
!> \version 1.0
! **************************************************************************************************
   SUBROUTINE coulomb2(la_max, npgfa, zeta, rpgfa, la_min, lc_max, npgfc, zetc, rpgfc, lc_min, &
                       rac, rac2, vac, v, f, screening)
      INTEGER, INTENT(IN)                                :: la_max, npgfa
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zeta, rpgfa
      INTEGER, INTENT(IN)                                :: la_min, lc_max, npgfc
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zetc, rpgfc
      INTEGER, INTENT(IN)                                :: lc_min
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rac
      REAL(KIND=dp), INTENT(IN)                          :: rac2
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: vac
      REAL(KIND=dp), DIMENSION(:, :, :)                  :: v
      REAL(KIND=dp), DIMENSION(0:)                       :: f
      LOGICAL, INTENT(IN), OPTIONAL                      :: screening

      INTEGER                                            :: i, ipgf, j, jpgf, n, na, nap, nc, ncp, &
                                                            nmax
      LOGICAL                                            :: do_screening
      REAL(KIND=dp)                                      :: dac, f0, rho, t, zetp, zetq, zetw

      do_screening = .TRUE.
      IF (PRESENT(screening)) do_screening = screening

      v = 0.0_dp

      nmax = la_max + lc_max + 1

      dac = SQRT(rac2)

      na = 0
      nap = 0
      DO ipgf = 1, npgfa

         nc = 0
         ncp = 0

         DO jpgf = 1, npgfc

            IF (do_screening .AND. rpgfa(ipgf) + rpgfc(jpgf) < dac) THEN
               DO j = nc + ncoset(lc_min - 1) + 1, nc + ncoset(lc_max)
                  DO i = na + ncoset(la_min - 1) + 1, na + ncoset(la_max)
                     vac(i, j) = 0.0_dp
                  END DO
               END DO
               nc = nc + ncoset(lc_max)
               CYCLE
            END IF

            zetp = 1.0_dp/zeta(ipgf)
            zetq = 1.0_dp/zetc(jpgf)
            zetw = 1.0_dp/(zeta(ipgf) + zetc(jpgf))

            rho = zeta(ipgf)*zetc(jpgf)*zetw

            f0 = 2.0_dp*SQRT(pi**5*zetw)*zetp*zetq

            t = rho*rac2

            CALL fgamma(nmax - 1, t, f)

            DO n = 1, nmax
               v(1, 1, n) = f0*f(n - 1)
            END DO

            CALL operator2_recurrence(la_max, la_min, lc_max, lc_min, zeta(ipgf), zetc(jpgf), &
                                      zetp, zetq, zetw, rho, rac, vac, v, na, nc, nap, ncp)

         END DO

         na = na + ncoset(la_max)
         nap = nap + ncoset(la_max)

      END DO

   END SUBROUTINE coulomb2
! **************************************************************************************************
!> \brief Evaluate native three-center Coulomb integrals for one primitive on C.
!> \param la_max highest A shell
!> \param npgfa number of A primitives
!> \param zeta A primitive exponents
!> \param la_min lowest A shell returned
!> \param lb_max highest B shell
!> \param npgfb number of B primitives
!> \param zetb B primitive exponents
!> \param lb_min lowest B shell returned
!> \param lc_max highest C shell
!> \param zetc C primitive exponent
!> \param lc_min lowest C shell returned
!> \param rab displacement B-A
!> \param rab2 squared distance between A and B
!> \param rac displacement C-A
!> \param rac2 squared distance between A and C
!> \param rbc2 squared distance between B and C
!> \param int_abc uncontracted primitive blocks, with C shells packed from lc_min
!> \param v angular recurrence workspace for a single primitive triple
!> \param f Boys function workspace
! **************************************************************************************************
   SUBROUTINE coulomb3(la_max, npgfa, zeta, la_min, lb_max, npgfb, zetb, lb_min, &
                       lc_max, zetc, lc_min, rab, rab2, rac, rac2, rbc2, int_abc, v, f)
      INTEGER, INTENT(IN)                                :: la_max, npgfa
      REAL(dp), INTENT(IN)                               :: zeta(:)
      INTEGER, INTENT(IN)                                :: la_min, lb_max, npgfb
      REAL(dp), INTENT(IN)                               :: zetb(:)
      INTEGER, INTENT(IN)                                :: lb_min, lc_max
      REAL(dp), INTENT(IN)                               :: zetc
      INTEGER, INTENT(IN)                                :: lc_min
      REAL(dp), INTENT(IN)                               :: rab(3), rab2, rac(3), rac2, rbc2
      REAL(dp), INTENT(OUT)                              :: int_abc(:, :, :)
      REAL(dp), INTENT(INOUT)                            :: v(:, :, :, :), f(0:)

      INTEGER                                            :: a_first, b_first, c_first, ipgf, jpgf, &
                                                            mmax, na, nb, nca, ncb, ncc
      REAL(dp)                                           :: f0, f1, f4, rap(3), rbp(3), rcp(3), t, &
                                                            zetp, zetq, zetw

      int_abc = 0.0_dp
      ! The native interface treated each primitive radius as 1e10 bohr.
      IF (SQRT(MAX(rab2, rac2, rbc2)) > 2.0e10_dp) RETURN

      a_first = ncoset(la_min - 1) + 1
      b_first = ncoset(lb_min - 1) + 1
      c_first = ncoset(lc_min - 1) + 1
      nca = ncoset(la_max)
      ncb = ncoset(lb_max)
      ncc = ncoset(lc_max)
      mmax = la_max + lb_max + lc_max
      zetq = 1.0_dp/zetc

      DO ipgf = 1, npgfa
         na = (ipgf - 1)*nca
         DO jpgf = 1, npgfb
            nb = (jpgf - 1)*ncb

            zetp = 1.0_dp/(zeta(ipgf) + zetb(jpgf))
            zetw = 1.0_dp/(zeta(ipgf) + zetb(jpgf) + zetc)
            f0 = 2.0_dp*SQRT(pi**5*zetw)*zetp*zetq
            f1 = zetb(jpgf)*zetp
            f4 = -zetc*zetw
            f0 = f0*EXP(-zeta(ipgf)*f1*rab2)

            rap = f1*rab
            rcp = rap - rac
            t = -f4*(rcp(1)*rcp(1) + rcp(2)*rcp(2) + rcp(3)*rcp(3))/zetp
            CALL fgamma(mmax, t, f)
            v(1, 1, 1, 1:mmax + 1) = f0*f(0:mmax)
            IF (mmax > 0) THEN
               rbp = rap - rab
               CALL os_rr_coulomb3(rap, la_max, rbp, lb_max, rcp, lc_max, zetp, zetq, zetw, v)
            END IF

            int_abc(na + a_first:na + nca, nb + b_first:nb + ncb, 1:ncc - c_first + 1) = &
               v(a_first:nca, b_first:ncb, c_first:ncc, 1)
         END DO
      END DO
   END SUBROUTINE coulomb3

END MODULE ai_coulomb
