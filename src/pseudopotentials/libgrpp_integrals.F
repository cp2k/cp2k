!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Semilocal ECP integrals and basis-center forces using libgrpp.
! **************************************************************************************************

MODULE libgrpp_integrals
   USE ai_cartesian_operators,          ONLY: apply_cartesian_operator
   USE kinds,                           ONLY: dp
   USE libgrpp,                         ONLY: libgrpp_init,&
                                              libgrpp_type2_integrals
   USE mathconstants,                   ONLY: pi
   USE orbital_pointers,                ONLY: nco,&
                                              ncoset
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'libgrpp_integrals'

   PUBLIC :: libgrpp_semilocal_integrals

CONTAINS

! **************************************************************************************************
!> \brief Accumulate semilocal ECP integrals and, given a density block, basis-center forces.
!> \param la_max_set highest bra shell
!> \param la_min_set lowest bra shell
!> \param npgfa number of bra primitives
!> \param rpgfa bra screening radii
!> \param zeta bra exponents
!> \param lb_max_set highest ket shell
!> \param lb_min_set lowest ket shell
!> \param npgfb number of ket primitives
!> \param rpgfb ket screening radii
!> \param zetb ket exponents
!> \param lmax_ecp highest ECP channel
!> \param npot_ecp number of terms per channel
!> \param alpha_ecp ECP exponents
!> \param coeffs_ecp ECP coefficients
!> \param nrpot_ecp ECP radial powers
!> \param rpgfc potential screening radius
!> \param rab displacement from A to B
!> \param dab distance between A and B
!> \param rac displacement from A to the potential center C
!> \param dac distance between A and C
!> \param dbc distance between B and C
!> \param vab accumulated primitive integral block
!> \param pab primitive density block for the force calculation
!> \param force_a accumulated bra-center force
!> \param force_b accumulated ket-center force
! **************************************************************************************************
   SUBROUTINE libgrpp_semilocal_integrals(la_max_set, la_min_set, npgfa, rpgfa, zeta, &
                                          lb_max_set, lb_min_set, npgfb, rpgfb, zetb, &
                                          lmax_ecp, npot_ecp, alpha_ecp, coeffs_ecp, nrpot_ecp, &
                                          rpgfc, rab, dab, rac, dac, dbc, vab, pab, force_a, force_b)

      INTEGER, INTENT(IN)                                :: la_max_set, la_min_set, npgfa
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rpgfa, zeta
      INTEGER, INTENT(IN)                                :: lb_max_set, lb_min_set, npgfb
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rpgfb, zetb
      INTEGER, INTENT(IN)                                :: lmax_ecp
      INTEGER, DIMENSION(0:10), INTENT(IN)               :: npot_ecp
      REAL(KIND=dp), DIMENSION(1:15, 0:10), INTENT(IN)   :: alpha_ecp, coeffs_ecp
      INTEGER, DIMENSION(1:15, 0:10), INTENT(IN)         :: nrpot_ecp
      REAL(KIND=dp), INTENT(IN)                          :: rpgfc
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rab
      REAL(KIND=dp), INTENT(IN)                          :: dab
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rac
      REAL(KIND=dp), INTENT(IN)                          :: dac, dbc
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: vab
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN), &
         OPTIONAL                                        :: pab
      REAL(KIND=dp), DIMENSION(3), INTENT(INOUT), &
         OPTIONAL                                        :: force_a, force_b

      INTEGER :: a_offset, a_offset_f, a_start, a_start_f, b_offset, b_offset_f, b_start, &
         b_start_f, extra, i, ipgf, j, jpgf, la_max, la_min, lb_max, lb_min, li, lj, lk, ncoa, ncob
      LOGICAL                                            :: calc_forces, in_bra, in_ket
      REAL(dp)                                           :: expi, expj, normi, normj, prefi, prefj, &
                                                            v, zeti, zetj
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: tmp
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: vab_f
      REAL(dp), DIMENSION(3)                             :: ra

      CALL libgrpp_init()

      calc_forces = PRESENT(pab)
      extra = MERGE(1, 0, calc_forces)
      la_min = MAX(0, la_min_set - extra)
      la_max = la_max_set + extra
      lb_min = MAX(0, lb_min_set - extra)
      lb_max = lb_max_set + extra

      IF (calc_forces) THEN
         CPASSERT(PRESENT(force_a) .AND. PRESENT(force_b))
         ALLOCATE (vab_f(npgfa*ncoset(la_max), npgfb*ncoset(lb_max)))
         vab_f(:, :) = 0.0_dp
      END IF
      ra(:) = 0.0_dp
      ALLOCATE (tmp(nco(la_max)*nco(lb_max)))

      DO ipgf = 1, npgfa
         IF (rpgfa(ipgf) + rpgfc < dac) CYCLE
         zeti = zeta(ipgf)
         a_start = (ipgf - 1)*ncoset(la_max_set)
         a_start_f = (ipgf - 1)*ncoset(la_max)

         DO jpgf = 1, npgfb
            IF (rpgfb(jpgf) + rpgfc < dbc) CYCLE
            IF (rpgfa(ipgf) + rpgfb(jpgf) < dab) CYCLE
            zetj = zetb(jpgf)
            b_start = (jpgf - 1)*ncoset(lb_max_set)
            b_start_f = (jpgf - 1)*ncoset(lb_max)

            DO li = la_min, la_max
               a_offset = a_start + ncoset(li - 1)
               a_offset_f = a_start_f + ncoset(li - 1)
               ncoa = nco(li)
               prefi = 2.0_dp**li*(2.0_dp/pi)**0.75_dp
               expi = 0.25_dp*REAL(2*li + 3, dp)
               normi = 1.0_dp/(prefi*zeti**expi)

               in_bra = li >= la_min_set .AND. li <= la_max_set
               DO lj = lb_min, lb_max
                  ! A first derivative can shift only one side outside its basis set.
                  in_ket = lj >= lb_min_set .AND. lj <= lb_max_set
                  IF (.NOT. (in_bra .OR. in_ket)) CYCLE
                  b_offset = b_start + ncoset(lj - 1)
                  b_offset_f = b_start_f + ncoset(lj - 1)
                  ncob = nco(lj)
                  prefj = 2.0_dp**lj*(2.0_dp/pi)**0.75_dp
                  expj = 0.25_dp*REAL(2*lj + 3, dp)
                  normj = 1.0_dp/(prefj*zetj**expj)

                  ! Undo libgrpp's primitive normalization and unpack its row-major result.
                  DO lk = 0, lmax_ecp
                     IF (npot_ecp(lk) == 0) CYCLE
                     CALL libgrpp_type2_integrals(ra, li, 1, [normi], [zeti], &
                                                  rab, lj, 1, [normj], [zetj], &
                                                  rac, lk, [npot_ecp(lk)], nrpot_ecp(:, lk), &
                                                  coeffs_ecp(:, lk), alpha_ecp(:, lk), tmp)

                     DO j = 1, ncob
                        DO i = 1, ncoa
                           v = tmp((i - 1)*ncob + j)
                           IF (in_bra .AND. in_ket) THEN
                              vab(a_offset + i, b_offset + j) = vab(a_offset + i, b_offset + j) + v
                           END IF
                           IF (calc_forces) vab_f(a_offset_f + i, b_offset_f + j) = vab_f(a_offset_f + i, b_offset_f + j) + v
                        END DO
                     END DO
                  END DO !lk
               END DO !lj
            END DO !li
         END DO !jpgf
      END DO !ipgf

      IF (calc_forces) THEN
         CALL contract_basis_center_forces(la_max_set, npgfa, zeta, lb_max_set, npgfb, zetb, &
                                           vab_f, pab, force_a, force_b)
      END IF
   END SUBROUTINE libgrpp_semilocal_integrals

! **************************************************************************************************
!> \brief Contract the bra and ket basis-center derivatives of precomputed ECP integrals.
!> \param la_max highest bra shell
!> \param npgfa number of bra primitives
!> \param zeta bra Gaussian exponents
!> \param lb_max highest ket shell
!> \param npgfb number of ket primitives
!> \param zetb ket Gaussian exponents
!> \param vab primitive integrals including raised shells and zero screened blocks
!> \param pab primitive density block
!> \param force_a accumulated bra-center force
!> \param force_b accumulated ket-center force
! **************************************************************************************************
   SUBROUTINE contract_basis_center_forces(la_max, npgfa, zeta, lb_max, npgfb, zetb, &
                                           vab, pab, force_a, force_b)
      INTEGER, INTENT(IN)                                :: la_max, npgfa
      REAL(KIND=dp), INTENT(IN)                          :: zeta(:)
      INTEGER, INTENT(IN)                                :: lb_max, npgfb
      REAL(KIND=dp), INTENT(IN)                          :: zetb(:), vab(:, :), pab(:, :)
      REAL(KIND=dp), INTENT(INOUT)                       :: force_a(3), force_b(3)

      INTEGER                                            :: i, j, na, nb
      REAL(KIND=dp), ALLOCATABLE                         :: deriv_ab(:, :, :)

      na = npgfa*ncoset(la_max)
      nb = npgfb*ncoset(lb_max)
      ALLOCATE (deriv_ab(na, nb, 3))
      CALL apply_cartesian_operator(la_max, 0, npgfa, lb_max, 0, npgfb, vab, deriv_ab, &
                                    right=.FALSE., derivative=.TRUE., exponents=zeta)
      DO j = 1, nb
         DO i = 1, na
            force_a = force_a + deriv_ab(i, j, :)*pab(i, j)
         END DO
      END DO
      CALL apply_cartesian_operator(la_max, 0, npgfa, lb_max, 0, npgfb, vab, deriv_ab, &
                                    right=.TRUE., derivative=.TRUE., exponents=zetb)
      DO j = 1, nb
         DO i = 1, na
            force_b = force_b + deriv_ab(i, j, :)*pab(i, j)
         END DO
      END DO
   END SUBROUTINE contract_basis_center_forces

END MODULE libgrpp_integrals
