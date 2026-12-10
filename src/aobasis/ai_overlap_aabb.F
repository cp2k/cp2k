!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Contract AABB overlap integrals in a same-center product basis.
!> \par Literature
!>      S. Obara and A. Saika, J. Chem. Phys. 84, 3963 (1986)
!> \author Dorothea Golze
! **************************************************************************************************
MODULE ai_overlap_aabb

   USE ai_os_rr,                        ONLY: os_rr_ovlp_1d
   USE ai_overlap_debug,                ONLY: init_os_overlap2,&
                                              os_overlap2
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE mathconstants,                   ONLY: pi
   USE orbital_pointers,                ONLY: coset,&
                                              indco,&
                                              ncoset
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ai_overlap_aabb'

   INTEGER, PARAMETER :: panel_elements = 8192

   TYPE aabb_products_type
      INTEGER :: first = 0, last = 0
      REAL(KIND=dp), ALLOCATABLE :: coefficients(:, :), zet(:), radius(:)
   END TYPE aabb_products_type

   PUBLIC :: overlap_aabb

CONTAINS

! **************************************************************************************************
!> \brief Contract one quartet of shell sets. The integral panel uses products
!>        of primitive Gaussians and the result uses products of spherical functions.
!> \param oba basis at center A
!> \param obb basis at center B
!> \param sets_a two shell sets at center A
!> \param sets_b two shell sets at center B
!> \param rab displacement from center A to center B
!> \param dab distance between the centers
!> \param debug compare compact primitive integrals with the recursive reference
!> \param dmax maximum primitive integral deviation
!> \param saabb contracted spherical overlap tensor for the quartet
! **************************************************************************************************
   SUBROUTINE overlap_aabb(oba, obb, sets_a, sets_b, rab, dab, debug, dmax, saabb)
      TYPE(gto_basis_set_type), INTENT(IN)               :: oba, obb
      INTEGER, INTENT(IN)                                :: sets_a(2), sets_b(2)
      REAL(KIND=dp), INTENT(IN)                          :: rab(3), dab
      LOGICAL, INTENT(IN)                                :: debug
      REAL(KIND=dp), INTENT(INOUT)                       :: dmax
      REAL(KIND=dp), INTENT(OUT)                         :: saabb(:, :, :, :)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'overlap_aabb'
      REAL(KIND=dp), PARAMETER                           :: origin(3) = 0.0_dp

      INTEGER :: axis, block_size, ca, cb, first, handle, i, ia, ib, ind_a, ind_b, ip, j, jp, k, &
         l, la, last, lb, na, nb, nc, np_a, np_b, ns_a, ns_b, offset_a, offset_b, power_a(3), &
         power_b(3)
      LOGICAL                                            :: equal_a, equal_b
      REAL(KIND=dp)                                      :: alpha, beta, f0, inv_p, p, radius_a, &
                                                            radius_b, rap(3), rbp(3)
      REAL(KIND=dp), ALLOCATABLE                         :: contracted(:, :), half(:, :), &
                                                            panel(:, :), rr(:, :, :)
      TYPE(aabb_products_type)                           :: pa, pb

      CALL timeset(routineN, handle)
      IF (SIZE(saabb, KIND=int_8) == 0_int_8 .OR. &
          ANY(oba%npgf(sets_a) == 0) .OR. ANY(obb%npgf(sets_b) == 0)) THEN
         saabb = 0.0_dp
         CALL timestop(handle)
         RETURN
      END IF
      radius_a = MIN(MAXVAL(oba%pgf_radius(:oba%npgf(sets_a(1)), sets_a(1))), &
                     MAXVAL(oba%pgf_radius(:oba%npgf(sets_a(2)), sets_a(2))))
      radius_b = MIN(MAXVAL(obb%pgf_radius(:obb%npgf(sets_b(1)), sets_b(1))), &
                     MAXVAL(obb%pgf_radius(:obb%npgf(sets_b(2)), sets_b(2))))
      IF (radius_a + radius_b < dab .AND. .NOT. debug) THEN
         saabb = 0.0_dp
         CALL timestop(handle)
         RETURN
      END IF

      CALL fold_products(oba, sets_a, dab, radius_b, debug, pa)
      CALL fold_products(obb, sets_b, dab, radius_a, debug, pb)
      na = pa%last - pa%first + 1
      nb = pb%last - pb%first + 1
      np_a = SIZE(pa%coefficients, 1)
      np_b = SIZE(pb%coefficients, 1)
      ns_a = SIZE(pa%coefficients, 2)
      ns_b = SIZE(pb%coefficients, 2)
      equal_a = sets_a(1) == sets_a(2)
      equal_b = sets_b(1) == sets_b(2)
      la = SUM(oba%lmax(sets_a))
      lb = SUM(obb%lmax(sets_b))

      ! Target a small panel, keeping each primitive pair's columns together so its recurrence runs once.
      block_size = MIN(SIZE(pb%zet), MAX(1, panel_elements/MAX(np_a, ns_a)/nb))
      ALLOCATE (panel(np_a, block_size*nb), half(ns_a, block_size*nb), contracted(ns_a, ns_b), rr(0:la, 0:lb, 3))
      contracted = 0.0_dp
      DO first = 1, SIZE(pb%zet), block_size
         last = MIN(SIZE(pb%zet), first + block_size - 1)
         nc = (last - first + 1)*nb
         DO jp = first, last
            beta = pb%zet(jp)
            offset_b = (jp - first)*nb
            DO ip = 1, SIZE(pa%zet)
               alpha = pa%zet(ip)
               offset_a = (ip - 1)*na
               IF (pa%radius(ip) + pb%radius(jp) < dab) THEN
                  panel(offset_a + 1:offset_a + na, offset_b + 1:offset_b + nb) = 0.0_dp
               ELSE
                  p = alpha + beta
                  inv_p = 1.0_dp/p
                  f0 = SQRT((pi*inv_p)**3)*EXP(-alpha*beta*inv_p*dab*dab)
                  rap = (beta*inv_p)*rab
                  rbp = (-alpha*inv_p)*rab
                  DO axis = 1, 3
                     CALL os_rr_ovlp_1d(rap(axis), la, rbp(axis), lb, p, rr(:, :, axis))
                  END DO
                  DO cb = pb%first, pb%last
                     power_b = indco(:, cb)
                     ib = offset_b + cb - pb%first + 1
                     DO ca = pa%first, pa%last
                        power_a = indco(:, ca)
                        ia = offset_a + ca - pa%first + 1
                        panel(ia, ib) = f0*rr(power_a(1), power_b(1), 1)* &
                                        rr(power_a(2), power_b(2), 2)*rr(power_a(3), power_b(3), 3)
                     END DO
                  END DO
               END IF
               IF (debug) THEN
                  CALL init_os_overlap2(alpha, beta, origin, rab)
                  DO cb = pb%first, pb%last
                     power_b = indco(:, cb)
                     ib = offset_b + cb - pb%first + 1
                     DO ca = pa%first, pa%last
                        power_a = indco(:, ca)
                        ia = offset_a + ca - pa%first + 1
                        dmax = MAX(dmax, ABS(os_overlap2(power_a, power_b) - panel(ia, ib)))
                     END DO
                  END DO
               END IF
            END DO
         END DO
         CALL dgemm("T", "N", ns_a, nc, np_a, 1.0_dp, pa%coefficients, np_a, panel, np_a, 0.0_dp, half, ns_a)
         CALL dgemm("N", "N", ns_a, ns_b, nc, 1.0_dp, half, ns_a, pb%coefficients((first - 1)*nb + 1, 1), &
                    np_b, 1.0_dp, contracted, ns_a)
      END DO

      DO l = 1, SIZE(saabb, 4)
         DO k = 1, SIZE(saabb, 3)
            ind_b = (l - 1)*SIZE(saabb, 3) + k
            IF (equal_b) ind_b = INT(INT(MAX(k, l), int_8)*INT(MAX(k, l) - 1, int_8)/2_int_8) + MIN(k, l)
            DO j = 1, SIZE(saabb, 2)
               DO i = 1, SIZE(saabb, 1)
                  ind_a = (j - 1)*SIZE(saabb, 1) + i
                  IF (equal_a) ind_a = INT(INT(MAX(i, j), int_8)*INT(MAX(i, j) - 1, int_8)/2_int_8) + MIN(i, j)
                  saabb(i, j, k, l) = contracted(ind_a, ind_b)
               END DO
            END DO
         END DO
      END DO
      CALL timestop(handle)
   END SUBROUTINE overlap_aabb

! **************************************************************************************************
!> \brief Form product coefficients indexed by summed Cartesian degree and
!>        primitive pair. For equal sets fold the exchanged primitive pair and
!>        retain only one coefficient column per spherical pair.
!> \param basis input Gaussian basis
!> \param sets two shell sets at the same center
!> \param dab distance from the other center
!> \param other_radius largest pair radius at the other center
!> \param debug retain screened pairs for validation
!> \param products coefficients and screening data for the product basis
! **************************************************************************************************
   SUBROUTINE fold_products(basis, sets, dab, other_radius, debug, products)
      TYPE(gto_basis_set_type), INTENT(IN)               :: basis
      INTEGER, INTENT(IN)                                :: sets(2)
      REAL(KIND=dp), INTENT(IN)                          :: dab, other_radius
      LOGICAL, INTENT(IN)                                :: debug
      TYPE(aabb_products_type), INTENT(OUT)              :: products

      INTEGER                                            :: ca, cb, col, first(2), first_sgf(2), i, &
                                                            j, k, l, nc(2), np(2), nprim, &
                                                            nproducts, ns(2), offset, pair, &
                                                            power(3), row, row_a, row_b
      INTEGER(KIND=int_8)                                :: ncolumns, nrows
      INTEGER, ALLOCATABLE                               :: map(:, :)
      LOGICAL                                            :: equal
      REAL(KIND=dp)                                      :: radius

      equal = sets(1) == sets(2)
      np = basis%npgf(sets)
      ns = basis%nsgf_set(sets)
      first_sgf = basis%first_sgf(1, sets)
      first = ncoset(basis%lmin(sets) - 1) + 1
      nc = ncoset(basis%lmax(sets))
      products%first = ncoset(SUM(basis%lmin(sets)) - 1) + 1
      products%last = ncoset(SUM(basis%lmax(sets)))
      nproducts = products%last - products%first + 1

      nprim = 0
      DO j = 1, np(2)
         DO i = 1, MERGE(j, np(1), equal)
            radius = MIN(basis%pgf_radius(i, sets(1)), basis%pgf_radius(j, sets(2)))
            IF (debug .OR. radius + other_radius >= dab) nprim = nprim + 1
         END DO
      END DO

      ncolumns = INT(ns(1), int_8)*INT(ns(2), int_8)
      IF (equal) ncolumns = (ncolumns + INT(ns(1), int_8))/2_int_8
      nrows = INT(nproducts, int_8)*INT(nprim, int_8)
      CPASSERT(MAX(ncolumns, nrows) <= INT(HUGE(0), int_8))
      ALLOCATE (products%coefficients(INT(nrows), INT(ncolumns)), products%zet(nprim), products%radius(nprim))
      products%coefficients(:, :) = 0.0_dp
      ALLOCATE (map(first(1):nc(1), first(2):nc(2)))
      DO cb = first(2), nc(2)
         DO ca = first(1), nc(1)
            power = indco(:, ca) + indco(:, cb)
            map(ca, cb) = coset(power(1), power(2), power(3)) - products%first + 1
         END DO
      END DO

      pair = 0
      DO j = 1, np(2)
         DO i = 1, MERGE(j, np(1), equal)
            radius = MIN(basis%pgf_radius(i, sets(1)), basis%pgf_radius(j, sets(2)))
            IF (radius + other_radius < dab .AND. .NOT. debug) CYCLE
            pair = pair + 1
            ! Pairs with the same exponent sum can have different radii.
            products%zet(pair) = basis%zet(i, sets(1)) + basis%zet(j, sets(2))
            products%radius(pair) = radius
            offset = (pair - 1)*nproducts
            col = 0
            DO l = 1, ns(2)
               DO k = 1, MERGE(l, ns(1), equal)
                  col = col + 1
                  DO cb = first(2), nc(2)
                     row_b = (j - 1)*nc(2) + cb
                     DO ca = first(1), nc(1)
                        row_a = (i - 1)*nc(1) + ca
                        row = offset + map(ca, cb)
                        products%coefficients(row, col) = products%coefficients(row, col) + &
                                                     basis%sphi(row_a, first_sgf(1) + k - 1)*basis%sphi(row_b, first_sgf(2) + l - 1)
                        IF (equal .AND. i /= j) THEN
                           products%coefficients(row, col) = products%coefficients(row, col) + &
                                                     basis%sphi(row_b, first_sgf(1) + k - 1)*basis%sphi(row_a, first_sgf(2) + l - 1)
                        END IF
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO
   END SUBROUTINE fold_products

END MODULE ai_overlap_aabb
