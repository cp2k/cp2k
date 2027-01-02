!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Integrals of primitive Gaussians χ_a, χ_b with the potential of many screened nuclei C,
!>
!>          V(r) = -Σ_C Z_C erfc(sqrt(α) |r - R_C|)/|r - R_C|,
!>
!>        and with their smooth charges ρ(r) = Σ_C Z_C (α/π)^(3/2) exp(-α |r - R_C|^2), and the
!>        derivatives of these integrals with respect to the atoms A, B and C.
!>
!>        The product of two Gaussians is a sum of Hermite Gaussians at P = (ζ_a A + ζ_b B)/p,
!>        p = ζ_a + ζ_b (McMurchie and Davidson, J. Comput. Phys. 26, 218 (1978)),
!>
!>          χ_a(r) χ_b(r) = Σ_tuv E^ab_tuv ∂_P^tuv exp(-p |r - P|^2),
!>
!>        so that <χ_a|V|χ_b> = Σ_tuv E^ab_tuv Σ_C V_tuv(P - R_C). Only V_tuv depends on C: the sum
!>        over the nuclei is done before the Cartesian functions a, b appear.
! **************************************************************************************************
MODULE ai_screened_nuclei
   USE ai_cartesian_operators,          ONLY: apply_cartesian_operator_pair,&
                                              cartesian_ladder,&
                                              cartesian_ladder_map
   USE eri_mme_gaussian,                ONLY: create_gaussian_overlap_dist_to_hermite
   USE gamma,                           ONLY: fgamma_1
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: pi
   USE orbital_pointers,                ONLY: coset,&
                                              indco,&
                                              ncoset
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'ai_screened_nuclei'

   PUBLIC :: screened_nuclei_integrals, screened_nuclei_gradient

CONTAINS

! **************************************************************************************************
!> \brief For one pair of sets of primitive Gaussians, Cartesian functions from l = 0,
!>
!>          V_ab = <χ_a|V|χ_b>,   W_ab = <∇χ_a|V|∇χ_b>,   D_ab = <χ_a|ρ|χ_b>,
!>          W^γ_ab = Σ_δε ε_γδε <∂_δ χ_a|V|∂_ε χ_b>.
!>
!>        Call init_orbital_pointers and init_md_ftable with la_max + lb_max + 2 before, outside
!>        of OpenMP regions, as they rebuild tables that all threads read.
!> \param la_max ...
!> \param npgfa ...
!> \param zeta ...
!> \param rpgfa ...
!> \param lb_max ...
!> \param npgfb ...
!> \param zetb ...
!> \param rpgfb ...
!> \param rab B - A
!> \param alpha α, exponent of the smooth charges
!> \param nnuclei number of nuclei C
!> \param charge Z_C
!> \param radius radius of V of the nucleus C
!> \param rac R_C - A
!> \param v_ab V_ab; only the block of this pair of sets is overwritten, also in w_ab, d_ab
!>        and w_so_ab
!> \param w_ab W_ab
!> \param d_ab D_ab
!> \param w_so_ab W^γ_ab, γ = x, y, z, for spin-orbit coupling
! **************************************************************************************************
   SUBROUTINE screened_nuclei_integrals(la_max, npgfa, zeta, rpgfa, lb_max, npgfb, zetb, rpgfb, &
                                        rab, alpha, nnuclei, charge, radius, rac, v_ab, w_ab, &
                                        d_ab, w_so_ab)
      INTEGER, INTENT(IN)                                :: la_max, npgfa
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zeta, rpgfa
      INTEGER, INTENT(IN)                                :: lb_max, npgfb
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zetb, rpgfb
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rab
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      INTEGER, INTENT(IN)                                :: nnuclei
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: charge, radius
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: rac
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: v_ab, w_ab, d_ab
      REAL(KIND=dp), DIMENSION(:, :, :), INTENT(INOUT), &
         OPTIONAL                                        :: w_so_ab

      INTEGER, DIMENSION(2, 3), PARAMETER :: gradient_pairs = RESHAPE([1, 1, 2, 2, 3, 3], [2, 3])
      INTEGER, DIMENSION(2, 6), PARAMETER :: &
         curl_pairs = RESHAPE([2, 3, 3, 2, 3, 1, 1, 3, 1, 2, 2, 1], [2, 6])

      INTEGER                                            :: axis, ipgf, jpgf, n_active, na, na1, nb, &
                                                            nb1, offset_a, offset_b
      INTEGER, DIMENSION(nnuclei)                        :: active
      INTEGER, DIMENSION(4, ncoset(lb_max), 3)           :: map_b
      INTEGER, DIMENSION(4, ncoset(la_max), 3)           :: map_a
      REAL(KIND=dp)                                      :: distance_ab
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: d_hermite, v_cartesian, v_hermite, work
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :, :)     :: derivatives
      REAL(KIND=dp), DIMENSION(-1:la_max+lb_max+3, -1:&
         la_max+1, -1:lb_max+1, 3)                       :: e
      REAL(KIND=dp), DIMENSION(nnuclei)                  :: distance_ac, distance_bc

      na = ncoset(la_max)
      nb = ncoset(lb_max)
      na1 = ncoset(la_max + 1)
      nb1 = ncoset(lb_max + 1)
      ALLOCATE (v_hermite(nnuclei, ncoset(la_max + lb_max + 2)), &
                d_hermite(nnuclei, ncoset(la_max + lb_max)), v_cartesian(na1, nb1), &
                work(na, nb1), derivatives(na, nb, 6))
      DO axis = 1, 3
         CALL cartesian_ladder_map(la_max, 0, axis, map_a(:, :, axis), source_lmin=0)
         CALL cartesian_ladder_map(lb_max, 0, axis, map_b(:, :, axis), source_lmin=0)
      END DO

      v_ab(1:npgfa*na, 1:npgfb*nb) = 0.0_dp
      w_ab(1:npgfa*na, 1:npgfb*nb) = 0.0_dp
      d_ab(1:npgfa*na, 1:npgfb*nb) = 0.0_dp
      IF (PRESENT(w_so_ab)) w_so_ab(1:npgfa*na, 1:npgfb*nb, :) = 0.0_dp
      distance_ab = NORM2(rab)
      distance_ac(:) = NORM2(rac, DIM=1)
      distance_bc(:) = NORM2(rac - SPREAD(rab, 2, nnuclei), DIM=1)
      DO jpgf = 1, npgfb
         offset_b = (jpgf - 1)*nb
         DO ipgf = 1, npgfa
            offset_a = (ipgf - 1)*na
            CALL nuclei_of_gaussian_pair(rpgfa(ipgf), rpgfb(jpgf), distance_ab, radius, &
                                         distance_ac, distance_bc, active, n_active)
            IF (n_active == 0) CYCLE
            CALL hermite_coefficients(la_max + 1, lb_max + 1, zeta(ipgf), zetb(jpgf), rab, e)
            CALL nuclei_in_hermite_gaussians(zeta(ipgf), zetb(jpgf), rab, alpha, charge, rac, &
                                             active(1:n_active), la_max + lb_max + 2, &
                                             la_max + lb_max, v_hermite, d_hermite)
            ! V_ab, up to l + 1 for W_ab
            CALL hermite_to_cartesian(la_max + 1, lb_max + 1, e, &
                                      SUM(v_hermite(1:n_active, :), DIM=1), v_cartesian)
            v_ab(offset_a + 1:offset_a + na, offset_b + 1:offset_b + nb) = v_cartesian(1:na, 1:nb)
            ! W_ab = Σ_δ <∂_δ χ_a|V|∂_δ χ_b>
            CALL apply_cartesian_operator_pair(v_cartesian, derivatives(:, :, 1:3), map_a, map_b, &
                                               gradient_pairs, [.TRUE., .TRUE.], &
                                               [zeta(ipgf), zetb(jpgf)], [.FALSE., .TRUE.], work)
            w_ab(offset_a + 1:offset_a + na, offset_b + 1:offset_b + nb) = &
               SUM(derivatives(:, :, 1:3), DIM=3)
            ! W^γ_ab from the pairs (δ, ε) - (ε, δ) of curl_pairs
            IF (PRESENT(w_so_ab)) THEN
               CALL apply_cartesian_operator_pair(v_cartesian, derivatives, map_a, map_b, &
                                                  curl_pairs, [.TRUE., .TRUE.], &
                                                  [zeta(ipgf), zetb(jpgf)], [.FALSE., .TRUE.], work)
               DO axis = 1, 3
                  w_so_ab(offset_a + 1:offset_a + na, offset_b + 1:offset_b + nb, axis) = &
                     derivatives(:, :, 2*axis - 1) - derivatives(:, :, 2*axis)
               END DO
            END IF
            ! D_ab
            CALL hermite_to_cartesian(la_max, lb_max, e, SUM(d_hermite(1:n_active, :), DIM=1), &
                                      v_cartesian)
            d_ab(offset_a + 1:offset_a + na, offset_b + 1:offset_b + nb) = v_cartesian(1:na, 1:nb)
         END DO
      END DO

   END SUBROUTINE screened_nuclei_integrals

! **************************************************************************************************
!> \brief Derivatives of e = Σ_ab (w^V_ab V_ab + w^W_ab W_ab + w^D_ab D_ab) of one pair of sets with
!>        respect to A, B and all C. V_ab and W_ab together are integrals of V,
!>
!>          e_V = Σ_ab w_ab <χ_a|V|χ_b>   with l up to l_a + 1, l_b + 1,
!>
!>        and with the Hermite Gaussians,
!>
!>          de_V/dR_C = -Σ_tuv (Σ_ab w_ab E^ab_tuv) ∂_P V_tuv(P - R_C),
!>          de_V/dA   = Σ_ab w_ab <∂χ_a/∂A|V|χ_b>;
!>
!>        D likewise; the derivative with respect to B by translation. Call init_orbital_pointers
!>        and init_md_ftable with la_max + lb_max + 3 before, outside of OpenMP regions.
!> \param la_max ...
!> \param npgfa ...
!> \param zeta ...
!> \param rpgfa ...
!> \param lb_max ...
!> \param npgfb ...
!> \param zetb ...
!> \param rpgfb ...
!> \param rab B - A
!> \param alpha α, exponent of the smooth charges
!> \param nnuclei number of nuclei C
!> \param charge Z_C
!> \param radius radius of V of the nucleus C
!> \param rac R_C - A
!> \param weight_v w^V_ab, Cartesian functions from l = 0
!> \param weight_w w^W_ab
!> \param weight_d w^D_ab
!> \param gradient_a de/dA
!> \param gradient_b de/dB
!> \param gradient_c de/dR_C
! **************************************************************************************************
   SUBROUTINE screened_nuclei_gradient(la_max, npgfa, zeta, rpgfa, lb_max, npgfb, zetb, rpgfb, &
                                       rab, alpha, nnuclei, charge, radius, rac, weight_v, &
                                       weight_w, weight_d, gradient_a, gradient_b, gradient_c)
      INTEGER, INTENT(IN)                                :: la_max, npgfa
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zeta, rpgfa
      INTEGER, INTENT(IN)                                :: lb_max, npgfb
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: zetb, rpgfb
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rab
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      INTEGER, INTENT(IN)                                :: nnuclei
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: charge, radius
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: rac, weight_v, weight_w, weight_d
      REAL(KIND=dp), DIMENSION(3), INTENT(OUT)           :: gradient_a, gradient_b
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: gradient_c

      INTEGER                                            :: axis, ipgf, jpgf, n_active, na, na1, nb, &
                                                            nb1, offset_a, offset_b, order_d, &
                                                            order_v
      INTEGER, DIMENSION(nnuclei)                        :: active
      INTEGER, DIMENSION(4, ncoset(lb_max), 3)           :: map_b
      INTEGER, DIMENSION(4, ncoset(la_max+lb_max+2), 3)  :: map_hermite
      INTEGER, DIMENSION(4, ncoset(la_max+1), 3)         :: map_a
      REAL(KIND=dp)                                      :: distance_ab
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: d_hermite, derivatives_c, v_hermite, &
                                                            weight
      REAL(KIND=dp), DIMENSION(-1:la_max+lb_max+4, -1:&
         la_max+2, -1:lb_max+1, 3)                       :: e
      REAL(KIND=dp), DIMENSION(nnuclei)                  :: distance_ac, distance_bc

      na = ncoset(la_max)
      nb = ncoset(lb_max)
      na1 = ncoset(la_max + 1)
      nb1 = ncoset(lb_max + 1)
      ! highest order of the Hermite Gaussians of the products χ_a χ_b
      order_v = la_max + lb_max + 2
      order_d = la_max + lb_max
      ALLOCATE (v_hermite(nnuclei, ncoset(order_v + 1)), &
                d_hermite(nnuclei, ncoset(order_d + 1)), &
                weight(na1, nb1), derivatives_c(nnuclei, 3))
      DO axis = 1, 3
         CALL cartesian_ladder_map(la_max + 1, 0, axis, map_a(:, :, axis), source_lmin=0)
         CALL cartesian_ladder_map(lb_max, 0, axis, map_b(:, :, axis), source_lmin=0)
         CALL cartesian_ladder_map(order_v, 0, axis, map_hermite(:, :, axis), source_lmin=0)
      END DO

      gradient_a(:) = 0.0_dp
      gradient_c(:, :) = 0.0_dp
      distance_ab = NORM2(rab)
      distance_ac(:) = NORM2(rac, DIM=1)
      distance_bc(:) = NORM2(rac - SPREAD(rab, 2, nnuclei), DIM=1)
      DO jpgf = 1, npgfb
         offset_b = (jpgf - 1)*nb
         DO ipgf = 1, npgfa
            offset_a = (ipgf - 1)*na
            CALL nuclei_of_gaussian_pair(rpgfa(ipgf), rpgfb(jpgf), distance_ab, radius, &
                                         distance_ac, distance_bc, active, n_active)
            IF (n_active == 0) CYCLE
            CALL hermite_coefficients(la_max + 2, lb_max + 1, zeta(ipgf), zetb(jpgf), rab, e)
            CALL nuclei_in_hermite_gaussians(zeta(ipgf), zetb(jpgf), rab, alpha, charge, rac, &
                                             active(1:n_active), order_v + 1, order_d + 1, &
                                             v_hermite, d_hermite)

            ! V and W: w_ab for l up to l_a + 1, l_b + 1
            CALL weights_of_potential(weight_w(offset_a + 1:offset_a + na, &
                                               offset_b + 1:offset_b + nb), &
                                      zeta(ipgf), zetb(jpgf), map_a, map_b, weight)
            weight(1:na, 1:nb) = weight(1:na, 1:nb) + &
                                 weight_v(offset_a + 1:offset_a + na, offset_b + 1:offset_b + nb)
            derivatives_c(1:n_active, :) = 0.0_dp
            CALL add_gradient_of_hermite_integrals(la_max + 1, lb_max + 1, e, weight, zeta(ipgf), &
                                                   map_a, map_hermite, v_hermite(1:n_active, :), &
                                                   gradient_a, derivatives_c(1:n_active, :))
            ! D
            CALL add_gradient_of_hermite_integrals(la_max, lb_max, e, &
                                                   weight_d(offset_a + 1:offset_a + na, &
                                                            offset_b + 1:offset_b + nb), &
                                                   zeta(ipgf), map_a, map_hermite, &
                                                   d_hermite(1:n_active, :), gradient_a, &
                                                   derivatives_c(1:n_active, :))
            gradient_c(:, active(1:n_active)) = gradient_c(:, active(1:n_active)) + &
                                                TRANSPOSE(derivatives_c(1:n_active, :))
         END DO
      END DO
      gradient_b(:) = -gradient_a(:) - SUM(gradient_c, DIM=2)

   END SUBROUTINE screened_nuclei_gradient

! **************************************************************************************************
!> \brief Adds the derivatives of Σ_C Σ_ab w_ab <χ_a|V_C|χ_b> for one pair of primitive Gaussians
!>        with respect to A and to every C, from the integrals V_tuv(P - R_C) of the Hermite
!>        Gaussians.
!> \param la l_a up to la
!> \param lb l_b up to lb
!> \param e coefficients of hermite_coefficients, at least up to la + 1 and lb
!> \param weight w_ab
!> \param zeta exponent of χ_a
!> \param map_a indices of a + 1_δ, a - 1_δ and a_δ (cartesian_ladder_map)
!> \param map_hermite the same for the Hermite Gaussians
!> \param hermite V_tuv(P - R_C) (nucleus, Hermite Gaussian) up to the order la + lb + 1
!> \param gradient_a derivative with respect to A
!> \param derivatives_c derivatives with respect to C (nucleus, direction)
! **************************************************************************************************
   PURE SUBROUTINE add_gradient_of_hermite_integrals(la, lb, e, weight, zeta, map_a, map_hermite, &
                                                     hermite, gradient_a, derivatives_c)
      INTEGER, INTENT(IN)                                :: la, lb
      REAL(KIND=dp), DIMENSION(-1:, -1:, -1:, :), &
         INTENT(IN)                                      :: e
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: weight
      REAL(KIND=dp), INTENT(IN)                          :: zeta
      INTEGER, DIMENSION(:, :, :), INTENT(IN)            :: map_a, map_hermite
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: hermite
      REAL(KIND=dp), DIMENSION(3), INTENT(INOUT)         :: gradient_a
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: derivatives_c

      INTEGER                                            :: axis, ico
      REAL(KIND=dp), DIMENSION(ncoset(la), ncoset(lb))   :: derivative
      REAL(KIND=dp), DIMENSION(ncoset(la+1), ncoset(lb)) :: cartesian
      REAL(KIND=dp), DIMENSION(ncoset(la+lb))            :: weight_hermite

      ! ∂/∂R_C = -∂/∂P
      CALL cartesian_to_hermite(la, lb, e, weight, weight_hermite)
      DO axis = 1, 3
         DO ico = 1, ncoset(la + lb)
            derivatives_c(:, axis) = derivatives_c(:, axis) - &
                                     weight_hermite(ico)*hermite(:, map_hermite(2, ico, axis))
         END DO
      END DO
      CALL hermite_to_cartesian(la + 1, lb, e, SUM(hermite, DIM=1), cartesian)
      ! ∂χ_a/∂A_δ = 2ζ χ_(a + 1_δ) - a_δ χ_(a - 1_δ)
      DO axis = 1, 3
         CALL cartesian_ladder(cartesian, derivative, map_a(:, 1:ncoset(la), axis), .TRUE., zeta, &
                               0.0_dp, .FALSE.)
         gradient_a(axis) = gradient_a(axis) + SUM(weight*derivative)
      END DO

   END SUBROUTINE add_gradient_of_hermite_integrals

! **************************************************************************************************
!> \brief Nuclei whose potential overlaps with both Gaussians; none if these do not overlap.
!> \param radius_a ...
!> \param radius_b ...
!> \param distance_ab |B - A|
!> \param radius radius of V of the nucleus C
!> \param distance_ac |R_C - A|
!> \param distance_bc |R_C - B|
!> \param active indices of the nuclei, the first n_active elements
!> \param n_active number of the nuclei
! **************************************************************************************************
   PURE SUBROUTINE nuclei_of_gaussian_pair(radius_a, radius_b, distance_ab, radius, distance_ac, &
                                           distance_bc, active, n_active)
      REAL(KIND=dp), INTENT(IN)                          :: radius_a, radius_b, distance_ab
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: radius, distance_ac, distance_bc
      INTEGER, DIMENSION(:), INTENT(INOUT)               :: active
      INTEGER, INTENT(OUT)                               :: n_active

      INTEGER                                            :: inucleus

      n_active = 0
      IF (radius_a + radius_b < distance_ab) RETURN
      DO inucleus = 1, SIZE(radius)
         IF (radius_a + radius(inucleus) < distance_ac(inucleus)) CYCLE
         IF (radius_b + radius(inucleus) < distance_bc(inucleus)) CYCLE
         n_active = n_active + 1
         active(n_active) = inucleus
      END DO

   END SUBROUTINE nuclei_of_gaussian_pair

! **************************************************************************************************
!> \brief Coefficients E^ij_t for the three directions,
!>
!>          x_A^i x_B^j exp(-ζ_a x_A^2 - ζ_b x_B^2) = Σ_t E^ij_t ∂_P^t exp(-p x_P^2).
!> \param la largest i
!> \param lb largest j
!> \param zeta ...
!> \param zetb ...
!> \param rab B - A
!> \param e E^ij_t (t, i, j, direction), zero for t > i + j
! **************************************************************************************************
   PURE SUBROUTINE hermite_coefficients(la, lb, zeta, zetb, rab, e)
      INTEGER, INTENT(IN)                                :: la, lb
      REAL(KIND=dp), INTENT(IN)                          :: zeta, zetb
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rab
      REAL(KIND=dp), &
         DIMENSION(-1:la+lb+1, -1:la, -1:lb, 3), &
         INTENT(OUT)                                     :: e

      INTEGER                                            :: axis

      DO axis = 1, 3
         CALL create_gaussian_overlap_dist_to_hermite(la, lb, zeta, zetb, 0.0_dp, rab(axis), 1, &
                                                      e(:, :, :, axis))
      END DO

   END SUBROUTINE hermite_coefficients

! **************************************************************************************************
!> \brief Integrals of the Hermite Gaussians at P with the potential and the smooth charge of every
!>        nucleus. Both are derivatives of functions f of R = P - R_C with known
!>        f^(n) = (1/R d/dR)^n f,
!>
!>          V:  f = -Z 2π/p [F_0(p R^2) - sqrt(α/(p + α)) F_0(θ R^2)],   θ = p α/(p + α),
!>          ρ:  f = Z (α/(p + α))^(3/2) exp(-θ R^2)
!>
!>        (F_n: Boys function), by the recursion
!>
!>          ∂_x^(t+1) f^(n) = R_x ∂_x^t f^(n+1) + t ∂_x^(t-1) f^(n+1).
!> \param zeta ...
!> \param zetb ...
!> \param rab B - A
!> \param alpha α
!> \param charge Z_C
!> \param rac R_C - A
!> \param active nuclei that are needed
!> \param order_v highest order of the Hermite Gaussians for V
!> \param order_d highest order of the Hermite Gaussians for ρ
!> \param v_hermite integrals with V (nucleus, Hermite Gaussian)
!> \param d_hermite integrals with ρ (nucleus, Hermite Gaussian)
! **************************************************************************************************
   SUBROUTINE nuclei_in_hermite_gaussians(zeta, zetb, rab, alpha, charge, rac, active, order_v, &
                                          order_d, v_hermite, d_hermite)
      REAL(KIND=dp), INTENT(IN)                          :: zeta, zetb
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: rab
      REAL(KIND=dp), INTENT(IN)                          :: alpha
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: charge
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: rac
      INTEGER, DIMENSION(:), INTENT(IN)                  :: active
      INTEGER, INTENT(IN)                                :: order_v, order_d
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: v_hermite, d_hermite

      INTEGER                                            :: axis, n
      REAL(KIND=dp)                                      :: p, prefactor, theta
      REAL(KIND=dp), DIMENSION(SIZE(active))             :: r2, z
      REAL(KIND=dp), DIMENSION(SIZE(active), 0:order_v)  :: boys_point, boys_smooth, f
      REAL(KIND=dp), DIMENSION(SIZE(active), 3)          :: r

      p = zeta + zetb
      theta = p*alpha/(p + alpha)
      DO axis = 1, 3
         r(:, axis) = zetb/p*rab(axis) - rac(axis, active)
      END DO
      r2(:) = r(:, 1)**2 + r(:, 2)**2 + r(:, 3)**2
      z(:) = charge(active)

      CALL fgamma_1(order_v, p*r2, boys_point)
      CALL fgamma_1(order_v, theta*r2, boys_smooth)
      prefactor = 2.0_dp*pi/p
      DO n = 0, order_v
         f(:, n) = -prefactor*z(:)* &
                   ((-2.0_dp*p)**n*boys_point(:, n) - &
                    SQRT(alpha/(p + alpha))*(-2.0_dp*theta)**n*boys_smooth(:, n))
      END DO
      CALL cartesian_derivatives_of_radial_functions(r, order_v, f, v_hermite)

      f(:, 0) = (alpha/(p + alpha))**1.5_dp*z(:)*EXP(-theta*r2(:))
      DO n = 1, order_d
         f(:, n) = -2.0_dp*theta*f(:, n - 1)
      END DO
      CALL cartesian_derivatives_of_radial_functions(r, order_d, f, d_hermite)

   END SUBROUTINE nuclei_in_hermite_gaussians

! **************************************************************************************************
!> \brief ∂_x^t ∂_y^u ∂_z^v f(|r|) for t + u + v <= order at many points from
!>        f^(n) = (1/r d/dr)^n f.
!>        The step from n + 1 to n needs only lower derivatives, so that one array is enough.
!> \param r points r (point, direction)
!> \param order ...
!> \param f f^(n) (point, n)
!> \param derivatives (point, coset(t, u, v))
! **************************************************************************************************
   PURE SUBROUTINE cartesian_derivatives_of_radial_functions(r, order, f, derivatives)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: r
      INTEGER, INTENT(IN)                                :: order
      REAL(KIND=dp), DIMENSION(:, 0:), INTENT(IN)        :: f
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: derivatives

      INTEGER                                            :: axis, ico, n, npoints
      INTEGER, DIMENSION(3)                              :: tuv
      INTEGER, DIMENSION(ncoset(order))                  :: direction, lower1, lower2, t

      npoints = SIZE(r, 1)
      DO ico = 2, ncoset(order)
         tuv(:) = indco(:, ico)
         axis = MAXLOC(tuv, DIM=1)
         direction(ico) = axis
         t(ico) = tuv(axis) - 1
         tuv(axis) = tuv(axis) - 1
         lower1(ico) = coset(tuv(1), tuv(2), tuv(3))
         tuv(axis) = MAX(tuv(axis) - 1, 0)
         lower2(ico) = coset(tuv(1), tuv(2), tuv(3))
      END DO
      derivatives(1:npoints, 1) = f(:, order)
      DO n = order - 1, 0, -1
         DO ico = ncoset(order - n), 2, -1
            derivatives(1:npoints, ico) = r(:, direction(ico))* &
                                          derivatives(1:npoints, lower1(ico))
            IF (t(ico) > 0) derivatives(1:npoints, ico) = derivatives(1:npoints, ico) + &
                                                          REAL(t(ico), dp)* &
                                                          derivatives(1:npoints, lower2(ico))
         END DO
         derivatives(1:npoints, 1) = f(:, n)
      END DO

   END SUBROUTINE cartesian_derivatives_of_radial_functions

! **************************************************************************************************
!> \brief I_ab = Σ_tuv E^(a_x,b_x)_t E^(a_y,b_y)_u E^(a_z,b_z)_v I_tuv, one direction after the
!>        other.
!> \param la ...
!> \param lb ...
!> \param e coefficients of hermite_coefficients
!> \param hermite I_tuv
!> \param cartesian I_ab for l_a <= la, l_b <= lb
! **************************************************************************************************
   PURE SUBROUTINE hermite_to_cartesian(la, lb, e, hermite, cartesian)
      INTEGER, INTENT(IN)                                :: la, lb
      REAL(KIND=dp), DIMENSION(-1:, -1:, -1:, :), &
         INTENT(IN)                                      :: e
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: hermite
      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: cartesian

      INTEGER                                            :: ax, ay, az, bx, by, bz, ib, lxy, t, u, v
      REAL(KIND=dp), DIMENSION(0:la+lb)                  :: sum_uv
      REAL(KIND=dp), DIMENSION(0:la+lb, 0:la+lb)         :: sum_v

      DO bz = 0, lb
         DO az = 0, la
            lxy = la + lb - az - bz
            DO u = 0, lxy
               DO t = 0, lxy - u
                  sum_v(t, u) = 0.0_dp
                  DO v = 0, az + bz
                     sum_v(t, u) = sum_v(t, u) + e(v, az, bz, 3)*hermite(coset(t, u, v))
                  END DO
               END DO
            END DO
            DO by = 0, lb - bz
               DO ay = 0, la - az
                  sum_uv(0:lxy - ay - by) = 0.0_dp
                  DO u = 0, ay + by
                     sum_uv(0:lxy - ay - by) = sum_uv(0:lxy - ay - by) + &
                                               e(u, ay, by, 2)*sum_v(0:lxy - ay - by, u)
                  END DO
                  DO bx = 0, lb - bz - by
                     ib = coset(bx, by, bz)
                     DO ax = 0, la - az - ay
                        cartesian(coset(ax, ay, az), ib) = SUM(e(0:ax + bx, ax, bx, 1)* &
                                                               sum_uv(0:ax + bx))
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO

   END SUBROUTINE hermite_to_cartesian

! **************************************************************************************************
!> \brief w_tuv = Σ_ab w_ab E^(a_x,b_x)_t E^(a_y,b_y)_u E^(a_z,b_z)_v, the transpose of
!>        hermite_to_cartesian.
!> \param la ...
!> \param lb ...
!> \param e coefficients of hermite_coefficients
!> \param cartesian w_ab for l_a <= la, l_b <= lb
!> \param hermite w_tuv
! **************************************************************************************************
   PURE SUBROUTINE cartesian_to_hermite(la, lb, e, cartesian, hermite)
      INTEGER, INTENT(IN)                                :: la, lb
      REAL(KIND=dp), DIMENSION(-1:, -1:, -1:, :), &
         INTENT(IN)                                      :: e
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: cartesian
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: hermite

      INTEGER                                            :: ax, ay, az, bx, by, bz, ib, lxy, t, u, v
      REAL(KIND=dp), DIMENSION(0:la+lb)                  :: sum_x
      REAL(KIND=dp), DIMENSION(0:la+lb, 0:la+lb)         :: sum_xy

      hermite(:) = 0.0_dp
      DO bz = 0, lb
         DO az = 0, la
            lxy = la + lb - az - bz
            sum_xy(:, :) = 0.0_dp
            DO by = 0, lb - bz
               DO ay = 0, la - az
                  sum_x(:) = 0.0_dp
                  DO bx = 0, lb - bz - by
                     ib = coset(bx, by, bz)
                     DO ax = 0, la - az - ay
                        sum_x(0:ax + bx) = sum_x(0:ax + bx) + cartesian(coset(ax, ay, az), ib)* &
                                           e(0:ax + bx, ax, bx, 1)
                     END DO
                  END DO
                  DO u = 0, ay + by
                     sum_xy(0:lxy - ay - by, u) = sum_xy(0:lxy - ay - by, u) + &
                                                  e(u, ay, by, 2)*sum_x(0:lxy - ay - by)
                  END DO
               END DO
            END DO
            DO v = 0, az + bz
               DO u = 0, lxy
                  DO t = 0, lxy - u
                     hermite(coset(t, u, v)) = hermite(coset(t, u, v)) + &
                                               e(v, az, bz, 3)*sum_xy(t, u)
                  END DO
               END DO
            END DO
         END DO
      END DO

   END SUBROUTINE cartesian_to_hermite

! **************************************************************************************************
!> \brief Weights w_ab of <χ_a|V|χ_b> (l up to l_a + 1, l_b + 1) with
!>
!>          Σ_ab w_ab <χ_a|V|χ_b> = Σ_ab w^W_ab Σ_δ <∂_δ χ_a|V|∂_δ χ_b>,
!>
!>        from -∂_δ χ_a = 2ζ χ_(a + 1_δ) - a_δ χ_(a - 1_δ).
!> \param weight_w w^W_ab of one pair of primitive Gaussians
!> \param zeta ...
!> \param zetb ...
!> \param map_a indices of a + 1_δ, a - 1_δ and a_δ (cartesian_ladder_map)
!> \param map_b ...
!> \param weight w_ab
! **************************************************************************************************
   PURE SUBROUTINE weights_of_potential(weight_w, zeta, zetb, map_a, map_b, weight)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: weight_w
      REAL(KIND=dp), INTENT(IN)                          :: zeta, zetb
      INTEGER, DIMENSION(:, :, :), INTENT(IN)            :: map_a, map_b
      REAL(KIND=dp), DIMENSION(:, :), INTENT(OUT)        :: weight

      INTEGER                                            :: axis, ia, ib
      REAL(KIND=dp), DIMENSION(SIZE(weight, 1))          :: weight_column

      weight(:, :) = 0.0_dp
      DO axis = 1, 3
         DO ib = 1, SIZE(weight_w, 2)
            weight_column(:) = 0.0_dp
            DO ia = 1, SIZE(weight_w, 1)
               ASSOCIATE (raised => map_a(2, ia, axis), lowered => map_a(3, ia, axis), &
                          degree => REAL(map_a(4, ia, axis), dp))
                  weight_column(raised) = weight_column(raised) + 2.0_dp*zeta*weight_w(ia, ib)
                  weight_column(lowered) = weight_column(lowered) - degree*weight_w(ia, ib)
               END ASSOCIATE
            END DO
            ASSOCIATE (raised => map_b(2, ib, axis), lowered => map_b(3, ib, axis), &
                       degree => REAL(map_b(4, ib, axis), dp))
               weight(:, raised) = weight(:, raised) + 2.0_dp*zetb*weight_column(:)
               weight(:, lowered) = weight(:, lowered) - degree*weight_column(:)
            END ASSOCIATE
         END DO
      END DO

   END SUBROUTINE weights_of_potential

END MODULE ai_screened_nuclei
