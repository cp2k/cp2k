!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Support routines for integrals of the Vxc/Fxc/Gxc potentials calculated
!>      for the atomic density in the basis set of spherical primitives
! **************************************************************************************************
MODULE qs_vxc_atom_utils
   USE basis_set_types,                 ONLY: get_gto_basis_set,&
                                              gto_basis_set_type
   USE external_potential_types,        ONLY: get_potential,&
                                              gth_potential_type,&
                                              sgp_potential_type
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: fac,&
                                              fourpi,&
                                              pi
   USE orbital_pointers,                ONLY: indso,&
                                              nsoset
   USE paw_basis_types,                 ONLY: get_paw_basis_info
   USE qs_grid_atom,                    ONLY: grid_atom_type
   USE qs_harmonics_atom,               ONLY: get_none0_cg_list,&
                                              harmonics_atom_type
   USE qs_kind_types,                   ONLY: has_nlcc,&
                                              qs_kind_type
   USE qs_rho_atom_types,               ONLY: rho_atom_coeff,&
                                              rho_atom_type
   USE upf_radial_fields,               ONLY: upf_radial_fields_evaluate,&
                                              upf_radial_fields_init,&
                                              upf_radial_fields_type
   USE upf_types,                       ONLY: upf_nlcc_kinetic
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_vxc_atom_utils'

   TYPE tau_basis_cache_type
      INTEGER                                            :: maxso = 0, na = 0, nr = 0, nsatbas = 0, &
                                                            nset = 0
      INTEGER, DIMENSION(:), POINTER                     :: lmax => NULL(), lmin => NULL(), &
                                                            n2oindex => NULL(), npgf => NULL(), &
                                                            o2nindex => NULL()
      REAL(dp), DIMENSION(:, :), POINTER                 :: zet => NULL()
      REAL(dp), ALLOCATABLE, DIMENSION(:, :, :)          :: grad
   END TYPE tau_basis_cache_type

   PUBLIC :: evaluate_nlcc_primitive_fields, damping_of_grid_point_close_to_atom, &
             gapw_atom_grid_support_radius, &
             create_tau_basis_cache, release_tau_basis_cache, &
             calc_rho_angular, calc_tau_atom, calc_rho_nlcc, &
             gaVxcgb_noGC, gaVxcgb_GC, dgaVtaudgb
   PUBLIC :: tau_basis_cache_type, nc_core_tau_atom
   PUBLIC :: calc_weight_function

! **************************************************************************************************

CONTAINS

! **************************************************************************************************
!> \brief Evaluate an NLCC density and its first two Cartesian derivatives.
!> \param point evaluation point
!> \param center pseudopotential center
!> \param gth_potential optional GTH potential
!> \param sgp_potential optional separable Gaussian potential
!> \param rho core density
!> \param gradient Cartesian density gradient
!> \param hessian Cartesian density Hessian
! **************************************************************************************************
   SUBROUTINE evaluate_nlcc_primitive_fields(point, center, gth_potential, sgp_potential, &
                                             rho, gradient, hessian)
      REAL(dp), DIMENSION(3), INTENT(IN)                 :: point, center
      TYPE(gth_potential_type), INTENT(IN), POINTER      :: gth_potential
      TYPE(sgp_potential_type), INTENT(IN), POINTER      :: sgp_potential
      REAL(dp), INTENT(OUT)                              :: rho
      REAL(dp), DIMENSION(3), INTENT(OUT)                :: gradient
      REAL(dp), DIMENSION(3, 3), INTENT(OUT)             :: hessian

      INTEGER                                            :: ic, idir, iexp, jdir, n_nlcc, nexp_nlcc, &
                                                            power
      INTEGER, DIMENSION(:), POINTER                     :: nct_nlcc
      LOGICAL                                            :: has_sgp_nlcc, nlcc_present
      REAL(dp)                                           :: alpha, beta, d2poly, dpoly, exponential, &
                                                            poly, r2, rho_x, rho_xx, scaled_r2
      REAL(dp), DIMENSION(3)                             :: displacement
      REAL(dp), DIMENSION(:), POINTER                    :: a_nlcc, alpha_nlcc, c_nlcc
      REAL(dp), DIMENSION(:, :), POINTER                 :: cval_nlcc

      NULLIFY (a_nlcc, alpha_nlcc, c_nlcc, cval_nlcc, nct_nlcc)
      rho = 0.0_dp
      rho_x = 0.0_dp
      rho_xx = 0.0_dp
      displacement = point - center
      r2 = DOT_PRODUCT(displacement, displacement)

      IF (ASSOCIATED(gth_potential)) THEN
         CALL get_potential(gth_potential, nlcc_present=nlcc_present, &
                            nexp_nlcc=nexp_nlcc, alpha_nlcc=alpha_nlcc, &
                            nct_nlcc=nct_nlcc, cval_nlcc=cval_nlcc)
         IF (nlcc_present) THEN
            DO iexp = 1, nexp_nlcc
               alpha = alpha_nlcc(iexp)
               beta = 0.5_dp/(alpha*alpha)
               scaled_r2 = r2/(alpha*alpha)
               exponential = EXP(-0.5_dp*scaled_r2)
               DO ic = 1, nct_nlcc(iexp)
                  power = ic - 1
                  poly = cval_nlcc(ic, iexp)*scaled_r2**power
                  dpoly = 0.0_dp
                  IF (power > 0) THEN
                     dpoly = cval_nlcc(ic, iexp)*REAL(power, dp)* &
                             scaled_r2**(power - 1)/(alpha*alpha)
                  END IF
                  d2poly = 0.0_dp
                  IF (power > 1) THEN
                     d2poly = cval_nlcc(ic, iexp)*REAL(power*(power - 1), dp)* &
                              scaled_r2**(power - 2)/(alpha**4)
                  END IF
                  rho = rho + exponential*poly
                  rho_x = rho_x + exponential*(dpoly - beta*poly)
                  rho_xx = rho_xx + exponential*(d2poly - 2.0_dp*beta*dpoly + beta*beta*poly)
               END DO
            END DO
         END IF
      ELSE IF (ASSOCIATED(sgp_potential)) THEN
         CALL get_potential(sgp_potential, has_nlcc=has_sgp_nlcc, n_nlcc=n_nlcc, &
                            a_nlcc=a_nlcc, c_nlcc=c_nlcc)
         IF (has_sgp_nlcc) THEN
            DO iexp = 1, n_nlcc
               exponential = EXP(-a_nlcc(iexp)*r2)
               rho = rho + c_nlcc(iexp)*exponential
               rho_x = rho_x - a_nlcc(iexp)*c_nlcc(iexp)*exponential
               rho_xx = rho_xx + a_nlcc(iexp)**2*c_nlcc(iexp)*exponential
            END DO
         END IF
      END IF

      gradient = 2.0_dp*rho_x*displacement
      DO idir = 1, 3
         DO jdir = 1, 3
            hessian(idir, jdir) = 4.0_dp*rho_xx*displacement(idir)*displacement(jdir)
         END DO
         hessian(idir, idir) = hessian(idir, idir) + 2.0_dp*rho_x
      END DO
   END SUBROUTINE evaluate_nlcc_primitive_fields

! **************************************************************************************************
!> \brief Damping of the weight that a grid point of one atom has in the non-local sums of Skala
!>        when the point is close to the nucleus of another atom. At a nucleus ∇ρ = 0, so the Skala
!>        feature ln(|∇ρ|² + 10⁻⁵) has a logarithmic singularity there. A grid point of another atom
!>        at distance d from this nucleus adds a term ∝ ln d to the energy and ∝ 1/d to forces and
!>        stress.
!>        damping = t³ (10 - 15 t + 6 t²) with t = d/(c r_w) for t < 1, damping = 1 for t ≥ 1.
!>        r_w = (3 w/(4π))^(1/3) is the radius of the sphere with volume w, where w is the
!>        quadrature weight of the grid point. The damped volume vanishes with finer atom grids.
!>        The coefficients 10, 15, 6 are not free: this is the only quintic with damping ∝ t³ for
!>        t → 0 (removes ln d and 1/d) and with damping = 1 and vanishing first and second
!>        derivative at t = 1. The only free parameter is c = damping_radius_factor = 1.5, chosen
!>        from tests on zincblende BN: energy and stress are smooth in the lattice constant for
!>        c = 1.0, 1.5 and 2.0, and a larger c shifts the total energy more on coarse atom grids.
!> \param distance d, distance between the grid point and the nucleus of the other atom
!> \param quadrature_weight w, radial times angular quadrature weight of the grid point
!> \param damping factor for the weight of the grid point in the non-local sums
!> \param damping_derivative derivative of the damping with respect to d
! **************************************************************************************************
   PURE SUBROUTINE damping_of_grid_point_close_to_atom(distance, quadrature_weight, damping, &
                                                       damping_derivative)
      REAL(dp), INTENT(IN)                               :: distance, quadrature_weight
      REAL(dp), INTENT(OUT)                              :: damping, damping_derivative

      REAL(dp), PARAMETER                                :: damping_radius_factor = 1.5_dp

      REAL(dp)                                           :: damping_radius, t

      damping_radius = damping_radius_factor*(0.75_dp*quadrature_weight/pi)**(1.0_dp/3.0_dp)
      IF (distance >= damping_radius) THEN
         damping = 1.0_dp
         damping_derivative = 0.0_dp
      ELSE
         t = distance/damping_radius
         damping = t**3*(10.0_dp - 15.0_dp*t + 6.0_dp*t**2)
         damping_derivative = 30.0_dp*t**2*(1.0_dp - t)**2/damping_radius
      END IF
   END SUBROUTINE damping_of_grid_point_close_to_atom

! **************************************************************************************************
!> \brief Compact support radius of one hard-minus-soft atom-grid field.
!> \param grid_atom radial and angular source grid
!> \param rho_h hard one-center density values
!> \param rho_s soft one-center density values
!> \param drho_h hard one-center density-gradient values
!> \param drho_s soft one-center density-gradient values
!> \param tau_h hard one-center kinetic-energy-density values
!> \param tau_s soft one-center kinetic-energy-density values
!> \return outermost radius required by any primitive hard-minus-soft field
! **************************************************************************************************
   FUNCTION gapw_atom_grid_support_radius( &
      grid_atom, rho_h, rho_s, drho_h, drho_s, tau_h, tau_s) RESULT(cutoff)
      TYPE(grid_atom_type), POINTER                      :: grid_atom
      REAL(dp), DIMENSION(:, :, :), INTENT(IN)           :: rho_h, rho_s
      REAL(dp), DIMENSION(:, :, :, :), INTENT(IN)        :: drho_h, drho_s
      REAL(dp), DIMENSION(:, :, :), INTENT(IN)           :: tau_h, tau_s
      REAL(dp)                                           :: cutoff

      INTEGER                                            :: ir, support_ir
      LOGICAL                                            :: descending
      REAL(dp)                                           :: amplitude

      cutoff = 0.0_dp
      descending = grid_atom%rad(1) > grid_atom%rad(grid_atom%nr)
      IF (descending) THEN
         DO ir = 1, grid_atom%nr
            amplitude = MAX( &
                        MAXVAL(ABS(rho_h(:, ir, :) - rho_s(:, ir, :))), &
                        MAXVAL(ABS(drho_h(1:3, :, ir, :) - drho_s(1:3, :, ir, :))), &
                        MAXVAL(ABS(tau_h(:, ir, :) - tau_s(:, ir, :))))
            IF (amplitude > 1.0E-12_dp) THEN
               support_ir = MAX(1, ir - 2)
               cutoff = grid_atom%rad(support_ir)
               RETURN
            END IF
         END DO
      ELSE
         DO ir = grid_atom%nr, 1, -1
            amplitude = MAX( &
                        MAXVAL(ABS(rho_h(:, ir, :) - rho_s(:, ir, :))), &
                        MAXVAL(ABS(drho_h(1:3, :, ir, :) - drho_s(1:3, :, ir, :))), &
                        MAXVAL(ABS(tau_h(:, ir, :) - tau_s(:, ir, :))))
            IF (amplitude > 1.0E-12_dp) THEN
               support_ir = MIN(grid_atom%nr, ir + 2)
               cutoff = grid_atom%rad(support_ir)
               RETURN
            END IF
         END DO
      END IF

   END FUNCTION gapw_atom_grid_support_radius

! **************************************************************************************************
!> \brief ...
!> \param grid_atom ...
!> \param harmonics ...
!> \param nspins ...
!> \param grad_func ...
!> \param ir ...
!> \param r_h ...
!> \param r_s ...
!> \param rho_h ...
!> \param rho_s ...
!> \param dr_h ...
!> \param dr_s ...
!> \param r_h_d ...
!> \param r_s_d ...
!> \param drho_h ...
!> \param drho_s ...
! **************************************************************************************************
   SUBROUTINE calc_rho_angular(grid_atom, harmonics, nspins, grad_func, &
                               ir, r_h, r_s, rho_h, rho_s, &
                               dr_h, dr_s, r_h_d, r_s_d, drho_h, drho_s)

      TYPE(grid_atom_type), POINTER                      :: grid_atom
      TYPE(harmonics_atom_type), POINTER                 :: harmonics
      INTEGER, INTENT(IN)                                :: nspins
      LOGICAL, INTENT(IN)                                :: grad_func
      INTEGER, INTENT(IN)                                :: ir
      TYPE(rho_atom_coeff), DIMENSION(:), POINTER        :: r_h, r_s
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: rho_h, rho_s
      TYPE(rho_atom_coeff), DIMENSION(:), POINTER        :: dr_h, dr_s
      TYPE(rho_atom_coeff), DIMENSION(:, :), POINTER     :: r_h_d, r_s_d
      REAL(KIND=dp), DIMENSION(:, :, :, :), POINTER      :: drho_h, drho_s

      INTEGER                                            :: ia, iso, ispin, na
      REAL(KIND=dp)                                      :: rad, urad

      CPASSERT(ASSOCIATED(r_h))
      CPASSERT(ASSOCIATED(r_s))
      CPASSERT(ASSOCIATED(rho_h))
      CPASSERT(ASSOCIATED(rho_s))
      IF (grad_func) THEN
         CPASSERT(ASSOCIATED(dr_h))
         CPASSERT(ASSOCIATED(dr_s))
         CPASSERT(ASSOCIATED(r_h_d))
         CPASSERT(ASSOCIATED(r_s_d))
         CPASSERT(ASSOCIATED(drho_h))
         CPASSERT(ASSOCIATED(drho_s))
      END IF

      na = grid_atom%ng_sphere
      rad = grid_atom%rad(ir)
      urad = grid_atom%oorad2l(ir, 1)
      DO ispin = 1, nspins
         DO iso = 1, harmonics%max_iso_not0
            DO ia = 1, na
               rho_h(ia, ir, ispin) = rho_h(ia, ir, ispin) + &
                                      r_h(ispin)%r_coef(ir, iso)*harmonics%slm(ia, iso)
               rho_s(ia, ir, ispin) = rho_s(ia, ir, ispin) + &
                                      r_s(ispin)%r_coef(ir, iso)*harmonics%slm(ia, iso)
            END DO ! ia
         END DO ! iso
      END DO ! ispin

      IF (grad_func) THEN
         DO ispin = 1, nspins
            DO iso = 1, harmonics%max_iso_not0
               DO ia = 1, na

                  ! components of the gradient of rho1 hard
                  drho_h(1, ia, ir, ispin) = drho_h(1, ia, ir, ispin) + &
                                             dr_h(ispin)%r_coef(ir, iso)* &
                                             harmonics%a(1, ia)*harmonics%slm(ia, iso) + &
                                             r_h_d(1, ispin)%r_coef(ir, iso)* &
                                             harmonics%slm(ia, iso)

                  drho_h(2, ia, ir, ispin) = drho_h(2, ia, ir, ispin) + &
                                             dr_h(ispin)%r_coef(ir, iso)* &
                                             harmonics%a(2, ia)*harmonics%slm(ia, iso) + &
                                             r_h_d(2, ispin)%r_coef(ir, iso)* &
                                             harmonics%slm(ia, iso)

                  drho_h(3, ia, ir, ispin) = drho_h(3, ia, ir, ispin) + &
                                             dr_h(ispin)%r_coef(ir, iso)* &
                                             harmonics%a(3, ia)*harmonics%slm(ia, iso) + &
                                             r_h_d(3, ispin)%r_coef(ir, iso)* &
                                             harmonics%slm(ia, iso)

                  ! components of the gradient of rho1 soft
                  drho_s(1, ia, ir, ispin) = drho_s(1, ia, ir, ispin) + &
                                             dr_s(ispin)%r_coef(ir, iso)* &
                                             harmonics%a(1, ia)*harmonics%slm(ia, iso) + &
                                             r_s_d(1, ispin)%r_coef(ir, iso)* &
                                             harmonics%slm(ia, iso)

                  drho_s(2, ia, ir, ispin) = drho_s(2, ia, ir, ispin) + &
                                             dr_s(ispin)%r_coef(ir, iso)* &
                                             harmonics%a(2, ia)*harmonics%slm(ia, iso) + &
                                             r_s_d(2, ispin)%r_coef(ir, iso)* &
                                             harmonics%slm(ia, iso)

                  drho_s(3, ia, ir, ispin) = drho_s(3, ia, ir, ispin) + &
                                             dr_s(ispin)%r_coef(ir, iso)* &
                                             harmonics%a(3, ia)*harmonics%slm(ia, iso) + &
                                             r_s_d(3, ispin)%r_coef(ir, iso)* &
                                             harmonics%slm(ia, iso)

               END DO ! ia
            END DO ! iso
            DO ia = 1, na
               drho_h(4, ia, ir, ispin) = SQRT( &
                                          drho_h(1, ia, ir, ispin)*drho_h(1, ia, ir, ispin) + &
                                          drho_h(2, ia, ir, ispin)*drho_h(2, ia, ir, ispin) + &
                                          drho_h(3, ia, ir, ispin)*drho_h(3, ia, ir, ispin))

               drho_s(4, ia, ir, ispin) = SQRT( &
                                          drho_s(1, ia, ir, ispin)*drho_s(1, ia, ir, ispin) + &
                                          drho_s(2, ia, ir, ispin)*drho_s(2, ia, ir, ispin) + &
                                          drho_s(3, ia, ir, ispin)*drho_s(3, ia, ir, ispin))
            END DO ! ia
         END DO ! ispin
      END IF

   END SUBROUTINE calc_rho_angular

! **************************************************************************************************
!> \brief Precompute radial and angular factors for GAPW meta-GGA tau contractions
!> \param tau_cache precomputed compact one-center gradient basis
!> \param grid_atom atom-centered integration grid
!> \param basis_1c GAPW one-center basis
!> \param harmonics spherical harmonics on the atom-centered grid
! **************************************************************************************************
   SUBROUTINE create_tau_basis_cache(tau_cache, grid_atom, basis_1c, harmonics)

      TYPE(tau_basis_cache_type), INTENT(INOUT)          :: tau_cache
      TYPE(grid_atom_type), POINTER                      :: grid_atom
      TYPE(gto_basis_set_type), POINTER                  :: basis_1c
      TYPE(harmonics_atom_type), POINTER                 :: harmonics

      INTEGER                                            :: dir, ia, igrid, ip, ipgf, ir, iset, iso, &
                                                            l, starti
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: a1, a2, gexp, r1, r2
      REAL(dp), DIMENSION(:, :), POINTER                 :: slm
      REAL(dp), DIMENSION(:, :, :), POINTER              :: dslm_dxyz

      NULLIFY (slm, dslm_dxyz)

      CALL release_tau_basis_cache(tau_cache)

      CALL get_gto_basis_set(gto_basis_set=basis_1c, lmax=tau_cache%lmax, &
                             lmin=tau_cache%lmin, maxso=tau_cache%maxso, &
                             npgf=tau_cache%npgf, nset=tau_cache%nset, &
                             zet=tau_cache%zet)
      CALL get_paw_basis_info(basis_1c, o2nindex=tau_cache%o2nindex, &
                              n2oindex=tau_cache%n2oindex, &
                              nsatbas=tau_cache%nsatbas)

      tau_cache%nr = grid_atom%nr
      tau_cache%na = grid_atom%ng_sphere
      slm => harmonics%slm
      dslm_dxyz => harmonics%dslm_dxyz

      ALLOCATE (tau_cache%grad(tau_cache%na*tau_cache%nr, tau_cache%nsatbas, 3))
      ALLOCATE (a1(tau_cache%na), a2(tau_cache%na), gexp(tau_cache%nr), &
                r1(tau_cache%nr), r2(tau_cache%nr))
      tau_cache%grad = 0.0_dp

      DO iset = 1, tau_cache%nset
         DO ipgf = 1, tau_cache%npgf(iset)
            starti = (iset - 1)*tau_cache%maxso + &
                     (ipgf - 1)*nsoset(tau_cache%lmax(iset))
            gexp(1:tau_cache%nr) = EXP(-tau_cache%zet(ipgf, iset)* &
                                       grid_atom%rad2(1:tau_cache%nr))
            DO iso = nsoset(tau_cache%lmin(iset) - 1) + 1, nsoset(tau_cache%lmax(iset))
               ip = tau_cache%o2nindex(starti + iso)
               IF (ip == 0) CYCLE
               l = indso(1, iso)

               r1(1:tau_cache%nr) = grid_atom%rad(1:tau_cache%nr)**(l - 1)*gexp(1:tau_cache%nr)
               r2(1:tau_cache%nr) = -2.0_dp*tau_cache%zet(ipgf, iset)* &
                                    grid_atom%rad2(1:tau_cache%nr)*r1(1:tau_cache%nr)

               DO dir = 1, 3
                  a1(1:tau_cache%na) = dslm_dxyz(dir, 1:tau_cache%na, iso)
                  a2(1:tau_cache%na) = harmonics%a(dir, 1:tau_cache%na)*slm(1:tau_cache%na, iso)
                  DO ir = 1, tau_cache%nr
                     DO ia = 1, tau_cache%na
                        igrid = ia + (ir - 1)*tau_cache%na
                        tau_cache%grad(igrid, ip, dir) = r1(ir)*a1(ia) + r2(ir)*a2(ia)
                     END DO
                  END DO
               END DO
            END DO
         END DO
      END DO

      DEALLOCATE (a1, a2, gexp, r1, r2)

   END SUBROUTINE create_tau_basis_cache

! **************************************************************************************************
!> \brief Release precomputed GAPW meta-GGA tau factors
!> \param tau_cache precomputed compact one-center gradient basis
! **************************************************************************************************
   SUBROUTINE release_tau_basis_cache(tau_cache)

      TYPE(tau_basis_cache_type), INTENT(INOUT)          :: tau_cache

      IF (ALLOCATED(tau_cache%grad)) DEALLOCATE (tau_cache%grad)
      IF (ASSOCIATED(tau_cache%n2oindex)) DEALLOCATE (tau_cache%n2oindex)
      IF (ASSOCIATED(tau_cache%o2nindex)) DEALLOCATE (tau_cache%o2nindex)
      NULLIFY (tau_cache%lmax, tau_cache%lmin, tau_cache%n2oindex, tau_cache%npgf, &
               tau_cache%zet, tau_cache%o2nindex)
      tau_cache%maxso = 0
      tau_cache%na = 0
      tau_cache%nr = 0
      tau_cache%nsatbas = 0
      tau_cache%nset = 0

   END SUBROUTINE release_tau_basis_cache

! **************************************************************************************************
!> \brief Sample an explicit NC model-core kinetic density on an atom's radial XC grid.
!> \param kind Atomic kind and original UPF.
!> \param radius Radial XC grid in bohr.
!> \param core_tau Spin-summed field. Left unallocated when there is no contribution.
! **************************************************************************************************
   SUBROUTINE nc_core_tau_atom(kind, radius, core_tau)
      TYPE(qs_kind_type), INTENT(IN)                     :: kind
      REAL(dp), INTENT(IN)                               :: radius(:)
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: core_tau(:)

      CHARACTER(LEN=256)                                 :: reason
      INTEGER                                            :: ir
      LOGICAL                                            :: available
      REAL(dp)                                           :: value(1)
      REAL(dp), ALLOCATABLE                              :: radial(:)
      TYPE(upf_radial_fields_type)                       :: field

      IF (kind%ghost .OR. .NOT. ASSOCIATED(kind%sgp_potential)) RETURN
      IF (.NOT. ALLOCATED(kind%sgp_potential%upf_data)) RETURN
      ASSOCIATE (pot => kind%sgp_potential%upf_data)
         IF (pot%is_ultrasoft .OR. pot%is_paw .OR. .NOT. ALLOCATED(pot%tau_nlcc)) RETURN
         CALL upf_nlcc_kinetic(pot, radial, available, reason)
         IF (.NOT. available) CPABORT(TRIM(reason))
         IF (ALL(radial == 0.0_dp)) RETURN
         CALL upf_radial_fields_init(pot%r, RESHAPE(SQRT(fourpi)*radial, [SIZE(radial), 1]), [0], field, &
                                     finite_table=radial(SIZE(radial)) /= 0.0_dp)
      END ASSOCIATE
      ALLOCATE (core_tau(SIZE(radius)), SOURCE=0.0_dp)
      DO ir = 1, SIZE(radius)
         IF (radius(ir) > field%radius) CYCLE
         CALL upf_radial_fields_evaluate(field, [0.0_dp, 0.0_dp, radius(ir)], value)
         core_tau(ir) = value(1)
      END DO
   END SUBROUTINE nc_core_tau_atom

! **************************************************************************************************
!> \brief Computes tau hard and soft on the atomic grids for meta-GGA calculations
!> \param tau_h the hard part of tau
!> \param tau_s the soft part of tau
!> \param rho_atom atom-centered density matrices
!> \param tau_cache precomputed compact one-center gradient basis
!> \param nspins number of spin channels
!> \param core_tau Optional spin-summed model-core field on the radial grid.
!> \note This is a rewrite to correct a meta-GGA GAPW bug. This is more brute force than the original,
!>       which was done along in qs_rho_atom_methods.F, but makes sure that no corner is cut in
!>       terms of accuracy (A. Bussy)
! **************************************************************************************************
   SUBROUTINE calc_tau_atom(tau_h, tau_s, rho_atom, tau_cache, nspins, core_tau)

      REAL(dp), DIMENSION(:, :, :), INTENT(INOUT)        :: tau_h, tau_s
      TYPE(rho_atom_type), POINTER                       :: rho_atom
      TYPE(tau_basis_cache_type), INTENT(IN)             :: tau_cache
      INTEGER, INTENT(IN)                                :: nspins
      REAL(dp), INTENT(IN), OPTIONAL                     :: core_tau(:)

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'calc_tau_atom'
      INTEGER, PARAMETER                                 :: target_points = 512

      INTEGER                                            :: first, handle, ir, ispin, last, na, &
                                                            nbas, ngrid, npts, nr, nrows

      CALL timeset(routineN, handle)
      CPASSERT(ALLOCATED(tau_cache%grad))

      nr = tau_cache%nr
      na = tau_cache%na
      nbas = tau_cache%nsatbas
      ngrid = na*nr
      IF (ngrid == 0 .OR. nbas == 0) THEN
         tau_h = 0.0_dp
         tau_s = 0.0_dp
         CALL timestop(handle)
         RETURN
      END IF
      nrows = MAX(1, target_points/na)

      ! Reuse each block of gradients for both densities before moving to the next shells.
!$OMP PARALLEL DO DEFAULT(NONE) COLLAPSE(2) SCHEDULE(STATIC) IF (nr > nrows) &
!$OMP SHARED(na, nbas, ngrid, nr, nrows, nspins, rho_atom, tau_cache, tau_h, tau_s) &
!$OMP PRIVATE(first, last, npts)
      DO ispin = 1, nspins
         DO ir = 1, nr, nrows
            last = MIN(ir + nrows - 1, nr)
            first = (ir - 1)*na + 1
            npts = (last - ir + 1)*na
            CALL contract_tau_block(ngrid, nbas, first, npts, tau_cache%grad, &
                                    rho_atom%cpc_h(ispin)%r_coef, tau_h(:, ir:last, ispin))
            CALL contract_tau_block(ngrid, nbas, first, npts, tau_cache%grad, &
                                    rho_atom%cpc_s(ispin)%r_coef, tau_s(:, ir:last, ispin))
         END DO
      END DO
!$OMP END PARALLEL DO

      IF (PRESENT(core_tau)) THEN
         CPASSERT(SIZE(core_tau) == nr)
         DO ir = 1, nr
            tau_h(:, ir, :) = tau_h(:, ir, :) + core_tau(ir)/REAL(nspins, dp)
            tau_s(:, ir, :) = tau_s(:, ir, :) + core_tau(ir)/REAL(nspins, dp)
         END DO
      END IF

      CALL timestop(handle)

   END SUBROUTINE calc_tau_atom

! **************************************************************************************************
!> \brief Contract one density matrix on a block of atom-grid points.
!> \param ngrid full grid size
!> \param nbas number of one-center basis functions
!> \param start first grid point in the full gradient matrix
!> \param count number of grid points in the block
!> \param grad gradients of the basis functions on the full grid
!> \param coeff hard or soft density matrix
!> \param tau kinetic energy density on the block
! **************************************************************************************************
   SUBROUTINE contract_tau_block(ngrid, nbas, start, count, grad, coeff, tau)
      INTEGER, INTENT(IN)                                :: ngrid, nbas, start, count
      REAL(dp), DIMENSION(ngrid, nbas, 3), INTENT(IN)    :: grad
      REAL(dp), DIMENSION(nbas, nbas), INTENT(IN)        :: coeff
      REAL(dp), DIMENSION(count), INTENT(OUT)            :: tau

      INTEGER                                            :: dir, ibas
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: work
      REAL(dp), DIMENSION(count)                         :: partial

      ALLOCATE (work(count, nbas))
      tau = 0.0_dp
      DO dir = 1, 3
         CALL dgemm('N', 'T', count, nbas, nbas, 0.5_dp, grad(start, 1, dir), &
                    ngrid, coeff, nbas, 0.0_dp, work, count)
         partial = 0.0_dp
         DO ibas = 1, nbas
            partial = partial + grad(start:start + count - 1, ibas, dir)*work(:, ibas)
         END DO
         tau = tau + partial
      END DO
      DEALLOCATE (work)
   END SUBROUTINE contract_tau_block

! **************************************************************************************************
!> \brief ...
!> \param grid_atom ...
!> \param nspins ...
!> \param grad_func ...
!> \param ir ...
!> \param rho_nlcc ...
!> \param rho_h ...
!> \param rho_s ...
!> \param drho_nlcc ...
!> \param drho_h ...
!> \param drho_s ...
!> \param nlcc_spin restrict the partial core to this spin for a single-spin exchange energy
! **************************************************************************************************
   SUBROUTINE calc_rho_nlcc(grid_atom, nspins, grad_func, &
                            ir, rho_nlcc, rho_h, rho_s, drho_nlcc, drho_h, drho_s, nlcc_spin)

      TYPE(grid_atom_type), POINTER                      :: grid_atom
      INTEGER, INTENT(IN)                                :: nspins
      LOGICAL, INTENT(IN)                                :: grad_func
      INTEGER, INTENT(IN)                                :: ir
      REAL(KIND=dp), DIMENSION(:)                        :: rho_nlcc
      REAL(KIND=dp), DIMENSION(:, :, :), POINTER         :: rho_h, rho_s
      REAL(KIND=dp), DIMENSION(:)                        :: drho_nlcc
      REAL(KIND=dp), DIMENSION(:, :, :, :), POINTER      :: drho_h, drho_s
      INTEGER, INTENT(IN), OPTIONAL                      :: nlcc_spin

      INTEGER                                            :: ia, ispin, na, nlcc_first, nlcc_last
      REAL(KIND=dp)                                      :: drho, dx, dy, dz, rad, rho, urad, xsp

      CPASSERT(ASSOCIATED(rho_h))
      CPASSERT(ASSOCIATED(rho_s))
      IF (grad_func) THEN
         CPASSERT(ASSOCIATED(drho_h))
         CPASSERT(ASSOCIATED(drho_s))
      END IF

      na = grid_atom%ng_sphere
      rad = grid_atom%rad(ir)
      urad = grid_atom%oorad2l(ir, 1)

      xsp = REAL(nspins, KIND=dp)
      rho = rho_nlcc(ir)/xsp
      nlcc_first = 1
      nlcc_last = nspins
      IF (PRESENT(nlcc_spin)) THEN
         nlcc_first = nlcc_spin
         nlcc_last = nlcc_spin
      END IF
      DO ispin = nlcc_first, nlcc_last
         rho_h(1:na, ir, ispin) = rho_h(1:na, ir, ispin) + rho
         rho_s(1:na, ir, ispin) = rho_s(1:na, ir, ispin) + rho
      END DO ! ispin

      IF (grad_func) THEN
         drho = drho_nlcc(ir)/xsp
         DO ispin = nlcc_first, nlcc_last
            DO ia = 1, na
               IF (grid_atom%azi(ia) == 0.0_dp) THEN
                  dx = 0.0_dp
                  dy = 0.0_dp
               ELSE
                  dx = grid_atom%sin_pol(ia)*grid_atom%sin_azi(ia)
                  dy = grid_atom%sin_pol(ia)*grid_atom%cos_azi(ia)
               END IF
               dz = grid_atom%cos_pol(ia)
               ! components of the gradient of rho1 hard
               drho_h(1, ia, ir, ispin) = drho_h(1, ia, ir, ispin) + drho*dx
               drho_h(2, ia, ir, ispin) = drho_h(2, ia, ir, ispin) + drho*dy
               drho_h(3, ia, ir, ispin) = drho_h(3, ia, ir, ispin) + drho*dz
               ! components of the gradient of rho1 soft
               drho_s(1, ia, ir, ispin) = drho_s(1, ia, ir, ispin) + drho*dx
               drho_s(2, ia, ir, ispin) = drho_s(2, ia, ir, ispin) + drho*dy
               drho_s(3, ia, ir, ispin) = drho_s(3, ia, ir, ispin) + drho*dz
               ! norm of gradient
               drho_h(4, ia, ir, ispin) = SQRT( &
                                          drho_h(1, ia, ir, ispin)*drho_h(1, ia, ir, ispin) + &
                                          drho_h(2, ia, ir, ispin)*drho_h(2, ia, ir, ispin) + &
                                          drho_h(3, ia, ir, ispin)*drho_h(3, ia, ir, ispin))

               drho_s(4, ia, ir, ispin) = SQRT( &
                                          drho_s(1, ia, ir, ispin)*drho_s(1, ia, ir, ispin) + &
                                          drho_s(2, ia, ir, ispin)*drho_s(2, ia, ir, ispin) + &
                                          drho_s(3, ia, ir, ispin)*drho_s(3, ia, ir, ispin))
            END DO ! ia
         END DO ! ispin
      END IF

   END SUBROUTINE calc_rho_nlcc

! **************************************************************************************************
!> \brief ...
!> \param vxc_h ...
!> \param vxc_s ...
!> \param int_hh ...
!> \param int_ss ...
!> \param grid_atom ...
!> \param basis_1c ...
!> \param harmonics ...
!> \param nspins ...
! **************************************************************************************************
   SUBROUTINE gaVxcgb_noGC(vxc_h, vxc_s, int_hh, int_ss, grid_atom, basis_1c, harmonics, nspins)

      REAL(dp), DIMENSION(:, :, :), POINTER              :: vxc_h, vxc_s
      TYPE(rho_atom_coeff), DIMENSION(:), POINTER        :: int_hh, int_ss
      TYPE(grid_atom_type), POINTER                      :: grid_atom
      TYPE(gto_basis_set_type), POINTER                  :: basis_1c
      TYPE(harmonics_atom_type), POINTER                 :: harmonics
      INTEGER, INTENT(IN)                                :: nspins

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'gaVxcgb_noGC'

      INTEGER :: handle, ia, ic, icg, ipgf1, ipgf2, ir, iset1, iset2, iso, iso1, iso2, ispin, l, &
         ld, lmax12, lmax_expansion, lmin12, m1, m2, max_iso_not0, max_iso_not0_local, max_s_harm, &
         maxl, maxso, n1, n2, na, ngau1, ngau2, nngau1, nr, nset, size1
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: cg_n_list
      INTEGER, ALLOCATABLE, DIMENSION(:, :, :)           :: cg_list
      INTEGER, DIMENSION(:), POINTER                     :: lmax, lmin, npgf
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: g1, g2
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: gg, gVg_h, gVg_s, matso_h, matso_s, vx
      REAL(dp), DIMENSION(:, :), POINTER                 :: zet
      REAL(dp), DIMENSION(:, :, :), POINTER              :: my_CG

      CALL timeset(routineN, handle)

      NULLIFY (lmin, lmax, npgf, zet, my_CG)

      CALL get_gto_basis_set(gto_basis_set=basis_1c, lmax=lmax, lmin=lmin, &
                             maxso=maxso, maxl=maxl, npgf=npgf, &
                             nset=nset, zet=zet)

      nr = grid_atom%nr
      na = grid_atom%ng_sphere
      my_CG => harmonics%my_CG
      max_iso_not0 = harmonics%max_iso_not0
      lmax_expansion = indso(1, max_iso_not0)
      max_s_harm = harmonics%max_s_harm

      ALLOCATE (g1(nr), g2(nr), gg(nr, 0:2*maxl))
      ALLOCATE (gVg_h(na, 0:2*maxl), gVg_s(na, 0:2*maxl))
      ALLOCATE (matso_h(nsoset(maxl), nsoset(maxl)), &
                matso_s(nsoset(maxl), nsoset(maxl)))
      ALLOCATE (vx(na, nr))
      ALLOCATE (cg_list(2, nsoset(maxl)**2, max_s_harm), cg_n_list(max_s_harm))

      g1 = 0.0_dp
      g2 = 0.0_dp
      m1 = 0
      DO iset1 = 1, nset
         n1 = nsoset(lmax(iset1))
         m2 = 0
         DO iset2 = 1, nset
            CALL get_none0_cg_list(my_CG, lmin(iset1), lmax(iset1), lmin(iset2), lmax(iset2), &
                                   max_s_harm, lmax_expansion, cg_list, cg_n_list, max_iso_not0_local)
            CPASSERT(max_iso_not0_local <= max_iso_not0)

            n2 = nsoset(lmax(iset2))
            DO ipgf1 = 1, npgf(iset1)
               ngau1 = n1*(ipgf1 - 1) + m1
               size1 = nsoset(lmax(iset1)) - nsoset(lmin(iset1) - 1)
               nngau1 = nsoset(lmin(iset1) - 1) + ngau1

               g1(1:nr) = EXP(-zet(ipgf1, iset1)*grid_atom%rad2(1:nr))
               DO ipgf2 = 1, npgf(iset2)
                  ngau2 = n2*(ipgf2 - 1) + m2

                  g2(1:nr) = EXP(-zet(ipgf2, iset2)*grid_atom%rad2(1:nr))
                  lmin12 = lmin(iset1) + lmin(iset2)
                  lmax12 = lmax(iset1) + lmax(iset2)

                  ! reduce expansion local densities
                  IF (lmin12 <= lmax_expansion) THEN

                     gg = 0.0_dp
                     IF (lmin12 == 0) THEN
                        gg(1:nr, lmin12) = g1(1:nr)*g2(1:nr)
                     ELSE
                        gg(1:nr, lmin12) = grid_atom%rad2l(1:nr, lmin12)*g1(1:nr)*g2(1:nr)
                     END IF

                     ! limit the expansion of the local densities to a max L
                     IF (lmax12 > lmax_expansion) lmax12 = lmax_expansion

                     DO l = lmin12 + 1, lmax12
                        gg(1:nr, l) = grid_atom%rad(1:nr)*gg(:, l - 1)
                     END DO

                     DO ispin = 1, nspins
                        ld = lmax12 + 1
                        DO ir = 1, nr
                           vx(1:na, ir) = vxc_h(1:na, ir, ispin)
                        END DO
                        CALL dgemm('N', 'N', na, ld, nr, 1.0_dp, vx(1:na, 1:nr), na, &
                                   gg(1:nr, 0:lmax12), nr, 0.0_dp, gVg_h(1:na, 0:lmax12), na)
                        DO ir = 1, nr
                           vx(1:na, ir) = vxc_s(1:na, ir, ispin)
                        END DO
                        CALL dgemm('N', 'N', na, ld, nr, 1.0_dp, vx(1:na, 1:nr), na, &
                                   gg(1:nr, 0:lmax12), nr, 0.0_dp, gVg_s(1:na, 0:lmax12), na)

                        matso_h = 0.0_dp
                        matso_s = 0.0_dp
                        DO iso = 1, max_iso_not0_local
                           DO icg = 1, cg_n_list(iso)
                              iso1 = cg_list(1, icg, iso)
                              iso2 = cg_list(2, icg, iso)
                              l = indso(1, iso1) + indso(1, iso2)

                              CPASSERT(l <= lmax_expansion)
                              DO ia = 1, na
                                 matso_h(iso1, iso2) = matso_h(iso1, iso2) + &
                                                       gVg_h(ia, l)* &
                                                       my_CG(iso1, iso2, iso)* &
                                                       harmonics%slm(ia, iso)
                                 matso_s(iso1, iso2) = matso_s(iso1, iso2) + &
                                                       gVg_s(ia, l)* &
                                                       my_CG(iso1, iso2, iso)* &
                                                       harmonics%slm(ia, iso)
                              END DO
                           END DO
                        END DO

                        ! Write in the global matrix
                        DO ic = nsoset(lmin(iset2) - 1) + 1, nsoset(lmax(iset2))
                           iso1 = nsoset(lmin(iset1) - 1) + 1
                           iso2 = ngau2 + ic
                           CALL daxpy(size1, 1.0_dp, matso_h(iso1, ic), 1, &
                                      int_hh(ispin)%r_coef(nngau1 + 1, iso2), 1)
                           CALL daxpy(size1, 1.0_dp, matso_s(iso1, ic), 1, &
                                      int_ss(ispin)%r_coef(nngau1 + 1, iso2), 1)
                        END DO

                     END DO ! ispin

                  END IF ! lmax_expansion

               END DO ! ipfg2
            END DO ! ipfg1
            m2 = m2 + maxso
         END DO ! iset2
         m1 = m1 + maxso
      END DO ! iset1

      DEALLOCATE (g1, g2, gg, matso_h, matso_s, gVg_s, gVg_h, vx)

      DEALLOCATE (cg_list, cg_n_list)

      CALL timestop(handle)

   END SUBROUTINE gaVxcgb_noGC

! **************************************************************************************************
!> \brief Integrate gradient-corrected Vxc and Vxg potentials with spherical primitive pairs.
!> \param vxc_h ...
!> \param vxc_s ...
!> \param vxg_h ...
!> \param vxg_s ...
!> \param int_hh ...
!> \param int_ss ...
!> \param grid_atom ...
!> \param basis_1c ...
!> \param harmonics ...
!> \param nspins ...
!> \note Pre-projects vxc, r*(vxg.a), and vxg/r onto harmonics%slm once per (atom, spin) via DGEMM,
!>       skips shell pairs with lmin12 > lmax_expansion, and mirrors off-diagonal primitive pairs.
! **************************************************************************************************
   SUBROUTINE gaVxcgb_GC(vxc_h, vxc_s, vxg_h, vxg_s, int_hh, int_ss, &
                         grid_atom, basis_1c, harmonics, nspins)

      REAL(dp), DIMENSION(:, :, :), POINTER              :: vxc_h, vxc_s
      REAL(dp), DIMENSION(:, :, :, :), POINTER           :: vxg_h, vxg_s
      TYPE(rho_atom_coeff), DIMENSION(:), POINTER        :: int_hh, int_ss
      TYPE(grid_atom_type), POINTER                      :: grid_atom
      TYPE(gto_basis_set_type), POINTER                  :: basis_1c
      TYPE(harmonics_atom_type), POINTER                 :: harmonics
      INTEGER, INTENT(IN)                                :: nspins

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'gaVxcgb_GC'

      INTEGER :: dmax_iso_not0, dmax_iso_not0_local, handle, ia, ic, icg, ipgf1, ipgf2, ir, iset1, &
         iset2, iso, iso1, iso1_lo, iso2, iso2_lo, ispin, l, ld_rad, lmax12, lmax_expansion, &
         lmin12, m1, m2, max_iso_not0, max_iso_not0_local, max_s_harm, maxl, maxso, n1, n2, na, &
         ngau1, ngau2, nl, nr, nset
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: cg_n_list, dcg_n_list
      INTEGER, ALLOCATABLE, DIMENSION(:, :, :)           :: cg_list, dcg_list
      INTEGER, DIMENSION(:), POINTER                     :: lmax, lmin, npgf
      REAL(dp)                                           :: a1, a2, a3, cg_val, rad_ir, urad, &
                                                            zet12_m2
      REAL(dp), ALLOCATABLE, DIMENSION(:)                :: g1, qv_h, qv_s
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: gg, matso_h, matso_s
      REAL(dp), ALLOCATABLE, DIMENSION(:, :, :)          :: rad_vc, rad_vg, vc_grid, vc_slm, &
                                                            vg_grid, vg_slm
      REAL(dp), DIMENSION(:, :), POINTER                 :: zet
      REAL(dp), DIMENSION(:, :, :), POINTER              :: my_CG
      REAL(dp), DIMENSION(:, :, :, :), POINTER           :: my_CG_dxyz

      CALL timeset(routineN, handle)

      NULLIFY (lmin, lmax, npgf, zet, my_CG, my_CG_dxyz)

      CALL get_gto_basis_set(gto_basis_set=basis_1c, lmax=lmax, lmin=lmin, &
                             maxso=maxso, maxl=maxl, npgf=npgf, &
                             nset=nset, zet=zet)

      nr = grid_atom%nr
      na = grid_atom%ng_sphere
      my_CG => harmonics%my_CG
      my_CG_dxyz => harmonics%my_CG_dxyz
      max_iso_not0 = harmonics%max_iso_not0
      dmax_iso_not0 = harmonics%dmax_iso_not0
      CPASSERT(max_iso_not0 > 0)
      CPASSERT(IS_CONTIGUOUS(harmonics%slm))
      lmax_expansion = indso(1, max_iso_not0)
      max_s_harm = harmonics%max_s_harm
      ld_rad = 2*maxl + 1

      ALLOCATE (g1(nr), gg(nr, 0:2*maxl), qv_h(0:2*maxl), qv_s(0:2*maxl))
      ALLOCATE (vc_grid(na, nr, 4), vc_slm(nr, 4, max_iso_not0), rad_vc(0:2*maxl, 4, max_iso_not0))
      ALLOCATE (vg_grid(na, nr, 6), vg_slm(nr, 6, dmax_iso_not0), rad_vg(0:2*maxl, 6, dmax_iso_not0))
      ALLOCATE (cg_list(2, nsoset(maxl)**2, max_s_harm), cg_n_list(max_s_harm), &
                dcg_list(2, nsoset(maxl)**2, max_s_harm), dcg_n_list(max_s_harm))

      ALLOCATE (matso_h(nsoset(maxl), nsoset(maxl)), &
                matso_s(nsoset(maxl), nsoset(maxl)))

      gg = 0.0_dp
      qv_h = 0.0_dp
      qv_s = 0.0_dp
      rad_vc = 0.0_dp
      rad_vg = 0.0_dp

      DO ispin = 1, nspins
         DO ir = 1, nr
            rad_ir = grid_atom%rad(ir)
            urad = grid_atom%oorad2l(ir, 1)
            DO ia = 1, na
               a1 = harmonics%a(1, ia)
               a2 = harmonics%a(2, ia)
               a3 = harmonics%a(3, ia)
               vc_grid(ia, ir, 1) = vxc_h(ia, ir, ispin)
               vc_grid(ia, ir, 2) = rad_ir*(vxg_h(1, ia, ir, ispin)*a1 + &
                                            vxg_h(2, ia, ir, ispin)*a2 + &
                                            vxg_h(3, ia, ir, ispin)*a3)
               vc_grid(ia, ir, 3) = vxc_s(ia, ir, ispin)
               vc_grid(ia, ir, 4) = rad_ir*(vxg_s(1, ia, ir, ispin)*a1 + &
                                            vxg_s(2, ia, ir, ispin)*a2 + &
                                            vxg_s(3, ia, ir, ispin)*a3)
               vg_grid(ia, ir, 1:3) = vxg_h(1:3, ia, ir, ispin)*urad
               vg_grid(ia, ir, 4:6) = vxg_s(1:3, ia, ir, ispin)*urad
            END DO
         END DO
         CALL dgemm('T', 'N', 4*nr, max_iso_not0, na, 1.0_dp, vc_grid(1, 1, 1), na, &
                    harmonics%slm, SIZE(harmonics%slm, 1), 0.0_dp, vc_slm(1, 1, 1), 4*nr)
         IF (dmax_iso_not0 > 0) THEN
            CALL dgemm('T', 'N', 6*nr, dmax_iso_not0, na, 1.0_dp, vg_grid(1, 1, 1), na, &
                       harmonics%slm, SIZE(harmonics%slm, 1), 0.0_dp, vg_slm(1, 1, 1), 6*nr)
         END IF

         DO iset1 = 1, nset
            m1 = (iset1 - 1)*maxso
            n1 = nsoset(lmax(iset1))
            iso1_lo = nsoset(lmin(iset1) - 1) + 1
            DO iset2 = iset1, nset
               lmin12 = lmin(iset1) + lmin(iset2)
               IF (lmin12 > lmax_expansion) CYCLE
               CALL get_none0_cg_list(my_CG, lmin(iset1), lmax(iset1), lmin(iset2), lmax(iset2), &
                                      max_s_harm, lmax_expansion, cg_list, cg_n_list, max_iso_not0_local)
               CPASSERT(max_iso_not0_local <= max_iso_not0)
               CALL get_none0_cg_list(my_CG_dxyz, lmin(iset1), lmax(iset1), lmin(iset2), lmax(iset2), &
                                      max_s_harm, lmax_expansion, dcg_list, dcg_n_list, dmax_iso_not0_local)
               CPASSERT(dmax_iso_not0_local <= dmax_iso_not0)
               IF (max_iso_not0_local <= 0 .AND. dmax_iso_not0_local <= 0) CYCLE

               m2 = (iset2 - 1)*maxso
               n2 = nsoset(lmax(iset2))
               iso2_lo = nsoset(lmin(iset2) - 1) + 1
               lmax12 = MIN(lmax(iset1) + lmax(iset2), lmax_expansion)
               nl = lmax12 - lmin12 + 1
               DO ipgf1 = 1, npgf(iset1)
                  ngau1 = n1*(ipgf1 - 1) + m1
                  g1(1:nr) = EXP(-zet(ipgf1, iset1)*grid_atom%rad2(1:nr))
                  DO ipgf2 = MERGE(ipgf1, 1, iset1 == iset2), npgf(iset2)
                     ngau2 = n2*(ipgf2 - 1) + m2
                     zet12_m2 = -2.0_dp*(zet(ipgf1, iset1) + zet(ipgf2, iset2))
                     gg(1:nr, lmin12) = g1(1:nr)*EXP(-zet(ipgf2, iset2)*grid_atom%rad2(1:nr))
                     IF (lmin12 > 0) gg(1:nr, lmin12) = grid_atom%rad2l(1:nr, lmin12)*gg(1:nr, lmin12)
                     DO l = lmin12 + 1, lmax12
                        gg(1:nr, l) = grid_atom%rad(1:nr)*gg(1:nr, l - 1)
                     END DO
                     IF (max_iso_not0_local > 0) THEN
                        CALL dgemm('T', 'N', nl, 4*max_iso_not0_local, nr, 1.0_dp, &
                                   gg(1, lmin12), nr, vc_slm(1, 1, 1), nr, 0.0_dp, &
                                   rad_vc(lmin12, 1, 1), ld_rad)
                     END IF
                     IF (dmax_iso_not0_local > 0) THEN
                        CALL dgemm('T', 'N', nl, 6*dmax_iso_not0_local, nr, 1.0_dp, &
                                   gg(1, lmin12), nr, vg_slm(1, 1, 1), nr, 0.0_dp, &
                                   rad_vg(lmin12, 1, 1), ld_rad)
                     END IF

                     matso_h(iso1_lo:n1, iso2_lo:n2) = 0.0_dp
                     matso_s(iso1_lo:n1, iso2_lo:n2) = 0.0_dp
                     DO iso = 1, max_iso_not0_local
                        DO l = lmin12, lmax12
                           qv_h(l) = rad_vc(l, 1, iso) + zet12_m2*rad_vc(l, 2, iso)
                           qv_s(l) = rad_vc(l, 3, iso) + zet12_m2*rad_vc(l, 4, iso)
                        END DO
                        DO icg = 1, cg_n_list(iso)
                           iso1 = cg_list(1, icg, iso)
                           iso2 = cg_list(2, icg, iso)
                           l = indso(1, iso1) + indso(1, iso2)
                           cg_val = my_CG(iso1, iso2, iso)
                           matso_h(iso1, iso2) = matso_h(iso1, iso2) + qv_h(l)*cg_val
                           matso_s(iso1, iso2) = matso_s(iso1, iso2) + qv_s(l)*cg_val
                        END DO
                     END DO
                     DO iso = 1, dmax_iso_not0_local
                        DO icg = 1, dcg_n_list(iso)
                           iso1 = dcg_list(1, icg, iso)
                           iso2 = dcg_list(2, icg, iso)
                           l = indso(1, iso1) + indso(1, iso2)
                           matso_h(iso1, iso2) = matso_h(iso1, iso2) + &
                                                 rad_vg(l, 1, iso)*my_CG_dxyz(1, iso1, iso2, iso) + &
                                                 rad_vg(l, 2, iso)*my_CG_dxyz(2, iso1, iso2, iso) + &
                                                 rad_vg(l, 3, iso)*my_CG_dxyz(3, iso1, iso2, iso)
                           matso_s(iso1, iso2) = matso_s(iso1, iso2) + &
                                                 rad_vg(l, 4, iso)*my_CG_dxyz(1, iso1, iso2, iso) + &
                                                 rad_vg(l, 5, iso)*my_CG_dxyz(2, iso1, iso2, iso) + &
                                                 rad_vg(l, 6, iso)*my_CG_dxyz(3, iso1, iso2, iso)
                        END DO
                     END DO

                     ! Write in the global matrix
                     DO ic = iso2_lo, n2
                        iso2 = ngau2 + ic
                        DO ir = iso1_lo, n1
                           iso1 = ngau1 + ir
                           int_hh(ispin)%r_coef(iso1, iso2) = int_hh(ispin)%r_coef(iso1, iso2) + matso_h(ir, ic)
                           int_ss(ispin)%r_coef(iso1, iso2) = int_ss(ispin)%r_coef(iso1, iso2) + matso_s(ir, ic)
                        END DO
                     END DO
                     IF (iset1 /= iset2 .OR. ipgf1 /= ipgf2) THEN
                        DO ir = iso1_lo, n1
                           iso1 = ngau1 + ir
                           DO ic = iso2_lo, n2
                              iso2 = ngau2 + ic
                              int_hh(ispin)%r_coef(iso2, iso1) = int_hh(ispin)%r_coef(iso2, iso1) + matso_h(ir, ic)
                              int_ss(ispin)%r_coef(iso2, iso1) = int_ss(ispin)%r_coef(iso2, iso1) + matso_s(ir, ic)
                           END DO
                        END DO
                     END IF
                  END DO ! ipgf2
               END DO ! ipgf1
            END DO ! iset2
         END DO ! iset1
      END DO ! ispin

      DEALLOCATE (g1, gg, qv_h, qv_s, vc_grid, vc_slm, vg_grid, vg_slm, rad_vc, rad_vg)
      DEALLOCATE (matso_h, matso_s, cg_list, cg_n_list, dcg_list, dcg_n_list)

      CALL timestop(handle)

   END SUBROUTINE gaVxcgb_GC

! **************************************************************************************************
!> \brief Integrates 0.5 * grad_ga .dot. (V_tau * grad_gb) on the atomic grid for meta-GGA
!> \param vtau_h the hard tau potential
!> \param vtau_s the soft tau potential
!> \param int_hh hard one-center matrix contribution
!> \param int_ss soft one-center matrix contribution
!> \param tau_cache precomputed compact one-center gradient basis
!> \param nspins number of spin channels
!> \note This is a rewrite to correct meta-GGA GAPW bug. This is more brute force than the original
!>       but makes sure that no corner is cut in terms of accuracy (A. Bussy)
! **************************************************************************************************
   SUBROUTINE dgaVtaudgb(vtau_h, vtau_s, int_hh, int_ss, tau_cache, nspins)

      REAL(dp), DIMENSION(:, :, :), POINTER              :: vtau_h, vtau_s
      TYPE(rho_atom_coeff), DIMENSION(:), POINTER        :: int_hh, int_ss
      TYPE(tau_basis_cache_type), INTENT(IN)             :: tau_cache
      INTEGER, INTENT(IN)                                :: nspins

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'dgaVtaudgb'
      INTEGER, PARAMETER                                 :: column_block = 8

      INTEGER                                            :: first, handle, ispin, last, &
                                                            max_old_basis, nbas, ngrid

      CALL timeset(routineN, handle)

      CPASSERT(ALLOCATED(tau_cache%grad))
      CPASSERT(ASSOCIATED(tau_cache%n2oindex))

      nbas = tau_cache%nsatbas
      ngrid = tau_cache%na*tau_cache%nr
      max_old_basis = MAXVAL(tau_cache%n2oindex)

      DO ispin = 1, nspins
         CPASSERT(SIZE(int_hh(ispin)%r_coef, 1) >= max_old_basis)
         CPASSERT(SIZE(int_hh(ispin)%r_coef, 2) >= max_old_basis)
         CPASSERT(SIZE(int_ss(ispin)%r_coef, 1) >= max_old_basis)
         CPASSERT(SIZE(int_ss(ispin)%r_coef, 2) >= max_old_basis)
!$OMP PARALLEL DO DEFAULT(NONE) SCHEDULE(STATIC, 1) IF (nbas > column_block) &
!$OMP SHARED(int_hh, int_ss, ispin, nbas, ngrid, tau_cache, vtau_h, vtau_s) PRIVATE(last)
         DO first = 1, nbas, column_block
            last = MIN(nbas, first + column_block - 1)
            CALL add_tau_columns(ngrid, nbas, first, last, tau_cache%grad, vtau_h(:, :, ispin), &
                                 tau_cache%n2oindex, int_hh(ispin)%r_coef)
            CALL add_tau_columns(ngrid, nbas, first, last, tau_cache%grad, vtau_s(:, :, ispin), &
                                 tau_cache%n2oindex, int_ss(ispin)%r_coef)
         END DO
!$OMP END PARALLEL DO
      END DO

      CALL timestop(handle)

   END SUBROUTINE dgaVtaudgb

! **************************************************************************************************
!> \brief Add a column panel of the symmetric one-center tau potential and its transpose.
!> \param ngrid full grid size
!> \param nbas number of one-center basis functions
!> \param first first column of the panel
!> \param last last column of the panel
!> \param grad basis gradients on the full grid
!> \param vtau potential on the atom grid
!> \param order map from compact to original basis indices
!> \param matrix one-center matrix to update
! **************************************************************************************************
   SUBROUTINE add_tau_columns(ngrid, nbas, first, last, grad, vtau, order, matrix)
      INTEGER, INTENT(IN)                                :: ngrid, nbas, first, last
      REAL(dp), DIMENSION(ngrid, nbas, 3), INTENT(IN)    :: grad
      REAL(dp), DIMENSION(ngrid), INTENT(IN)             :: vtau
      INTEGER, DIMENSION(:), INTENT(IN)                  :: order
      REAL(dp), DIMENSION(:, :), INTENT(INOUT)           :: matrix

      INTEGER, PARAMETER                                 :: grid_block = 512

      INTEGER                                            :: col, count, dir, i, j, start
      REAL(dp), ALLOCATABLE, DIMENSION(:, :)             :: panel, weighted

      ALLOCATE (panel(last, first:last), weighted(MIN(ngrid, grid_block), first:last))
      panel = 0.0_dp
      DO dir = 1, 3
         DO start = 1, ngrid, grid_block
            count = MIN(grid_block, ngrid - start + 1)
            DO col = first, last
               weighted(:count, col) = vtau(start:start + count - 1)*grad(start:start + count - 1, col, dir)
            END DO
            CALL dgemm('T', 'N', last, last - first + 1, count, 0.5_dp, grad(start, 1, dir), ngrid, &
                       weighted, SIZE(weighted, 1), 1.0_dp, panel, last)
         END DO
      END DO

      ! G^T diag(vtau) G is symmetric even when the potential changes sign.
      DO col = first, last
         j = order(col)
         DO i = 1, col - 1
            matrix(order(i), j) = matrix(order(i), j) + panel(i, col)
            matrix(j, order(i)) = matrix(j, order(i)) + panel(i, col)
         END DO
         matrix(j, j) = matrix(j, j) + panel(col, col)
      END DO
      DEALLOCATE (panel, weighted)
   END SUBROUTINE add_tau_columns

! **************************************************************************************************
!> \brief Calculates the radial weight function for accurate XC integration
!> \param fun  The weight function
!> \param r2   Radial values of the grid (squared)
!> \param order  Polynomial order (2n)
!> \param alpha  Gaussian exponent
! **************************************************************************************************
   SUBROUTINE calc_weight_function(fun, r2, order, alpha)

      REAL(dp), DIMENSION(:), INTENT(INOUT)              :: fun
      REAL(dp), DIMENSION(:), INTENT(IN)                 :: r2
      INTEGER, INTENT(IN)                                :: order
      REAL(dp), INTENT(IN)                               :: alpha

      INTEGER                                            :: i
      REAL(dp)                                           :: pval

      CPASSERT(SIZE(fun) == SIZE(r2))

      fun(:) = 1.0_dp
      DO i = 1, order
         pval = alpha**i/fac(i)
         fun(:) = fun(:) + pval*r2**i
      END DO
      fun(:) = fun(:)*EXP(-alpha*r2(:))

   END SUBROUTINE calc_weight_function

! **************************************************************************************************

END MODULE qs_vxc_atom_utils
