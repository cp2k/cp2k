!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Prepare and evaluate screened four-center Gaussian integrals and derivatives.
! **************************************************************************************************
MODULE four_center_integral_methods
   USE cell_types,                      ONLY: cell_type
   USE four_center_integral_derivatives,ONLY: eri4_hermite_density_type,&
                                              prepare_hermite_density,&
                                              select_hermite_density,&
                                              ssss_density_weight,&
                                              strain_to_cell_derivative
   USE four_center_integral_interface,  ONLY: &
        eri4_dispatch_cost_type, evaluate_deriv_eri, evaluate_eri, &
        four_center_integral_context_type, hermite_supported, prefer_hermite, &
        prepare_eri4_dispatch_cost, prepare_four_center_batch, prepare_hermite_batch, &
        prepare_hermite_energy_batch
   USE four_center_integral_preparation,ONLY: min_image_gap_sq,&
                                              prepare_eri4_pair
   USE four_center_integral_types,      ONLY: eri4_cell_type,&
                                              eri4_contraction_type,&
                                              eri4_density_type,&
                                              eri4_pgf_pair_type,&
                                              eri4_screen_coeff_type
   USE integral_library_types,          ONLY: coulomb_operator_type
   USE kinds,                           ONLY: dp,&
                                              int_8
   USE orbital_pointers,                ONLY: nco,&
                                              ncoset,&
                                              nso
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: coulomb4, forces4, min_image_gap_sq

CONTAINS

! **************************************************************************************************
!> \brief ...
!> \param npgfa ...
!> \param npgfb ...
!> \param list ...
!> \param zeta ...
!> \param zetb ...
!> \param screen1 ...
!> \param screen2 ...
!> \param pgf ...
!> \param R_pgf ...
!> \param log10_pmax ...
!> \param log10_eps_schwarz ...
!> \param ra ...
!> \param rb ...
!> \param nelements ...
!> \param neighbor_cells ...
!> \param nimages ...
!> \param do_periodic ...
!> \param cell ...
! **************************************************************************************************
   SUBROUTINE build_pair_list_pgf(npgfa, npgfb, list, zeta, zetb, screen1, screen2, pgf, R_pgf, &
                                  log10_pmax, log10_eps_schwarz, ra, rb, nelements, &
                                  neighbor_cells, nimages, do_periodic, cell)
      INTEGER, INTENT(IN)                                :: npgfa, npgfb
      TYPE(eri4_pgf_pair_type), DIMENSION(npgfa*npgfb)   :: list
      REAL(dp), DIMENSION(1:npgfa), INTENT(IN)           :: zeta
      REAL(dp), DIMENSION(1:npgfb), INTENT(IN)           :: zetb
      REAL(dp), INTENT(IN)                               :: screen1(2), screen2(2)
      TYPE(eri4_screen_coeff_type), DIMENSION(:, :), &
         POINTER                                         :: pgf, R_pgf
      REAL(dp), INTENT(IN)                               :: log10_pmax, log10_eps_schwarz, ra(3), &
                                                            rb(3)
      INTEGER, INTENT(OUT)                               :: nelements
      TYPE(eri4_cell_type), DIMENSION(:), POINTER        :: neighbor_cells
      INTEGER                                            :: nimages(npgfa*npgfb)
      LOGICAL, INTENT(IN)                                :: do_periodic
      TYPE(cell_type), POINTER                           :: cell

      REAL(dp), PARAMETER                                :: min_img_eps = 1.0E-12_dp

      INTEGER                                            :: element_counter, i, i_max, ipgf, j, jpgf
      REAL(dp)                                           :: AB(3), im_B(3), min_img_delta, pgf_max, &
                                                            rab2

      i_max = SIZE(neighbor_cells)
      IF (do_periodic) THEN
         IF (cell%orthorhombic .AND. screen1(1) <= 0.0_dp .AND. i_max > 1) THEN
            IF (ALL(cell%perd == 1) .AND. ALL(neighbor_cells(1)%cell_r == 0.0_dp)) THEN
               AB = ra - rb
               rab2 = AB(1)**2 + AB(2)**2 + AB(3)**2
               min_img_delta = min_image_gap_sq(AB, cell%hmat)
               IF (min_img_delta >= 0.0_dp) THEN
                  IF (screen1(1)*rab2 + screen1(2) + screen2(2) + log10_pmax < log10_eps_schwarz) THEN
                     nelements = 0
                     RETURN
                  END IF
                  IF (screen1(1)*(rab2 + min_img_delta)*(1.0_dp - min_img_eps) + &
                      screen1(2) + screen2(2) + log10_pmax < log10_eps_schwarz) i_max = 1
               END IF
            END IF
         END IF
      ELSE
         i_max = MIN(i_max, 1)
      END IF
      nimages = 0
      ! ** inner loop may never be reached
      nelements = npgfa*npgfb
      DO i = 1, i_max
         IF (do_periodic) THEN
            im_B = rb + neighbor_cells(i)%cell_r(:)
         ELSE
            im_B = rb
         END IF
         AB = ra - im_B
         rab2 = AB(1)**2 + AB(2)**2 + AB(3)**2
         IF (screen1(1)*rab2 + screen1(2) + screen2(2) + log10_pmax < log10_eps_schwarz) CYCLE
         element_counter = 0
         DO ipgf = 1, npgfa
            DO jpgf = 1, npgfb
               element_counter = element_counter + 1
               pgf_max = pgf(jpgf, ipgf)%x(1)*rab2 + pgf(jpgf, ipgf)%x(2)
               IF (pgf_max + screen2(2) + log10_pmax < log10_eps_schwarz) THEN
                  CYCLE
               END IF
               nimages(element_counter) = nimages(element_counter) + 1
               list(element_counter)%image_list(nimages(element_counter))%pgf_max = pgf_max
               CALL prepare_eri4_pair(ra, im_B, zeta(ipgf), zetb(jpgf), rab2, &
                                      list(element_counter), list(element_counter)%image_list(nimages(element_counter)))
               IF (nimages(element_counter) == 1) THEN
                  list(element_counter)%ipgf = ipgf
                  list(element_counter)%jpgf = jpgf
               END IF

               list(element_counter)%image_list(nimages(element_counter))%R = &
                  MAX(0.0_dp, R_pgf(jpgf, ipgf)%x(1)*rab2 + R_pgf(jpgf, ipgf)%x(2))
            END DO
         END DO
         nelements = MAX(nelements, element_counter)
      END DO
      DO j = 1, nelements
         list(j)%nimages = nimages(j)
      END DO
      ! ** Remove unused elements

      element_counter = 0
      DO j = 1, nelements
         IF (list(j)%nimages == 0) CYCLE
         element_counter = element_counter + 1
         list(element_counter)%nimages = list(j)%nimages
         list(element_counter)%zetapzetb = list(j)%zetapzetb
         list(element_counter)%ZetaInv = list(j)%ZetaInv
         list(element_counter)%zeta = list(j)%zeta
         list(element_counter)%zetb = list(j)%zetb
         list(element_counter)%ipgf = list(j)%ipgf
         list(element_counter)%jpgf = list(j)%jpgf
         DO i = 1, list(j)%nimages
            list(element_counter)%image_list(i) = list(j)%image_list(i)
         END DO
      END DO

      nelements = element_counter

   END SUBROUTINE build_pair_list_pgf

! **************************************************************************************************
!> \brief calculates two-electron integrals of a quartet/shell using the library
!>      lib_int in the periodic case
!> \param context four-center integral context
!> \param ra ...
!> \param rb ...
!> \param rc ...
!> \param rd ...
!> \param npgfa ...
!> \param npgfb ...
!> \param npgfc ...
!> \param npgfd ...
!> \param la_min ...
!> \param la_max ...
!> \param lb_min ...
!> \param lb_max ...
!> \param lc_min ...
!> \param lc_max ...
!> \param ld_min ...
!> \param ld_max ...
!> \param nsgfa ...
!> \param nsgfb ...
!> \param nsgfc ...
!> \param nsgfd ...
!> \param zeta ...
!> \param zetb ...
!> \param zetc ...
!> \param zetd ...
!> \param primitive_integrals array of primitive_integrals
!> \param potential_parameter contains info for libint
!> \param neighbor_cells Periodic images
!> \param screen1 set based coefficients for near field screening
!> \param screen2 set based coefficients for near field screening
!> \param eps_schwarz threshold
!> \param max_contraction_val maximum multiplication factor for cart -> sph
!> \param cart_estimate maximum calculated integral value
!> \param cell cell
!> \param neris_tmp counter for calculated cart integrals
!> \param log10_pmax logarithm of initial p matrix max element
!> \param log10_eps_schwarz log of threshold
!> \param R1_pgf coefficients for radii of product distribution function
!> \param R2_pgf coefficients for radii of product distribution function
!> \param pgf1 schwarz coefficients pgf basid
!> \param pgf2 schwarz coefficients pgf basid
!> \param pgf_list_ij ...
!> \param pgf_list_kl ...
!> \param contraction_a angular transforms and radial weights for the shell set on A
!> \param contraction_b angular transforms and radial weights for the shell set on B
!> \param contraction_c angular transforms and radial weights for the shell set on C
!> \param contraction_d angular transforms and radial weights for the shell set on D
!> \param ee_work2 ...
!> \param ee_buffer1 ...
!> \param ee_buffer2 ...
!> \param nimages ...
!> \param do_periodic ...
!> \param use_hermite allow measured Hermite energy kernels for native HFX
!> \par History
!>      11.2006 created [Manuel Guidon]
!>      02.2009 completely rewritten screening part [Manuel Guidon]
!> \author Manuel Guidon
! **************************************************************************************************
   SUBROUTINE coulomb4(context, ra, rb, rc, rd, npgfa, npgfb, npgfc, npgfd, &
                       la_min, la_max, lb_min, lb_max, &
                       lc_min, lc_max, ld_min, ld_max, nsgfa, nsgfb, nsgfc, nsgfd, &
                       zeta, zetb, zetc, zetd, &
                       primitive_integrals, &
                       potential_parameter, neighbor_cells, &
                       screen1, screen2, eps_schwarz, max_contraction_val, &
                       cart_estimate, cell, neris_tmp, log10_pmax, &
                       log10_eps_schwarz, R1_pgf, R2_pgf, pgf1, pgf2, &
                       pgf_list_ij, pgf_list_kl, &
                       contraction_a, contraction_b, contraction_c, contraction_d, &
                       ee_work2, ee_buffer1, ee_buffer2, &
                       nimages, do_periodic, use_hermite)

      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      REAL(dp), INTENT(IN)                               :: ra(3), rb(3), rc(3), rd(3)
      INTEGER, INTENT(IN)                                :: npgfa, npgfb, npgfc, npgfd, la_min, &
                                                            la_max, lb_min, lb_max, lc_min, &
                                                            lc_max, ld_min, ld_max, nsgfa, nsgfb, &
                                                            nsgfc, nsgfd
      REAL(dp), DIMENSION(1:npgfa), INTENT(IN)           :: zeta
      REAL(dp), DIMENSION(1:npgfb), INTENT(IN)           :: zetb
      REAL(dp), DIMENSION(1:npgfc), INTENT(IN)           :: zetc
      REAL(dp), DIMENSION(1:npgfd), INTENT(IN)           :: zetd
      REAL(dp), DIMENSION(nsgfa, nsgfb, nsgfc, nsgfd)    :: primitive_integrals
      TYPE(coulomb_operator_type)                        :: potential_parameter
      TYPE(eri4_cell_type), DIMENSION(:), POINTER        :: neighbor_cells
      REAL(dp), INTENT(IN)                               :: screen1(2), screen2(2), eps_schwarz, &
                                                            max_contraction_val
      REAL(dp)                                           :: cart_estimate
      TYPE(cell_type), POINTER                           :: cell
      INTEGER(int_8)                                     :: neris_tmp
      REAL(dp), INTENT(IN)                               :: log10_pmax, log10_eps_schwarz
      TYPE(eri4_screen_coeff_type), DIMENSION(:, :), &
         POINTER                                         :: R1_pgf, R2_pgf, pgf1, pgf2
      TYPE(eri4_pgf_pair_type), DIMENSION(*)             :: pgf_list_ij, pgf_list_kl
      TYPE(eri4_contraction_type), INTENT(IN)            :: contraction_a(0:), contraction_b(0:), &
                                                            contraction_c(0:), contraction_d(0:)
      REAL(dp), DIMENSION(*)                             :: ee_work2, ee_buffer1, ee_buffer2
      INTEGER, DIMENSION(*)                              :: nimages
      LOGICAL, INTENT(IN)                                :: do_periodic
      LOGICAL, INTENT(IN), OPTIONAL                      :: use_hermite

      INTEGER :: ipgf, jpgf, kpgf, la, lb, lc, ld, list_ij, list_kl, lower(4), lpgf, max_l, ncoa, &
         ncob, ncoc, ncod, nelements_ij, nelements_kl, nproducts, nsgfla, nsgflb, nsgflc, nsgfld, &
         nsoa, nsob, nsoc, nsod, s_offset_a, s_offset_b, s_offset_c, s_offset_d, upper(4)
      LOGICAL                                            :: select_backend
      REAL(dp)                                           :: tmp_max
      TYPE(eri4_dispatch_cost_type)                      :: dispatch_cost

      cart_estimate = 0.0_dp
      neris_tmp = 0
      primitive_integrals = 0.0_dp

      CALL build_pair_list_pgf(npgfa, npgfb, pgf_list_ij, zeta, zetb, screen1, screen2, &
                               pgf1, R1_pgf, log10_pmax, log10_eps_schwarz, ra, rb, &
                               nelements_ij, &
                               neighbor_cells, nimages, do_periodic, cell)
      IF (nelements_ij == 0) RETURN
      CALL build_pair_list_pgf(npgfc, npgfd, pgf_list_kl, zetc, zetd, screen2, screen1, &
                               pgf2, R2_pgf, log10_pmax, log10_eps_schwarz, rc, rd, &
                               nelements_kl, &
                               neighbor_cells, nimages, do_periodic, cell)
      IF (nelements_kl == 0) RETURN

      lower = [la_min, lb_min, lc_min, ld_min]
      upper = [la_max, lb_max, lc_max, ld_max]
      max_l = SUM(upper)
      select_backend = .FALSE.
      IF (PRESENT(use_hermite)) THEN
         select_backend = use_hermite .AND. ANY(upper > 0) .AND. &
                          hermite_supported(upper, potential_parameter%potential_type)
      END IF
      IF (select_backend) THEN
         CALL prepare_eri4_dispatch_cost(lower, upper, [nsgfa, nsgfb, nsgfc, nsgfd], &
                                         [nelements_ij, nelements_kl], 0, .FALSE., dispatch_cost)
      END IF

      DO list_ij = 1, nelements_ij
         ipgf = pgf_list_ij(list_ij)%ipgf
         jpgf = pgf_list_ij(list_ij)%jpgf

         DO list_kl = 1, nelements_kl
            kpgf = pgf_list_kl(list_kl)%ipgf
            lpgf = pgf_list_kl(list_kl)%jpgf

            CALL prepare_four_center_batch(context, pgf_list_ij(list_ij), pgf_list_kl(list_kl), &
                                           nproducts, log10_pmax, log10_eps_schwarz, neighbor_cells, cell, &
                                           potential_parameter, max_l, do_periodic, group_images=.TRUE., &
                                           force_image_groups=select_backend)
            IF (nproducts == 0) CYCLE
            IF (select_backend) CALL prepare_hermite_energy_batch(context, lower, upper, dispatch_cost)

            s_offset_a = 0
            DO la = la_min, la_max
               s_offset_b = 0
               ncoa = nco(la)
               nsgfla = SIZE(contraction_a(la)%weights, 1)
               nsoa = nso(la)

               DO lb = lb_min, lb_max
                  s_offset_c = 0
                  ncob = nco(lb)
                  nsgflb = SIZE(contraction_b(lb)%weights, 1)
                  nsob = nso(lb)

                  DO lc = lc_min, lc_max
                     s_offset_d = 0
                     ncoc = nco(lc)
                     nsgflc = SIZE(contraction_c(lc)%weights, 1)
                     nsoc = nso(lc)

                     DO ld = ld_min, ld_max
                        ncod = nco(ld)
                        nsgfld = SIZE(contraction_d(ld)%weights, 1)
                        nsod = nso(ld)

                        tmp_max = 0.0_dp
                        CALL evaluate_eri(context, &
                                          la, lb, lc, ld, &
                                          ncoa, ncob, ncoc, ncod, &
                                          nsgfa, nsgfb, nsgfc, nsgfd, &
                                          primitive_integrals, &
                                          max_contraction_val, tmp_max, eps_schwarz, &
                                          neris_tmp, &
                                          s_offset_a, s_offset_b, s_offset_c, s_offset_d, &
                                          nsgfla, nsgflb, nsgflc, nsgfld, nsoa, nsob, nsoc, nsod, &
                                          contraction_a(la)%angular, contraction_b(lb)%angular, &
                                          contraction_c(lc)%angular, contraction_d(ld)%angular, &
                                          contraction_a(la)%weights(:, ipgf), contraction_b(lb)%weights(:, jpgf), &
                                          contraction_c(lc)%weights(:, kpgf), contraction_d(ld)%weights(:, lpgf), &
                                          ee_work2, ee_buffer1, ee_buffer2)
                        cart_estimate = MAX(tmp_max, cart_estimate)
                        s_offset_d = s_offset_d + nsod*nsgfld
                     END DO !ld
                     s_offset_c = s_offset_c + nsoc*nsgflc
                  END DO !lc
                  s_offset_b = s_offset_b + nsob*nsgflb
               END DO !lb
               s_offset_a = s_offset_a + nsoa*nsgfla
            END DO !la
         END DO
      END DO

   END SUBROUTINE coulomb4

! **************************************************************************************************
!> \brief ...
!> \param context four-center integral context
!> \param ra ...
!> \param rb ...
!> \param rc ...
!> \param rd ...
!> \param npgfa ...
!> \param npgfb ...
!> \param npgfc ...
!> \param npgfd ...
!> \param la_min ...
!> \param la_max ...
!> \param lb_min ...
!> \param lb_max ...
!> \param lc_min ...
!> \param lc_max ...
!> \param ld_min ...
!> \param ld_max ...
!> \param nsgfa ...
!> \param nsgfb ...
!> \param nsgfc ...
!> \param nsgfd ...
!> \param zeta ...
!> \param zetb ...
!> \param zetc ...
!> \param zetd ...
!> \param primitive_integrals ...
!> \param potential_parameter ...
!> \param neighbor_cells ...
!> \param screen1 ...
!> \param screen2 ...
!> \param eps_schwarz ...
!> \param max_contraction_val ...
!> \param cart_estimate ...
!> \param cell ...
!> \param neris_tmp ...
!> \param log10_pmax ...
!> \param log10_eps_schwarz ...
!> \param R1_pgf ...
!> \param R2_pgf ...
!> \param pgf1 ...
!> \param pgf2 ...
!> \param pgf_list_ij ...
!> \param pgf_list_kl ...
!> \param contraction_a angular transforms and radial weights for the shell set on A
!> \param contraction_b angular transforms and radial weights for the shell set on B
!> \param contraction_c angular transforms and radial weights for the shell set on C
!> \param contraction_d angular transforms and radial weights for the shell set on D
!> \param ede_work ...
!> \param ede_work2 ...
!> \param ede_work_forces ...
!> \param ede_buffer1 ...
!> \param ede_buffer2 ...
!> \param nimages ...
!> \param do_periodic ...
!> \param use_virial ...
!> \param ede_work_virial ...
!> \param ede_work2_virial ...
!> \param primitive_integrals_virial ...
!> \param cart_estimate_virial maximum of the uncontracted stress on the remaining backends
!> \param density AO exchange density
!> \param exchange_factor exchange and quartet symmetry coefficient
!> \param density_virial cell derivative already contracted with the exchange density
!> \param direct_force contract Hermite forces with the density when AO force storage is unnecessary
!> \param density_force force already contracted with the exchange density
! **************************************************************************************************
   SUBROUTINE forces4(context, ra, rb, rc, rd, npgfa, npgfb, npgfc, npgfd, &
                      la_min, la_max, lb_min, lb_max, &
                      lc_min, lc_max, ld_min, ld_max, nsgfa, nsgfb, nsgfc, nsgfd, &
                      zeta, zetb, zetc, zetd, &
                      primitive_integrals, &
                      potential_parameter, neighbor_cells, &
                      screen1, screen2, eps_schwarz, max_contraction_val, &
                      cart_estimate, cell, neris_tmp, log10_pmax, &
                      log10_eps_schwarz, R1_pgf, R2_pgf, pgf1, pgf2, &
                      pgf_list_ij, pgf_list_kl, &
                      contraction_a, contraction_b, contraction_c, contraction_d, &
                      ede_work, ede_work2, ede_work_forces, &
                      ede_buffer1, ede_buffer2, &
                      nimages, do_periodic, use_virial, ede_work_virial, &
                      ede_work2_virial, primitive_integrals_virial, &
                      cart_estimate_virial, density, exchange_factor, density_virial, direct_force, density_force)

      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      REAL(dp), INTENT(IN)                               :: ra(3), rb(3), rc(3), rd(3)
      INTEGER, INTENT(IN)                                :: npgfa, npgfb, npgfc, npgfd, la_min, &
                                                            la_max, lb_min, lb_max, lc_min, &
                                                            lc_max, ld_min, ld_max, nsgfa, nsgfb, &
                                                            nsgfc, nsgfd
      REAL(dp), DIMENSION(1:npgfa), INTENT(IN)           :: zeta
      REAL(dp), DIMENSION(1:npgfb), INTENT(IN)           :: zetb
      REAL(dp), DIMENSION(1:npgfc), INTENT(IN)           :: zetc
      REAL(dp), DIMENSION(1:npgfd), INTENT(IN)           :: zetd
      REAL(dp), &
         DIMENSION(nsgfa, nsgfb, nsgfc, nsgfd, 12)       :: primitive_integrals
      TYPE(coulomb_operator_type)                        :: potential_parameter
      TYPE(eri4_cell_type), DIMENSION(:), POINTER        :: neighbor_cells
      REAL(dp), INTENT(IN)                               :: screen1(2), screen2(2), eps_schwarz, &
                                                            max_contraction_val
      REAL(dp)                                           :: cart_estimate
      TYPE(cell_type), POINTER                           :: cell
      INTEGER(int_8)                                     :: neris_tmp
      REAL(dp), INTENT(IN)                               :: log10_pmax, log10_eps_schwarz
      TYPE(eri4_screen_coeff_type), DIMENSION(:, :), &
         POINTER                                         :: R1_pgf, R2_pgf, pgf1, pgf2
      TYPE(eri4_pgf_pair_type), DIMENSION(*)             :: pgf_list_ij, pgf_list_kl
      TYPE(eri4_contraction_type), INTENT(IN)            :: contraction_a(0:), contraction_b(0:), &
                                                            contraction_c(0:), contraction_d(0:)
      REAL(dp), DIMENSION(*)                             :: ede_work, ede_work2, ede_work_forces, &
                                                            ede_buffer1, ede_buffer2
      INTEGER, DIMENSION(*)                              :: nimages
      LOGICAL, INTENT(IN)                                :: do_periodic, use_virial
      REAL(dp), DIMENSION(*)                             :: ede_work_virial, ede_work2_virial
      REAL(dp), &
         DIMENSION(nsgfa, nsgfb, nsgfc, nsgfd, 3, 3)     :: primitive_integrals_virial
      REAL(dp)                                           :: cart_estimate_virial
      TYPE(eri4_density_type), INTENT(IN)                :: density
      REAL(dp), INTENT(IN)                               :: exchange_factor
      REAL(dp), INTENT(OUT)                              :: density_virial(3, 3)
      LOGICAL, INTENT(IN)                                :: direct_force
      REAL(dp), INTENT(OUT)                              :: density_force(12)

      INTEGER :: ia, ib, ic, id, ipgf, jpgf, kpgf, la, lb, lc, ld, list_ij, list_kl, lower(4), &
         lpgf, m_max, ncart(4), ncoa, ncob, ncoc, ncod, nelements_ij, nelements_kl, nproducts, &
         nsgfla, nsgflb, nsgflc, nsgfld, nsoa, nsob, nsoc, nsod, s_offset_a, s_offset_b, &
         s_offset_c, s_offset_d, upper(4)
      LOGICAL :: batch_virial, density_ready, force_integrals_ready, hermite, hermite_available, &
         select_backend, symmetric_strain, virial_initialized
      REAL(dp)                                           :: all_s(15), force_budget, &
                                                            primitive_budget, tmp_max, &
                                                            tmp_max_virial, virial_budget, wbcd, &
                                                            wcd, weight
      TYPE(eri4_dispatch_cost_type)                      :: dispatch_cost
      TYPE(eri4_hermite_density_type)                    :: primitive_density

      density_virial = 0.0_dp
      density_force = 0.0_dp
      density_ready = .FALSE.
      force_integrals_ready = .NOT. direct_force
      virial_initialized = .FALSE.
      lower = [la_min, lb_min, lc_min, ld_min]
      upper = [la_max, lb_max, lc_max, ld_max]
      m_max = SUM(upper) + 1
      ncart = ncoset(upper) - ncoset(lower - 1)
      hermite_available = hermite_supported(upper, potential_parameter%potential_type)
      symmetric_strain = hermite_available .AND. ALL(upper == 0)
      ! The direct path uses Hermite whenever it can contract the density without an AO block.
      select_backend = hermite_available .AND. .NOT. (symmetric_strain .OR. direct_force)
      cart_estimate = 0.0_dp
      IF (force_integrals_ready) primitive_integrals = 0.0_dp
      IF (use_virial) cart_estimate_virial = 0.0_dp
      neris_tmp = 0_int_8

      CALL build_pair_list_pgf(npgfa, npgfb, pgf_list_ij, zeta, zetb, screen1, screen2, &
                               pgf1, R1_pgf, log10_pmax, log10_eps_schwarz, ra, rb, &
                               nelements_ij, &
                               neighbor_cells, nimages, do_periodic, cell)
      IF (nelements_ij == 0) RETURN
      CALL build_pair_list_pgf(npgfc, npgfd, pgf_list_kl, zetc, zetd, screen2, screen1, &
                               pgf2, R2_pgf, log10_pmax, log10_eps_schwarz, rc, rd, &
                               nelements_kl, &
                               neighbor_cells, nimages, do_periodic, cell)
      IF (nelements_kl == 0) RETURN

      IF (select_backend) THEN
         CALL prepare_eri4_dispatch_cost(lower, upper, [nsgfa, nsgfb, nsgfc, nsgfd], &
                                         [nelements_ij, nelements_kl], 1, use_virial, dispatch_cost)
      END IF

      ! Share the shell-quartet error budget among all candidate primitive quartets.
      ! The cell matrix factor bounds conversion from cell derivatives to virial components.
      primitive_budget = MAX(0.0_dp, eps_schwarz)/(REAL(nelements_ij, dp)*REAL(nelements_kl, dp))
      force_budget = MERGE(primitive_budget, 0.0_dp, direct_force)
      virial_budget = 0.0_dp
      IF (use_virial) THEN
         virial_budget = primitive_budget/MAXVAL(SUM(ABS(cell%hmat), DIM=2))
      END IF

      DO list_ij = 1, nelements_ij
         ipgf = pgf_list_ij(list_ij)%ipgf
         jpgf = pgf_list_ij(list_ij)%jpgf

         DO list_kl = 1, nelements_kl
            kpgf = pgf_list_kl(list_kl)%ipgf
            lpgf = pgf_list_kl(list_kl)%jpgf

            ! Libint's grouped kernels omit the per-image coordinates needed for stress.
            CALL prepare_four_center_batch(context, pgf_list_ij(list_ij), pgf_list_kl(list_kl), nproducts, &
                                           log10_pmax, log10_eps_schwarz, neighbor_cells, cell, &
                                           potential_parameter, m_max, do_periodic, &
                                           group_images=.NOT. use_virial, force_image_groups=hermite_available)
            IF (nproducts == 0) CYCLE
            hermite = hermite_available .AND. .NOT. symmetric_strain
            IF (select_backend) hermite = prefer_hermite(context, dispatch_cost)
            IF ((use_virial .OR. direct_force) .AND. (hermite .OR. symmetric_strain)) THEN
               IF (.NOT. density_ready) THEN
                  CALL prepare_hermite_density(primitive_density, density, exchange_factor, lower, upper, &
                                               [npgfa, npgfb, npgfc, npgfd], [nsgfa, nsgfb, nsgfc, nsgfd], &
                                               contraction_a, contraction_b, contraction_c, contraction_d)
                  density_ready = .TRUE.
               END IF
               IF (hermite) THEN
                  CALL select_hermite_density(primitive_density, [ipgf, jpgf, kpgf, lpgf], ncart, force_budget, virial_budget)
               END IF
            END IF
            IF (symmetric_strain .OR. hermite) THEN
               CALL prepare_hermite_batch(context, lower, upper, symmetric_strain, cell, use_virial, &
                                          primitive_density, density_virial, all_s, direct_force, density_force)
            END IF
            IF (symmetric_strain) THEN
               neris_tmp = neris_tmp + 12_int_8*nproducts
               IF (use_virial .OR. direct_force) weight = ssss_density_weight(primitive_density, ipgf, jpgf, kpgf, lpgf)
               IF (use_virial) THEN
                  ! For all-s, the strain derivative already bounds the final virial.
                  IF (ABS(weight)*MAXVAL(ABS(all_s(10:15))) > primitive_budget) THEN
                     density_virial(:, 1) = density_virial(:, 1) + weight*all_s(10:12)
                     density_virial(2:3, 2) = density_virial(2:3, 2) + weight*all_s(13:14)
                     density_virial(3, 3) = density_virial(3, 3) + weight*all_s(15)
                  END IF
               END IF
               tmp_max = max_contraction_val*MAX(MAXVAL(ABS(all_s(:9))), &
                                                 MAXVAL(ABS(all_s(1:3) + all_s(4:6) + all_s(7:9))))
               IF (.NOT. direct_force) cart_estimate = MAX(cart_estimate, tmp_max)
               IF (tmp_max < eps_schwarz) CYCLE
               IF (direct_force) THEN
                  density_force(1:3) = density_force(1:3) + weight*all_s(1:3)
                  density_force(7:12) = density_force(7:12) + weight*all_s(4:9)
               ELSE
                  ! Build AO forces for the shared screening and quantized force cache.
                  DO id = 1, nsgfd
                     DO ic = 1, nsgfc
                        wcd = contraction_d(0)%weights(id, lpgf)*contraction_c(0)%weights(ic, kpgf)
                        DO ib = 1, nsgfb
                           wbcd = wcd*contraction_b(0)%weights(ib, jpgf)
                           DO ia = 1, nsgfa
                              weight = wbcd*contraction_a(0)%weights(ia, ipgf)
                              primitive_integrals(ia, ib, ic, id, 1:3) = &
                                 primitive_integrals(ia, ib, ic, id, 1:3) + weight*all_s(1:3)
                              primitive_integrals(ia, ib, ic, id, 7:12) = &
                                 primitive_integrals(ia, ib, ic, id, 7:12) + weight*all_s(4:9)
                           END DO
                        END DO
                     END DO
                  END DO
               END IF
               CYCLE
            END IF
            IF (hermite .AND. direct_force) THEN
               neris_tmp = neris_tmp + 12_int_8*nproducts*PRODUCT(ncart)
               CYCLE
            END IF
            IF (.NOT. force_integrals_ready) THEN
               primitive_integrals = 0.0_dp
               force_integrals_ready = .TRUE.
            END IF
            batch_virial = use_virial .AND. .NOT. hermite
            IF (batch_virial .AND. .NOT. virial_initialized) THEN
               primitive_integrals_virial = 0.0_dp
               virial_initialized = .TRUE.
            END IF
            s_offset_a = 0
            DO la = la_min, la_max
               s_offset_b = 0
               ncoa = nco(la)
               nsgfla = SIZE(contraction_a(la)%weights, 1)
               nsoa = nso(la)

               DO lb = lb_min, lb_max
                  s_offset_c = 0
                  ncob = nco(lb)
                  nsgflb = SIZE(contraction_b(lb)%weights, 1)
                  nsob = nso(lb)

                  DO lc = lc_min, lc_max
                     s_offset_d = 0
                     ncoc = nco(lc)
                     nsgflc = SIZE(contraction_c(lc)%weights, 1)
                     nsoc = nso(lc)

                     DO ld = ld_min, ld_max
                        ncod = nco(ld)
                        nsgfld = SIZE(contraction_d(ld)%weights, 1)
                        nsod = nso(ld)
                        tmp_max = 0.0_dp
                        tmp_max_virial = 0.0_dp
                        CALL evaluate_deriv_eri(context, &
                                                la, lb, lc, ld, &
                                                ncoa, ncob, ncoc, ncod, &
                                                nsgfa, nsgfb, nsgfc, nsgfd, &
                                                primitive_integrals, &
                                                max_contraction_val, tmp_max, eps_schwarz, neris_tmp, &
                                                s_offset_a, s_offset_b, s_offset_c, s_offset_d, &
                                                nsgfla, nsgflb, nsgflc, nsgfld, nsoa, nsob, nsoc, nsod, &
                                                contraction_a(la)%angular, contraction_b(lb)%angular, &
                                                contraction_c(lc)%angular, contraction_d(ld)%angular, &
                                                contraction_a(la)%weights(:, ipgf), contraction_b(lb)%weights(:, jpgf), &
                                                contraction_c(lc)%weights(:, kpgf), contraction_d(ld)%weights(:, lpgf), &
                                                ede_work, ede_work2, ede_work_forces, &
                                                ede_buffer1, ede_buffer2, batch_virial, &
                                                ede_work_virial, ede_work2_virial, &
                                                primitive_integrals_virial, cell, tmp_max_virial)
                        cart_estimate = MAX(tmp_max, cart_estimate)
                        IF (batch_virial) cart_estimate_virial = MAX(tmp_max_virial, cart_estimate_virial)
                        s_offset_d = s_offset_d + nsod*nsgfld
                     END DO !ld
                     s_offset_c = s_offset_c + nsoc*nsgflc
                  END DO !lc
                  s_offset_b = s_offset_b + nsob*nsgflb
               END DO !lb
               s_offset_a = s_offset_a + nsoa*nsgfla
            END DO !la
         END DO
      END DO

      ! Translation invariance survives the common basis and radial contractions.
      IF (direct_force) THEN
         density_force(4:6) = -(density_force(1:3) + density_force(7:9) + density_force(10:12))
      END IF
      IF (force_integrals_ready .AND. cart_estimate >= eps_schwarz) THEN
         primitive_integrals(:, :, :, :, 4:6) = -(primitive_integrals(:, :, :, :, 1:3) + &
                                                  primitive_integrals(:, :, :, :, 7:9) + &
                                                  primitive_integrals(:, :, :, :, 10:12))
      END IF
      IF (symmetric_strain .AND. use_virial) CALL strain_to_cell_derivative(density_virial, cell)
   END SUBROUTINE forces4

END MODULE four_center_integral_methods
