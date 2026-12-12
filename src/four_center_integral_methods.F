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
   USE four_center_integral_derivatives,ONLY: contract_hermite_bra,&
                                              eri4_hermite_density_type,&
                                              eri4_pair_transform_type,&
                                              prepare_hermite_density,&
                                              prepare_pair_transform,&
                                              select_hermite_density,&
                                              strain_to_cell_derivative
   USE four_center_integral_interface,  ONLY: evaluate_deriv_eri,&
                                              evaluate_eri,&
                                              four_center_integral_context_type,&
                                              hermite_supported,&
                                              prepare_four_center_batch,&
                                              prepare_hermite_batch,&
                                              prepare_hermite_energy_batch
   USE four_center_integral_preparation,ONLY: min_image_gap_sq,&
                                              prepare_eri4_pair
   USE four_center_integral_types,      ONLY: eri4_cell_type,&
                                              eri4_contraction_type,&
                                              eri4_density_type,&
                                              eri4_pgf_image_type,&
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

   PUBLIC :: coulomb4, forces4, min_image_gap_sq, accumulate_eri4_shell, screen_eri4_pair

   PUBLIC :: begin_eri4_quartet

!> \brief Compact storage of the surviving pair images for a single pair of shell sets.
   TYPE :: eri4_geometry_type
      INTEGER(int_8) :: epoch = -1
      REAL(dp) :: bound = 0.0_dp
      INTEGER :: count = 0
      TYPE(eri4_pgf_pair_type), ALLOCATABLE :: pairs(:)
      TYPE(eri4_pgf_image_type), ALLOCATABLE :: images(:)
   END TYPE eri4_geometry_type

!> \brief Thread-local storage for one HFX traversal. Only the basis maps survive a change of atoms.
   TYPE, PUBLIC :: eri4_pair_cache_type
      PRIVATE
      INTEGER :: kinds(4) = 0
      LOGICAL :: reuse(2) = .FALSE.
      TYPE(eri4_hermite_density_type) :: density
      INTEGER(int_8) :: epoch = 0
      TYPE(eri4_geometry_type), ALLOCATABLE :: geometry(:, :, :)
      TYPE(eri4_pair_transform_type), ALLOCATABLE :: maps(:, :, :)
      REAL(dp), ALLOCATABLE :: intermediate(:)
   END TYPE eri4_pair_cache_type

CONTAINS

! **************************************************************************************************
!> \brief Invalidate geometry and density blocks before visiting the sets of a new atomic quartet.
!> \param cache thread-local storage
!> \param kinds ordered atom kinds
!> \param max_set largest number of sets in the basis
!> \param multiple whether each atom pair has more than one candidate set pair
!> \param derivative use four density maps instead of two integral maps
! **************************************************************************************************
   SUBROUTINE begin_eri4_quartet(cache, kinds, max_set, multiple, derivative)
      TYPE(eri4_pair_cache_type), INTENT(INOUT)          :: cache
      INTEGER, INTENT(IN)                                :: kinds(4), max_set
      LOGICAL, INTENT(IN)                                :: multiple(2), derivative

      IF (.NOT. ALLOCATED(cache%geometry)) THEN
         ALLOCATE (cache%geometry(max_set, max_set, 2), cache%maps(max_set, max_set, MERGE(4, 2, derivative)))
      END IF
      ! Reuse is possible only when the opposite pair has multiple sets.
      cache%reuse = multiple(2:1:-1)
      cache%kinds = kinds
      cache%epoch = cache%epoch + 1
   END SUBROUTINE begin_eri4_quartet

! **************************************************************************************************
!> \brief Reuse a screened pair list if the previous partner bound was at least as permissive.
!> \param cache thread-local storage, absent outside native HFX
!> \param sets quartet set indices
!> \param side bra or ket
!> \param reuse whether to retain the list
!> \param list workspace on entry, view of the selected pairs on return
!> \param na first primitive count
!> \param nb second primitive count
!> \param za first exponents
!> \param zb second exponents
!> \param screen pair screening coefficients
!> \param partner partner screening coefficients
!> \param pgf primitive screening data
!> \param radius primitive distribution radii
!> \param log_pmax log density bound
!> \param eps log screening threshold
!> \param ra first center
!> \param rb second center
!> \param n number of active pairs
!> \param cells periodic translations
!> \param nimages scratch image counts
!> \param periodic enable periodic images
!> \param cell simulation cell
! **************************************************************************************************
   SUBROUTINE get_pair_list(cache, sets, side, reuse, list, na, nb, za, zb, screen, partner, pgf, radius, &
                            log_pmax, eps, ra, rb, n, cells, nimages, periodic, cell)
      TYPE(eri4_pair_cache_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: cache
      INTEGER, INTENT(IN), OPTIONAL                      :: sets(4)
      INTEGER, INTENT(IN)                                :: side
      LOGICAL, INTENT(IN)                                :: reuse
      TYPE(eri4_pgf_pair_type), CONTIGUOUS, &
         INTENT(INOUT), POINTER                          :: list(:)
      INTEGER, INTENT(IN)                                :: na, nb
      REAL(dp), INTENT(IN)                               :: za(na), zb(nb), screen(2), partner(2)
      TYPE(eri4_screen_coeff_type), POINTER              :: pgf(:, :), radius(:, :)
      REAL(dp), INTENT(IN)                               :: log_pmax, eps, ra(3), rb(3)
      INTEGER, INTENT(OUT)                               :: n
      TYPE(eri4_cell_type), POINTER                      :: cells(:)
      INTEGER                                            :: nimages(na*nb)
      LOGICAL, INTENT(IN)                                :: periodic
      TYPE(cell_type), POINTER                           :: cell

      INTEGER                                            :: first, i, last, total
      TYPE(eri4_geometry_type), POINTER                  :: slot

      NULLIFY (slot)
      IF (reuse) THEN
         IF (cache%reuse(side)) slot => cache%geometry(sets(2*side - 1), sets(2*side), side)
      END IF
      IF (ASSOCIATED(slot)) THEN
         IF (slot%epoch == cache%epoch .AND. slot%bound >= partner(2) + log_pmax) THEN
            n = slot%count
            IF (n > 0) list => slot%pairs
            RETURN
         END IF
      END IF
      CALL build_pair_list_pgf(na, nb, list, za, zb, screen, partner, pgf, radius, log_pmax, eps, &
                               ra, rb, n, cells, nimages, periodic, cell)
      IF (.NOT. ASSOCIATED(slot)) RETURN
      slot%epoch = cache%epoch
      slot%bound = partner(2) + log_pmax
      slot%count = n
      IF (n == 0) RETURN
      ! Pack just the surviving images across all primitives in this set pair.
      total = SUM(list(:n)%nimages)
      IF (ALLOCATED(slot%pairs)) THEN
         IF (SIZE(slot%pairs) < n) DEALLOCATE (slot%pairs)
      END IF
      IF (ALLOCATED(slot%images)) THEN
         IF (SIZE(slot%images) < total) DEALLOCATE (slot%images)
      END IF
      IF (.NOT. ALLOCATED(slot%pairs)) ALLOCATE (slot%pairs(n))
      IF (.NOT. ALLOCATED(slot%images)) ALLOCATE (slot%images(total))
      first = 1
      DO i = 1, n
         last = first + list(i)%nimages - 1
         slot%pairs(i) = list(i)
         slot%pairs(i)%image_list => slot%images(first:last)
         slot%images(first:last) = list(i)%image_list(:list(i)%nimages)
         first = last + 1
      END DO
      list => slot%pairs
   END SUBROUTINE get_pair_list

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
      LOGICAL                                            :: keep
      REAL(dp)                                           :: AB(3), im_B(3), min_img_delta, rab2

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
               ASSOCIATE (pair => list(element_counter), n => nimages(element_counter))
                  CALL screen_eri4_pair(ra, im_B, rab2, ipgf, jpgf, zeta(ipgf), zetb(jpgf), pgf(jpgf, ipgf)%x, &
                                        R_pgf(jpgf, ipgf)%x, screen2(2), log10_pmax, log10_eps_schwarz, &
                                        pair, pair%image_list(n + 1), keep)
                  IF (keep) n = n + 1
               END ASSOCIATE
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
!> \brief Screen one primitive pair image and prepare the retained Gaussian product.
!> \param ra first center
!> \param rb second center in the selected image
!> \param rab2 squared center distance
!> \param ipgf first primitive index
!> \param jpgf second primitive index
!> \param zeta first Gaussian exponent
!> \param zetb second Gaussian exponent
!> \param screen primitive-pair screening coefficients
!> \param radius coefficients for the pair-distribution radius
!> \param partner maximum screening intercept of a partner shell pair
!> \param log_pmax logarithm of the density bound
!> \param eps logarithmic screening threshold
!> \param pair exponent data for a retained pair
!> \param image geometry and screening data for a retained image
!> \param keep true when the pair image passes screening
! **************************************************************************************************
   SUBROUTINE screen_eri4_pair(ra, rb, rab2, ipgf, jpgf, zeta, zetb, screen, radius, partner, log_pmax, eps, pair, image, keep)
      REAL(dp), INTENT(IN)                               :: ra(3), rb(3), rab2
      INTEGER, INTENT(IN)                                :: ipgf, jpgf
      REAL(dp), INTENT(IN)                               :: zeta, zetb, screen(2), radius(2), &
                                                            partner, log_pmax, eps
      TYPE(eri4_pgf_pair_type), INTENT(INOUT)            :: pair
      TYPE(eri4_pgf_image_type), INTENT(INOUT)           :: image
      LOGICAL, INTENT(OUT)                               :: keep

      REAL(dp)                                           :: pgf_max

      pgf_max = screen(1)*rab2 + screen(2)
      keep = pgf_max + partner + log_pmax >= eps
      IF (.NOT. keep) RETURN
      pair%ipgf = ipgf
      pair%jpgf = jpgf
      CALL prepare_eri4_pair(ra, rb, zeta, zetb, rab2, pair, image)
      image%pgf_max = pgf_max
      image%R = MAX(0.0_dp, radius(1)*rab2 + radius(2))
   END SUBROUTINE screen_eri4_pair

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
!> \param cache native HFX pair cache, initialized only for Hermite energy
!> \param sets quartet set indices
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
                       nimages, do_periodic, cache, sets)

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
      TYPE(eri4_pgf_pair_type), DIMENSION(*), TARGET     :: pgf_list_ij, pgf_list_kl
      TYPE(eri4_contraction_type), INTENT(IN)            :: contraction_a(0:), contraction_b(0:), &
                                                            contraction_c(0:), contraction_d(0:)
      REAL(dp), DIMENSION(*)                             :: ee_work2, ee_buffer1, ee_buffer2
      INTEGER, DIMENSION(*)                              :: nimages
      LOGICAL, INTENT(IN)                                :: do_periodic
      TYPE(eri4_pair_cache_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: cache
      INTEGER, INTENT(IN), OPTIONAL                      :: sets(4)

      INTEGER                                            :: list_ij, list_kl, lmax(4), lmin(4), &
                                                            max_l, ncart, nelements_ij, &
                                                            nelements_kl, nproducts
      LOGICAL                                            :: hermite, started
      TYPE(eri4_pgf_pair_type), CONTIGUOUS, POINTER      :: bra(:), ket(:)

      cart_estimate = 0.0_dp
      neris_tmp = 0
      primitive_integrals = 0.0_dp

      lmin = [la_min, lb_min, lc_min, ld_min]
      lmax = [la_max, lb_max, lc_max, ld_max]
      max_l = SUM(lmax)
      hermite = PRESENT(cache) .AND. PRESENT(sets) .AND. hermite_supported(lmax, potential_parameter%potential_type)
      bra => pgf_list_ij(:npgfa*npgfb)
      ket => pgf_list_kl(:npgfc*npgfd)
      CALL get_pair_list(cache, sets, 1, hermite, bra, npgfa, npgfb, zeta, zetb, screen1, screen2, &
                         pgf1, R1_pgf, log10_pmax, log10_eps_schwarz, ra, rb, &
                         nelements_ij, &
                         neighbor_cells, nimages, do_periodic, cell)
      IF (nelements_ij == 0) RETURN
      CALL get_pair_list(cache, sets, 2, hermite, ket, npgfc, npgfd, zetc, zetd, screen2, screen1, &
                         pgf2, R2_pgf, log10_pmax, log10_eps_schwarz, rc, rd, &
                         nelements_kl, &
                         neighbor_cells, nimages, do_periodic, cell)
      IF (nelements_kl == 0) RETURN

      IF (hermite) THEN
         ncart = PRODUCT(ncoset(lmax) - ncoset(lmin - 1))
         CALL prepare_pair_transform(cache%maps(sets(1), sets(2), 1), cache%kinds(1:2), lmin(1:2), lmax(1:2), &
                                     [npgfa, npgfb], [nsgfa, nsgfb], contraction_a, contraction_b)
         CALL prepare_pair_transform(cache%maps(sets(3), sets(4), 2), cache%kinds(3:4), lmin(3:4), lmax(3:4), &
                                     [npgfc, npgfd], [nsgfc, nsgfd], contraction_c, contraction_d)
      END IF
      DO list_ij = 1, nelements_ij
         started = .FALSE.
         DO list_kl = 1, nelements_kl
            CALL prepare_four_center_batch(context, bra(list_ij), ket(list_kl), &
                                           nproducts, log10_pmax, log10_eps_schwarz, neighbor_cells, cell, &
                                           potential_parameter, max_l, do_periodic, group_images=.TRUE., &
                                           force_image_groups=hermite)
            IF (nproducts == 0) CYCLE
            IF (hermite) THEN
               neris_tmp = neris_tmp + INT(nproducts, int_8)*ncart
               CALL prepare_hermite_energy_batch(context, lmin, lmax, cache%maps(sets(3), sets(4), 2), &
                                                 [ket(list_kl)%ipgf, ket(list_kl)%jpgf], max_contraction_val, eps_schwarz, &
                                                 cart_estimate, cache%intermediate, started)
            ELSE
               CALL accumulate_eri4_shell(context, lmin, lmax, primitive_integrals, &
                                          contraction_a, contraction_b, contraction_c, contraction_d, &
                                          bra(list_ij), ket(list_kl), max_contraction_val, eps_schwarz, &
                                          cart_estimate, neris_tmp, ee_work2, ee_buffer1, ee_buffer2)
            END IF
         END DO
         IF (started) THEN
            CALL contract_hermite_bra(cache%maps(sets(1), sets(2), 1), [bra(list_ij)%ipgf, bra(list_ij)%jpgf], &
                                      nsgfc*nsgfd, cache%intermediate, primitive_integrals)
         END IF
      END DO
   END SUBROUTINE coulomb4

! **************************************************************************************************
!> \brief Accumulate a prepared quartet over the angular momenta of four shell sets.
!> \param context thread-local backend workspace
!> \param lmin lowest angular momentum on each center, in A,B,C,D order
!> \param lmax highest angular momentum on each center
!> \param primitive_integrals accumulated spherical shell quartet
!> \param contraction_a angular transforms and radial weights on A
!> \param contraction_b angular transforms and radial weights on B
!> \param contraction_c angular transforms and radial weights on C
!> \param contraction_d angular transforms and radial weights on D
!> \param bra primitive pair identifying the radial weights on A and B
!> \param ket primitive pair identifying the radial weights on C and D
!> \param max_contraction_val Cartesian-to-spherical contraction bound
!> \param eps_schwarz screening threshold
!> \param cart_estimate largest weighted Cartesian estimate encountered
!> \param neris_tmp Cartesian integral counter
!> \param ee_work2 thread-local contraction workspace
!> \param ee_buffer1 thread-local Cartesian integral buffer
!> \param ee_buffer2 thread-local contraction buffer
! **************************************************************************************************
   SUBROUTINE accumulate_eri4_shell(context, lmin, lmax, primitive_integrals, &
                                    contraction_a, contraction_b, contraction_c, contraction_d, bra, ket, &
                                    max_contraction_val, eps_schwarz, cart_estimate, neris_tmp, ee_work2, ee_buffer1, ee_buffer2)
      TYPE(four_center_integral_context_type), &
         INTENT(INOUT)                                   :: context
      INTEGER, INTENT(IN)                                :: lmin(4), lmax(4)
      REAL(dp), CONTIGUOUS, INTENT(INOUT) :: primitive_integrals(:, :, :, :)
      TYPE(eri4_contraction_type), INTENT(IN)            :: contraction_a(0:), contraction_b(0:), &
                                                            contraction_c(0:), contraction_d(0:)
      TYPE(eri4_pgf_pair_type), INTENT(IN)               :: bra, ket
      REAL(dp), INTENT(IN)                               :: max_contraction_val, eps_schwarz
      REAL(dp), INTENT(INOUT)                            :: cart_estimate
      INTEGER(int_8), INTENT(INOUT)                      :: neris_tmp
      REAL(dp), INTENT(INOUT)                            :: ee_work2(*), ee_buffer1(*), ee_buffer2(*)

      INTEGER :: la, lb, lc, ld, ncoa, ncob, ncoc, ncod, nsgf(4), nsgfla, nsgflb, nsgflc, nsgfld, &
         nsoa, nsob, nsoc, nsod, s_offset_a, s_offset_b, s_offset_c, s_offset_d
      REAL(dp)                                           :: tmp_max

      nsgf = SHAPE(primitive_integrals)
      s_offset_a = 0
      DO la = lmin(1), lmax(1)
         s_offset_b = 0
         ncoa = nco(la)
         nsgfla = SIZE(contraction_a(la)%weights, 1)
         nsoa = nso(la)

         DO lb = lmin(2), lmax(2)
            s_offset_c = 0
            ncob = nco(lb)
            nsgflb = SIZE(contraction_b(lb)%weights, 1)
            nsob = nso(lb)

            DO lc = lmin(3), lmax(3)
               s_offset_d = 0
               ncoc = nco(lc)
               nsgflc = SIZE(contraction_c(lc)%weights, 1)
               nsoc = nso(lc)

               DO ld = lmin(4), lmax(4)
                  ncod = nco(ld)
                  nsgfld = SIZE(contraction_d(ld)%weights, 1)
                  nsod = nso(ld)

                  tmp_max = 0.0_dp
                  CALL evaluate_eri(context, &
                                    la, lb, lc, ld, &
                                    ncoa, ncob, ncoc, ncod, &
                                    nsgf(1), nsgf(2), nsgf(3), nsgf(4), &
                                    primitive_integrals, &
                                    max_contraction_val, tmp_max, eps_schwarz, &
                                    neris_tmp, &
                                    s_offset_a, s_offset_b, s_offset_c, s_offset_d, &
                                    nsgfla, nsgflb, nsgflc, nsgfld, nsoa, nsob, nsoc, nsod, &
                                    contraction_a(la)%angular, contraction_b(lb)%angular, &
                                    contraction_c(lc)%angular, contraction_d(ld)%angular, &
                                    contraction_a(la)%weights(:, bra%ipgf), contraction_b(lb)%weights(:, bra%jpgf), &
                                    contraction_c(lc)%weights(:, ket%ipgf), contraction_d(ld)%weights(:, ket%jpgf), &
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
   END SUBROUTINE accumulate_eri4_shell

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
!> \param cart_estimate_virial maximum uncontracted Libint cell derivative
!> \param density AO exchange density
!> \param exchange_factor exchange and quartet symmetry coefficient
!> \param density_virial cell derivative already contracted with the exchange density
!> \param direct_force contract Hermite forces with the density when AO force storage is unnecessary
!> \param density_force force already contracted with the exchange density
!> \param cache thread-local pair cache
!> \param sets quartet set indices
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
                      cart_estimate_virial, density, exchange_factor, density_virial, direct_force, density_force, &
                      cache, sets)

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
      TYPE(eri4_pgf_pair_type), DIMENSION(*), TARGET     :: pgf_list_ij, pgf_list_kl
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
      TYPE(eri4_pair_cache_type), INTENT(INOUT), TARGET  :: cache
      INTEGER, INTENT(IN)                                :: sets(4)

      INTEGER :: ipgf, jpgf, kpgf, la, lb, lc, ld, list_ij, list_kl, lower(4), lpgf, m_max, &
         ncart(4), ncoa, ncob, ncoc, ncod, nelements_ij, nelements_kl, nproducts, nsgfla, nsgflb, &
         nsgflc, nsgfld, nsoa, nsob, nsoc, nsod, s_offset_a, s_offset_b, s_offset_c, s_offset_d, &
         upper(4)
      LOGICAL                                            :: density_ready, symmetric_strain, &
                                                            virial_initialized
      REAL(dp)                                           :: all_s(15), primitive_budget, tmp_max, &
                                                            tmp_max_virial, virial_budget, weight
      TYPE(eri4_pgf_pair_type), CONTIGUOUS, POINTER      :: bra(:), ket(:)

      density_virial = 0.0_dp
      density_force = 0.0_dp
      density_ready = .FALSE.
      virial_initialized = .FALSE.
      lower = [la_min, lb_min, lc_min, ld_min]
      upper = [la_max, lb_max, lc_max, ld_max]
      m_max = SUM(upper) + 1
      ncart = ncoset(upper) - ncoset(lower - 1)
      symmetric_strain = direct_force .AND. ALL(upper == 0)
      cart_estimate = 0.0_dp
      IF (.NOT. direct_force) primitive_integrals = 0.0_dp
      IF (use_virial) cart_estimate_virial = 0.0_dp
      neris_tmp = 0_int_8

      bra => pgf_list_ij(:npgfa*npgfb)
      ket => pgf_list_kl(:npgfc*npgfd)
      CALL get_pair_list(cache, sets, 1, direct_force, bra, npgfa, npgfb, zeta, zetb, screen1, screen2, &
                         pgf1, R1_pgf, log10_pmax, log10_eps_schwarz, ra, rb, &
                         nelements_ij, &
                         neighbor_cells, nimages, do_periodic, cell)
      IF (nelements_ij == 0) RETURN
      CALL get_pair_list(cache, sets, 2, direct_force, ket, npgfc, npgfd, zetc, zetd, screen2, screen1, &
                         pgf2, R2_pgf, log10_pmax, log10_eps_schwarz, rc, rd, &
                         nelements_kl, &
                         neighbor_cells, nimages, do_periodic, cell)
      IF (nelements_kl == 0) RETURN

      ! Share the shell-quartet error budget among all candidate primitive quartets.
      ! The cell matrix factor bounds conversion from cell derivatives to virial components.
      primitive_budget = MAX(0.0_dp, eps_schwarz)/(REAL(nelements_ij, dp)*REAL(nelements_kl, dp))
      virial_budget = 0.0_dp
      IF (use_virial) THEN
         virial_budget = primitive_budget/MAXVAL(SUM(ABS(cell%hmat), DIM=2))
      END IF

      DO list_ij = 1, nelements_ij
         ipgf = bra(list_ij)%ipgf
         jpgf = bra(list_ij)%jpgf

         DO list_kl = 1, nelements_kl
            kpgf = ket(list_kl)%ipgf
            lpgf = ket(list_kl)%jpgf

            ! Libint's grouped kernels omit the per-image coordinates needed for stress.
            CALL prepare_four_center_batch(context, bra(list_ij), ket(list_kl), nproducts, &
                                           log10_pmax, log10_eps_schwarz, neighbor_cells, cell, &
                                           potential_parameter, m_max, do_periodic, &
                                           group_images=.NOT. use_virial, force_image_groups=direct_force)
            IF (nproducts == 0) CYCLE
            IF (direct_force) THEN
               IF (.NOT. density_ready) THEN
                  CALL prepare_hermite_density(cache%density, density, exchange_factor, lower, upper, &
                                               [npgfa, npgfb, npgfc, npgfd], [nsgfa, nsgfb, nsgfc, nsgfd], &
                                               contraction_a, contraction_b, contraction_c, contraction_d, &
                                               cache%maps, cache%epoch, cache%kinds, sets)
                  density_ready = .TRUE.
               END IF
               neris_tmp = neris_tmp + 12_int_8*nproducts*PRODUCT(ncart)
               CALL select_hermite_density(cache%density, [ipgf, jpgf, kpgf, lpgf], ncart, &
                                           primitive_budget, virial_budget, weight)
               CALL prepare_hermite_batch(context, lower, upper, symmetric_strain, cell, use_virial, &
                                          cache%density, density_virial, all_s, density_force)
               IF (symmetric_strain) THEN
                  ! Bound all four centers, including B recovered by translation invariance.
                  tmp_max = MAX(MAXVAL(ABS(all_s(:9))), MAXVAL(ABS(all_s(1:3) + all_s(4:6) + all_s(7:9))))
                  IF (ABS(weight)*tmp_max*(1.0_dp + 1.0E-12_dp) > primitive_budget) THEN
                     density_force(1:3) = density_force(1:3) + weight*all_s(1:3)
                     density_force(7:12) = density_force(7:12) + weight*all_s(4:9)
                  END IF
                  IF (use_virial) THEN
                     ! The symmetric strain already bounds the final virial.
                     IF (ABS(weight)*MAXVAL(ABS(all_s(10:15))) > primitive_budget) THEN
                        density_virial(:, 1) = density_virial(:, 1) + weight*all_s(10:12)
                        density_virial(2:3, 2) = density_virial(2:3, 2) + weight*all_s(13:14)
                        density_virial(3, 3) = density_virial(3, 3) + weight*all_s(15)
                     END IF
                  END IF
               END IF
               CYCLE
            END IF
            IF (use_virial .AND. .NOT. virial_initialized) THEN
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
                                                ede_buffer1, ede_buffer2, use_virial, &
                                                ede_work_virial, ede_work2_virial, &
                                                primitive_integrals_virial, cell, tmp_max_virial)
                        cart_estimate = MAX(tmp_max, cart_estimate)
                        IF (use_virial) cart_estimate_virial = MAX(tmp_max_virial, cart_estimate_virial)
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
         IF (symmetric_strain .AND. use_virial) CALL strain_to_cell_derivative(density_virial, cell)
      ELSE IF (cart_estimate >= eps_schwarz) THEN
         primitive_integrals(:, :, :, :, 4:6) = -(primitive_integrals(:, :, :, :, 1:3) + &
                                                  primitive_integrals(:, :, :, :, 7:9) + &
                                                  primitive_integrals(:, :, :, :, 10:12))
      END IF
   END SUBROUTINE forces4

END MODULE four_center_integral_methods
