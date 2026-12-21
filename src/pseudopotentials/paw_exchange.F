!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Valence transition products and frozen-core exact exchange for scalar PAW.
! **************************************************************************************************
MODULE paw_exchange
   USE cp_array_sort,                   ONLY: cp_1d_r_sort
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE kinds,                           ONLY: dp
   USE mathconstants,                   ONLY: fourpi,&
                                              pi
   USE message_passing,                 ONLY: mp_comm_type
   USE paw_core_kinetic,                ONLY: paw_core_kinetic_build_ae
   USE paw_onecenter,                   ONLY: paw_radial_coulomb
   USE paw_types,                       ONLY: paw_core_exchange_type
   USE splines,                         ONLY: spline3ders
   USE upf_projector_integrals,         ONLY: upf_projector_angular_init,&
                                              upf_projector_product_gaunt,&
                                              upf_projector_type
   USE upf_types,                       ONLY: atom_upfpot_type
   USE uspp_augmentation,               ONLY: uspp_augmentation_init,&
                                              uspp_augmentation_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: paw_core_exchange_prepare, paw_valence_augmentation_init

CONTAINS

! **************************************************************************************************
!> \brief Original AE-minus-PS valence products for reconstructed PAW transition integrals.
!>        The UPF compensation Q is not a valence transition density. Factor through the
!>        supplied wave differences to preserve their exact zero suffix without cancellation.
!>        Retain the full original radial mesh and its quadrature weights. No core term is added.
!> \param pot Original scalar PAW data with projector-indexed full AE/PS wave pairs.
!> \param projectors Native radial and magnetic projector ordering.
!> \param augmentation Derived valence product cache, independent of the compensation Q cache.
! **************************************************************************************************
   SUBROUTINE paw_valence_augmentation_init(pot, projectors, augmentation)
      TYPE(atom_upfpot_type), INTENT(IN)                 :: pot
      TYPE(upf_projector_type), INTENT(IN)               :: projectors
      TYPE(uspp_augmentation_type), INTENT(OUT)          :: augmentation

      INTEGER                                            :: i, j, l, n, nb, pair
      REAL(dp), ALLOCATABLE                              :: delta(:, :), PRODUCT(:)
      TYPE(atom_upfpot_type)                             :: radial

      CPASSERT(pot%is_paw .AND. .NOT. pot%has_so)
      CPASSERT(ALLOCATED(pot%paw))
      CPASSERT(ALLOCATED(pot%paw%ae_wfc) .AND. ALLOCATED(pot%paw%ps_wfc))
      n = SIZE(pot%r)
      nb = pot%number_of_proj
      CPASSERT(ALL(SHAPE(pot%paw%ae_wfc) == [n, nb]))
      CPASSERT(ALL(SHAPE(pot%paw%ps_wfc) == [n, nb]))
      CPASSERT(ALL(pot%paw%angular_momenta == pot%lbeta))
      CPASSERT(ALL(ieee_is_finite(pot%paw%ae_wfc)))
      CPASSERT(ALL(ieee_is_finite(pot%paw%ps_wfc)))
      radial%number_of_proj = nb
      ALLOCATE (radial%r, SOURCE=pot%r)
      ALLOCATE (radial%rab, SOURCE=pot%rab)
      ALLOCATE (radial%lbeta, SOURCE=pot%lbeta)
      ALLOCATE (radial%qijl(n, nb*(nb + 1)/2, 0:2*MAXVAL(pot%lbeta)), SOURCE=0.0_dp)
      ALLOCATE (delta(n, nb), PRODUCT(n))
      delta(:, :) = pot%paw%ae_wfc - pot%paw%ps_wfc
      DO j = 1, nb
         DO i = 1, j
            pair = j*(j - 1)/2 + i
            PRODUCT(:) = delta(:, i)*delta(:, j) + &
                         delta(:, i)*pot%paw%ps_wfc(:, j) + pot%paw%ps_wfc(:, i)*delta(:, j)
            DO l = ABS(pot%lbeta(i) - pot%lbeta(j)), pot%lbeta(i) + pot%lbeta(j), 2
               radial%qijl(:, pair, l) = product
            END DO
         END DO
      END DO
      CALL uspp_augmentation_init(radial, projectors, augmentation)
   END SUBROUTINE paw_valence_augmentation_init

! **************************************************************************************************
!> \brief Prepare unit-fraction core exchange using an original UPF dataset and interaction.
!> \param pot Original scalar PAW data with complete core orbitals.
!> \param projectors Original valence magnetic ordering.
!> \param interactions Cached core exchange for this dataset, independent of geometry and basis.
!> \param cache_index Entry for the requested interaction, including unavailable-data diagnostics.
!> \param cutoff_radius Optional real-space truncation radius in bohr.
!> \param omega Optional inverse erfc screening length. With neither argument use Coulomb.
!> \param comm Optional communicator sharing the screened radial quadrature.
! **************************************************************************************************
   SUBROUTINE paw_core_exchange_prepare(pot, projectors, interactions, cache_index, cutoff_radius, omega, comm)
      TYPE(atom_upfpot_type), INTENT(IN)                 :: pot
      TYPE(upf_projector_type), INTENT(IN)               :: projectors
      TYPE(paw_core_exchange_type), ALLOCATABLE, &
         INTENT(INOUT)                                   :: interactions(:)
      INTEGER, INTENT(OUT)                               :: cache_index
      REAL(dp), INTENT(IN), OPTIONAL                     :: cutoff_radius, omega
      CLASS(mp_comm_type), INTENT(IN), OPTIONAL          :: comm

      INTEGER                                            :: i, n
      REAL(dp)                                           :: cutoff, screening
      TYPE(paw_core_exchange_type), ALLOCATABLE          :: extended(:)

      CPASSERT(.NOT. (PRESENT(cutoff_radius) .AND. PRESENT(omega)))
      cutoff = -1.0_dp
      screening = -1.0_dp
      IF (PRESENT(cutoff_radius)) THEN
         CPASSERT(ieee_is_finite(cutoff_radius) .AND. cutoff_radius >= 0.0_dp)
         cutoff = cutoff_radius
      END IF
      IF (PRESENT(omega)) THEN
         CPASSERT(ieee_is_finite(omega) .AND. omega >= 0.0_dp)
         screening = omega
      END IF
      n = 0
      IF (ALLOCATED(interactions)) THEN
         n = SIZE(interactions)
         DO i = 1, n
            IF (interactions(i)%cutoff_radius /= cutoff .OR. interactions(i)%omega /= screening) CYCLE
            cache_index = i
            RETURN
         END DO
      END IF
      ALLOCATE (extended(n + 1))
      IF (n > 0) extended(:n) = interactions
      CALL paw_core_exchange_build(pot, projectors, projectors%nproj, extended(n + 1), cutoff_radius, omega, comm)
      CALL MOVE_ALLOC(extended, interactions)
      cache_index = n + 1
   END SUBROUTINE paw_core_exchange_prepare

! **************************************************************************************************
!> \brief Build a unit-fraction AE core-valence matrix and core-core energy from original orbitals.
!> \param pot Original scalar PAW data, without fitted orbitals or shortened tails.
!> \param projectors Original valence magnetic ordering.
!> \param nproj Number of valence magnetic projectors.
!> \param core Prepared data or an explicit unavailable-data reason.
!> \param cutoff_radius Optional truncated interaction; absence selects Coulomb.
!> \param omega ...
!> \param comm Optional communicator sharing the screened radial quadrature.
! **************************************************************************************************
   SUBROUTINE paw_core_exchange_build(pot, projectors, nproj, core, cutoff_radius, omega, comm)
      TYPE(atom_upfpot_type), INTENT(IN)                 :: pot
      TYPE(upf_projector_type), INTENT(IN)               :: projectors
      INTEGER, INTENT(IN)                                :: nproj
      TYPE(paw_core_exchange_type), INTENT(OUT)          :: core
      REAL(dp), INTENT(IN), OPTIONAL                     :: cutoff_radius, omega
      CLASS(mp_comm_type), INTENT(IN), OPTIONAL          :: comm

      INTEGER                                            :: c, d, first_c, first_d, i, j, l, lc, ld, &
                                                            lm, nb, nr, nshell, p, q, shell, t
      INTEGER, ALLOCATABLE                               :: angular(:), selected(:), shells(:)
      LOGICAL                                            :: available
      REAL(dp)                                           :: angular_factor, core_fraction, &
                                                            multiplicity, scalar_coulomb(1, 1)
      REAL(dp), ALLOCATABLE                              :: coulomb(:, :), gaunt(:, :, :), &
                                                            products(:, :), scalar_product(:, :), &
                                                            tau_ae(:)
      TYPE(upf_projector_type)                           :: combined

      CPASSERT(nproj == projectors%nproj)
      core%initialized = .TRUE.
      core%available = .FALSE.
      core%energy = 0.0_dp
      CPASSERT(.NOT. (PRESENT(cutoff_radius) .AND. PRESENT(omega)))
      IF (PRESENT(cutoff_radius)) core%cutoff_radius = cutoff_radius
      IF (PRESENT(omega)) core%omega = omega
      CALL paw_core_kinetic_build_ae(pot, tau_ae, available, core%reason, selected)
      IF (.NOT. available) RETURN
      DEALLOCATE (tau_ae)
      ALLOCATE (core%matrix(nproj, nproj), SOURCE=0.0_dp)
      nshell = COUNT(selected > 0)
      IF (nshell == 0) THEN
         core%available = .TRUE.
         core%reason = ''
         RETURN
      END IF
      nb = pot%number_of_proj
      nr = SIZE(pot%r)
      CPASSERT(ALL(pot%lbeta == projectors%lbeta))
      core%reason = 'PAW core exchange requires complete original AE partial waves'
      IF (.NOT. ALLOCATED(pot%paw%ae_wfc)) RETURN
      IF (.NOT. ALL(SHAPE(pot%paw%ae_wfc) == [nr, nb])) RETURN
      IF (.NOT. ALL(ieee_is_finite(pot%paw%ae_wfc))) RETURN
      ALLOCATE (shells(nshell), angular(nb + nshell))
      angular(:nb) = pot%lbeta
      shell = 0
      DO i = 1, SIZE(selected)
         IF (selected(i) == 0) CYCLE
         shell = shell + 1
         shells(shell) = i
         angular(nb + shell) = pot%paw%gipaw_core_orbitals%angular_momenta(i)
      END DO
      CALL upf_projector_angular_init(angular, MAXVAL(angular), combined)
      CALL upf_projector_product_gaunt(combined, gaunt)
      CPASSERT(ALL(combined%radial_index(:nproj) == projectors%radial_index))
      CPASSERT(ALL(combined%angular_index(:nproj) == projectors%angular_index))
      ALLOCATE (products(nr, nb), coulomb(nb, nb), scalar_product(nr, 1))
      first_c = nproj + 1
      DO shell = 1, nshell
         i = shells(shell)
         lc = angular(nb + shell)
         core_fraction = REAL(selected(i), dp)/REAL(2*(2*lc + 1), dp)
         ! Each closed-core magnetic state has this occupation in either spin.
         DO l = 0, MAXVAL(pot%lbeta) + lc
            products = 0.0_dp
            DO j = 1, nb
               IF (l < ABS(pot%lbeta(j) - lc) .OR. l > pot%lbeta(j) + lc) CYCLE
               IF (MODULO(l + pot%lbeta(j) + lc, 2) /= 0) CYCLE
               products(:, j) = pot%paw%ae_wfc(:, j)*pot%paw%gipaw_core_orbitals%wfc(:, i)
            END DO
            IF (.NOT. ANY(products /= 0.0_dp)) CYCLE
            CALL paw_core_radial_integral(pot%r, products, l, coulomb, cutoff_radius, omega, comm)
            DO q = 1, nproj
               DO p = 1, q
                  angular_factor = 0.0_dp
                  DO c = first_c, first_c + 2*lc
                     DO lm = l*l + 1, (l + 1)**2
                        angular_factor = angular_factor + gaunt(p, c, lm)*gaunt(q, c, lm)
                     END DO
                  END DO
                  core%matrix(p, q) = core%matrix(p, q) - &
                                      core_fraction*angular_factor*coulomb(projectors%radial_index(p), projectors%radial_index(q))
               END DO
            END DO
         END DO
         first_d = nproj + 1
         DO t = 1, shell
            j = shells(t)
            ld = angular(nb + t)
            ! Two physical spins cancel the exchange energy factor 1/2.
            ! The off-diagonal shell pair occurs in both ordered summations.
            multiplicity = MERGE(1.0_dp, 2.0_dp, t == shell)*core_fraction* &
                           REAL(selected(j), dp)/REAL(2*(2*ld + 1), dp)
            scalar_product(:, 1) = pot%paw%gipaw_core_orbitals%wfc(:, i)* &
                                   pot%paw%gipaw_core_orbitals%wfc(:, j)
            DO l = ABS(lc - ld), lc + ld, 2
               CALL paw_core_radial_integral(pot%r, scalar_product, l, scalar_coulomb, cutoff_radius, omega, comm)
               angular_factor = 0.0_dp
               DO d = first_d, first_d + 2*ld
                  DO c = first_c, first_c + 2*lc
                     DO lm = l*l + 1, (l + 1)**2
                        angular_factor = angular_factor + gaunt(c, d, lm)**2
                     END DO
                  END DO
               END DO
               core%energy = core%energy - &
                             multiplicity*angular_factor*scalar_coulomb(1, 1)
            END DO
            first_d = first_d + 2*ld + 1
         END DO
         first_c = first_c + 2*lc + 1
      END DO
      DO q = 1, nproj
         DO p = q + 1, nproj
            core%matrix(p, q) = core%matrix(q, p)
         END DO
      END DO
      core%reason = 'Nonfinite original-data PAW core exchange integral'
      IF (.NOT. ALL(ieee_is_finite(core%matrix))) RETURN
      IF (.NOT. ieee_is_finite(core%energy)) RETURN
      core%available = .TRUE.
      core%reason = ''
   END SUBROUTINE paw_core_exchange_build

! **************************************************************************************************
!> \brief Select the original-data radial core interaction.
!> \param r Complete supplied radial mesh.
!> \param products Original orbital products, including r**2.
!> \param l Angular momentum.
!> \param integral Symmetric bilinear matrix.
!> \param cutoff_radius Optional truncated interaction; absence selects Coulomb.
!> \param omega ...
!> \param comm Optional communicator sharing the screened radial quadrature.
! **************************************************************************************************
   SUBROUTINE paw_core_radial_integral(r, products, l, integral, cutoff_radius, omega, comm)
      REAL(dp), INTENT(IN)                               :: r(:), products(:, :)
      INTEGER, INTENT(IN)                                :: l
      REAL(dp), INTENT(OUT)                              :: integral(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: cutoff_radius, omega
      CLASS(mp_comm_type), INTENT(IN), OPTIONAL          :: comm

      CPASSERT(.NOT. (PRESENT(cutoff_radius) .AND. PRESENT(omega)))
      IF (PRESENT(omega)) THEN
         CALL paw_radial_short(r, products, l, omega, integral, comm)
      ELSE IF (PRESENT(cutoff_radius)) THEN
         CALL paw_radial_truncated(r, products, l, cutoff_radius, integral)
      ELSE
         CALL paw_radial_coulomb(r, products, l, integral)
      END IF
   END SUBROUTINE paw_core_radial_integral

! **************************************************************************************************
!> \brief Radial bilinear form for Theta(Rc-|r-s|)/|r-s| on the complete original mesh.
!>        The angular coefficient is integrated in the interpoint distance u. Its integrand
!>        is a polynomial of degree 2*l, so l+1 Gauss nodes suffice without a fixed angular cap.
!>        Radial triangles and the surfaces r+s=Rc and |r-s|=Rc are resolved separately.
!>        Cubic interpolation knots crossed by these surfaces also split the outer panels.
!> \param r Increasing nonnegative coordinates; channels vanish outside the supplied mesh.
!> \param products Radial channels including r**2, without quadrature weights.
!> \param l Angular momentum.
!> \param cutoff_radius Fixed physical radius in bohr, with zero selecting a zero interaction.
!> \param integral Symmetric matrix including 4*pi/(2*l+1), without the energy factor 1/2.
! **************************************************************************************************
   SUBROUTINE paw_radial_truncated(r, products, l, cutoff_radius, integral)
      REAL(dp), INTENT(IN)                               :: r(:), products(:, :)
      INTEGER, INTENT(IN)                                :: l
      REAL(dp), INTENT(IN)                               :: cutoff_radius
      REAL(dp), INTENT(OUT)                              :: integral(:, :)

      REAL(dp), PARAMETER :: nodes(8) = [0.019855071751231884_dp, 0.10166676129318663_dp, &
         0.23723379504183550_dp, 0.40828267875217510_dp, 0.59171732124782490_dp, &
         0.76276620495816450_dp, 0.89833323870681337_dp, 0.98014492824876812_dp], weights(8) = [ &
         0.05061426814518813_dp, 0.11119051722668724_dp, 0.15685332293894364_dp, &
         0.18134189168918099_dp, 0.18134189168918099_dp, 0.15685332293894364_dp, &
         0.11119051722668724_dp, 0.05061426814518813_dp]

      INTEGER                                            :: a, b, i, j, k, n, nc, panel, source_panel
      INTEGER, ALLOCATABLE                               :: order(:)
      REAL(dp)                                           :: factor, full_upper, h, kernel, left, &
                                                            partial_lower, radius, right, &
                                                            source_h, source_left, source_r, &
                                                            source_right, t
      REAL(dp), ALLOCATABLE :: angular_nodes(:), angular_weights(:), c(:, :, :), cumulative(:, :), &
         inner(:), knots(:), sample(:), slopes(:, :), value(:)

      n = SIZE(r)
      nc = SIZE(products, 2)
      CPASSERT(n >= 4 .AND. SIZE(products, 1) == n .AND. l >= 0)
      CPASSERT(ALL(SHAPE(integral) == nc))
      CPASSERT(r(1) >= 0.0_dp .AND. ALL(r(2:) > r(:n - 1)))
      CPASSERT(ieee_is_finite(cutoff_radius) .AND. cutoff_radius >= 0.0_dp)
      integral = 0.0_dp
      IF (cutoff_radius == 0.0_dp) RETURN
      IF (cutoff_radius >= 2.0_dp*r(n)) THEN
         CALL paw_radial_coulomb(r, products, l, integral)
         RETURN
      END IF
      ALLOCATE (slopes(n, nc), c(0:3, nc, n - 1), cumulative(nc, n), inner(nc), sample(nc), value(nc))
      ALLOCATE (knots(3*n + 2), order(3*n + 2), angular_nodes(l + 1), angular_weights(l + 1))
      CALL paw_angular_gauss(angular_nodes, angular_weights)
      DO a = 1, nc
         CALL spline3ders(r, products(:, a), r, dynew=slopes(:, a))
      END DO
      cumulative(:, 1) = 0.0_dp
      DO i = 1, n - 1
         h = r(i + 1) - r(i)
         c(0, :, i) = products(i, :)
         c(1, :, i) = h*slopes(i, :)
         c(2, :, i) = 3.0_dp*(products(i + 1, :) - products(i, :)) - h*(2.0_dp*slopes(i, :) + slopes(i + 1, :))
         c(3, :, i) = 2.0_dp*(products(i, :) - products(i + 1, :)) + h*(slopes(i, :) + slopes(i + 1, :))
         cumulative(:, i + 1) = cumulative(:, i)
         DO k = 1, SIZE(nodes)
            t = nodes(k)
            sample(:) = c(0, :, i) + t*(c(1, :, i) + t*(c(2, :, i) + t*c(3, :, i)))
            cumulative(:, i + 1) = cumulative(:, i + 1) + h*weights(k)*(r(i) + h*t)**l*sample
         END DO
      END DO
      knots(:n) = r
      knots(n + 1:2*n) = r + cutoff_radius
      knots(2*n + 1:3*n) = ABS(r - cutoff_radius)
      knots(3*n + 1:) = [0.5_dp*cutoff_radius, cutoff_radius]
      CALL cp_1d_r_sort(knots, SIZE(knots), order)
      DO panel = 1, SIZE(knots) - 1
         left = knots(panel)
         right = knots(panel + 1)
         IF (right <= left .OR. left < r(1) .OR. right > r(n)) CYCLE
         i = paw_radial_interval(r, left)
         h = r(i + 1) - r(i)
         DO j = 1, SIZE(nodes)
            radius = left + (right - left)*nodes(j)
            t = (radius - r(i))/h
            value(:) = c(0, :, i) + t*(c(1, :, i) + t*(c(2, :, i) + t*c(3, :, i)))
            ! The complete Coulomb triangle below r+s=Rc uses cumulative source moments.
            inner = 0.0_dp
            full_upper = MIN(radius, cutoff_radius - radius)
            IF (full_upper > r(1)) THEN
               source_panel = paw_radial_interval(r, full_upper)
               inner(:) = cumulative(:, source_panel)
               source_h = full_upper - r(source_panel)
               DO k = 1, SIZE(nodes)
                  source_r = r(source_panel) + source_h*nodes(k)
                  t = (source_r - r(source_panel))/(r(source_panel + 1) - r(source_panel))
                  sample(:) = c(0, :, source_panel) + t*(c(1, :, source_panel) + &
                                                         t*(c(2, :, source_panel) + t*c(3, :, source_panel)))
                  inner(:) = inner + source_h*weights(k)*source_r**l*sample
               END DO
               inner(:) = inner/radius**(l + 1)
            END IF
            ! For |r-s|<Rc<r+s, integrate only the resolved partial source panels.
            partial_lower = MAX(r(1), ABS(radius - cutoff_radius))
            IF (partial_lower < radius) THEN
               DO source_panel = paw_radial_interval(r, partial_lower), paw_radial_interval(r, radius)
                  source_left = MAX(r(source_panel), partial_lower)
                  source_right = MIN(r(source_panel + 1), radius)
                  source_h = source_right - source_left
                  IF (source_h <= 0.0_dp) CYCLE
                  DO k = 1, SIZE(nodes)
                     source_r = source_left + source_h*nodes(k)
                     t = (source_r - r(source_panel))/(r(source_panel + 1) - r(source_panel))
                     sample(:) = c(0, :, source_panel) + t*(c(1, :, source_panel) + &
                                                            t*(c(2, :, source_panel) + t*c(3, :, source_panel)))
                     kernel = paw_truncated_multipole(radius, source_r, cutoff_radius, l, angular_nodes, angular_weights)
                     inner(:) = inner + source_h*weights(k)*kernel*sample
                  END DO
               END DO
            END IF
            factor = (right - left)*weights(j)
            DO b = 1, nc
               DO a = 1, b
                  integral(a, b) = integral(a, b) + factor*(value(a)*inner(b) + inner(a)*value(b))
               END DO
            END DO
         END DO
      END DO
      integral = integral*fourpi/REAL(2*l + 1, dp)
      DO b = 1, nc
         DO a = b + 1, nc
            integral(a, b) = integral(b, a)
         END DO
      END DO
   END SUBROUTINE paw_radial_truncated

! **************************************************************************************************
!> \brief Original-mesh bilinear form for erfc(omega*|r-s|)/|r-s|.
!>        Integrate the two radial triangles, including each partial diagonal panel.
!>        Subpanels resolve the screening length; no original orbital tail is shortened.
!> \param r Increasing nonnegative radial coordinates.
!> \param products Radial channels including r**2, without quadrature weights.
!> \param l Angular momentum.
!> \param omega Nonnegative inverse screening length in bohr**-1; zero selects Coulomb.
!> \param integral Symmetric bilinear matrix including 4*pi/(2*l+1).
!> \param comm Optional communicator receiving the full integral on every rank.
! **************************************************************************************************
   SUBROUTINE paw_radial_short(r, products, l, omega, integral, comm)
      REAL(dp), INTENT(IN)                               :: r(:), products(:, :)
      INTEGER, INTENT(IN)                                :: l
      REAL(dp), INTENT(IN)                               :: omega
      REAL(dp), INTENT(OUT)                              :: integral(:, :)
      CLASS(mp_comm_type), INTENT(IN), OPTIONAL          :: comm

      INTEGER                                            :: a, b, chunk, chunks, first_panel, i, j, &
                                                            k, n, nc, nprocs, outer, outers, &
                                                            source_panel
      REAL(dp)                                           :: factor, h, kernel, left, lower, &
                                                            nodes(8), radius, right, source_h, &
                                                            source_left, source_r, source_right, &
                                                            t, weights(8)
      REAL(dp), ALLOCATABLE                              :: angular_nodes(:), angular_weights(:), &
                                                            c(:, :, :), inner(:), sample(:), &
                                                            slopes(:, :), value(:)
      TYPE(mp_comm_type)                                 :: radial_comm

      n = SIZE(r)
      nc = SIZE(products, 2)
      CPASSERT(n >= 4 .AND. SIZE(products, 1) == n .AND. l >= 0)
      CPASSERT(ALL(SHAPE(integral) == nc))
      CPASSERT(r(1) >= 0.0_dp .AND. ALL(r(2:) > r(:n - 1)))
      CPASSERT(ieee_is_finite(omega) .AND. omega >= 0.0_dp)
      IF (omega == 0.0_dp) THEN
         CALL paw_radial_coulomb(r, products, l, integral)
         RETURN
      END IF
      CPASSERT(omega*(r(n) - r(1)) < REAL(HUGE(0) - 1, dp))
      ALLOCATE (slopes(n, nc), c(0:3, nc, n - 1), inner(nc), sample(nc), value(nc))
      ALLOCATE (angular_nodes(MAX(16, l + 1)), angular_weights(MAX(16, l + 1)))
      CALL paw_angular_gauss(nodes, weights)
      CALL paw_angular_gauss(angular_nodes, angular_weights)
      DO a = 1, nc
         CALL spline3ders(r, products(:, a), r, dynew=slopes(:, a))
      END DO
      DO i = 1, n - 1
         h = r(i + 1) - r(i)
         c(0, :, i) = products(i, :)
         c(1, :, i) = h*slopes(i, :)
         c(2, :, i) = 3.0_dp*(products(i + 1, :) - products(i, :)) - h*(2.0_dp*slopes(i, :) + slopes(i + 1, :))
         c(3, :, i) = 2.0_dp*(products(i, :) - products(i + 1, :)) + h*(slopes(i, :) + slopes(i + 1, :))
      END DO
      integral = 0.0_dp
      first_panel = 1
      nprocs = 1
      IF (PRESENT(comm)) THEN
         CALL radial_comm%set_handle(comm%get_handle())
         first_panel = radial_comm%mepos + 1
         nprocs = radial_comm%num_pe
      END IF
      ! Interleave independent outer panels across MPI ranks and share them among local threads.
!$OMP PARALLEL DO DEFAULT(NONE) IF(n >= 256) SCHEDULE(GUIDED) &
!$OMP SHARED(r, l, omega, n, nc, c, nodes, weights, angular_nodes, angular_weights, first_panel, nprocs) &
!$OMP PRIVATE(A, b, chunk, chunks, factor, h, inner, j, k, kernel, left, lower, outer, outers, radius, right, &
!$OMP         sample, source_h, source_left, source_panel, source_r, source_right, t, value) REDUCTION(+:integral)
      DO i = first_panel, n - 1, nprocs
         IF (.NOT. ANY(c(:, :, i) /= 0.0_dp)) CYCLE
         h = r(i + 1) - r(i)
         outers = MAX(1, CEILING(omega*h))
         DO outer = 1, outers
            left = r(i) + h*REAL(outer - 1, dp)/REAL(outers, dp)
            right = r(i) + h*REAL(outer, dp)/REAL(outers, dp)
            DO j = 1, SIZE(nodes)
               radius = left + (right - left)*nodes(j)
               t = (radius - r(i))/h
               value(:) = c(0, :, i) + t*(c(1, :, i) + t*(c(2, :, i) + t*c(3, :, i)))
               inner = 0.0_dp
               ! erfc(x) is below the smallest IEEE double at x>=28.
               lower = MAX(r(1), radius - 28.0_dp/omega)
               DO source_panel = paw_radial_interval(r, lower), i
                  IF (.NOT. ANY(c(:, :, source_panel) /= 0.0_dp)) CYCLE
                  source_left = MAX(lower, r(source_panel))
                  source_right = MIN(radius, r(source_panel + 1))
                  source_h = source_right - source_left
                  IF (source_h <= 0.0_dp) CYCLE
                  chunks = MAX(1, CEILING(omega*source_h))
                  DO chunk = 1, chunks
                     DO k = 1, SIZE(nodes)
                        source_r = source_left + source_h*(REAL(chunk - 1, dp) + nodes(k))/REAL(chunks, dp)
                        t = (source_r - r(source_panel))/(r(source_panel + 1) - r(source_panel))
                        sample(:) = c(0, :, source_panel) + t*(c(1, :, source_panel) + &
                                                               t*(c(2, :, source_panel) + t*c(3, :, source_panel)))
                        kernel = paw_short_multipole(radius, source_r, l, omega, angular_nodes, angular_weights)
                        inner(:) = inner + source_h/REAL(chunks, dp)*weights(k)*kernel*sample
                     END DO
                  END DO
               END DO
               factor = (right - left)*weights(j)
               DO b = 1, nc
                  DO a = 1, b
                     integral(a, b) = integral(a, b) + factor*(value(a)*inner(b) + inner(a)*value(b))
                  END DO
               END DO
            END DO
         END DO
      END DO
!$OMP END PARALLEL DO
      IF (nprocs > 1) CALL radial_comm%sum(integral)
      integral = integral*fourpi/REAL(2*l + 1, dp)
      DO b = 1, nc
         DO a = b + 1, nc
            integral(a, b) = integral(b, a)
         END DO
      END DO
   END SUBROUTINE paw_radial_short

! **************************************************************************************************
!> \brief Short-range Legendre coefficient integrated in interpoint distance, for r>=s>0.
!>        This removes the coincident-angle Coulomb singularity before quadrature.
!> \param r Outer radius.
!> \param s Inner radius.
!> \param l Angular momentum.
!> \param omega Positive inverse screening length.
!> \param nodes Unit-interval Gauss nodes, with order at least l+1.
!> \param weights Corresponding weights.
!> \return Coefficient v_l without 4*pi/(2*l+1); retain its sign.
! **************************************************************************************************
   FUNCTION paw_short_multipole(r, s, l, omega, nodes, weights) RESULT(value)
      REAL(dp), INTENT(IN)                               :: r, s
      INTEGER, INTENT(IN)                                :: l
      REAL(dp), INTENT(IN)                               :: omega, nodes(:), weights(:)
      REAL(dp)                                           :: value

      INTEGER                                            :: chunk, chunks, i, k
      REAL(dp)                                           :: current, next, previous, span, u, z

      span = MIN(2.0_dp*s, MAX(0.0_dp, 28.0_dp/omega - (r - s)))
      value = 0.0_dp
      IF (span == 0.0_dp) RETURN
      chunks = MAX(1, CEILING(omega*span))
      DO chunk = 1, chunks
         DO i = 1, SIZE(nodes)
            u = span*(REAL(chunk - 1, dp) + nodes(i))/REAL(chunks, dp)
            z = 1.0_dp - u*(2.0_dp*(r - s) + u)/(2.0_dp*r*s)
            z = MIN(1.0_dp, MAX(-1.0_dp, z))
            previous = 1.0_dp
            current = z
            DO k = 2, l
               next = (REAL(2*k - 1, dp)*z*current - REAL(k - 1, dp)*previous)/REAL(k, dp)
               previous = current
               current = next
            END DO
            IF (l == 0) current = 1.0_dp
            value = value + weights(i)*current*ERFC(omega*(r - s + u))
         END DO
      END DO
      value = REAL(2*l + 1, dp)*span/REAL(chunks, dp)*value/(2.0_dp*r*s)
   END FUNCTION paw_short_multipole

! **************************************************************************************************
!> \brief Original mesh interval containing a supplied radius.
!> \param r Increasing radial coordinates.
!> \param x Radius inside the mesh.
!> \return Left endpoint index, including the final closed interval.
! **************************************************************************************************
   FUNCTION paw_radial_interval(r, x) RESULT(interval)
      REAL(dp), INTENT(IN)                               :: r(:), x
      INTEGER                                            :: interval

      INTEGER                                            :: high, low, middle

      low = 1
      high = SIZE(r)
      DO WHILE (high - low > 1)
         middle = (low + high)/2
         IF (r(middle) > x) THEN
            high = middle
         ELSE
            low = middle
         END IF
      END DO
      interval = low
   END FUNCTION paw_radial_interval

! **************************************************************************************************
!> \brief Partial truncated Legendre coefficient for the radial triangle r>=s.
!> \param r Outer radius.
!> \param s Inner radius.
!> \param cutoff_radius Interaction radius.
!> \param l Angular momentum.
!> \param nodes Unit-interval Gauss nodes of order l+1.
!> \param weights Corresponding weights.
!> \return Coefficient v_l, without 4*pi/(2*l+1); its sign must not be clipped.
! **************************************************************************************************
   FUNCTION paw_truncated_multipole(r, s, cutoff_radius, l, nodes, weights) RESULT(value)
      REAL(dp), INTENT(IN)                               :: r, s, cutoff_radius
      INTEGER, INTENT(IN)                                :: l
      REAL(dp), INTENT(IN)                               :: nodes(:), weights(:)
      REAL(dp)                                           :: value

      INTEGER                                            :: i, k
      REAL(dp)                                           :: current, next, previous, span, u, z

      span = MIN(2.0_dp*s, MAX(0.0_dp, cutoff_radius - r + s))
      value = 0.0_dp
      DO i = 1, SIZE(nodes)
         u = span*nodes(i)
         ! Factored difference of squares retains the angular coordinate for s<<r.
         z = 1.0_dp - u*(2.0_dp*(r - s) + u)/(2.0_dp*r*s)
         z = MIN(1.0_dp, MAX(-1.0_dp, z))
         previous = 1.0_dp
         current = z
         DO k = 2, l
            next = (REAL(2*k - 1, dp)*z*current - REAL(k - 1, dp)*previous)/REAL(k, dp)
            previous = current
            current = next
         END DO
         IF (l == 0) current = 1.0_dp
         value = value + weights(i)*current
      END DO
      value = REAL(2*l + 1, dp)*span*value/(2.0_dp*r*s)
   END FUNCTION paw_truncated_multipole

! **************************************************************************************************
!> \brief Generate a unit-interval Gauss rule with the order required by the angular polynomial.
!> \param nodes Gauss nodes; their array size determines the order.
!> \param weights Corresponding weights.
! **************************************************************************************************
   SUBROUTINE paw_angular_gauss(nodes, weights)
      REAL(dp), INTENT(OUT)                              :: nodes(:), weights(:)

      INTEGER                                            :: i, iteration, k, n
      REAL(dp)                                           :: current, derivative, next, previous, &
                                                            step, z

      n = SIZE(nodes)
      CPASSERT(n > 0 .AND. SIZE(weights) == n)
      DO i = 1, (n + 1)/2
         z = COS(pi*(REAL(i, dp) - 0.25_dp)/(REAL(n, dp) + 0.5_dp))
         DO iteration = 1, 100
            previous = 1.0_dp
            current = z
            DO k = 2, n
               next = (REAL(2*k - 1, dp)*z*current - REAL(k - 1, dp)*previous)/REAL(k, dp)
               previous = current
               current = next
            END DO
            derivative = REAL(n, dp)*(z*current - previous)/(z*z - 1.0_dp)
            step = current/derivative
            z = z - step
            IF (ABS(step) <= 4.0_dp*EPSILON(1.0_dp)) EXIT
         END DO
         CPASSERT(iteration <= 100)
         nodes(i) = 0.5_dp*(1.0_dp - z)
         nodes(n + 1 - i) = 0.5_dp*(1.0_dp + z)
         weights(i) = 1.0_dp/((1.0_dp - z*z)*derivative**2)
         weights(n + 1 - i) = weights(i)
      END DO
   END SUBROUTINE paw_angular_gauss

END MODULE paw_exchange
