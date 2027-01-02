!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Fixed-N ensemble OT in a moving basis of S-orthonormal orbitals.
! **************************************************************************************************
MODULE qs_ot_ensemble
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_get_submatrix,&
                                              cp_cfm_release,&
                                              cp_cfm_set_submatrix,&
                                              cp_cfm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_unit_nr,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: high_print_level,&
                                              medium_print_level
   USE ieee_arithmetic,                 ONLY: ieee_is_finite
   USE input_constants,                 ONLY: ot_precond_none
   USE input_section_types,             ONLY: section_vals_val_get
   USE kinds,                           ONLY: dp
   USE kpoint_types,                    ONLY: kpoint_type
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE mathlib,                         ONLY: diag_complex
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE preconditioner,                  ONLY: apply_preconditioner
   USE qs_environment_types,            ONLY: qs_environment_type
   USE qs_kpp1_env_types,               ONLY: kpp1_release,&
                                              qs_kpp1_env_type
   USE qs_ot_types,                     ONLY: qs_ot_krylov_pair,&
                                              qs_ot_type
   USE scf_control_types,               ONLY: smear_type
   USE smearing_utils,                  ONLY: Smearkp,&
                                              smearing_separate_spin,&
                                              smearing_spin_targets
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: ensemble_step, ensemble_response, ensemble_secant, ensemble_occupation_inverse

   REAL(KIND=dp), PARAMETER :: cg_tol_sq = 0.01_dp

   ABSTRACT INTERFACE
! **************************************************************************************************
!> \brief Apply the self-consistent density response to a product direction.
!> \param qs_env current self-consistent density and response kernel
!> \param kernel_env ground-state XC derivatives shared by one Krylov solve
!> \param y unweighted occupation matrix variation
!> \param xf orbital variation times the occupations
!> \param vc induced Hxc potential applied to C
!> \param valid true for supported finite kernel actions
! **************************************************************************************************
      SUBROUTINE kernel_action(qs_env, kernel_env, y, xf, vc, valid)
         IMPORT dp, qs_environment_type, qs_kpp1_env_type
         TYPE(qs_environment_type), POINTER :: qs_env
         TYPE(qs_kpp1_env_type), INTENT(INOUT) :: kernel_env
         COMPLEX(KIND=dp), INTENT(IN) :: y(:, :, :), xf(:, :, :)
         COMPLEX(KIND=dp), INTENT(OUT) :: vc(:, :, :)
         LOGICAL, INTENT(OUT) :: valid
      END SUBROUTINE kernel_action
   END INTERFACE

CONTAINS

! **************************************************************************************************
!> \brief Compute R_AO=(HC-SCh)f and the distance to the canonical ensemble before changing C.
!>        Only small band spectra cross k-point groups. Spin channels share mu unless constrained.
!> \param qs_env current self-consistent density and response kernel
!> \param kp local Bloch states and cached operators
!> \param ot local spin and k-point channels with accepted-step history
!> \param comm communicator between k-point groups
!> \param weights global integration weights
!> \param smear temperature and spin constraints
!> \param occupations current band populations on the full integration grid
!> \param entropy current negative temperature times entropy
!> \param value trial Helmholtz free energy
!> \param eps SCF convergence tolerance
!> \param delta combined stationarity measure
!> \param kernel matrix-free Hxc action on the total density tangent
!> \param refresh allow one physical subspace check on entry, request it on exit
! **************************************************************************************************
   SUBROUTINE ensemble_step(qs_env, kp, ot, comm, weights, smear, occupations, entropy, value, eps, delta, kernel, refresh)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      PROCEDURE(kernel_action) :: kernel
      TYPE(kpoint_type), POINTER :: kp
      TYPE(qs_ot_type), INTENT(INOUT) :: ot(:)
      TYPE(mp_para_env_type), POINTER :: comm
      REAL(KIND=dp), INTENT(IN) :: weights(:), occupations(:, :, :), entropy, value, eps
      TYPE(smear_type), INTENT(IN) :: smear
      REAL(KIND=dp), INTENT(OUT) :: delta
      LOGICAL, INTENT(INOUT) :: refresh

      COMPLEX(KIND=dp), ALLOCATABLE :: c(:, :, :), sc(:, :, :), h(:, :, :), r(:, :, :), u(:, :), p(:, :, :)
      REAL(KIND=dp), ALLOCATABLE :: spectrum(:, :, :), f(:, :, :), canon(:, :, :), w(:), e(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE :: gx(:, :, :), ge(:, :, :), dx(:, :, :), de(:, :, :), linear(:, :, :)
      REAL(KIND=dp) :: slope(2), norm(2), radius, curvature, ratio, tol
      INTEGER :: groups(SIZE(ot))
      LOGICAL :: history, may_refresh, reuse, model_resolved, boundary, chord, occupation_switch
      REAL(KIND=dp) :: sigma, maxocc, gap, density, orbital, energy_resolution, fraction, gap_limit
      REAL(KIND=dp) :: metrics(3), TARGET(2), populations(2), worst_block, block_error, charge_error
      INTEGER :: a, m, n, ns, nk, i, b, k, spin, unit, ne(2), ng
      TYPE(cp_cfm_type) :: product
      TYPE(cp_logger_type), POINTER :: logger

      may_refresh = refresh
      refresh = .FALSE.
      ns = SIZE(occupations, 3)
      nk = SIZE(weights)
      m = SIZE(occupations, 1)
      n = SIZE(ot)
      a = kp%kp_env(1)%mos(1)%cmo_coeff%matrix_struct%nrow_global
      sigma = smear%electronic_temperature
      maxocc = 2.0_dp/ns
      ng = MERGE(ns, 1, smearing_separate_spin(smear%fixed_mag_mom))
      ne = 0
      ne(:ns) = kp%kp_env(1)%mos(:)%nelectron
      TARGET = smearing_spin_targets(ne, smear%fixed_mag_mom)
      IF (ng == 1) TARGET(1) = SUM(ne)
      ALLOCATE (c(a, m, n), sc(a, m, n), r(a, m, n), h(m, m, n), u(m, m), p(m, m, n), &
                spectrum(m, nk, ns), canon(m, nk, ns), f(m, m, n), w(n))
      spectrum = 0.0_dp
      f = 0.0_dp
      populations = 0.0_dp
      DO b = 1, n
         k = ot(b)%kpoint_index
         spin = ot(b)%spin_index
         w(b) = weights(k)
         ASSOCIATE (point => kp%kp_env(ot(b)%local_kpoint_index))
            ASSOCIATE (coeff => point%mos(spin)%cmo_coeff)
               CALL cp_cfm_get_submatrix(coeff, c(:, :, b))
               CALL cp_cfm_create(product, coeff%matrix_struct)
               CALL parallel_gemm('N', 'N', a, m, a, z_one, point%ot_smat%cfm, coeff, z_zero, product)
               CALL cp_cfm_get_submatrix(product, sc(:, :, b))
               CALL parallel_gemm('N', 'N', a, m, a, z_one, point%ot_hmat(spin)%cfm, coeff, z_zero, product)
               CALL cp_cfm_get_submatrix(product, r(:, :, b))
               CALL cp_cfm_release(product)
            END ASSOCIATE
         END ASSOCIATE
         CALL zgemm('C', 'N', m, m, a, z_one, c(:, :, b), a, r(:, :, b), a, z_zero, h(:, :, b), m)
         h(:, :, b) = 0.5_dp*(h(:, :, b) + CONJG(TRANSPOSE(h(:, :, b))))
         CALL zgemm('N', 'N', a, m, m, -z_one, sc(:, :, b), a, h(:, :, b), m, z_one, r(:, :, b), a)
         CALL diag_complex(h(:, :, b), p(:, :, b), spectrum(:, k, spin))
         DO i = 1, m
            f(i, i, b) = occupations(i, k, spin)
         END DO
         populations(spin) = populations(spin) + w(b)*SUM(occupations(:, k, spin))
      END DO
      CALL comm%sum(populations)
      gap = entropy
      CALL fill_spectrum(gap)
      metrics = 0.0_dp
      worst_block = 0.0_dp
      DO b = 1, n
         k = ot(b)%kpoint_index
         spin = ot(b)%spin_index
         u(:, :) = p(:, :, b)
         DO i = 1, m
            p(:, i, b) = u(:, i)*canon(i, k, spin)
            metrics(1) = metrics(1) + w(b)*(f(i, i, b)*REAL(h(i, i, b), dp) - canon(i, k, spin)*spectrum(i, k, spin))
            metrics(2) = metrics(2) + w(b)*f(i, i, b)**2*SUM(ABS(r(:, i, b))**2)
         END DO
         p(:, :, b) = MATMUL(p(:, :, b), CONJG(TRANSPOSE(u)))
         DO i = 1, m
            p(i, i, b) = p(i, i, b) - f(i, i, b)
         END DO
         block_error = SUM(ABS(p(:, :, b))**2)
         metrics(3) = metrics(3) + w(b)*block_error
         IF (w(b) > 0.0_dp) worst_block = MAX(worst_block, block_error)
      END DO
      CALL comm%sum(metrics)
      CALL comm%max(worst_block)
      gap = gap + metrics(1)
      orbital = SQRT(metrics(2)/MAX(1, SUM(ne)))
      density = SQRT(metrics(3))
      ! Require both an orbital residual and a thermodynamic test. The gap is
      ! quadratic, while the density becomes sensitive to tiny splittings at low T.
      ! Bound the unweighted error of every spin/k block, too. A small
      ! integration weight must not hide a Fermi-surface rearrangement.
      charge_error = ABS(SUM(populations) - SUM(ne))
      IF (ng > 1) charge_error = MAXVAL(ABS(populations - TARGET))
      delta = MAX(orbital, metrics(3), worst_block, ABS(gap)/SQRT(eps), charge_error/MAX(1, SUM(ne)))
      ! An orbital stationary point can have a saturated, incorrect
      ! occupation pattern. A half-band mismatch is invariant under
      ! unitary rotations of degenerate orbitals.
      occupation_switch = orbital < SQRT(eps) .AND. worst_block >= (0.5_dp*maxocc)**2 .AND. &
                          gap > eps*SQRT(eps)
      logger => cp_get_default_logger()
      unit = -1
      IF (logger%iter_info%print_level >= medium_print_level .AND. logger%para_env%is_source()) THEN
         unit = cp_logger_get_default_unit_nr(logger)
         IF (.NOT. ALLOCATED(ot(1)%ensemble)) THEN
            WRITE (unit, '(A)') ' OT PHYSICAL: orbital residual, density mismatch, gap [Ha], N(1), N(2), F [Ha]'
            WRITE (unit, '(A)') ' OT WORST BLOCK: maximum density mismatch, electron count error'
         END IF
         WRITE (unit, '(A,6ES19.10)') ' OT PHYSICAL| ', orbital, density, gap, populations, value
         WRITE (unit, '(A,2ES19.10)') ' OT WORST BLOCK| ', SQRT(worst_block), charge_error
      END IF
      IF (logger%iter_info%print_level < high_print_level) unit = -1
      history = ALLOCATED(ot(1)%ensemble)
      ot(1)%OT_METHOD_FULL = "OT TRUST"
      ot(1)%ds_min = 0.0_dp
      ! The product norm grows as the square root of the number of copies
      ! of a cell. Use the actual canonical occupation displacement as a
      ! scale away from stationarity, retaining the local trust region.
      radius = MAX(0.5_dp, 0.5_dp*density)
      gap_limit = MAX(eps, 2.0_dp*sigma*SQRT(eps))
      model_resolved = .FALSE.
      IF (history) THEN
         ASSOCIATE (old => ot(1)%ensemble)
            tol = 32.0_dp*EPSILON(value)*MAX(ABS(value), 1.0_dp)
            ! Below the free-energy resolution, allow an improving physical
            ! residual to break ties. Never relax the convergence test.
            IF (delta < ot(1)%delta .AND. -old%alpha*SUM(old%slope) < eps*SQRT(eps)) THEN
               tol = MAX(tol, eps*SQRT(eps))
            END IF
            ! At a stationary endpoint the predicted decrease may be below
            ! the QS energy resolution. Do not backtrack into a larger
            ! residual on account of an unresolved energy difference.
            IF (delta < eps .AND. delta < ot(1)%delta .AND. value > old%value) THEN
               CALL section_vals_val_get(qs_env%input, "DFT%QS%EPS_DEFAULT", r_val=energy_resolution)
               energy_resolution = MIN(energy_resolution, eps)
               IF (-old%alpha*SUM(old%slope) < energy_resolution) tol = MAX(tol, energy_resolution)
            END IF
            radius = old%radius
            IF (.NOT. ieee_is_finite(value) .OR. value - old%value > tol + 1.0E-4_dp*old%alpha*SUM(old%slope)) THEN
               old%retries = old%retries + 1
               IF (old%retries > 32) CPABORT("Ensemble OT backtracking failed to find a descent step")
               old%alpha = old%alpha*0.5_dp
               old%radius = 0.5_dp*radius
               delta = MAX(delta, 2.0_dp*eps)
               ot(1)%OT_METHOD_FULL = "OT RETRY"
               CALL retract(kp, ot, .FALSE., sigma, maxocc)
               RETURN
            END IF
            ratio = (old%value - value)/MAX(TINY(value), -old%alpha*SUM(old%slope) - 0.5_dp*old%alpha**2*old%curvature)
            IF (ratio < 0.25_dp) radius = 0.5_dp*radius
            IF (ratio > 0.75_dp) radius = MIN(2.0_dp*radius, MAX(2.0_dp, density))
            ! Only an accepted, resolved full step tests the unscaled model.
            model_resolved = old%alpha >= 1.0_dp .AND. old%value - value > tol .AND. ABS(ratio - 1.0_dp) <= cg_tol_sq
            ! Extrapolate only an accepted full step. If one more contraction
            ! would reach the orbital rebuild tolerance for the entire metric,
            ! let the current band space finish that reduction first.
            IF (old%alpha >= 1.0_dp .AND. delta < ot(1)%delta) THEN
               IF (delta <= SQRT(SQRT(eps)*ot(1)%delta)) gap_limit = eps
            END IF
         END ASSOCIATE
      END IF
      ot(1)%delta = delta
      ! In a truncated band space the occupation-weighted residual cannot
      ! detect a missing low eigenstate. Rebuild once at an accepted endpoint,
      ! never from a pending trial or when the whole AO space is present.
      IF (may_refresh .AND. m < a) THEN
         ! Normalize the squared density distance by the band capacity as
         ! well as the charge. At half filling the quadratic entropy cost
         ! is 2*kT/maxocc times that distance. Use this thermal scale only
         ! to schedule the rebuild, not to change the stationarity test.
         IF (orbital <= SQRT(eps) .AND. metrics(3) <= SUM(ne)*maxocc*SQRT(eps) .AND. &
             ABS(gap) <= SUM(ne)*gap_limit) THEN
            refresh = .TRUE.
            RETURN
         END IF
      END IF
      IF (delta < eps) RETURN
      ALLOCATE (gx(a, m, n), dx(a, m, n), ge(m, m, n), de(m, m, n), e(m, n))
      DO b = 1, n
         groups(b) = MIN(ot(b)%spin_index, ng)
         e(:, b) = ot(b)%ener_x(:)
         de(:, :, b) = h(:, :, b)
         DO i = 1, m
            de(i, i, b) = de(i, i, b) - e(i, b)
            gx(:, i, b) = 2.0_dp*r(:, i, b)*f(i, i, b)
         END DO
         IF (ot(b)%settings%preconditioner_type == ot_precond_none) THEN
            dx(:, :, b) = -euclidean_projection(r(:, :, b), sc(:, :, b))
         ELSE
            CALL precondition(kp, ot(b), r(:, :, b), dx(:, :, b))
            dx(:, :, b) = -horizontal(dx(:, :, b), c(:, :, b), sc(:, :, b))
         END IF
      END DO
      CALL ensemble_response(e, f, sigma, maxocc, w, groups, de, ge, comm)
      norm = -products(gx, ge, dx, de, w, comm)
      IF (norm(1) < 0.0_dp) THEN
         DO b = 1, n
            dx(:, :, b) = -euclidean_projection(gx(:, :, b), sc(:, :, b))
         END DO
         norm = -products(gx, ge, dx, de, w, comm)
      END IF
      ! A complete band basis has zero external residual even far from
      ! stationarity. Keep Newton unless the quadratic frozen-band drop
      ! falls below the CG resolution relative to the exact Mermin gap.
      chord = occupation_switch .AND. density > 0.0_dp .AND. &
              0.5_dp*norm(2) < cg_tol_sq*gap
      IF (chord) THEN
         CALL occupation_chord(kernel)
         reuse = .FALSE.
      ELSE
         CALL truncated_newton(qs_env, kp, ot, comm, kernel, c, sc, r, h, e, f, sigma, maxocc, SUM(ne), w, groups, &
                               gx, ge, dx, de, radius, curvature, unit, linear, boundary, &
                               MERGE(eps, 0.0_dp,.NOT. may_refresh .AND. delta < SQRT(eps)))
         slope = products(gx, ge, dx, de, w, comm)
         fraction = 1.0_dp
         IF (ALLOCATED(linear)) CALL screen_step()
         reuse = ALLOCATED(linear) .AND. fraction >= 1.0_dp
         IF (ALLOCATED(linear)) DEALLOCATE (linear)
      END IF
      DO b = 1, n
         IF (.NOT. ALLOCATED(ot(b)%ensemble)) ALLOCATE (ot(b)%ensemble)
         ASSOCIATE (old => ot(b)%ensemble)
            IF (.NOT. ALLOCATED(old%c)) THEN
               ALLOCATE (old%c(a, m), old%dx(a, m), old%u(m, m), old%e(m), old%de(m, m))
            END IF
            old%c(:, :) = c(:, :, b)
            old%e(:) = e(:, b)
            old%dx(:, :) = dx(:, :, b)
            old%de(:, :) = de(:, :, b)
            old%density_step = chord
            IF (chord) THEN
               IF (ALLOCATED(old%pair)) DEALLOCATE (old%pair)
               old%e(:) = occupations(:, ot(b)%kpoint_index, ot(b)%spin_index)
               old%de(:, :) = p(:, :, b)
            END IF
            old%alpha = fraction
            old%value = value
            old%slope = slope
            old%retries = 0
            ! A short density chord does not contract the orbital trust radius.
            old%radius = MERGE(radius, fraction*radius, chord)
            old%curvature = curvature
            IF (reuse) THEN
               old%u(:, :) = p(:, :, b)
               ot(b)%ener_x(:) = spectrum(:, ot(b)%kpoint_index, ot(b)%spin_index)
            END IF
         END ASSOCIATE
      END DO
      CALL retract(kp, ot, reuse, sigma, maxocc)

   CONTAINS

! **************************************************************************************************
!> \brief A finite, fixed-N fallback when a saturated Fermi derivative misses a band crossing.
!> \param apply_kernel Hxc action on the occupation change
! **************************************************************************************************
      SUBROUTINE occupation_chord(apply_kernel)
         PROCEDURE(kernel_action) :: apply_kernel

         COMPLEX(dp), ALLOCATABLE                           :: vc(:, :, :)
         INTEGER                                            :: channel
         LOGICAL                                            :: valid
         TYPE(qs_kpp1_env_type)                             :: kernel_env

         ! P(alpha) = F + alpha*(Fermi(h)-F) stays in the Pauli interval
         ! and preserves every linear spin/charge constraint. Convexity
         ! bounds the frozen free-energy change by -alpha*gap. Add the
         ! self-consistent density curvature, not a second entropy term.
         dx = z_zero
         ALLOCATE (vc(a, m, n))
         CALL apply_kernel(qs_env, kernel_env, p, dx, vc, valid)
         CALL kpp1_release(kernel_env)
         curvature = 0.0_dp
         IF (valid) THEN
            DO channel = 1, n
               CALL zgemm('C', 'N', m, m, a, z_one, c(:, :, channel), a, vc(:, :, channel), a, z_zero, u, m)
               curvature = curvature + w(channel)*inner(p(:, :, channel), u)
            END DO
            CALL comm%sum(curvature)
            IF (.NOT. ieee_is_finite(curvature)) curvature = 0.0_dp
         END IF
         fraction = MIN(1.0_dp, radius/density)
         IF (curvature > 0.0_dp) fraction = MIN(fraction, gap/curvature)
         slope = [0.0_dp, -gap]
         IF (unit > 0) WRITE (unit, '(A,3ES17.8)') ' OT CHORD| ', gap, curvature, fraction
      END SUBROUTINE occupation_chord

! **************************************************************************************************
!> \brief Fill the projected or trial spectrum with the same spin and charge constraints.
!> \param difference subtract the canonical entropy term when computing the frozen gap
! **************************************************************************************************
      SUBROUTINE fill_spectrum(difference)
         REAL(KIND=dp), INTENT(INOUT), OPTIONAL             :: difference

         INTEGER                                            :: g, j
         REAL(KIND=dp)                                      :: mu, ts

         CALL comm%sum(spectrum)
         DO g = 1, ng
            j = MERGE(ns, g, ng == 1)
            CALL Smearkp(canon(:, :, g:j), mu, ts, spectrum(:, :, g:j), TARGET(g), weights, sigma, maxocc, smear%method)
            IF (PRESENT(difference)) difference = difference - ts
         END DO
      END SUBROUTINE fill_spectrum

! **************************************************************************************************
!> \brief Check the linear occupation response against the finite Fermi matrix before building a density.
! **************************************************************************************************
      SUBROUTINE screen_step()
         INTEGER                                            :: channel, ik, is, j
         REAL(KIND=dp)                                      :: budget, check(3)

         spectrum = 0.0_dp
         DO channel = 1, n
            ik = ot(channel)%kpoint_index
            is = ot(channel)%spin_index
            u(:, :) = de(:, :, channel)
            DO j = 1, m
               u(j, j) = u(j, j) + e(j, channel)
            END DO
            CALL diag_complex(u, p(:, :, channel), spectrum(:, ik, is))
         END DO
         CALL fill_spectrum()
         check = 0.0_dp
         DO channel = 1, n
            ik = ot(channel)%kpoint_index
            is = ot(channel)%spin_index
            ASSOCIATE (v => p(:, :, channel), y => linear(:, :, channel), defect => h(:, :, channel))
               DO j = 1, m
                  u(:, j) = v(:, j)*canon(j, ik, is)
               END DO
               CALL zgemm('N', 'C', m, m, m, z_one, u, m, v, m, z_zero, defect, m)
               DO j = 1, m
                  defect(j, j) = defect(j, j) - f(j, j, channel)
               END DO
               defect(:, :) = defect - y
               check = check + w(channel)*[inner(defect, defect), inner(y, y), -0.5_dp*inner(de(:, :, channel), y)]
            END ASSOCIATE
         END DO
         CALL comm%sum(check)
         ! With accurate model agreement, compare the entropy cost to the
         ! linear descent: the net decrease already subtracts this cost.
         ! Otherwise retain the smaller predicted decrease as a safeguard.
         budget = -SUM(slope)
         IF (.NOT. model_resolved) budget = budget - 0.5_dp*curvature
         ! Only an already radius-limited step gets slack at the scale of
         ! the CG forcing tolerance. Keep the full test for interior steps.
         IF (check(1) > MERGE(1.0_dp + cg_tol_sq, 1.0_dp, boundary)*check(2) .OR. &
             (check(3) > MAX(budget, ABS(gap)) .AND. check(1) > density*SQRT(check(2)))) fraction = 0.5_dp
      END SUBROUTINE screen_step
   END SUBROUTINE ensemble_step

! **************************************************************************************************
!> \brief Frechet derivative of the Fermi matrix. The diagonal projects out the
!>        global chemical potential, including fractional and separate spin constraints.
!> \param e auxiliary spectrum per local channel
!> \param f diagonal band occupations per local channel
!> \param sigma thermal energy in hartree
!> \param cap maximum occupation per band
!> \param w local integration weights
!> \param group chemical potential index per channel
!> \param d Hermitian perturbation of the auxiliary Hamiltonian
!> \param z Hermitian fixed-charge occupation response
!> \param comm communicator between k-point groups
! **************************************************************************************************
   SUBROUTINE ensemble_response(e, f, sigma, cap, w, group, d, z, comm)
      REAL(KIND=dp), INTENT(IN)                          :: e(:, :), f(:, :, :), sigma, cap, w(:)
      INTEGER, INTENT(IN)                                :: group(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: d(:, :, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: z(:, :, :)
      TYPE(mp_para_env_type), OPTIONAL, POINTER          :: comm

      INTEGER                                            :: b, g, i, j
      REAL(KIND=dp)                                      :: coeff, diff, proj(2, 2), df(SIZE(e, 1))

      proj = 0.0_dp
      DO b = 1, SIZE(w)
         g = group(b)
         DO i = 1, SIZE(e, 1)
            df(i) = -f(i, i, b)*(1.0_dp - f(i, i, b)/cap)/sigma
            proj(:, g) = proj(:, g) + w(b)*df(i)*[1.0_dp, REAL(d(i, i, b), dp)]
         END DO
         DO j = 1, SIZE(e, 1)
            DO i = 1, SIZE(e, 1)
               diff = e(i, b) - e(j, b)
               IF (ABS(diff) > SQRT(EPSILON(diff))*sigma) THEN
                  coeff = (f(i, i, b) - f(j, j, b))/diff
               ELSE
                  coeff = 0.5_dp*(df(i) + df(j))
               END IF
               z(i, j, b) = coeff*d(i, j, b)
            END DO
         END DO
      END DO
      IF (PRESENT(comm)) CALL comm%sum(proj)
      DO b = 1, SIZE(w)
         g = group(b)
         IF (ABS(proj(1, g)) < TINY(sigma)) CYCLE
         DO i = 1, SIZE(e, 1)
            coeff = -f(i, i, b)*(1.0_dp - f(i, i, b)/cap)/sigma
            z(i, i, b) = coeff*(REAL(d(i, i, b), dp) - proj(2, g)/proj(1, g))
         END DO
      END DO
   END SUBROUTINE ensemble_response

! **************************************************************************************************
!> \brief Apply the existing complex orbital preconditioner before tangent projection.
!> \param kp local Bloch states and cached operators
!> \param ot local spin and k-point channels with accepted-step history
!> \param x AO residual
!> \param y preconditioned orbital direction
! **************************************************************************************************
   SUBROUTINE precondition(kp, ot, x, y)
      TYPE(kpoint_type), POINTER                         :: kp
      TYPE(qs_ot_type), INTENT(INOUT)                    :: ot
      COMPLEX(KIND=dp), INTENT(IN)                       :: x(:, :)
      COMPLEX(KIND=dp), INTENT(OUT)                      :: y(:, :)

      TYPE(cp_cfm_type)                                  :: input, output

      IF (.NOT. ASSOCIATED(ot%preconditioner)) THEN
         y = x
         RETURN
      END IF
      ASSOCIATE (c => kp%kp_env(ot%local_kpoint_index)%mos(ot%spin_index)%cmo_coeff)
         CALL cp_cfm_create(input, c%matrix_struct)
         CALL cp_cfm_create(output, c%matrix_struct)
      END ASSOCIATE
      CALL cp_cfm_set_submatrix(input, x)
      CALL apply_preconditioner(ot%preconditioner, input, output)
      CALL cp_cfm_get_submatrix(output, y)
      CALL cp_cfm_release(input)
      CALL cp_cfm_release(output)
   END SUBROUTINE precondition

! **************************************************************************************************
!> \brief Always retract from the accepted origin, even after a rejected trial.
!> \param kp local Bloch states and cached operators
!> \param ot local spin and k-point channels with accepted-step history
!> \param reuse full-step eigenpairs already computed by the occupation check
!> \param sigma electronic temperature in energy units
!> \param cap maximum occupation per orbital
! **************************************************************************************************
   SUBROUTINE retract(kp, ot, reuse, sigma, cap)
      TYPE(kpoint_type), POINTER                         :: kp
      TYPE(qs_ot_type), INTENT(INOUT)                    :: ot(:)
      LOGICAL, INTENT(IN)                                :: reuse
      REAL(dp), INTENT(IN)                               :: sigma, cap

      COMPLEX(KIND=dp), ALLOCATABLE                      :: q(:, :), sx(:, :), t(:, :), x(:, :), &
                                                            y(:, :)
      INTEGER                                            :: a, b, i, m
      REAL(KIND=dp)                                      :: alpha
      REAL(KIND=dp), ALLOCATABLE                         :: v(:)
      TYPE(cp_cfm_type)                                  :: product

      a = SIZE(ot(1)%ensemble%c, 1)
      m = SIZE(ot(1)%ensemble%c, 2)
      alpha = ot(1)%ensemble%alpha
      ot(1)%ds_min = alpha
      ALLOCATE (x(a, m), sx(a, m), t(m, m), y(m, m), q(m, m), v(m))
      DO b = 1, SIZE(ot)
         ASSOCIATE (old => ot(b)%ensemble, point => kp%kp_env(ot(b)%local_kpoint_index))
            ASSOCIATE (mo => point%mos(ot(b)%spin_index))
               x(:, :) = old%c + alpha*old%dx
               CALL cp_cfm_set_submatrix(mo%cmo_coeff, x)
               CALL cp_cfm_create(product, mo%cmo_coeff%matrix_struct)
               CALL parallel_gemm('N', 'N', a, m, a, z_one, point%ot_smat%cfm, mo%cmo_coeff, z_zero, product)
               CALL cp_cfm_get_submatrix(product, sx)
               CALL cp_cfm_release(product)
               CALL zgemm('C', 'N', m, m, a, z_one, x, a, sx, a, z_zero, t, m)
               CALL diag_complex(t, q, v)
               CPASSERT(MINVAL(v) > 0.0_dp)
               DO i = 1, m
                  y(:, i) = q(:, i)/SQRT(v(i))
               END DO
               IF (.NOT. reuse) THEN
                  t(:, :) = alpha*old%de
                  DO i = 1, m
                     t(i, i) = t(i, i) + old%e(i)
                  END DO
                  IF (old%density_step) THEN
                     CALL ensemble_occupation_inverse(t, sigma, cap, old%u, ot(b)%ener_x)
                  ELSE
                     CALL diag_complex(t, old%u, ot(b)%ener_x)
                  END IF
               END IF
               mo%eigenvalues(:) = ot(b)%ener_x
               t(:, :) = MATMUL(y, MATMUL(CONJG(TRANSPOSE(q)), old%u))
               CALL zgemm('N', 'N', a, m, m, z_one, x, a, t, m, z_zero, sx, a)
               CALL cp_cfm_set_submatrix(mo%cmo_coeff, sx)
            END ASSOCIATE
         END ASSOCIATE
      END DO
   END SUBROUTINE retract

! **************************************************************************************************
!> \brief Invert a Hermitian Fermi matrix in a common zero chemical-potential gauge.
!> \param p occupation matrix
!> \param sigma electronic temperature in energy units
!> \param cap maximum occupation
!> \param u natural orbitals in descending occupation order
!> \param e auxiliary energies in ascending order
! **************************************************************************************************
   SUBROUTINE ensemble_occupation_inverse(p, sigma, cap, u, e)
      COMPLEX(dp), INTENT(IN)                            :: p(:, :)
      REAL(dp), INTENT(IN)                               :: sigma, cap
      COMPLEX(dp), INTENT(OUT)                           :: u(:, :)
      REAL(dp), INTENT(OUT)                              :: e(:)

      CALL diag_complex(-p, u, e)
      ! Avoid infinities for occupations at the spectral endpoints. The
      ! regular global Fermi solve restores the prescribed charge on reuse.
      e(:) = MAX(EPSILON(cap), MIN(1.0_dp - EPSILON(cap), -e/cap))
      e(:) = sigma*(LOG(1.0_dp - e) - LOG(e))
   END SUBROUTINE ensemble_occupation_inverse

! **************************************************************************************************
!> \brief Remove components inside the current orbital subspace.
!> \param x input direction
!> \param c current orbital coefficients
!> \param sc overlap times current coefficients
!> \return horizontal component
! **************************************************************************************************
   FUNCTION horizontal(x, c, sc) RESULT(z)
      COMPLEX(KIND=dp), INTENT(IN)                       :: x(:, :), c(:, :), sc(:, :)
      COMPLEX(KIND=dp)                                   :: z(SIZE(x, 1), SIZE(x, 2))

      COMPLEX(KIND=dp), ALLOCATABLE                      :: gram(:, :)
      INTEGER                                            :: a, m

      a = SIZE(x, 1)
      m = SIZE(x, 2)
      ALLOCATE (gram(m, m))
      CALL zgemm('C', 'N', m, m, a, z_one, sc, a, x, a, z_zero, gram, m)
      z = x
      CALL zgemm('N', 'N', a, m, m, -z_one, c, a, gram, m, z_one, z, a)
   END FUNCTION horizontal

! **************************************************************************************************
!> \brief Euclidean orthogonal projection onto ker((SC)^H) for an identity AO metric.
!> \param x orbital direction
!> \param sc overlap times current orbitals
!> \return projected direction
! **************************************************************************************************
   FUNCTION euclidean_projection(x, sc) RESULT(z)
      COMPLEX(KIND=dp), INTENT(IN)                       :: x(:, :), sc(:, :)
      COMPLEX(KIND=dp)                                   :: z(SIZE(x, 1), SIZE(x, 2))

      COMPLEX(KIND=dp), ALLOCATABLE                      :: gram(:, :), rhs(:, :)
      INTEGER                                            :: info, m

      m = SIZE(sc, 2)
      ALLOCATE (gram(m, m), rhs(m, m))
      gram(:, :) = MATMUL(CONJG(TRANSPOSE(sc)), sc)
      rhs(:, :) = MATMUL(CONJG(TRANSPOSE(sc)), x)
      CALL zpotrf('L', m, gram, m, info)
      CPASSERT(info == 0)
      CALL zpotrs('L', m, m, gram, m, rhs, m, info)
      CPASSERT(info == 0)
      z = x - MATMUL(sc, rhs)
   END FUNCTION euclidean_projection

! **************************************************************************************************
!> \brief Transport a Hermitian operator into the new basis.
!> \param x operator in the old orbital basis
!> \param u unitary change of basis
!> \return transformed operator
! **************************************************************************************************
   PURE FUNCTION rotate(x, u) RESULT(z)
      COMPLEX(KIND=dp), INTENT(IN)                       :: x(:, :), u(:, :)
      COMPLEX(KIND=dp)                                   :: z(SIZE(x, 1), SIZE(x, 2))

      z = MATMUL(CONJG(TRANSPOSE(u)), MATMUL(x, u))
   END FUNCTION rotate

! **************************************************************************************************
!> \brief Real Frobenius product of two complex arrays.
!> \param x first operand
!> \param y second operand
!> \return real scalar product
! **************************************************************************************************
   PURE REAL(KIND=dp) FUNCTION inner(x, y)
      COMPLEX(KIND=dp), INTENT(IN)                       :: x(:, :), y(:, :)

      inner = REAL(SUM(CONJG(x)*y), dp)
   END FUNCTION inner

! **************************************************************************************************
!> \brief Reduce the two directional derivatives over all k points.
!> \param gx orbital gradient
!> \param ge auxiliary Hamiltonian gradient
!> \param x orbital direction
!> \param d second block of the direction
!> \param w local integration weights
!> \param comm optional communicator, omit to batch several local products
!> \return weighted products in the two blocks
! **************************************************************************************************
   FUNCTION products(gx, ge, x, d, w, comm) RESULT(z)
      COMPLEX(KIND=dp), INTENT(IN)                       :: gx(:, :, :), ge(:, :, :), x(:, :, :), &
                                                            d(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: w(:)
      TYPE(mp_para_env_type), OPTIONAL, POINTER          :: comm
      REAL(KIND=dp)                                      :: z(2)

      INTEGER                                            :: b

      z = 0.0_dp
      DO b = 1, SIZE(w)
         z = z + w(b)*[inner(gx(:, :, b), x(:, :, b)), inner(ge(:, :, b), d(:, :, b))]
      END DO
      IF (PRESENT(comm)) CALL comm%sum(z)
   END FUNCTION products

! **************************************************************************************************
!> \brief Transport the last positive Krylov pair to the accepted reference.
!>        Tangents and covectors have adjoint AO projections. Regenerating the
!>        density increment at the new spectrum preserves all charge constraints.
!> \param ot local ensemble histories
!> \param c current orbitals
!> \param sc overlap times current orbitals
!> \param pair previous direction and its Hessian action
! **************************************************************************************************
   SUBROUTINE transport_pair(ot, c, sc, pair)
      TYPE(qs_ot_type), INTENT(IN)                       :: ot(:)
      COMPLEX(KIND=dp), INTENT(IN)                       :: c(:, :, :), sc(:, :, :)
      TYPE(qs_ot_krylov_pair), INTENT(INOUT)             :: pair

      COMPLEX(KIND=dp), ALLOCATABLE                      :: tmp(:, :)
      INTEGER                                            :: a, b, m

      a = SIZE(c, 1)
      m = SIZE(c, 2)
      ALLOCATE (tmp(a, m))
      DO b = 1, SIZE(ot)
         ASSOCIATE (u => ot(b)%ensemble%u)
            CALL zgemm('N', 'N', a, m, m, z_one, pair%x(:, :, b), a, u, m, z_zero, tmp, a)
            pair%x(:, :, b) = horizontal(tmp, c(:, :, b), sc(:, :, b))
            CALL zgemm('N', 'N', a, m, m, z_one, pair%hx(:, :, b), a, u, m, z_zero, tmp, a)
            pair%hx(:, :, b) = horizontal(tmp, sc(:, :, b), c(:, :, b))
            pair%eta(:, :, b) = rotate(pair%eta(:, :, b), u)
            pair%he(:, :, b) = rotate(pair%he(:, :, b), u)
         END ASSOCIATE
      END DO
   END SUBROUTINE transport_pair

! **************************************************************************************************
!> \brief Apply one factor of the inverse BFGS update on the product tangent.
!>        Before the diagonal inverse, project the dual residual orthogonal to
!>        s=(X,Df[eta]). Afterwards apply the adjoint and the rank-one inverse.
!> \param pair transported s and q = Hs
!> \param sy fixed-charge density part of s
!> \param shs positive weighted s.q
!> \param w local integration weights
!> \param comm communicator between k-point groups
!> \param coeff right projection coefficient, carried across the diagonal solve
!> \param x orbital component
!> \param y density component or its dual
!> \param eta auxiliary perturbation, present on the primal side only
! **************************************************************************************************
   SUBROUTINE ensemble_secant(pair, sy, shs, w, comm, coeff, x, y, eta)
      TYPE(qs_ot_krylov_pair), INTENT(IN)                :: pair
      COMPLEX(KIND=dp), INTENT(IN)                       :: sy(:, :, :)
      REAL(KIND=dp), INTENT(IN)                          :: shs, w(:)
      TYPE(mp_para_env_type), POINTER                    :: comm
      REAL(KIND=dp), INTENT(INOUT)                       :: coeff
      COMPLEX(KIND=dp), INTENT(INOUT)                    :: x(:, :, :), y(:, :, :)
      COMPLEX(KIND=dp), INTENT(INOUT), OPTIONAL          :: eta(:, :, :)

      IF (PRESENT(eta)) THEN
         coeff = coeff - SUM(products(pair%hx, pair%he, x, y, w, comm))/shs
         x = x + coeff*pair%x
         eta = eta + coeff*pair%eta
         y = y + coeff*sy
      ELSE
         coeff = SUM(products(x, y, pair%x, sy, w, comm))/shs
         x = x - coeff*pair%hx
         y = y - coeff*pair%he
      END IF
   END SUBROUTINE ensemble_secant

! **************************************************************************************************
!> \brief Steihaug CG in orbital and density coordinates. The density increment is
!>        Y = Df[d_eta], never inverted at a saturated or degenerate band. On its
!>        range the entropy Hessian applied to Y is -d_eta modulo a constant.
!>        Hxc acts on the combined AO fluctuation, once per Krylov direction.
!> \param qs_env current self-consistent density and response kernel
!> \param kp local Bloch states and cached operators
!> \param ot local spin and k-point channels with accepted-step history
!> \param comm communicator between k-point groups
!> \param kernel matrix-free Hxc action on the total density tangent
!> \param c current orbital coefficients
!> \param sc overlap times current coefficients
!> \param r unweighted orbital residual
!> \param h projected Kohn-Sham Hamiltonian
!> \param e auxiliary spectrum per local channel
!> \param f diagonal band occupations per local channel
!> \param sigma thermal energy in hartree
!> \param cap maximum occupation per band
!> \param nelectron total number of electrons in the cell
!> \param w local integration weights
!> \param group chemical potential index per channel
!> \param gx orbital gradient
!> \param ge auxiliary Hamiltonian gradient
!> \param dx orbital step, initially a descent fallback
!> \param de pseudo-Hamiltonian step, initially h minus the auxiliary Hamiltonian
!> \param radius trust radius for orbital and occupation increments
!> \param curvature Hessian quadratic form for the proposed step
!> \param unit diagnostic output unit
!> \param linear occupation tangent for checking a nonlocal Newton step
!> \param boundary whether the trust radius truncated the Krylov solve
!> \param tol outer tolerance for local interior solves, zero to disable
! **************************************************************************************************
   SUBROUTINE truncated_newton(qs_env, kp, ot, comm, kernel, c, sc, r, h, e, f, sigma, cap, nelectron, w, group, &
                               gx, ge, dx, de, radius, curvature, unit, linear, boundary, tol)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(kpoint_type), POINTER                         :: kp
      TYPE(qs_ot_type), INTENT(INOUT)                    :: ot(:)
      TYPE(mp_para_env_type), POINTER                    :: comm

      PROCEDURE(kernel_action) :: kernel
      COMPLEX(KIND=dp), INTENT(IN) :: c(:, :, :), sc(:, :, :), r(:, :, :), h(:, :, :), gx(:, :, :), ge(:, :, :)
      REAL(KIND=dp), INTENT(IN) :: e(:, :), f(:, :, :), sigma, cap, w(:), radius, tol
      INTEGER, INTENT(IN) :: nelectron, group(:), unit
      COMPLEX(KIND=dp), INTENT(INOUT) :: dx(:, :, :), de(:, :, :)
      REAL(KIND=dp), INTENT(OUT) :: curvature
      COMPLEX(KIND=dp), ALLOCATABLE, INTENT(OUT) :: linear(:, :, :)
      LOGICAL, INTENT(OUT) :: boundary

      COMPLEX(KIND=dp), ALLOCATABLE :: x(:, :, :), d(:, :, :), y(:, :, :), px(:, :, :), pe(:, :, :), py(:, :, :), &
              rx(:, :, :), re(:, :, :), zx(:, :, :), ze(:, :, :), zy(:, :, :), hx(:, :, :), he(:, :, :), xf(:, :, :), vc(:, :, :), &
                                       action(:, :), sx(:, :), lagrange(:, :), dh(:, :)
      COMPLEX(KIND=dp), ALLOCATABLE :: sy(:, :, :)
      REAL(KIND=dp) :: rho, rho0, last, alpha, beta, pp, xp, xx, bound, php, model, slope
      REAL(KIND=dp) :: shs, coeff, block(2), gram(2, 4)
      REAL(KIND=dp) :: terms(3), orbital, envelope, hxc
      INTEGER :: b, i, j, k, a, m, n, max_cg, actions
      LOGICAL :: valid
      TYPE(cp_cfm_type) :: input, output
      TYPE(qs_kpp1_env_type) :: kernel_env
      TYPE(qs_ot_krylov_pair), ALLOCATABLE :: pair

      a = SIZE(c, 1)
      m = SIZE(c, 2)
      n = SIZE(c, 3)
      ALLOCATE (x(a, m, n), px(a, m, n), rx(a, m, n), zx(a, m, n), hx(a, m, n), xf(a, m, n), vc(a, m, n), action(a, m), sx(a, m))
      ALLOCATE(d(m,m,n),y(m,m,n),pe(m,m,n),py(m,m,n),re(m,m,n),ze(m,m,n),zy(m,m,n),he(m,m,n),lagrange(m,m),dh(m,m))
      x = z_zero
      d = z_zero
      y = z_zero
      rx(:, :, :) = -gx
      re(:, :, :) = -de
      model = 0.0_dp
      curvature = 0.0_dp
      boundary = .FALSE.
      valid = .FALSE.
      last = 0.0_dp
      rho0 = 0.0_dp
      actions = 0
      max_cg = MERGE(32, 8, ot(1)%settings%preconditioner_type == ot_precond_none)
      shs = 0.0_dp
      IF (ALLOCATED(ot(1)%ensemble)) THEN
         CALL MOVE_ALLOC(ot(1)%ensemble%pair, pair)
         IF (ot(1)%ensemble%retries > 0 .AND. ALLOCATED(pair)) DEALLOCATE (pair)
      END IF
      IF (ALLOCATED(pair)) THEN
         CALL transport_pair(ot, c, sc, pair)
         ALLOCATE (sy(m, m, n))
         CALL ensemble_response(e, f, sigma, cap, w, group, pair%eta, sy, comm)
         block = products(pair%hx, pair%he, pair%x, sy, w, comm)
         shs = SUM(block)
         IF (.NOT. ieee_is_finite(shs) .OR. shs <= SQRT(EPSILON(shs))*SUM(ABS(block))) DEALLOCATE (pair)
      END IF
      DO k = 1, max_cg
         ! Keep the secant pair fixed throughout each Krylov solve.
         IF (ALLOCATED(pair)) THEN
            hx(:, :, :) = rx
            he(:, :, :) = re
            CALL ensemble_secant(pair, sy, shs, w, comm, coeff, hx, he)
            ze(:, :, :) = -he
         ELSE
            ze(:, :, :) = -re
         END IF
         DO b = 1, n
            ! Dual and primal projections are adjoints in the nonorthogonal AO basis.
            IF (ot(b)%settings%preconditioner_type == ot_precond_none) THEN
               IF (.NOT. ALLOCATED(pair)) hx(:, :, b) = rx(:, :, b)
               zx(:, :, b) = euclidean_projection(hx(:, :, b), sc(:, :, b))
               CYCLE
            END IF
            IF (ALLOCATED(pair)) THEN
               hx(:, :, b) = horizontal(hx(:, :, b), sc(:, :, b), c(:, :, b))
            ELSE
               rx(:, :, b) = horizontal(rx(:, :, b), sc(:, :, b), c(:, :, b))
               hx(:, :, b) = rx(:, :, b)
            END IF
            CALL precondition(kp, ot(b), hx(:, :, b), zx(:, :, b))
            zx(:, :, b) = horizontal(zx(:, :, b), c(:, :, b), sc(:, :, b))
         END DO
         CALL ensemble_response(e, f, sigma, cap, w, group, ze, zy, comm)
         IF (ALLOCATED(pair)) CALL ensemble_secant(pair, sy, shs, w, comm, coeff, zx, zy, ze)
         rho = SUM(products(rx, re, zx, zy, w, comm))
         IF (k == 1) THEN
            rho0 = rho
            IF (rho <= 0.0_dp) EXIT
            px(:, :, :) = zx
            pe(:, :, :) = ze
            py(:, :, :) = zy
         ELSE
            IF (rho <= cg_tol_sq*rho0) EXIT
            ! Stop an interior solve when its linearized residual fits inside
            ! the three outer tolerances. The model energy per electron must
            ! already be small. Reconstruct the unpreconditioned response
            ! if a secant pair transformed the two blocks.
            IF (tol > 0.0_dp .AND. -model < nelectron*tol*SQRT(tol)) THEN
               IF (ALLOCATED(pair)) THEN
                  CALL ensemble_response(e, f, sigma, cap, w, group, re, he, comm)
               ELSE
                  he(:, :, :) = -zy
               END IF
               terms = 0.0_dp
               DO b = 1, n
                  IF (ALLOCATED(pair) .OR. ot(b)%settings%preconditioner_type == ot_precond_none) THEN
                     hx(:, :, b) = horizontal(rx(:, :, b), sc(:, :, b), c(:, :, b))
                  END IF
                  terms = terms + w(b)*[inner(hx(:, :, b), hx(:, :, b)), inner(he(:, :, b), he(:, :, b)), &
                                        -0.5_dp*inner(he(:, :, b), re(:, :, b))]
               END DO
               CALL comm%sum(terms)
               ! gx = 2 R f. The frozen occupation gap is -<Df[re],re>/2.
               IF (terms(1)/(4.0_dp*MAX(1, nelectron)) + tol*terms(2) + SQRT(tol)*ABS(terms(3)) < tol**2) EXIT
            END IF
            beta = rho/last
            px(:, :, :) = zx + beta*px
            pe(:, :, :) = ze + beta*pe
            py(:, :, :) = zy + beta*py
         END IF
         last = rho
         DO b = 1, n
            DO i = 1, m
               xf(:, i, b) = px(:, i, b)*f(i, i, b)
            END DO
         END DO
         ! Only the tangent changes within this solve. Never reuse the
         ! ground-state derivatives after a retraction or a rejected trial.
         CALL kernel(qs_env, kernel_env, py, xf, vc, valid)
         actions = actions + 1
         IF (.NOT. valid) THEN
            IF (unit > 0) WRITE (unit, '(A)') ' OT NEWTON| Hxc unavailable, using pseudo-Hamiltonian direction'
            EXIT
         END IF
         DO b = 1, n
            ASSOCIATE (point => kp%kp_env(ot(b)%local_kpoint_index))
               CALL cp_cfm_create(input, point%mos(ot(b)%spin_index)%cmo_coeff%matrix_struct)
               CALL cp_cfm_create(output, input%matrix_struct)
               CALL cp_cfm_set_submatrix(input, px(:, :, b))
               CALL parallel_gemm('N', 'N', a, m, a, z_one, point%ot_hmat(ot(b)%spin_index)%cfm, input, z_zero, output)
               CALL cp_cfm_get_submatrix(output, action)
               CALL parallel_gemm('N', 'N', a, m, a, z_one, point%ot_smat%cfm, input, z_zero, output)
               CALL cp_cfm_get_submatrix(output, sx)
               CALL cp_cfm_release(input)
               CALL cp_cfm_release(output)
            END ASSOCIATE
            DO j = 1, m
               action(:, j) = (action(:, j) + vc(:, j, b))*f(j, j, b)
               DO i = 1, m
                  lagrange(i, j) = 0.5_dp*h(i, j, b)*(f(i, i, b) + f(j, j, b))
               END DO
            END DO
            CALL zgemm('N', 'N', a, m, m, -z_one, sx, a, lagrange, m, z_one, action, a)
            CALL zgemm('N', 'N', a, m, m, z_one, r(:, :, b), a, py(:, :, b), m, z_one, action, a)
            hx(:, :, b) = 2.0_dp*action
            CALL zgemm('C', 'N', m, m, a, z_one, px(:, :, b), a, r(:, :, b), a, z_zero, dh, m)
            he(:, :, b) = dh + CONJG(TRANSPOSE(dh)) - pe(:, :, b)
            CALL zgemm('C', 'N', m, m, a, z_one, c(:, :, b), a, vc(:, :, b), a, z_one, he(:, :, b), m)
            he(:, :, b) = 0.5_dp*(he(:, :, b) + CONJG(TRANSPOSE(he(:, :, b))))
         END DO
         ! One collective for the Hessian curvature and the trust-sphere intersection.
         gram(:, 1) = products(hx, he, px, py, w)
         gram(:, 2) = products(px, py, px, py, w)
         gram(:, 3) = products(x, y, px, py, w)
         gram(:, 4) = products(x, y, x, y, w)
         CALL comm%sum(gram)
         php = SUM(gram(:, 1))
         pp = SUM(gram(:, 2))
         xp = SUM(gram(:, 3))
         xx = SUM(gram(:, 4))
         IF (pp <= TINY(pp)) EXIT
         bound = (SQRT(MAX(0.0_dp, xp*xp + pp*(radius**2 - xx))) - xp)/pp
         alpha = bound
         IF (php > 0.0_dp) alpha = MIN(bound, rho/php)
         boundary = alpha >= bound
         IF (boundary .AND. k > 1 .AND. xx > TINY(xx)) THEN
            ! At truncation, cancellation can make the final CG direction
            ! look nearly flat. Bound its curvature by the absolute orbital,
            ! mixed, entropy and Hxc contributions. Keep the interior step.
            terms = 0.0_dp
            DO b = 1, n
               CALL zgemm('C', 'N', m, m, a, z_one, px(:, :, b), a, r(:, :, b), a, z_zero, dh, m)
               terms(1) = terms(1) + w(b)*4.0_dp*inner(dh, py(:, :, b))
               terms(2) = terms(2) - w(b)*inner(pe(:, :, b), py(:, :, b))
               CALL zgemm('C', 'N', m, m, a, z_one, c(:, :, b), a, vc(:, :, b), a, z_zero, dh, m)
               hxc = inner(dh, py(:, :, b)) + 2.0_dp*inner(vc(:, :, b), xf(:, :, b))
               terms(3) = terms(3) + w(b)*hxc
            END DO
            CALL comm%sum(terms)
            orbital = php - SUM(terms)
            envelope = ABS(orbital) + SUM(ABS(terms))
            IF (envelope > 0.0_dp) alpha = MIN(alpha, rho/envelope)
         END IF
         ! Predict the energy of the actual step with the signed Hessian.
         model = model - alpha*rho + 0.5_dp*alpha**2*php
         x(:, :, :) = x + alpha*px
         d(:, :, :) = d + alpha*pe
         y(:, :, :) = y + alpha*py
         IF (boundary) EXIT
         rx(:, :, :) = rx - alpha*hx
         re(:, :, :) = re - alpha*he
      END DO
      CALL kpp1_release(kernel_env)
      IF (.NOT. valid) RETURN
      slope = SUM(products(gx, ge, x, d, w, comm))
      IF (unit > 0) WRITE (unit, '(A,I3,L2,2ES17.8)') ' OT NEWTON| ', actions, boundary, slope, model
      IF (model < 0.0_dp .AND. slope < 0.0_dp .AND. ieee_is_finite(model) .AND. ieee_is_finite(slope)) THEN
         curvature = 2.0_dp*(model - slope)
         dx = x
         de = d
         ! For an interior solve reaching the residual tolerance, compare
         ! the predicted decrease per electron to kT. Check truncated solves
         ! more conservatively, except in the local secant regime below.
         IF (actions > 1 .AND. (boundary .OR. -model > sigma*MERGE(1, nelectron, actions == max_cg))) THEN
            CALL MOVE_ALLOC(y, linear)
         END IF
         ! Recycle only a locally quadratic, interior step that exhausted CG.
         IF (ot(1)%settings%occupation_preconditioner .AND. actions == max_cg .AND. &
             .NOT. boundary .AND. php > 0.0_dp .AND. -model < sigma) THEN
            IF (.NOT. ALLOCATED(ot(1)%ensemble)) ALLOCATE (ot(1)%ensemble)
            ALLOCATE (ot(1)%ensemble%pair)
            ASSOCIATE (next => ot(1)%ensemble%pair)
               CALL MOVE_ALLOC(px, next%x)
               CALL MOVE_ALLOC(pe, next%eta)
               CALL MOVE_ALLOC(hx, next%hx)
               CALL MOVE_ALLOC(he, next%he)
            END ASSOCIATE
         END IF
      END IF
   END SUBROUTINE truncated_newton

END MODULE qs_ot_ensemble
