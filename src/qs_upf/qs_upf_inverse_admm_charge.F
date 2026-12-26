!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Charge-dependent auxiliary density matrix methods for USPP and PAW.
!>        The normalization is a ratio of two traces over the full mesh for each spin.
!>        Only valence exchange is projected. PAW core exchange stays in the primary basis.
! **************************************************************************************************
MODULE qs_upf_inverse_admm_charge
   USE admm_types,                      ONLY: get_admm_env
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_add,&
                                              dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_type
   USE input_constants,                 ONLY: do_admm_aux_exch_func_pbex,&
                                              do_admm_purify_mo_diag
   USE kinds,                           ONLY: dp
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: add_qs_force,&
                                              qs_force_type
   USE qs_ks_types,                     ONLY: get_ks_env
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_upf_inverse_admm,             ONLY: metric_force
   USE qs_upf_inverse_admm_xc,          ONLY: qs_upf_admm_correction
   USE qs_upf_inverse_grid,             ONLY: qs_upf_inverse_matrix_gather,&
                                              qs_upf_inverse_matrix_scatter
   USE qs_upf_inverse_kpoints,          ONLY: qs_upf_inverse_kpoints_density
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_scf_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: qs_upf_admm_project, qs_upf_admm_finish

CONTAINS

! **************************************************************************************************
!> \brief Gather the primary density in the same representation as the mixed overlap.
!> \param qs_env Quickstep environment.
!> \param state Orbital and auxiliary bases.
!> \param spin Spin index.
!> \param density Primary density on the full mesh.
! **************************************************************************************************
   SUBROUTINE primary_density(qs_env, state, spin, density)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      INTEGER, INTENT(IN)                                :: spin
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: density(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: p(:, :)
      TYPE(dbcsr_p_type), POINTER                        :: matrices(:)
      TYPE(qs_rho_type), POINTER                         :: rho

      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CALL qs_upf_inverse_kpoints_density(state%bloch, spin, density)
      ELSE
         CALL get_qs_env(qs_env, rho=rho)
         CALL qs_rho_get(rho, rho_ao=matrices)
         CALL qs_upf_inverse_matrix_gather(state%frame%ao, matrices(spin)%matrix, p)
         ALLOCATE (density(SIZE(p, 1), SIZE(p, 2), 1))
         density(:, :, 1) = p
      END IF
   END SUBROUTINE primary_density

! **************************************************************************************************
!> \brief Prepare eta P_aux for RI exchange. The exchange energy is quadratic in the density,
!>        so this also implements the eta squared prefactor of ADMMP.
!> \param qs_env Quickstep environment.
!> \param state Projection and metric for each member of each star.
!> \param nspin Number of spins.
! **************************************************************************************************
   SUBROUTINE qs_upf_admm_project(qs_env, state, nspin)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state
      INTEGER, INTENT(IN)                                :: nspin

      COMPLEX(dp), ALLOCATABLE                           :: p(:, :, :), projected(:, :), s(:, :)
      INTEGER                                            :: k, n, nk, spin
      LOGICAL                                            :: gamma
      REAL(dp)                                           :: charge, eta, fitted, weight
      TYPE(dbcsr_p_type), POINTER                        :: matrices(:), overlap(:)
      TYPE(dbcsr_type)                                   :: im, re
      TYPE(qs_rho_type), POINTER                         :: rho

      gamma = .NOT. ASSOCIATED(state%bloch%kpoints)
      nk = SIZE(state%bloch%admm)
      n = SIZE(state%bloch%admm(1)%projection, 1)
      ALLOCATE (projected(n, n))
      IF (.NOT. ALLOCATED(state%bloch%charge_ratio)) THEN
         ALLOCATE (state%bloch%charge_ratio(nspin), state%bloch%projected_density(n, n, nk, nspin))
      END IF
      IF (gamma) THEN
         CALL get_admm_env(qs_env%admm_env, rho_aux_fit=rho)
         CALL qs_rho_get(rho, rho_ao=matrices)
         IF (.NOT. ALLOCATED(state%metric_k)) THEN
            CALL get_ks_env(qs_env%ks_env, matrix_metric=overlap)
            CALL qs_upf_inverse_matrix_gather(state%frame%ao, overlap(1)%matrix, s)
            ALLOCATE (state%metric_k(SIZE(s, 1), SIZE(s, 2), 1))
            state%metric_k(:, :, 1) = s
         END IF
      END IF
      ! RI receives the scaled density directly, including in its force evaluation.
      qs_env%admm_env%gsi = 1.0_dp
      DO spin = 1, nspin
         CALL primary_density(qs_env, state, spin, p)
         charge = 0.0_dp
         fitted = 0.0_dp
         weight = 1.0_dp
         DO k = 1, nk
            IF (.NOT. gamma) weight = state%bloch%weights(k)
            ASSOCIATE (fit => state%bloch%admm(k))
               projected(:, :) = MATMUL(MATMUL(fit%projection, p(:, :, k)), CONJG(TRANSPOSE(fit%projection)))
               state%bloch%projected_density(:, :, k, spin) = projected
               charge = charge + weight*REAL(SUM(CONJG(state%metric_k(:, :, k))*p(:, :, k)), dp)
               fitted = fitted + weight*REAL(SUM(CONJG(fit%metric)*projected), dp)
            END ASSOCIATE
         END DO
         eta = 1.0_dp
         IF (ABS(charge) > 100.0_dp*EPSILON(1.0_dp) .AND. &
             (qs_env%admm_env%charge_constrain .OR. qs_env%admm_env%do_admmp)) THEN
            IF (fitted <= 0.0_dp) THEN
               CPABORT("Nonpositive auxiliary charge in ADMM")
            END IF
            eta = charge/fitted
         END IF
         state%bloch%charge_ratio(spin) = eta
         IF (gamma) THEN
            CALL qs_upf_inverse_matrix_scatter(state%bloch%admm(1)%auxiliary%ao, eta*projected, matrices(spin)%matrix, re, im)
            CALL dbcsr_add(matrices(spin)%matrix, re, 0.0_dp, 1.0_dp)
            CALL dbcsr_release(re)
            CALL dbcsr_release(im)
         END IF
      END DO
   END SUBROUTINE qs_upf_admm_project

! **************************************************************************************************
!> \brief Differentiate eta = N/N_aux and S_aux A = Q. The primary metric term enters
!>        the existing orbital response through the energy-weighted density.
!> \param qs_env Quickstep environment.
!> \param state Projection, primary metric and exchange matrices.
!> \param calculate_forces Accumulate atomic gradients and stress.
!> \param grid_energy Smooth exchange correction.
!> \param atom_energy One-center exchange correction.
! **************************************************************************************************
   SUBROUTINE qs_upf_admm_finish(qs_env, state, calculate_forces, grid_energy, atom_energy)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state
      LOGICAL, INTENT(IN)                                :: calculate_forces
      REAL(dp), INTENT(OUT)                              :: grid_energy, atom_energy

      COMPLEX(dp), ALLOCATABLE                           :: aux(:, :, :), correction(:, :, :, :), &
                                                            h(:, :, :), mixed(:, :, :), &
                                                            p(:, :, :), tmp(:, :)
      INTEGER                                            :: info, k, m, n, natom, nk, nspin, spin
      LOGICAL                                            :: gamma
      REAL(dp)                                           :: deriv, eta, fitted, lambda, weight
      REAL(dp), ALLOCATABLE                              :: derivative(:), gradient(:, :)
      TYPE(atomic_kind_type), POINTER                    :: kinds(:)
      TYPE(dbcsr_p_type), POINTER                        :: matrices(:)
      TYPE(qs_force_type), POINTER                       :: force(:)

      gamma = .NOT. ASSOCIATED(state%bloch%kpoints)
      IF (gamma) CALL get_admm_env(qs_env%admm_env, matrix_ks_aux_fit=matrices)
      IF (qs_env%admm_env%purification_method == do_admm_purify_mo_diag) THEN
         ! Add PBEX to the auxiliary Hamiltonian before the native OT and overlap derivatives.
         BLOCK
            TYPE(qs_rho_type), POINTER :: rho
            TYPE(dbcsr_p_type), POINTER :: density(:)
            TYPE(dbcsr_type) :: re, im

            CALL get_admm_env(qs_env%admm_env, rho_aux_fit=rho)
            CALL qs_rho_get(rho, rho_ao=density)
            nspin = SIZE(density)
            ALLOCATE (derivative(nspin))
            ASSOCIATE (ao => state%bloch%admm(1)%auxiliary%ao)
               IF (.NOT. ALLOCATED(state%bloch%charge_ratio)) THEN
                  n = ao%ao_last(SIZE(ao%ao_last))
                  ALLOCATE (state%bloch%charge_ratio(nspin), SOURCE=1.0_dp)
                  ALLOCATE (state%bloch%projected_density(n, n, 1, nspin))
               END IF
               DO spin = 1, nspin
                  CALL qs_upf_inverse_matrix_gather(ao, density(spin)%matrix, tmp)
                  state%bloch%projected_density(:, :, 1, spin) = tmp
               END DO
               CALL qs_upf_admm_correction(qs_env, state, calculate_forces, grid_energy, atom_energy, correction, derivative)
               DO spin = 1, nspin
                  CALL qs_upf_inverse_matrix_scatter(ao, correction(:, :, 1, spin), matrices(spin)%matrix, re, im)
                  CALL dbcsr_add(matrices(spin)%matrix, re, 1.0_dp, 1.0_dp)
                  CALL dbcsr_release(re)
                  CALL dbcsr_release(im)
               END DO
            END ASSOCIATE
         END BLOCK
         RETURN
      END IF
      nspin = SIZE(state%bloch%charge_ratio)
      nk = SIZE(state%bloch%admm)
      n = SIZE(state%bloch%admm(1)%projection, 1)
      m = SIZE(state%bloch%admm(1)%projection, 2)
      IF (.NOT. ALLOCATED(state%admm_lambda)) ALLOCATE (state%admm_lambda(nspin), state%admm_operator(m, m, nk, nspin))
      ALLOCATE (h(n, n, nk), derivative(nspin))
      derivative = 0.0_dp
      grid_energy = 0.0_dp
      atom_energy = 0.0_dp
      IF (qs_env%admm_env%aux_exch_func == do_admm_aux_exch_func_pbex) THEN
         CALL qs_upf_admm_correction(qs_env, state, calculate_forces, grid_energy, atom_energy, correction, derivative)
      END IF
      IF (calculate_forces) THEN
         CALL get_qs_env(qs_env, atomic_kind_set=kinds, force=force, natom=natom)
         ALLOCATE (gradient(3, natom), SOURCE=0.0_dp)
         ALLOCATE (mixed(n, m, nk), aux(n, n, nk), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
      END IF
      weight = 1.0_dp
      DO spin = 1, nspin
         CALL primary_density(qs_env, state, spin, p)
         IF (gamma) THEN
            CALL qs_upf_inverse_matrix_gather(state%bloch%admm(1)%auxiliary%ao, matrices(spin)%matrix, tmp)
            h(:, :, 1) = tmp
         ELSE
            h(:, :, :) = state%exchange_k(:, :, :, spin)
         END IF
         eta = state%bloch%charge_ratio(spin)
         fitted = 0.0_dp
         deriv = derivative(spin)
         ASSOCIATE (pa => state%bloch%projected_density(:, :, :, spin))
         DO k = 1, nk
            IF (.NOT. gamma) weight = state%bloch%weights(k)
            ASSOCIATE (fit => state%bloch%admm(k))
               fitted = fitted + weight*REAL(SUM(CONJG(fit%metric)*pa(:, :, k)), dp)
               deriv = deriv + weight*REAL(SUM(CONJG(h(:, :, k))*pa(:, :, k)), dp)
            END ASSOCIATE
         END DO
         lambda = 0.0_dp
         IF (fitted > 100.0_dp*EPSILON(1.0_dp) .AND. &
             (qs_env%admm_env%charge_constrain .OR. qs_env%admm_env%do_admmp)) lambda = deriv/fitted
         state%admm_lambda(spin) = lambda
         DO k = 1, nk
            IF (.NOT. gamma) weight = state%bloch%weights(k)
            ASSOCIATE (fit => state%bloch%admm(k))
               h(:, :, k) = eta*(h(:, :, k) - lambda*fit%metric)
               IF (ALLOCATED(correction)) h(:, :, k) = h(:, :, k) + correction(:, :, k, spin)
               state%admm_operator(:, :, k, spin) = MATMUL(CONJG(TRANSPOSE(fit%projection)), &
                                                           MATMUL(h(:, :, k), fit%projection)) + lambda*state%metric_k(:, :, k)
               ! A Hermitian variation couples only to the Hermitian part of the RI derivative.
               ASSOCIATE (op => state%admm_operator(:, :, k, spin))
                  op = 0.5_dp*(op + CONJG(TRANSPOSE(op)))
               END ASSOCIATE
               IF (calculate_forces) THEN
                  mixed(:, :, k) = mixed(:, :, k) + weight*MATMUL(h(:, :, k) + CONJG(TRANSPOSE(h(:, :, k))), &
                                                                  MATMUL(fit%projection, p(:, :, k)))
                  aux(:, :, k) = aux(:, :, k) - weight*eta*lambda*pa(:, :, k)
               END IF
            END ASSOCIATE
         END DO
         END ASSOCIATE
      END DO
      IF (.NOT. calculate_forces) RETURN
      DO k = 1, nk
         ASSOCIATE (fit => state%bloch%admm(k))
            CALL zpotrs('L', n, m, fit%factor, n, mixed(:, :, k), n, info)
            CPASSERT(info == 0)
            aux(:, :, k) = aux(:, :, k) - MATMUL(mixed(:, :, k), CONJG(TRANSPOSE(fit%projection)))
            IF (gamma) THEN
               CALL metric_force(qs_env%ks_env, fit%auxiliary%ao, state%frame%ao, aux(:, :, k), mixed(:, :, k), gradient)
            ELSE
               CALL metric_force(qs_env%ks_env, fit%auxiliary%ao, state%bloch%frames(k)%ao, aux(:, :, k), mixed(:, :, k), gradient)
            END IF
         END ASSOCIATE
      END DO
      CALL add_qs_force(gradient, force, "overlap_admm", kinds)
   END SUBROUTINE qs_upf_admm_finish
END MODULE qs_upf_inverse_admm_charge
