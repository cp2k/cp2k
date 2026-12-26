!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Geometry derivatives of the auxiliary and mixed USPP and PAW charge metrics.
! **************************************************************************************************
MODULE qs_upf_inverse_admm
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE pw_grid_types,                   ONLY: pw_grid_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_upf_inverse,                  ONLY: qs_upf_inverse_response
   USE qs_upf_inverse_grid,             ONLY: qs_upf_inverse_grid_metric_dense,&
                                              qs_upf_inverse_grid_prepare
   USE qs_upf_inverse_kpoints,          ONLY: qs_upf_inverse_kpoints_density
   USE qs_upf_inverse_types,            ONLY: qs_upf_admm_kpoint_type,&
                                              qs_upf_inverse_grid_type,&
                                              qs_upf_inverse_kpoints_type,&
                                              qs_upf_inverse_scf_type,&
                                              qs_upf_inverse_type
   USE upf_inverse_quadrature,          ONLY: upf_inverse_pair_response
   USE virial_types,                    ONLY: virial_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: qs_upf_admm_force, qs_upf_admm_force_kp, qs_upf_admm_prepare_kpoints, &
             qs_upf_admm_add_exchange, qs_upf_admm_fit, qs_upf_admm_auxiliary, metric_force

CONTAINS

! **************************************************************************************************
!> \brief Use the same auxiliary basis for the orbital fit and its geometry derivative at Gamma.
!> \param state The charge-dependent ADMM terms keep their basis in a single mesh point.
!> \return Auxiliary frame used for RI exchange.
! **************************************************************************************************
   FUNCTION qs_upf_admm_auxiliary(state) RESULT(aux)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN), TARGET  :: state
      TYPE(qs_upf_inverse_grid_type), POINTER            :: aux

      IF (state%charge_admm) THEN
         aux => state%bloch%admm(1)%auxiliary
      ELSE
         aux => state%auxiliary
      END IF
   END FUNCTION qs_upf_admm_auxiliary

! **************************************************************************************************
!> \brief Factor the auxiliary charge metric and solve S(k) A(k) = Q(k) on the full mesh.
!> \param ks_env Primary Quickstep environment.
!> \param grid Shared integration grid.
!> \param images Periodic translations.
!> \param bloch Orbital and auxiliary basis functions on each member of each star.
!> \param info Error returned by the reconstruction.
!> \param atom_local Use the one-center inverse.
!> \param direct Use pseudo-orbitals.
! **************************************************************************************************
   SUBROUTINE qs_upf_admm_prepare_kpoints(ks_env, grid, images, bloch, info, atom_local, direct)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(pw_grid_type), INTENT(IN)                     :: grid
      INTEGER, INTENT(IN)                                :: images(:, :)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(INOUT)   :: bloch
      INTEGER, INTENT(OUT)                               :: info
      LOGICAL, INTENT(IN), OPTIONAL                      :: atom_local, direct

      INTEGER                                            :: k

      info = 0
      ALLOCATE (bloch%admm(SIZE(bloch%weights)))
      DO k = 1, SIZE(bloch%weights)
         ASSOCIATE (fit => bloch%admm(k), orb => bloch%frames(k))
            CALL qs_upf_inverse_grid_prepare(ks_env, grid, images, bloch%reduced_k(:, k), fit%auxiliary, &
                                             info, atom_local, direct, 'AUX_FIT')
            IF (info /= 0) RETURN
            CALL qs_upf_admm_fit(orb, fit)
         END ASSOCIATE
      END DO
   END SUBROUTINE qs_upf_admm_prepare_kpoints

! **************************************************************************************************
!> \brief Solve the metric projection equation for one orbital basis.
!> \param orb Primary basis.
!> \param fit Auxiliary basis, charge metric and projection.
! **************************************************************************************************
   SUBROUTINE qs_upf_admm_fit(orb, fit)
      TYPE(qs_upf_inverse_grid_type), INTENT(IN)         :: orb
      TYPE(qs_upf_admm_kpoint_type), INTENT(INOUT)       :: fit

      INTEGER                                            :: info, n

      CALL qs_upf_inverse_grid_metric_dense(fit%auxiliary, orb%ao%radial_q, fit%factor)
      CALL qs_upf_inverse_grid_metric_dense(fit%auxiliary, orb%ao%radial_q, fit%projection, right_frame=orb)
      n = SIZE(fit%factor, 1)
      ALLOCATE (fit%metric, SOURCE=fit%factor)
      CALL zpotrf('L', n, fit%factor, n, info)
      IF (info /= 0) CPABORT("The ADMM auxiliary charge metric is not positive definite")
      CALL zpotrs('L', n, SIZE(fit%projection, 2), fit%factor, n, fit%projection, n, info)
      CPASSERT(info == 0)
   END SUBROUTINE qs_upf_admm_fit

! **************************************************************************************************
!> \brief Return exchange to the primary basis before symmetry reduction.
!> \param bloch Mesh with optional auxiliary projections.
!> \param exchange Exchange operator in the selected basis.
!> \param dense Primary Hamiltonian on the full mesh.
! **************************************************************************************************
   SUBROUTINE qs_upf_admm_add_exchange(bloch, exchange, dense)
      TYPE(qs_upf_inverse_kpoints_type), INTENT(IN)      :: bloch
      COMPLEX(dp), INTENT(IN)                            :: exchange(:, :, :)
      COMPLEX(dp), INTENT(INOUT)                         :: dense(:, :, :)

      INTEGER                                            :: k

      IF (.NOT. ALLOCATED(bloch%admm)) THEN
         dense(:, :, :) = dense + exchange
         RETURN
      END IF
      DO k = 1, SIZE(bloch%weights)
         ASSOCIATE (a => bloch%admm(k)%projection)
            dense(:, :, k) = dense(:, :, k) + MATMUL(CONJG(TRANSPOSE(a)), MATMUL(exchange(:, :, k), a))
         END ASSOCIATE
      END DO
   END SUBROUTINE qs_upf_admm_add_exchange

! **************************************************************************************************
!> \brief Differentiate S A = Q at fixed reduced k. The full mesh already contains all star members.
!> \param ks_env Quickstep environment.
!> \param state Exchange matrices and projection factors.
!> \param gradient Atomic gradients in particle order.
! **************************************************************************************************
   SUBROUTINE qs_upf_admm_force_kp(ks_env, state, gradient)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      REAL(dp), INTENT(INOUT)                            :: gradient(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: density(:, :, :), w_aux(:, :), &
                                                            w_mixed(:, :, :)
      INTEGER                                            :: info, k, n, spin

      IF (.NOT. ALLOCATED(state%exchange_k)) RETURN
      ASSOCIATE (bloch => state%bloch)
         n = SIZE(state%exchange_k, 1)
         ALLOCATE (w_aux(n, n))
         ALLOCATE (w_mixed(n, bloch%nao, SIZE(bloch%weights)), SOURCE=CMPLX(0.0_dp, 0.0_dp, dp))
         DO spin = 1, SIZE(state%exchange_k, 4)
            CALL qs_upf_inverse_kpoints_density(bloch, spin, density)
            DO k = 1, SIZE(bloch%weights)
               ASSOCIATE (h => state%exchange_k(:, :, k, spin), a => bloch%admm(k)%projection)
                  w_mixed(:, :, k) = w_mixed(:, :, k) + bloch%weights(k)* &
                                     MATMUL(h + CONJG(TRANSPOSE(h)), MATMUL(a, density(:, :, k)))
               END ASSOCIATE
            END DO
         END DO
         DO k = 1, SIZE(bloch%weights)
            ASSOCIATE (fit => bloch%admm(k))
               CALL zpotrs('L', n, bloch%nao, fit%factor, n, w_mixed(:, :, k), n, info)
               CPASSERT(info == 0)
               w_aux(:, :) = -MATMUL(w_mixed(:, :, k), CONJG(TRANSPOSE(fit%projection)))
               CALL metric_force(ks_env, fit%auxiliary%ao, bloch%frames(k)%ao, w_aux, w_mixed(:, :, k), gradient)
            END ASSOCIATE
         END DO
      END ASSOCIATE
   END SUBROUTINE qs_upf_admm_force_kp

! **************************************************************************************************
!> \brief Contract the derivative of A = S_aux^(-1) Q with the ADMM energy gradient.
!> \param ks_env Primary and auxiliary orbital representations.
!> \param w_aux Energy derivative with respect to the auxiliary metric.
!> \param w_mixed Energy derivative with respect to the mixed metric.
!> \param gradient Atomic gradients in particle order.
! **************************************************************************************************
   SUBROUTINE qs_upf_admm_force(ks_env, w_aux, w_mixed, gradient)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      REAL(dp), INTENT(IN)                               :: w_aux(:, :), w_mixed(:, :)
      REAL(dp), INTENT(INOUT)                            :: gradient(:, :)

      TYPE(qs_upf_inverse_grid_type), POINTER            :: aux
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      aux => qs_upf_admm_auxiliary(state)
      CALL metric_force(ks_env, aux%ao, state%frame%ao, CMPLX(w_aux, KIND=dp), CMPLX(w_mixed, KIND=dp), gradient)
   END SUBROUTINE qs_upf_admm_force

! **************************************************************************************************
!> \brief Accumulate metric derivatives for a single k-point in the atomic gradient and virial.
!> \param ks_env Quickstep environment.
!> \param aux Auxiliary basis.
!> \param orb Orbital basis.
!> \param w_aux Auxiliary metric derivative of the energy.
!> \param w_mixed Mixed metric derivative of the energy.
!> \param gradient Atomic gradients in particle order.
! **************************************************************************************************
   SUBROUTINE metric_force(ks_env, aux, orb, w_aux, w_mixed, gradient)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: aux, orb
      COMPLEX(dp), INTENT(IN)                            :: w_aux(:, :), w_mixed(:, :)
      REAL(dp), INTENT(INOUT)                            :: gradient(:, :)

      INTEGER                                            :: atom, axis, column
      REAL(dp)                                           :: response, strain(3, 3)
      REAL(dp), ALLOCATABLE                              :: dr(:, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(virial_type), POINTER                         :: virial

      CALL get_ks_env(ks_env, para_env=para_env, virial=virial)
      ALLOCATE (dr, MOLD=gradient)
      strain = 0.0_dp
      DO atom = 1, SIZE(dr, 2)
         DO axis = 1, 3
            dr = 0.0_dp
            dr(axis, atom) = 1.0_dp
            response = projection_response(aux, orb, w_aux, w_mixed, dr, strain)
            IF (para_env%is_source()) gradient(axis, atom) = gradient(axis, atom) + response
         END DO
      END DO
      IF (virial%pv_availability .AND. .NOT. virial%pv_numer) THEN
         DO column = 1, 3
            DO axis = 1, 3
               strain = 0.0_dp
               strain(axis, column) = 1.0_dp
               dr(:, :) = MATMUL(strain, orb%positions)
               response = projection_response(aux, orb, w_aux, w_mixed, dr, strain)
               IF (para_env%is_source()) THEN
                  virial%pv_virial(axis, column) = virial%pv_virial(axis, column) - response
                  virial%pv_overlap(axis, column) = virial%pv_overlap(axis, column) - response
               END IF
            END DO
         END DO
      END IF
   END SUBROUTINE metric_force

! **************************************************************************************************
!> \brief Differentiate the two soft overlaps and their projector contributions on the same grid.
!> \param aux Auxiliary frame.
!> \param orb Primary frame.
!> \param w_aux Auxiliary metric derivative of the energy.
!> \param w_mixed Mixed metric derivative of the energy.
!> \param dr Atomic displacements, including affine motion for a strain.
!> \param strain Infinitesimal cell deformation.
!> \return Directional energy derivative.
! **************************************************************************************************
   FUNCTION projection_response(aux, orb, w_aux, w_mixed, dr, strain) RESULT(response)
      TYPE(qs_upf_inverse_type), INTENT(IN), TARGET      :: aux, orb
      COMPLEX(dp), INTENT(IN)                            :: w_aux(:, :), w_mixed(:, :)
      REAL(dp), INTENT(IN)                               :: dr(:, :), strain(3, 3)
      REAL(dp)                                           :: response

      COMPLEX(dp), ALLOCATABLE                           :: da(:, :), db(:, :), dq(:, :), ds(:, :), &
                                                            dsa(:, :), dsb(:, :)
      INTEGER                                            :: atom, p, row
      REAL(dp)                                           :: dc(3, 3), dk(3), dv
      REAL(dp), ALLOCATABLE                              :: dx(:, :)
      REAL(dp), POINTER                                  :: weights(:)

      dk = 0.0_dp
      dc = MATMUL(strain, orb%cell)
      dv = strain(1, 1) + strain(2, 2) + strain(3, 3)
      ALLOCATE (dx, MOLD=orb%points)
      dx(:, :) = MATMUL(strain, orb%points)
      ! The positive and negative patch contributions move with the same atom.
      DO p = 1, orb%patch_points
         atom = orb%center_atoms(orb%patch_center(p))
         row = orb%coarse_points + p
         dx(:, row) = dx(:, row) + dr(:, atom) - MATMUL(strain, orb%positions(:, atom))
         dx(:, row + orb%patch_points) = dx(:, row)
      END DO
      ALLOCATE (da, MOLD=aux%coefficients)
      ALLOCATE (db, MOLD=orb%coefficients)
      ALLOCATE (dsa, MOLD=aux%soft)
      ALLOCATE (dsb, MOLD=orb%soft)
      CALL qs_upf_inverse_response(aux, dx, dr, dc, dk, dv*aux%weights, da, dsa)
      CALL qs_upf_inverse_response(orb, dx, dr, dc, dk, dv*orb%weights, db, dsb)
      weights => orb%weights
      IF (ALLOCATED(orb%metric_weights)) weights => orb%metric_weights
      ALLOCATE (ds(SIZE(da, 2), SIZE(da, 2)), dq(SIZE(da, 2), SIZE(db, 2)))
      CALL upf_inverse_pair_response(aux%soft, aux%soft, weights, dsa, dsa, dv*weights, ds, orb%point_comm)
      CALL upf_inverse_pair_response(aux%soft, orb%soft, weights, dsa, dsb, dv*weights, dq, orb%point_comm)
      ASSOCIATE (a => aux%coefficients, b => orb%coefficients, q => orb%radial_q)
         ds(:, :) = ds + MATMUL(CONJG(TRANSPOSE(da)), MATMUL(q, a)) + MATMUL(CONJG(TRANSPOSE(a)), MATMUL(q, da))
         dq(:, :) = dq + MATMUL(CONJG(TRANSPOSE(da)), MATMUL(q, b)) + MATMUL(CONJG(TRANSPOSE(a)), MATMUL(q, db))
      END ASSOCIATE
      response = REAL(SUM(CONJG(w_aux)*ds) + SUM(CONJG(w_mixed)*dq), dp)
   END FUNCTION projection_response

END MODULE qs_upf_inverse_admm
