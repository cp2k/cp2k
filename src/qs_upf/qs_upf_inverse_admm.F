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
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_upf_inverse,                  ONLY: qs_upf_inverse_response
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_scf_type,&
                                              qs_upf_inverse_type
   USE upf_inverse_quadrature,          ONLY: upf_inverse_pair_response
   USE virial_types,                    ONLY: virial_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: qs_upf_admm_force

CONTAINS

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

      INTEGER                                            :: atom, axis, column
      REAL(dp)                                           :: response, strain(3, 3)
      REAL(dp), ALLOCATABLE                              :: dr(:, :)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(virial_type), POINTER                         :: virial

      CALL get_ks_env(ks_env, upf_inverse=state, para_env=para_env, virial=virial)
      ALLOCATE (dr, MOLD=gradient)
      ASSOCIATE (aux => state%auxiliary%ao, orb => state%frame%ao)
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
      END ASSOCIATE
   END SUBROUTINE qs_upf_admm_force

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
      REAL(dp), INTENT(IN)                               :: w_aux(:, :), w_mixed(:, :), dr(:, :), &
                                                            strain(3, 3)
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
      response = SUM(w_aux*REAL(ds, dp)) + SUM(w_mixed*REAL(dq, dp))
   END FUNCTION projection_response

END MODULE qs_upf_inverse_admm
