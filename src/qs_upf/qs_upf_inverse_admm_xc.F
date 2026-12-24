!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Semilocal exchange correction for ADMM in the USPP and PAW auxiliary basis.
! **************************************************************************************************
MODULE qs_upf_inverse_admm_xc
   USE accint_weights_forces,           ONLY: accint_weight_force
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE cp_control_types,                ONLY: dft_control_type
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE paw_types,                       ONLY: paw_potential_type
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_grids,                        ONLY: pw_grid_compare
   USE pw_methods,                      ONLY: pw_axpy,&
                                              pw_transfer
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: add_qs_force,&
                                              qs_force_type
   USE qs_ks_types,                     ONLY: get_ks_env
   USE qs_rho_types,                    ONLY: qs_rho_type
   USE qs_upf_inverse_augmentation,     ONLY: qs_upf_inverse_augmentation_prepare
   USE qs_upf_inverse_core,             ONLY: qs_upf_inverse_core_force
   USE qs_upf_inverse_grid,             ONLY: qs_upf_inverse_grid_collocate_dense,&
                                              qs_upf_inverse_grid_integrate_dense,&
                                              qs_upf_inverse_grid_response
   USE qs_upf_inverse_paw,              ONLY: qs_upf_inverse_paw_evaluate,&
                                              qs_upf_inverse_paw_response
   USE qs_upf_inverse_scf_xc,           ONLY: qs_upf_inverse_scf_xc_evaluate,&
                                              qs_upf_inverse_scf_xc_response
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_scf_type
   USE virial_types,                    ONLY: virial_type
   USE xc,                              ONLY: xc_exc_pw_create,&
                                              xc_vxc_pw_create
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: qs_upf_admm_correction

CONTAINS

! **************************************************************************************************
!> \brief Apply the spin-dependent rescaling to valence exchange relative to the empty valence shell.
!>        This counts frozen-core exchange once even when the two charge ratios differ.
!> \param qs_env Quickstep environment.
!> \param state Charge ratios and projected density matrices.
!> \param forces Include geometry derivatives.
!> \param grid Smooth exchange energy.
!> \param atom One-center exchange energy.
!> \param correction Derivative with respect to the projected density at fixed charge ratio.
!> \param derivative Partial derivatives with respect to the spin charge ratios.
! **************************************************************************************************
   SUBROUTINE qs_upf_admm_correction(qs_env, state, forces, grid, atom, correction, derivative)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state
      LOGICAL, INTENT(IN)                                :: forces
      REAL(dp), INTENT(OUT)                              :: grid, atom
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: correction(:, :, :, :)
      REAL(dp), INTENT(OUT)                              :: derivative(:)

      COMPLEX(dp), ALLOCATABLE                           :: v(:, :, :, :)
      INTEGER                                            :: k, ns, spin
      REAL(dp)                                           :: energies(2), part(2), power, scale, &
                                                            zero(2)
      REAL(dp), ALLOCATABLE                              :: factors(:), weights(:)
      TYPE(pw_env_type), POINTER                         :: env
      TYPE(pw_pool_type), POINTER                        :: pool, xc_pool
      TYPE(pw_r3d_rs_type), POINTER                      :: core
      TYPE(qs_upf_inverse_scf_type)                      :: context

      ns = SIZE(derivative)
      ALLOCATE (weights(SIZE(state%bloch%admm)), SOURCE=1.0_dp)
      IF (ASSOCIATED(state%bloch%kpoints)) weights(:) = state%bloch%weights
      ALLOCATE (correction, MOLD=state%bloch%projected_density)
      ALLOCATE (context%xc_matrices, MOLD=correction)
      CALL qs_upf_inverse_augmentation_prepare(qs_env%ks_env, state%bloch%admm(1)%auxiliary%ao, context%augmentation)
      CALL get_ks_env(qs_env%ks_env, rho_nlcc=core, pw_env=env)
      CALL pw_env_get(env, auxbas_pw_pool=pool, xc_pw_pool=xc_pool)
      IF (.NOT. pw_grid_compare(pool%pw_grid, xc_pool%pw_grid)) THEN
         CPABORT("UPF ADMM exchange correction requires a common density and XC grid")
      END IF
      power = 0.0_dp
      IF (qs_env%admm_env%do_admmp) power = 2.0_dp
      IF (qs_env%admm_env%do_admms) power = 2.0_dp/3.0_dp
      ASSOCIATE (eta => state%bloch%charge_ratio, pa => state%bloch%projected_density)
         ALLOCATE (factors, SOURCE=eta**power)
         zero = 0.0_dp
         IF (power /= 0.0_dp .AND. (ASSOCIATED(core) .OR. ALLOCATED(state%paw))) THEN
            context%xc_matrices = CMPLX(0.0_dp, 0.0_dp, dp)
            CALL component(qs_env, state, context, weights, forces, 1.0_dp - SUM(factors), zero, v)
         END IF
         energies = zero
         derivative = 0.0_dp
         IF (power == 0.0_dp) THEN
            ! ADMM2 and ADMMQ need only one evaluation for both spins.
            DO spin = 1, ns
               context%xc_matrices(:, :, :, spin) = eta(spin)*pa(:, :, :, spin)
            END DO
            CALL component(qs_env, state, context, weights, forces, 1.0_dp, energies, v)
         END IF
         DO spin = 1, ns
            IF (power /= 0.0_dp) THEN
               context%xc_matrices = CMPLX(0.0_dp, 0.0_dp, dp)
               scale = MERGE(eta(spin), 1.0_dp, qs_env%admm_env%charge_constrain)
               context%xc_matrices(:, :, :, spin) = scale*pa(:, :, :, spin)
               CALL component(qs_env, state, context, weights, forces, factors(spin), part, v)
               energies = energies + factors(spin)*(part - zero)
               derivative(spin) = power*factors(spin)*SUM(part - zero)/eta(spin)
            END IF
            correction(:, :, :, spin) = factors(spin)*v(:, :, :, spin)
            IF (qs_env%admm_env%charge_constrain) THEN
               DO k = 1, SIZE(weights)
                  derivative(spin) = derivative(spin) + weights(k)*REAL(SUM(CONJG(correction(:, :, k, spin))*pa(:, :, k, spin)), dp)
               END DO
               correction(:, :, :, spin) = eta(spin)*correction(:, :, :, spin)
            END IF
         END DO
      END ASSOCIATE
      grid = energies(1)
      atom = energies(2)
   END SUBROUTINE qs_upf_admm_correction

! **************************************************************************************************
!> \brief Evaluate smooth, atom-grid and PAW exchange with one common projected density.
!> \param qs_env Quickstep environment.
!> \param state Primary state with auxiliary projections.
!> \param context Auxiliary density and local XC response.
!> \param weights Normalized k-point weights.
!> \param forces Include geometry derivatives.
!> \param factor Coefficient of this term in the energy.
!> \param energies Smooth and atomic exchange contributions.
!> \param v Auxiliary potential on the full mesh.
! **************************************************************************************************
   SUBROUTINE component(qs_env, state, context, weights, forces, factor, energies, v)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state, context
      REAL(dp), INTENT(IN)                               :: weights(:)
      LOGICAL, INTENT(IN)                                :: forces
      REAL(dp), INTENT(IN)                               :: factor
      REAL(dp), INTENT(OUT)                              :: energies(2)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: v(:, :, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: h(:, :), onsite(:, :, :, :)
      INTEGER                                            :: i, k, ns, s
      LOGICAL                                            :: stress
      REAL(dp)                                           :: cutoff, epaw(3), gcut, tensor(3, 3), &
                                                            volume
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(paw_potential_type), ALLOCATABLE              :: paw(:)
      TYPE(pw_c1d_gs_type), POINTER                      :: fourier(:)
      TYPE(pw_env_type), POINTER                         :: env
      TYPE(pw_pool_type), POINTER                        :: pool
      TYPE(pw_r3d_rs_type)                               :: field, gradient(3), kinetic
      TYPE(pw_r3d_rs_type), POINTER                      :: core, mask, potential(:), rho(:), &
                                                            tau(:), vtau(:)
      TYPE(section_vals_type), POINTER                   :: functional, xc_section
      TYPE(virial_type), POINTER                         :: virial

      NULLIFY (potential, tau, vtau, mask)
      xc_section => qs_env%admm_env%xc_section_aux
      CALL get_ks_env(qs_env%ks_env, pw_env=env, virial=virial, dft_control=control, rho_nlcc=core, &
                      xcint_weights=mask)
      CALL pw_env_get(env, auxbas_pw_pool=pool)
      stress = forces .AND. virial%pv_availability .AND. .NOT. virial%pv_numer
      ns = SIZE(context%xc_matrices, 4)
      ALLOCATE (rho(ns), fourier(ns))
      CALL field%create(pool%pw_grid)
      CALL kinetic%create(pool%pw_grid)
      DO i = 1, 3
         CALL gradient(i)%create(pool%pw_grid)
      END DO
      DO s = 1, ns
         CALL rho(s)%create(pool%pw_grid)
         CALL fourier(s)%create(pool%pw_grid)
         rho(s)%array = 0.0_dp
         DO k = 1, SIZE(weights)
            CALL qs_upf_inverse_grid_collocate_dense(state%bloch%admm(k)%auxiliary, context%xc_matrices(:, :, k, s), &
                                                 field, gradient, kinetic, augmentation=context%augmentation, fourier_charge=.TRUE.)
            CALL pw_axpy(field, rho(s), weights(k))
         END DO
         IF (ASSOCIATED(core)) CALL pw_axpy(core, rho(s))
         CALL pw_transfer(rho(s), fourier(s))
      END DO
      IF (forces .AND. ASSOCIATED(mask)) THEN
         BLOCK
            TYPE(qs_rho_type), POINTER :: unused
            TYPE(pw_r3d_rs_type), POINTER :: unweighted
            NULLIFY (unused, unweighted)
            CALL xc_exc_pw_create(rho, fourier, tau, xc_section, unweighted, pool, field)
            field%array = factor*field%array
            CALL accint_weight_force(qs_env, unused, unused, 0, xc_section, integrand=field)
         END BLOCK
      END IF
      CALL xc_vxc_pw_create(potential, vtau, energies(1), rho, fourier, tau, xc_section, mask, pool, stress, tensor)
      CPASSERT(.NOT. ASSOCIATED(vtau))
      energies(2) = 0.0_dp
      IF (control%qs_control%gapw_xc .OR. control%qs_control%gapw) THEN
         CALL qs_upf_inverse_scf_xc_evaluate(qs_env%ks_env, rho, xc_section, energies(2), potential, auxiliary=context)
      END IF
      DO i = 1, 3
         gradient(i)%array = 0.0_dp
      END DO
      kinetic%array = 0.0_dp
      ALLOCATE (v, MOLD=context%xc_matrices)
      volume = 0.0_dp
      DO s = 1, ns
         DO k = 1, SIZE(weights)
            CALL qs_upf_inverse_grid_integrate_dense(state%bloch%admm(k)%auxiliary, potential(s), gradient, kinetic, h, &
                                                     augmentation=context%augmentation, fourier_charge=.TRUE.)
            v(:, :, k, s) = h
            IF (stress) volume = volume + weights(k)*REAL(SUM(CONJG(h)*context%xc_matrices(:, :, k, s)), dp)
         END DO
         CALL rho(s)%release()
         CALL fourier(s)%release()
      END DO
      DEALLOCATE (rho, fourier)
      IF (ALLOCATED(context%xc%operators)) v(:, :, :, :) = v + context%xc%operators
      IF (ALLOCATED(state%paw)) THEN
         ALLOCATE (onsite, MOLD=v)
         functional => section_vals_get_subs_vals(xc_section, "XC_FUNCTIONAL")
         CALL section_vals_val_get(xc_section, "DENSITY_CUTOFF", r_val=cutoff)
         CALL section_vals_val_get(xc_section, "GRADIENT_CUTOFF", r_val=gcut)
         CALL qs_upf_inverse_paw_evaluate(state%paw, state%bloch%admm%auxiliary, context%xc_matrices, weights, &
                                          functional, cutoff, gcut, epaw, onsite, paw, .TRUE., xc_only=.TRUE.)
         energies(2) = energies(2) + epaw(2)
         v(:, :, :, :) = v + onsite
      END IF
      IF (forces) THEN
         IF (stress) THEN
            virial%pv_exc = virial%pv_exc - factor*tensor
            virial%pv_virial = virial%pv_virial - factor*tensor
         END IF
         CALL geometry(qs_env, state, context, weights, potential, gradient, kinetic, paw, factor, volume, stress)
         IF (ASSOCIATED(core)) THEN
            DO s = 1, ns
               potential(s)%array = factor*potential(s)%array
            END DO
            CALL qs_upf_inverse_core_force(qs_env, potential)
         END IF
      END IF
      DO s = 1, ns
         CALL pool%give_back_pw(potential(s))
      END DO
      DEALLOCATE (potential)
      DO i = 1, 3
         CALL gradient(i)%release()
      END DO
      CALL field%release()
      CALL kinetic%release()
   END SUBROUTINE component

! **************************************************************************************************
!> \brief Contract the auxiliary exchange potential with orbital and augmentation derivatives.
!> \param qs_env Quickstep environment.
!> \param state Orbital and auxiliary bases.
!> \param context Projected densities and atom quadrature.
!> \param weights Normalized k-point weights.
!> \param potential Unweighted grid potential.
!> \param zeros Zero gradient field.
!> \param zero Zero scalar field.
!> \param paw Optional PAW potentials.
!> \param factor Coefficient of this term in the energy.
!> \param volume Integrated valence potential to remove the operator integration measure.
!> \param stress Include strain derivatives.
! **************************************************************************************************
   SUBROUTINE geometry(qs_env, state, context, weights, potential, zeros, zero, paw, factor, volume, stress)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state, context
      REAL(dp), INTENT(IN)                               :: weights(:)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: potential(:), zeros(3), zero
      TYPE(paw_potential_type), ALLOCATABLE, INTENT(IN)  :: paw(:)
      REAL(dp), INTENT(IN)                               :: factor, volume
      LOGICAL, INTENT(IN)                                :: stress

      COMPLEX(dp), ALLOCATABLE                           :: dh(:, :), ds(:, :)
      INTEGER                                            :: i, j, k, n, s
      REAL(dp)                                           :: dc(3, 3), partial, response
      REAL(dp), ALLOCATABLE                              :: dk(:, :), dr(:, :), gradient(:, :)
      TYPE(atomic_kind_type), POINTER                    :: kinds(:)
      TYPE(mp_para_env_type), POINTER                    :: comm
      TYPE(qs_force_type), POINTER                       :: force(:)
      TYPE(virial_type), POINTER                         :: virial

      CALL get_qs_env(qs_env, atomic_kind_set=kinds, force=force, para_env=comm, virial=virial, natom=n)
      ALLOCATE (gradient(3, n), dr(3, n), dk(3, SIZE(weights)), SOURCE=0.0_dp)
      ASSOCIATE (frames => state%bloch%admm)
         DO j = 1, n + MERGE(3, 0, stress)
            DO i = 1, 3
               dr = 0.0_dp
               dc = 0.0_dp
               IF (j <= n) THEN
                  dr(i, j) = 1.0_dp
               ELSE
                  dr(i, :) = frames(1)%auxiliary%ao%positions(j - n, :)
                  dc(i, :) = frames(1)%auxiliary%ao%cell(j - n, :)
               END IF
               response = 0.0_dp
               DO s = 1, SIZE(potential)
                  DO k = 1, SIZE(weights)
                     ASSOCIATE (frame => frames(k)%auxiliary)
                        CALL qs_upf_inverse_grid_response(frame, context%augmentation, frame%ao%radial_q, potential(s), &
                                                          zeros, zero, dr, dc, dk(:, k), zero, zeros, zero, dh, ds)
                     END ASSOCIATE
                     response = response + weights(k)*REAL(SUM(CONJG(dh)*context%xc_matrices(:, :, k, s)), dp)
                  END DO
               END DO
               IF (ASSOCIATED(context%xc_grid)) THEN
                  CALL qs_upf_inverse_scf_xc_response(qs_env%ks_env, dr, dc, dk, partial, auxiliary=context)
                  response = response + partial
               END IF
               IF (ALLOCATED(paw)) THEN
                  CALL qs_upf_inverse_paw_response(frames%auxiliary, context%xc_matrices, weights, paw, dr, dc, dk, partial)
                  response = response + partial
               END IF
               IF (.NOT. comm%is_source()) CYCLE
               IF (j <= n) THEN
                  gradient(i, j) = factor*response
               ELSE
                  IF (i == j - n) response = response - volume
                  virial%pv_virial(i, j - n) = virial%pv_virial(i, j - n) - factor*response
                  virial%pv_exc(i, j - n) = virial%pv_exc(i, j - n) - factor*response
               END IF
            END DO
         END DO
      END ASSOCIATE
      CALL add_qs_force(gradient, force, "overlap_admm", kinds)
   END SUBROUTINE geometry
END MODULE qs_upf_inverse_admm_xc
