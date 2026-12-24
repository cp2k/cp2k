!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
!> \brief Native partial-core XC source and derivatives from the same original UPF Fourier map.
MODULE qs_upf_inverse_core
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE cell_types,                      ONLY: cell_type
   USE cp_control_types,                ONLY: dft_control_type
   USE kinds,                           ONLY: dp
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE pw_methods,                      ONLY: pw_axpy,&
                                              pw_integral_ab,&
                                              pw_transfer,&
                                              pw_zero
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_collocate_density,            ONLY: calculate_rho_nlcc
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_kind_types,                   ONLY: has_augmented_upf,&
                                              qs_kind_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type,&
                                              set_ks_env
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_scf_type
   USE rs_pw_interface,                 ONLY: pw_real_transfer
   USE upf_core,                        ONLY: upf_core_fourier
   USE upf_types,                       ONLY: atom_upfpot_type,&
                                              upf_nlcc_kinetic
   USE virial_types,                    ONLY: virial_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: qs_upf_inverse_core_collocate, qs_upf_inverse_core_force, qs_upf_inverse_core_kinetic

   PUBLIC :: qs_upf_inverse_core_tau_table, qs_upf_nc_core_prepare, qs_upf_core_kinetic_add

CONTAINS

! **************************************************************************************************
!> \brief Select Gaussian nonlinear cores without counting any tabulated UPF core twice.
!> \param kinds Atomic kinds of the mixed system.
!> \param mask Atomic kinds with a native GTH core.
! **************************************************************************************************
   SUBROUTINE gth_core_mask(kinds, mask)
      TYPE(qs_kind_type), INTENT(IN)                     :: kinds(:)
      LOGICAL, INTENT(OUT)                               :: mask(:)

      INTEGER                                            :: kind

      mask = .FALSE.
      DO kind = 1, SIZE(kinds)
         IF (kinds(kind)%ghost) CYCLE
         IF (ASSOCIATED(kinds(kind)%gth_potential)) mask(kind) = kinds(kind)%gth_potential%nlcc
      END DO
   END SUBROUTINE gth_core_mask

! **************************************************************************************************
!> \brief Replace the auxiliary Gaussian core fit by the original core's native Fourier image.
!>        Called once for each newly prepared inverse geometry. Real and reciprocal core sources
!>        share the native real-field projection and prescribed spin split.
!> \param ks_env Live inverse KS environment with allocated native partial-core storage.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_core_collocate(ks_env)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env

      COMPLEX(dp), ALLOCATABLE                           :: values(:)
      INTEGER                                            :: atom, kind
      LOGICAL, ALLOCATABLE                               :: native_kinds(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(pw_c1d_gs_type), POINTER                      :: core_g
      TYPE(pw_r3d_rs_type)                               :: core_tau, native_core
      TYPE(pw_r3d_rs_type), POINTER                      :: core_r
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, rho_nlcc=core_r, rho_nlcc_g=core_g, dft_control=control, &
                      cell=cell, particle_set=atoms, qs_kind_set=kinds, upf_inverse=state)
      IF (.NOT. ASSOCIATED(core_r)) RETURN
      CPASSERT(ASSOCIATED(core_g))
      CPASSERT(ASSOCIATED(core_r%pw_grid, core_g%pw_grid))
      CPASSERT(ALL(cell%perd == 1))
      ALLOCATE (values(SIZE(core_g%array)))
      core_g%array = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (control%use_kinetic_energy_density) THEN
         CALL state%core_tau_g%create(core_g%pw_grid)
         state%core_tau_g%array = CMPLX(0.0_dp, 0.0_dp, dp)
      END IF
      DO atom = 1, SIZE(atoms)
         kind = atoms(atom)%atomic_kind%kind_number
         IF (kinds(kind)%ghost .OR. .NOT. ASSOCIATED(kinds(kind)%sgp_potential)) CYCLE
         CALL upf_core_fourier(kinds(kind)%sgp_potential%upf_data, core_g%pw_grid%g, atoms(atom)%r, &
                               core_g%pw_grid%vol, values)
         core_g%array = core_g%array + values/REAL(control%nspins, dp)
         IF (control%use_kinetic_energy_density) THEN
            CALL core_kinetic_fourier(kinds(kind)%sgp_potential%upf_data, state, kind, &
                                      core_g%pw_grid%g, atoms(atom)%r, core_g%pw_grid%vol, values)
            state%core_tau_g%array = state%core_tau_g%array + values/REAL(control%nspins, dp)
         END IF
      END DO
      CALL pw_transfer(core_g, core_r)
      ALLOCATE (native_kinds(SIZE(kinds)))
      CALL gth_core_mask(kinds, native_kinds)
      IF (ANY(native_kinds)) THEN
         CALL native_core%create(core_r%pw_grid)
         CALL calculate_rho_nlcc(native_core, ks_env=ks_env, kind_mask=native_kinds)
         core_r%array = core_r%array + native_core%array
         CALL native_core%release()
      END IF
      CALL pw_transfer(core_r, core_g)
      IF (control%use_kinetic_energy_density) THEN
         CALL core_tau%create(core_g%pw_grid)
         CALL pw_transfer(state%core_tau_g, core_tau)
         CALL pw_transfer(core_tau, state%core_tau_g)
         CALL core_tau%release()
      END IF
   END SUBROUTINE qs_upf_inverse_core_collocate

! **************************************************************************************************
!> \brief Collocate explicitly supplied NC core tau on the native auxiliary grid.
!> \param ks_env Geometry and model-core source field.
! **************************************************************************************************
   SUBROUTINE qs_upf_nc_core_prepare(ks_env)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env

      CHARACTER(LEN=256)                                 :: reason
      COMPLEX(dp), ALLOCATABLE                           :: values(:)
      INTEGER                                            :: atom, kind
      LOGICAL                                            :: available
      REAL(dp), ALLOCATABLE                              :: radial(:)
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(pw_c1d_gs_type), POINTER                      :: core_g, tau_g
      TYPE(pw_r3d_rs_type)                               :: tau_r
      TYPE(qs_kind_type), POINTER                        :: kinds(:)

      CALL get_ks_env(ks_env, dft_control=control)
      IF (.NOT. control%use_kinetic_energy_density) RETURN
      IF (.NOT. (control%qs_control%gpw .OR. control%qs_control%gapw_xc .OR. control%qs_control%gapw)) RETURN
      CALL get_ks_env(ks_env, qs_kind_set=kinds, particle_set=atoms, rho_nlcc_g=core_g, rho_nlcc_tau_g=tau_g)
      IF (has_augmented_upf(kinds)) RETURN
      IF (ASSOCIATED(tau_g)) CALL pw_zero(tau_g)
      DO atom = 1, SIZE(atoms)
         kind = atoms(atom)%atomic_kind%kind_number
         IF (kinds(kind)%ghost) CYCLE
         IF (.NOT. ASSOCIATED(kinds(kind)%sgp_potential)) CYCLE
         IF (.NOT. ALLOCATED(kinds(kind)%sgp_potential%upf_data)) CYCLE
         IF (.NOT. ALLOCATED(kinds(kind)%sgp_potential%upf_data%tau_nlcc)) CYCLE
         CALL upf_nlcc_kinetic(kinds(kind)%sgp_potential%upf_data, radial, available, reason)
         IF (.NOT. available) CPABORT(TRIM(reason))
         IF (ALL(radial == 0.0_dp)) CYCLE
         IF (.NOT. ASSOCIATED(tau_g)) THEN
            CPASSERT(ASSOCIATED(core_g))
            ALLOCATE (tau_g)
            CALL tau_g%create(core_g%pw_grid)
            CALL pw_zero(tau_g)
            CALL set_ks_env(ks_env, rho_nlcc_tau_g=tau_g)
         END IF
         IF (.NOT. ALLOCATED(values)) ALLOCATE (values(SIZE(tau_g%array)))
         CALL upf_core_fourier(kinds(kind)%sgp_potential%upf_data, tau_g%pw_grid%g, atoms(atom)%r, &
                               tau_g%pw_grid%vol, values, radial_field=radial)
         tau_g%array = tau_g%array + values/REAL(control%nspins, dp)
      END DO
      IF (ASSOCIATED(tau_g)) THEN
         CALL tau_r%create(tau_g%pw_grid)
         CALL pw_transfer(tau_g, tau_r)
         CALL pw_transfer(tau_r, tau_g)
         CALL tau_r%release()
      END IF
   END SUBROUTINE qs_upf_nc_core_prepare

! **************************************************************************************************
!> \brief Add the smooth frozen-core kinetic density to the XC grid or restore the valence field.
!> \param ks_env Prepared geometry and frozen-core source.
!> \param kinetic Kinetic-density fields, one per spin.
!> \param scale Plus one before evaluating XC and minus one afterwards.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_core_kinetic(ks_env, kinetic, scale)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: kinetic(:)
      REAL(dp), INTENT(IN)                               :: scale

      TYPE(pw_c1d_gs_type), POINTER                      :: core_tau_g
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state, rho_nlcc_tau_g=core_tau_g)
      IF (ASSOCIATED(state)) core_tau_g => state%core_tau_g
      IF (ASSOCIATED(core_tau_g)) CALL qs_upf_core_kinetic_add(core_tau_g, kinetic, scale)
   END SUBROUTINE qs_upf_inverse_core_kinetic

! **************************************************************************************************
!> \brief Add a per-spin model core to the current XC grid using the real-field transfer.
!> \param core_tau_g Model-core field on its native reciprocal grid.
!> \param kinetic Kinetic-density fields, one per spin.
!> \param scale Sign and scale of the addition.
! **************************************************************************************************
   SUBROUTINE qs_upf_core_kinetic_add(core_tau_g, kinetic, scale)
      TYPE(pw_c1d_gs_type), INTENT(IN)                   :: core_tau_g
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: kinetic(:)
      REAL(dp), INTENT(IN)                               :: scale

      INTEGER                                            :: spin
      TYPE(pw_c1d_gs_type)                               :: field_g
      TYPE(pw_r3d_rs_type)                               :: field_r

      IF (.NOT. ASSOCIATED(core_tau_g%pw_grid)) RETURN
      CALL field_g%create(kinetic(1)%pw_grid)
      CALL field_r%create(kinetic(1)%pw_grid)
      CALL pw_real_transfer(core_tau_g, field_g)
      CALL pw_transfer(field_g, field_r)
      DO spin = 1, SIZE(kinetic)
         CALL pw_axpy(field_r, kinetic(spin), scale)
      END DO
      CALL field_r%release()
      CALL field_g%release()
   END SUBROUTINE qs_upf_core_kinetic_add

! **************************************************************************************************
!> \brief Apply the adjoint of the original partial-core Fourier source to native XC potentials.
!>        The native XC consumer retains its own explicit functional volume/gradient terms.
!>        These derivatives include the core source's phase, reciprocal vector and 1/volume.
!> \param qs_env Native geometry and force/virial storage.
!> \param potential Folded unweighted XC spin potentials on the auxiliary PW grid.
!> \param kinetic Whether the potential acts on the smooth core kinetic density.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_core_force(qs_env, potential, kinetic)
      USE qs_integrate_potential_single, ONLY: integrate_rho_nlcc
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: potential(:)
      LOGICAL, INTENT(IN), OPTIONAL                      :: kinetic

      CHARACTER(LEN=256)                                 :: reason
      COMPLEX(dp), ALLOCATABLE                           :: density(:), dg(:, :), dr(:, :)
      INTEGER                                            :: atom, axis, index, kind, other, spin
      INTEGER, ALLOCATABLE                               :: atom_of_kind(:), kind_of(:)
      LOGICAL                                            :: available, use_kinetic
      LOGICAL, ALLOCATABLE                               :: native_kinds(:)
      REAL(dp)                                           :: gradient, spin_factor
      REAL(dp), ALLOCATABLE                              :: radial(:)
      TYPE(atomic_kind_type), POINTER                    :: atomic_kinds(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(pw_c1d_gs_type)                               :: derivative_g, potential_g
      TYPE(pw_c1d_gs_type), POINTER                      :: core_tau_g
      TYPE(qs_force_type), POINTER                       :: force(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(virial_type), POINTER                         :: virial

      CALL get_qs_env(qs_env, cell=cell, particle_set=atoms, qs_kind_set=kinds, force=force, &
                      virial=virial, atomic_kind_set=atomic_kinds, para_env=para_env, ks_env=ks_env)
      use_kinetic = .FALSE.
      IF (PRESENT(kinetic)) use_kinetic = kinetic
      IF (.NOT. use_kinetic) THEN
         ALLOCATE (native_kinds(SIZE(kinds)))
         CALL gth_core_mask(kinds, native_kinds)
         IF (ANY(native_kinds)) THEN
            DO spin = 1, SIZE(potential)
               CALL integrate_rho_nlcc(potential(spin), qs_env, kind_mask=native_kinds)
            END DO
         END IF
      END IF
      IF (use_kinetic) THEN
         CALL get_ks_env(ks_env, upf_inverse=state, rho_nlcc_tau_g=core_tau_g)
         IF (ASSOCIATED(state)) core_tau_g => state%core_tau_g
         IF (.NOT. ASSOCIATED(core_tau_g)) RETURN
         IF (.NOT. ASSOCIATED(core_tau_g%pw_grid)) RETURN
      END IF
      CPASSERT(SIZE(potential) > 0 .AND. ASSOCIATED(force))
      CPASSERT(ALL(cell%perd == 1))
      CALL get_atomic_kind_set(atomic_kinds, atom_of_kind=atom_of_kind, kind_of=kind_of)
      CALL potential_g%create(potential(1)%pw_grid)
      CALL derivative_g%create(potential(1)%pw_grid)
      ALLOCATE (density(SIZE(derivative_g%array)), dr(3, SIZE(derivative_g%array)), &
                dg(3, SIZE(derivative_g%array)))
      spin_factor = 1.0_dp/REAL(SIZE(potential), dp)
      DO atom = 1, SIZE(atoms)
         kind = kind_of(atom)
         index = atom_of_kind(atom)
         IF (kinds(kind)%ghost .OR. .NOT. ASSOCIATED(kinds(kind)%sgp_potential)) CYCLE
         IF (.NOT. ALLOCATED(kinds(kind)%sgp_potential%upf_data)) CYCLE
         IF (use_kinetic) THEN
            IF (ASSOCIATED(state)) THEN
               CALL core_kinetic_fourier(kinds(kind)%sgp_potential%upf_data, state, kind, &
                                         derivative_g%pw_grid%g, atoms(atom)%r, derivative_g%pw_grid%vol, density, dr, dg)
            ELSE
               IF (.NOT. ALLOCATED(kinds(kind)%sgp_potential%upf_data%tau_nlcc)) CYCLE
               CALL upf_nlcc_kinetic(kinds(kind)%sgp_potential%upf_data, radial, available, reason)
               IF (.NOT. available) CPABORT(TRIM(reason))
               IF (ALL(radial == 0.0_dp)) CYCLE
               CALL upf_core_fourier(kinds(kind)%sgp_potential%upf_data, derivative_g%pw_grid%g, atoms(atom)%r, &
                                     derivative_g%pw_grid%vol, density, dr, dg, radial_field=radial)
            END IF
         ELSE
            IF (.NOT. kinds(kind)%sgp_potential%upf_data%core_correction) CYCLE
            CALL upf_core_fourier(kinds(kind)%sgp_potential%upf_data, derivative_g%pw_grid%g, atoms(atom)%r, &
                                  derivative_g%pw_grid%vol, density, dr, dg)
         END IF
         DO spin = 1, SIZE(potential)
            CPASSERT(ASSOCIATED(potential(spin)%pw_grid, potential_g%pw_grid))
            CALL pw_transfer(potential(spin), potential_g)
            DO axis = 1, 3
               derivative_g%array = spin_factor*dr(axis, :)
               gradient = pw_integral_ab(potential_g, derivative_g)
               IF (para_env%is_source()) force(kind)%gth_nlcc(axis, index) = &
                  force(kind)%gth_nlcc(axis, index) + gradient
            END DO
            IF (.NOT. virial%pv_availability .OR. virial%pv_numer) CYCLE
            DO axis = 1, 3
               DO other = 1, 3
                  derivative_g%array = atoms(atom)%r(other)*dr(axis, :) - &
                                       derivative_g%pw_grid%g(axis, :)*dg(other, :)
                  IF (axis == other) derivative_g%array = derivative_g%array - density
                  derivative_g%array = spin_factor*derivative_g%array
                  gradient = pw_integral_ab(potential_g, derivative_g)
                  IF (para_env%is_source()) THEN
                     virial%pv_nlcc(axis, other) = virial%pv_nlcc(axis, other) - gradient
                     virial%pv_virial(axis, other) = virial%pv_virial(axis, other) - gradient
                  END IF
               END DO
            END DO
         END DO
      END DO
      CALL potential_g%release()
      CALL derivative_g%release()
   END SUBROUTINE qs_upf_inverse_core_force

! **************************************************************************************************
!> \brief Use the same validated PAW or USPP core field for collocation and geometry derivatives.
!> \param pot Original scalar PAW or USPP dataset.
!> \param state Prepared kind data, including the smooth PAW core field.
!> \param kind Native kind index.
!> \param gvecs Cartesian reciprocal vectors.
!> \param position Cartesian atom position.
!> \param volume Cell volume.
!> \param kinetic Fourier coefficients of the spin-summed kinetic density.
!> \param dr Optional derivatives with respect to the atom position.
!> \param dg Optional derivatives with respect to the reciprocal vectors.
! **************************************************************************************************
   SUBROUTINE core_kinetic_fourier(pot, state, kind, gvecs, position, volume, kinetic, dr, dg)
      TYPE(atom_upfpot_type), INTENT(IN), TARGET         :: pot
      TYPE(qs_upf_inverse_scf_type), INTENT(IN), TARGET  :: state
      INTEGER, INTENT(IN)                                :: kind
      REAL(dp), INTENT(IN)                               :: gvecs(:, :), position(3), volume
      COMPLEX(dp), INTENT(OUT)                           :: kinetic(:)
      COMPLEX(dp), INTENT(OUT), OPTIONAL                 :: dr(:, :), dg(:, :)

      REAL(dp), POINTER                                  :: radial(:)

      radial => qs_upf_inverse_core_tau_table(pot, state, kind)
      IF (ASSOCIATED(radial)) THEN
         CALL upf_core_fourier(pot, gvecs, position, volume, kinetic, dr, dg, radial_field=radial)
      ELSE
         kinetic = 0.0_dp
         IF (PRESENT(dr)) dr = 0.0_dp
         IF (PRESENT(dg)) dg = 0.0_dp
      END IF
   END SUBROUTINE core_kinetic_fourier

! **************************************************************************************************
!> \brief Borrow the validated smooth core kinetic-density samples on the UPF radial mesh.
!> \param pot Original UPF dataset.
!> \param state Prepared original PAW kind data.
!> \param kind Native kind index.
!> \return Radial table, or a null pointer when the field is absent.
! **************************************************************************************************
   FUNCTION qs_upf_inverse_core_tau_table(pot, state, kind) RESULT(radial)
      TYPE(atom_upfpot_type), INTENT(IN), TARGET         :: pot
      TYPE(qs_upf_inverse_scf_type), INTENT(IN), TARGET  :: state
      INTEGER, INTENT(IN)                                :: kind
      REAL(dp), POINTER                                  :: radial(:)

      NULLIFY (radial)
      IF (pot%is_paw) THEN
         radial => state%paw(kind)%xcgrid%core_tau(:, 2)
      ELSE IF (ALLOCATED(pot%tau_nlcc)) THEN
         radial => pot%tau_nlcc
      END IF
   END FUNCTION qs_upf_inverse_core_tau_table

END MODULE qs_upf_inverse_core
