!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!
!> \brief Native SCF consumers of the inverse atom-centered XC residual.
MODULE qs_upf_inverse_scf_xc
   USE ao_util,                         ONLY: exp_radius
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE input_section_types,             ONLY: section_get_ival,&
                                              section_vals_type
   USE kinds,                           ONLY: dp
   USE lebedev,                         ONLY: deallocate_lebedev_grids,&
                                              init_lebedev_grids
   USE mathconstants,                   ONLY: fourpi
   USE message_passing,                 ONLY: mp_comm_type,&
                                              mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE paw_core_kinetic,                ONLY: paw_core_tau_value
   USE pw_types,                        ONLY: pw_r3d_rs_type
   USE qs_grid_atom,                    ONLY: grid_atom_type
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type
   USE qs_nlcc_methods,                 ONLY: get_nlcc_gaussians
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_upf_inverse,                  ONLY: qs_upf_atom_kind_grid,&
                                              qs_upf_inverse_coefficients_response
   USE qs_upf_inverse_atom_grid,        ONLY: qs_upf_inverse_atom_grid_adjoint,&
                                              qs_upf_inverse_atom_grid_prepare,&
                                              qs_upf_inverse_atom_grid_ref_type
   USE qs_upf_inverse_core,             ONLY: qs_upf_inverse_core_tau_table
   USE qs_upf_inverse_grid,             ONLY: qs_upf_inverse_matrix_gather
   USE qs_upf_inverse_kpoints,          ONLY: qs_upf_inverse_kpoints_density
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_augmentation_type,&
                                              qs_upf_inverse_scf_type,&
                                              qs_upf_inverse_type
   USE qs_upf_inverse_xc,               ONLY: qs_upf_inverse_frame_ref_type,&
                                              qs_upf_inverse_xc_grid_evaluate,&
                                              qs_upf_inverse_xc_grid_response,&
                                              qs_upf_inverse_xc_pw_adjoint,&
                                              qs_upf_inverse_xc_pw_fields
   USE skala_env_types,                 ONLY: skala_gpw_state_type
   USE skala_model_selection,           ONLY: xc_section_uses_native_skala_grid
   USE upf_inverse,                     ONLY: upf_inverse_kinetic_init,&
                                              upf_inverse_kinetic_type
   USE upf_radial_fields,               ONLY: upf_radial_fields_init,&
                                              upf_radial_fields_periodic,&
                                              upf_radial_fields_type
   USE xc_input_constants,              ONLY: xc_deriv_pw,&
                                              xc_rho_no_smooth
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: qs_upf_inverse_scf_xc_evaluate, qs_upf_inverse_scf_xc_response

CONTAINS

! **************************************************************************************************
!> \brief Evaluate the same atom residual for native energy, direct AO and background operators.
!> \param ks_env Current native inverse environment, supplying the accepted occupation matrices.
!> \param density Actual native XC spin densities, including the native frozen-core background.
!> \param xc_section Functional and density cutoffs shared with the native grid evaluation.
!> \param energy Globally reduced atom residual, to be stored as the native one-center XC energy.
!> \param potential Optional native unweighted XC potentials to receive the background transpose.
!> \param kinetic Optional native kinetic densities, including the prescribed core.
!> \param kinetic_potential Optional native XC potentials to receive the kinetic background transpose.
!> \param auxiliary Separate ADMM fields and projected density matrices.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_xc_evaluate(ks_env, density, xc_section, energy, potential, kinetic, kinetic_potential, auxiliary)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: density(:)
      TYPE(section_vals_type), POINTER                   :: xc_section
      REAL(dp), INTENT(OUT)                              :: energy
      TYPE(pw_r3d_rs_type), INTENT(INOUT), OPTIONAL      :: potential(:)
      TYPE(pw_r3d_rs_type), INTENT(IN), OPTIONAL         :: kinetic(:)
      TYPE(pw_r3d_rs_type), INTENT(INOUT), OPTIONAL      :: kinetic_potential(:)
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: auxiliary

      COMPLEX(dp), ALLOCATABLE                           :: gamma(:, :), matrix(:, :, :)
      INTEGER                                            :: nao, nk, np, ns, spin
      REAL(dp), ALLOCATABLE                              :: adjoint(:, :, :, :), core(:, :), &
                                                            core_gradient(:, :, :), &
                                                            core_tau(:, :), kweights(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), POINTER                        :: density_ao(:, :)
      TYPE(mp_comm_type)                                 :: comm
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(pw_r3d_rs_type), ALLOCATABLE                  :: background_kinetic(:), &
                                                            background_potential(:)
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_upf_inverse_augmentation_type), POINTER    :: augmentation
      TYPE(qs_upf_inverse_frame_ref_type), ALLOCATABLE   :: frames(:)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(skala_gpw_state_type), POINTER                :: skala
      TYPE(upf_inverse_kinetic_type), POINTER            :: kernels(:)

      CALL get_ks_env(ks_env, upf_inverse=state, rho=rho, cell=cell, para_env=para_env, skala=skala)
      IF (.NOT. xc_section_uses_native_skala_grid(xc_section)) NULLIFY (skala)
      CALL comm%set_handle(para_env%get_handle())
      CPASSERT(ASSOCIATED(state) .AND. state%enabled)
      IF (section_get_ival(xc_section, "XC_GRID%XC_DERIV") /= xc_deriv_pw .OR. &
          section_get_ival(xc_section, "XC_GRID%XC_SMOOTH_RHO") /= xc_rho_no_smooth) THEN
         CPABORT("Inverse mixed XC currently requires XC_DERIV PW and XC_SMOOTH_RHO NONE")
      END IF
      CALL frame_refs(state, frames, augmentation, kweights, auxiliary)
      IF (PRESENT(auxiliary)) state => auxiliary
      nk = SIZE(frames)
      nao = SIZE(frames(1)%frame%coefficients, 2)
      ns = SIZE(density)
      IF (.NOT. ALLOCATED(state%atom_grid%points)) CALL prepare_atom_grid(ks_env, state, frames(1)%frame, ASSOCIATED(skala))
      NULLIFY (kernels)
      IF (ALLOCATED(state%kinetic_cache)) kernels => state%kinetic_cache
      IF (ALLOCATED(state%xc_kinetic)) THEN
         kernels => state%xc_kinetic
         augmentation => state%xc_augmentation
      END IF
      np = SIZE(state%atom_grid%weights)
      IF (.NOT. PRESENT(auxiliary)) THEN
         IF (ALLOCATED(state%xc_matrices)) DEALLOCATE (state%xc_matrices)
         ALLOCATE (state%xc_matrices(nao, nao, nk, ns))
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            DO spin = 1, ns
               CALL qs_upf_inverse_kpoints_density(state%bloch, spin, matrix)
               state%xc_matrices(:, :, :, spin) = matrix
            END DO
         ELSE
            CALL qs_rho_get(rho, rho_ao_kp=density_ao)
            DO spin = 1, ns
               CALL qs_upf_inverse_matrix_gather(state%frame%ao, density_ao(spin, 1)%matrix, gamma)
               state%xc_matrices(:, :, 1, spin) = gamma
            END DO
         END IF
      END IF
      state%xc_grid => density(1)%pw_grid
      CALL qs_upf_inverse_xc_pw_fields(density, state%xc_fields, kinetic)
      ALLOCATE (core(np, ns), core_gradient(np, 3, ns))
      CALL core_fields(ks_env, state, state%core_cache, core, core_gradient)
      IF (PRESENT(kinetic)) THEN
         ALLOCATE (core_tau(np, ns))
         CALL core_fields(ks_env, state, state%core_tau_cache, core_tau, kinetic=.TRUE.)
      END IF
      CALL qs_upf_inverse_xc_grid_evaluate(frames, augmentation, state%xc_matrices, kweights, &
                                           state%atom_grid%points, state%atom_grid%weights, state%xc_fields, &
                                           state%xc_grid, cell, core, core_gradient, xc_section, ns == 2, &
                                           comm, state%xc, energy, adjoint, kernels, core_tau, state%atom_grid, skala)
      IF (PRESENT(potential)) THEN
         CPASSERT(SIZE(potential) == ns)
         ALLOCATE (background_potential(ns))
         DO spin = 1, ns
            CALL background_potential(spin)%create(state%xc_grid)
         END DO
         IF (PRESENT(kinetic_potential)) THEN
            ALLOCATE (background_kinetic(ns))
            DO spin = 1, ns
               CALL background_kinetic(spin)%create(state%xc_grid)
            END DO
         END IF
         CALL qs_upf_inverse_xc_pw_adjoint(adjoint, background_potential, background_kinetic)
         DO spin = 1, ns
            CPASSERT(ASSOCIATED(potential(spin)%pw_grid, state%xc_grid))
            potential(spin)%array = potential(spin)%array + background_potential(spin)%array
            CALL background_potential(spin)%release()
            IF (PRESENT(kinetic_potential)) THEN
               CPASSERT(ASSOCIATED(kinetic_potential(spin)%pw_grid, state%xc_grid))
               kinetic_potential(spin)%array = kinetic_potential(spin)%array + background_kinetic(spin)%array
               CALL background_kinetic(spin)%release()
            END IF
         END DO
      END IF
   END SUBROUTINE qs_upf_inverse_scf_xc_evaluate

! **************************************************************************************************
!> \brief Atom XC geometry response after the native folded source-density response is accounted for.
!>        The folded background potential already differentiates the native valence/core source.
!>        Here retain its spectral-gradient lattice response and the moving interpolation, original
!>        core, inverse transformation and atom partition. No PW measure Jacobian is added here.
!> \param ks_env ...
!> \param atom_response ...
!> \param cell_response ...
!> \param reduced_k_response ...
!> \param response Globally reduced additional energy gradient.
!> \param auxiliary Separate ADMM fields and projected density matrices.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_xc_response(ks_env, atom_response, cell_response, reduced_k_response, response, auxiliary)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(:, :)
      REAL(dp), INTENT(OUT)                              :: response
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: auxiliary

      COMPLEX(dp), ALLOCATABLE                           :: coefficients(:, :, :)
      INTEGER                                            :: axis, ik, nk, np, ns, other, stride
      REAL(dp)                                           :: strain(3, 3)
      REAL(dp), ALLOCATABLE                              :: core(:, :), core_gradient(:, :, :), &
                                                            core_tau(:, :), fields(:, :, :, :), &
                                                            kweights(:), points(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(mp_comm_type)                                 :: comm
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_upf_inverse_augmentation_type), POINTER    :: augmentation
      TYPE(qs_upf_inverse_frame_ref_type), ALLOCATABLE   :: frames(:)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(qs_upf_inverse_type), POINTER                 :: frame
      TYPE(upf_inverse_kinetic_type), POINTER            :: kernels(:)

      response = 0.0_dp
      CALL get_ks_env(ks_env, upf_inverse=state, cell=cell, para_env=para_env)
      CALL comm%set_handle(para_env%get_handle())
      CPASSERT(ASSOCIATED(state))
      IF (.NOT. PRESENT(auxiliary) .AND. .NOT. ASSOCIATED(state%xc_grid)) RETURN
      CALL frame_refs(state, frames, augmentation, kweights, auxiliary)
      IF (PRESENT(auxiliary)) state => auxiliary
      frame => frames(1)%frame
      nk = SIZE(frames)
      NULLIFY (kernels)
      IF (ALLOCATED(state%kinetic_cache)) kernels => state%kinetic_cache
      IF (ALLOCATED(state%xc_kinetic)) THEN
         kernels => state%xc_kinetic
         augmentation => state%xc_augmentation
      END IF
      np = SIZE(state%atom_grid%weights)
      ns = SIZE(state%xc_matrices, 4)
      ALLOCATE (points(3, np), core(np, ns), core_gradient(np, 3, ns), &
                coefficients(SIZE(frame%coefficients, 1), SIZE(frame%coefficients, 2), nk))
      points(:, :) = atom_response(:, state%atom_grid%atoms)
      IF (.NOT. ALLOCATED(state%xc%partition_atoms)) THEN
         CALL qs_upf_inverse_atom_grid_adjoint(state%atom_grid, state%xc%energy_density, &
                                               state%xc%partition_atoms, state%xc%partition_strain)
      END IF
      strain = MATMUL(cell_response, cell%h_inv)
      DO ik = 1, nk
         frame => frames(ik)%frame
         CALL qs_upf_inverse_coefficients_response(frame, atom_response, cell_response, reduced_k_response(:, ik), &
                                                   coefficients(:, :, ik))
      END DO
      stride = SIZE(state%xc_fields, 4)/ns
      IF (ANY(strain /= 0.0_dp)) THEN
         ALLOCATE (fields, MOLD=state%xc_fields)
         fields = 0.0_dp
         DO ik = 1, ns
            DO axis = 1, 3
               DO other = 1, 3
                  IF (strain(other, axis) == 0.0_dp) CYCLE
                  fields(:, :, :, stride*(ik - 1) + 1 + axis) = fields(:, :, :, stride*(ik - 1) + 1 + axis) - &
                                                           strain(other, axis)*state%xc_fields(:, :, :, stride*(ik - 1) + 1 + other)
               END DO
            END DO
         END DO
      END IF
      CALL core_fields(ks_env, state, state%core_cache, core, core_gradient, points, atom_response, cell_response)
      IF (stride == 5) THEN
         ALLOCATE (core_tau(np, ns))
         CALL core_fields(ks_env, state, state%core_tau_cache, core_tau, kinetic=.TRUE., point_response=points, &
                          atom_response=atom_response, cell_response=cell_response)
      END IF
      CALL qs_upf_inverse_xc_grid_response(frames, augmentation, state%xc_matrices, kweights, &
                                           state%atom_grid%points, state%atom_grid%weights, state%xc, state%xc_fields, &
                                           fields, state%xc_grid, cell, points, strain, atom_response, cell_response, &
                                           reduced_k_response, coefficients, core, core_gradient, comm, response, &
                                           kernels, core_tau)
   END SUBROUTINE qs_upf_inverse_scf_xc_response

! **************************************************************************************************
!> \brief Borrow each defining inverse frame in the same global k order used by the native density.
!> \param state ...
!> \param frames ...
!> \param augmentation ...
!> \param kweights Normalized weights in the same order as the frames.
!> \param auxiliary Optional auxiliary basis context.
! **************************************************************************************************
   SUBROUTINE frame_refs(state, frames, augmentation, kweights, auxiliary)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(qs_upf_inverse_frame_ref_type), ALLOCATABLE, &
         INTENT(OUT)                                     :: frames(:)
      TYPE(qs_upf_inverse_augmentation_type), POINTER    :: augmentation
      REAL(dp), ALLOCATABLE, INTENT(OUT)                 :: kweights(:)
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT), &
         OPTIONAL, TARGET                                :: auxiliary

      INTEGER                                            :: ik

      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         ALLOCATE (kweights, SOURCE=state%bloch%weights)
         ALLOCATE (frames(SIZE(kweights)))
         DO ik = 1, SIZE(frames)
            frames(ik)%frame => state%bloch%frames(ik)%ao
         END DO
         augmentation => state%bloch%augmentation
      ELSE
         ALLOCATE (kweights(1), SOURCE=1.0_dp)
         ALLOCATE (frames(1))
         frames(1)%frame => state%frame%ao
         augmentation => state%augmentation
      END IF
      IF (PRESENT(auxiliary)) THEN
         DO ik = 1, SIZE(frames)
            frames(ik)%frame => state%bloch%admm(ik)%auxiliary%ao
         END DO
         augmentation => auxiliary%augmentation
      END IF
   END SUBROUTINE frame_refs

! **************************************************************************************************
!> \brief Reuse native radial/Lebedev grids with fixed support from basis and original radial fields.
!> \param ks_env ...
!> \param state ...
!> \param frame ...
!> \param model Group complete atoms for Skala and reconstruct the PAW fields only on this grid.
! **************************************************************************************************
   SUBROUTINE prepare_atom_grid(ks_env, state, frame, model)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT), &
         TARGET                                          :: state
      TYPE(qs_upf_inverse_type), INTENT(IN)              :: frame
      LOGICAL, INTENT(IN)                                :: model

      INTEGER                                            :: atom, exponent, ikind, m, quadrature
      INTEGER, ALLOCATABLE                               :: kind_of(:), nct(:)
      REAL(dp)                                           :: core_radius
      REAL(dp), ALLOCATABLE                              :: coefficients(:, :), radial(:, :), &
                                                            support(:), widths(:)
      REAL(dp), POINTER                                  :: core_tau(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(grid_atom_type), POINTER                      :: grid
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(mp_comm_type)                                 :: comm
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_upf_inverse_atom_grid_ref_type), &
         ALLOCATABLE                                     :: grids(:)

      CALL get_ks_env(ks_env, qs_kind_set=kinds, particle_set=atoms, cell=cell, para_env=para_env, dft_control=control)
      CALL comm%set_handle(para_env%get_handle())
      quadrature = control%qs_control%gapw_control%quadrature
      ALLOCATE (grids(SIZE(kinds)), state%core_cache(SIZE(kinds)), kind_of(SIZE(atoms)), support(SIZE(atoms)))
      IF (control%use_kinetic_energy_density) ALLOCATE (state%core_tau_cache(SIZE(kinds)))
      IF (model .AND. ALLOCATED(state%paw)) THEN
         ALLOCATE (state%xc_kinetic(SIZE(kinds)), state%xc_augmentation%kinds(SIZE(kinds)))
      END IF
      CALL init_lebedev_grids()
      DO ikind = 1, SIZE(kinds)
         CALL qs_upf_atom_kind_grid(kinds(ikind), quadrature, grid)
         grids(ikind)%grid => grid
         IF (kinds(ikind)%ghost) CYCLE
         IF (ASSOCIATED(kinds(ikind)%gth_potential)) THEN
            CALL get_nlcc_gaussians(kinds(ikind), widths, nct, coefficients)
            DO exponent = 1, SIZE(widths)
               DO m = 1, nct(exponent)
                  IF (coefficients(m, exponent) == 0.0_dp) CYCLE
                  state%core_cache(ikind)%radius = MAX(state%core_cache(ikind)%radius, &
                                       exp_radius(2*m - 2, 1.0_dp/(2.0_dp*widths(exponent)**2), control%qs_control%eps_rho_rspace, &
                                                                  coefficients(m, exponent)/widths(exponent)**(2*m - 2)))
               END DO
            END DO
            CYCLE
         END IF
         IF (.NOT. ASSOCIATED(kinds(ikind)%sgp_potential)) CYCLE
         ASSOCIATE (pot => kinds(ikind)%sgp_potential%upf_data)
            ! The PW background keeps its compensation charge and smooth core. The
            ! atom-centered model instead sees AE minus PS products and the AE core.
            IF (ALLOCATED(state%xc_kinetic)) THEN
               IF (pot%is_paw) THEN
                  CALL upf_inverse_kinetic_init(pot, state%xc_kinetic(ikind))
                  ASSOCIATE (aug => state%xc_augmentation%kinds(ikind))
                     aug%paw_waves = state%xc_kinetic(ikind)
                     aug%nproj = aug%paw_waves%delta%nproj
                     aug%realspace_radius = aug%paw_waves%delta%radius
                  END ASSOCIATE
               ELSE IF (pot%is_ultrasoft) THEN
                  state%xc_kinetic(ikind) = state%kinetic_cache(ikind)
                  IF (ASSOCIATED(state%bloch%kpoints)) THEN
                     state%xc_augmentation%kinds(ikind) = state%bloch%augmentation%kinds(ikind)
                  ELSE
                     state%xc_augmentation%kinds(ikind) = state%augmentation%kinds(ikind)
                  END IF
               END IF
            END IF
            IF (model .AND. pot%is_paw) THEN
               IF (ANY(pot%paw%rho_core /= 0.0_dp)) THEN
                  ALLOCATE (radial(SIZE(pot%r), 1))
                  radial(:, 1) = SQRT(fourpi)*pot%paw%rho_core
                  CALL upf_radial_fields_init(pot%r, radial, [0], state%core_cache(ikind), &
                                              finite_table=radial(SIZE(radial, 1), 1) /= 0.0_dp)
                  DEALLOCATE (radial)
               END IF
            ELSE IF (ALLOCATED(pot%rho_nlcc)) THEN
               IF (ANY(pot%rho_nlcc /= 0.0_dp)) THEN
                  ALLOCATE (radial(SIZE(pot%r), 1))
                  radial(:, 1) = SQRT(fourpi)*pot%rho_nlcc
                  CALL upf_radial_fields_init(pot%r, radial, [0], state%core_cache(ikind), &
                                              finite_table=radial(SIZE(radial, 1), 1) /= 0.0_dp)
                  DEALLOCATE (radial)
               END IF
            END IF
            IF (ALLOCATED(state%core_tau_cache)) THEN
               IF (pot%is_paw) THEN
                  ! Keep the support for image bounds. PAW evaluates tau from the signed waves.
                  state%core_tau_cache(ikind)%radius = state%paw(ikind)%xcgrid%core_field%radius
                  CYCLE
               END IF
               core_tau => qs_upf_inverse_core_tau_table(pot, state, ikind)
               IF (ASSOCIATED(core_tau)) THEN
                  IF (ANY(core_tau /= 0.0_dp)) THEN
                     ALLOCATE (radial(SIZE(pot%r), 1))
                     radial(:, 1) = SQRT(fourpi)*core_tau
                     CALL upf_radial_fields_init(pot%r, radial, [0], state%core_tau_cache(ikind), &
                                                 finite_table=core_tau(SIZE(core_tau)) /= 0.0_dp)
                     DEALLOCATE (radial)
                  END IF
               END IF
            END IF
         END ASSOCIATE
      END DO
      CALL deallocate_lebedev_grids()
      DO atom = 1, SIZE(atoms)
         ikind = atoms(atom)%atomic_kind%kind_number
         kind_of(atom) = ikind
         basis => frame%bases(atom)%gto_basis_set
         support(atom) = MAX(basis%kind_radius, frame%beta_cache(ikind)%radius, &
                             frame%delta_cache(ikind)%radius, state%core_cache(ikind)%radius)
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            support(atom) = MAX(support(atom), state%bloch%augmentation%kinds(ikind)%realspace_radius)
         ELSE
            support(atom) = MAX(support(atom), state%augmentation%kinds(ikind)%realspace_radius)
         END IF
         IF (ALLOCATED(state%core_tau_cache)) support(atom) = MAX(support(atom), state%core_tau_cache(ikind)%radius)
         IF (ALLOCATED(state%kinetic_cache)) support(atom) = MAX(support(atom), state%kinetic_cache(ikind)%delta%radius)
         IF (ALLOCATED(state%xc_kinetic)) support(atom) = MAX(support(atom), state%xc_kinetic(ikind)%delta%radius)
         support(atom) = support(atom)/0.75_dp
      END DO
     CALL qs_upf_inverse_atom_grid_prepare(frame%positions, cell, kind_of, grids, support, comm, state%atom_grid, whole_atoms=model)
      ! The core image bounds also cover atom rows outside the defining physical-cell grid.
      core_radius = MAXVAL(state%core_cache%radius)
      IF (ALLOCATED(state%core_tau_cache)) core_radius = MAX(core_radius, MAXVAL(state%core_tau_cache%radius))
      CALL prepare_core_images(frame%positions, support, cell, core_radius, state%core_images)
   END SUBROUTINE prepare_atom_grid

! **************************************************************************************************
!> \brief Enumerate core images reaching any supported atom row, at fixed topology during responses.
!> \param positions ...
!> \param support ...
!> \param cell ...
!> \param radius ...
!> \param images ...
! **************************************************************************************************
   SUBROUTINE prepare_core_images(positions, support, cell, radius, images)
      REAL(dp), INTENT(IN)                               :: positions(:, :), support(:)
      TYPE(cell_type), POINTER                           :: cell
      REAL(dp), INTENT(IN)                               :: radius
      INTEGER, ALLOCATABLE, INTENT(OUT)                  :: images(:, :)

      INTEGER                                            :: axis, i, j, k, lower(3), row, upper(3)
      REAL(dp)                                           :: reach
      REAL(dp), ALLOCATABLE                              :: fractional(:, :)

      ALLOCATE (fractional(3, SIZE(positions, 2)))
      fractional(:, :) = MATMUL(cell%h_inv, positions)
      DO axis = 1, 3
         reach = (MAXVAL(support) + radius)*SQRT(SUM(cell%h_inv(axis, :)**2))
         upper(axis) = CEILING(MAXVAL(fractional(axis, :)) - MINVAL(fractional(axis, :)) + reach)
         lower(axis) = -upper(axis)
      END DO
      ALLOCATE (images(3, PRODUCT(upper - lower + 1)))
      row = 0
      DO k = lower(3), upper(3)
         DO j = lower(2), upper(2)
            DO i = lower(1), upper(1)
               row = row + 1
               images(:, row) = [i, j, k]
            END DO
         END DO
      END DO
   END SUBROUTINE prepare_core_images

! **************************************************************************************************
!> \brief Original frozen-core point fields or their complete moving-point geometry response.
!> \param ks_env ...
!> \param state ...
!> \param cache Original radial fields for each kind.
!> \param density ...
!> \param gradient ...
!> \param point_response ...
!> \param atom_response ...
!> \param cell_response ...
!> \param kinetic Use the kinetic density, including the PAW core on atomic grids.
! **************************************************************************************************
   SUBROUTINE core_fields(ks_env, state, cache, density, gradient, point_response, atom_response, cell_response, kinetic)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(upf_radial_fields_type), INTENT(IN)           :: cache(:)
      REAL(dp), INTENT(OUT)                              :: density(:, :)
      REAL(dp), INTENT(OUT), OPTIONAL                    :: gradient(:, :, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: point_response(:, :), &
                                                            atom_response(:, :), &
                                                            cell_response(3, 3)
      LOGICAL, INTENT(IN), OPTIONAL                      :: kinetic

      COMPLEX(dp), ALLOCATABLE                           :: dg(:, :, :), dv(:, :), spatial(:, :, :), &
                                                            value(:, :)
      INTEGER                                            :: atom, i, ikind, image, np, spin
      LOGICAL                                            :: use_tau
      REAL(dp)                                           :: extent, motion(3), origin(3), r(3), r2, &
                                                            radius, slope, tau
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)

      CALL get_ks_env(ks_env, particle_set=atoms, cell=cell, qs_kind_set=kinds)
      use_tau = .FALSE.
      IF (PRESENT(kinetic)) use_tau = kinetic
      np = SIZE(density, 1)
      density = 0.0_dp
      IF (PRESENT(gradient)) gradient = 0.0_dp
      ALLOCATE (value(np, 1), spatial(np, 1, 3), dv(np, 1), dg(np, 1, 3))
      DO atom = 1, SIZE(atoms)
         ikind = atoms(atom)%atomic_kind%kind_number
         IF (use_tau .AND. ALLOCATED(state%paw)) THEN
            IF (state%paw(ikind)%active) THEN
               extent = cache(ikind)%radius
               IF (extent <= 0.0_dp) CYCLE
               DO image = 1, SIZE(state%core_images, 2)
                  origin = atoms(atom)%r + MATMUL(cell%hmat, REAL(state%core_images(:, image), dp))
                  IF (PRESENT(point_response)) THEN
                     CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
                     motion = atom_response(:, atom) + MATMUL(cell_response, REAL(state%core_images(:, image), dp))
                  END IF
                  DO i = 1, np
                     r = state%atom_grid%points(:, i) - origin
                     r2 = DOT_PRODUCT(r, r)
                     IF (r2 > extent**2) CYCLE
                     radius = SQRT(r2)
                     ! Reconstructed Skala uses the AE core. Other atomic grids use the smooth core.
                     CALL paw_core_tau_value(state%paw(ikind)%xcgrid%core_field, radius, &
                                             ALLOCATED(state%xc_kinetic), tau, slope)
                     IF (PRESENT(point_response)) THEN
                        IF (radius == 0.0_dp) CYCLE
                        tau = slope*DOT_PRODUCT(r, point_response(:, i) - motion)/radius
                     END IF
                     density(i, :) = density(i, :) + tau/REAL(SIZE(density, 2), dp)
                  END DO
               END DO
               CYCLE
            END IF
         END IF
         IF (cache(ikind)%nproj == 0) THEN
            ! A native Gaussian core contributes charge only, never a model kinetic density.
            IF (cache(ikind)%radius <= 0.0_dp .OR. .NOT. ASSOCIATED(kinds(ikind)%gth_potential)) CYCLE
            CALL gaussian_core_fields(kinds(ikind), state, atom, atoms(atom)%r, cell%hmat, cache(ikind)%radius, &
                                      value(:, 1), spatial(:, 1, :), point_response, atom_response, cell_response)
         ELSE IF (PRESENT(point_response)) THEN
            CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
            CALL upf_radial_fields_periodic(cache(ikind), state%atom_grid%points, atoms(atom)%r, &
                                            cell%hmat, state%core_images, [0.0_dp, 0.0_dp, 0.0_dp], value, spatial, dv, dg, &
                                            point_response, atom_response(:, atom), cell_response)
            value(:, :) = dv
            spatial(:, :, :) = dg
         ELSE
            CALL upf_radial_fields_periodic(cache(ikind), state%atom_grid%points, atoms(atom)%r, &
                                            cell%hmat, state%core_images, [0.0_dp, 0.0_dp, 0.0_dp], value, spatial)
         END IF
         DO spin = 1, SIZE(density, 2)
            density(:, spin) = density(:, spin) + REAL(value(:, 1), dp)/REAL(SIZE(density, 2), dp)
            IF (PRESENT(gradient)) THEN
               gradient(:, :, spin) = gradient(:, :, spin) + REAL(spatial(:, 1, :), dp)/REAL(SIZE(density, 2), dp)
            END IF
         END DO
      END DO
   END SUBROUTINE core_fields

! **************************************************************************************************
!> \brief Evaluate a native GTH core or its directional derivative on the moving XC grid.
!> \param kind GTH kind.
!> \param state Atomic points and periodic images.
!> \param atom Atom index.
!> \param center Atomic position.
!> \param h Cell matrix.
!> \param radius Gaussian support.
!> \param value Density or its variation.
!> \param gradient Gradient or its variation.
!> \param point_response Displacements of the atomic quadrature points.
!> \param atom_response Atomic displacements.
!> \param cell_response Cell variation.
! **************************************************************************************************
SUBROUTINE gaussian_core_fields(kind, state, atom, center, h, radius, value, gradient, point_response, atom_response, cell_response)
   TYPE(qs_kind_type), INTENT(IN)                     :: kind
   TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
   INTEGER, INTENT(IN)                                :: atom
   REAL(dp), INTENT(IN)                               :: center(3), h(3, 3), radius
   COMPLEX(dp), INTENT(OUT)                           :: value(:), gradient(:, :)
   REAL(dp), INTENT(IN), OPTIONAL                     :: point_response(:, :), atom_response(:, :), &
                                                         cell_response(3, 3)

   INTEGER                                            :: i, image, j, m
   INTEGER, ALLOCATABLE                               :: nct(:)
   REAL(dp)                                           :: d2pdx2, dpdx, dr(3), ex, first, inv_width2, &
                                                         motion(3), origin(3), p, r(3), r2, &
                                                         second, x
   REAL(dp), ALLOCATABLE                              :: coefficients(:, :), widths(:)

      CALL get_nlcc_gaussians(kind, widths, nct, coefficients)
      value = CMPLX(0.0_dp, 0.0_dp, dp)
      gradient = CMPLX(0.0_dp, 0.0_dp, dp)
      DO image = 1, SIZE(state%core_images, 2)
         origin = center + MATMUL(h, REAL(state%core_images(:, image), dp))
         IF (PRESENT(point_response)) THEN
            CPASSERT(PRESENT(atom_response) .AND. PRESENT(cell_response))
            motion = atom_response(:, atom) + MATMUL(cell_response, REAL(state%core_images(:, image), dp))
         END IF
         DO i = 1, SIZE(value)
            r = state%atom_grid%points(:, i) - origin
            r2 = DOT_PRODUCT(r, r)
            IF (r2 > radius**2) CYCLE
            DO j = 1, SIZE(widths)
               IF (nct(j) == 0) CYCLE
               inv_width2 = 1.0_dp/widths(j)**2
               x = r2*inv_width2
               ! Evaluate the radial polynomial and both derivatives in one pass.
               p = coefficients(nct(j), j)
               dpdx = 0.0_dp
               d2pdx2 = 0.0_dp
               DO m = nct(j) - 1, 1, -1
                  d2pdx2 = d2pdx2*x + 2.0_dp*dpdx
                  dpdx = dpdx*x + p
                  p = p*x + coefficients(m, j)
               END DO
               ex = EXP(-0.5_dp*x)
               first = 2.0_dp*inv_width2*ex*(dpdx - 0.5_dp*p)
               IF (PRESENT(point_response)) THEN
                  dr = point_response(:, i) - motion
                  second = 4.0_dp*inv_width2**2*ex*(d2pdx2 - dpdx + 0.25_dp*p)
                  value(i) = value(i) + first*DOT_PRODUCT(r, dr)
                  gradient(i, :) = gradient(i, :) + first*dr + second*DOT_PRODUCT(r, dr)*r
               ELSE
                  value(i) = value(i) + ex*p
                  gradient(i, :) = gradient(i, :) + first*r
               END IF
            END DO
         END DO
      END DO
   END SUBROUTINE gaussian_core_fields

END MODULE qs_upf_inverse_scf_xc
