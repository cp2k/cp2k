!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Explicit inverse-orbital attachment to native Quickstep density and operator consumers.
!>        Scalar semilocal GPW with USPP and PAW at Gamma and on full Bloch meshes.
! **************************************************************************************************
MODULE qs_upf_inverse_scf
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE basis_set_types,                 ONLY: gto_basis_set_type
   USE cell_types,                      ONLY: cell_type
   USE core_ppl,                        ONLY: build_core_ppl
   USE cp_cfm_types,                    ONLY: cp_cfm_create,&
                                              cp_cfm_release,&
                                              cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_add,&
                                              dbcsr_copy,&
                                              dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_scale,&
                                              dbcsr_set,&
                                              dbcsr_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_allocate_matrix_set,&
                                              dbcsr_deallocate_matrix_set
   USE cp_fm_struct,                    ONLY: cp_fm_struct_type
   USE gth_local_fields,                ONLY: gth_local_fields_init,&
                                              gth_local_fields_type,&
                                              gth_local_fourier
   USE input_constants,                 ONLY: &
        do_admm_aux_exch_func_none, do_admm_aux_exch_func_pbex, do_admm_basis_projection, &
        do_admm_charge_constrained_projection, do_admm_exch_scaling_merlot, &
        do_admm_exch_scaling_none, do_admm_purify_mo_diag, do_admm_purify_none, sic_none, &
        uspp_method_direct, uspp_method_inverse, uspp_method_inverse_1c
   USE input_section_types,             ONLY: section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: dp
   USE kpoint_methods,                  ONLY: kpoint_star_operator,&
                                              kpoint_star_symmetrize_guess
   USE kpoint_transitional,             ONLY: set_1d_pointer,&
                                              set_2d_pointer
   USE kpoint_types,                    ONLY: kpoint_native_operator_clear
   USE lebedev,                         ONLY: deallocate_lebedev_grids,&
                                              init_lebedev_grids
   USE mathlib,                         ONLY: invmat
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE paw_types,                       ONLY: paw_potential_type
   USE paw_xc,                          ONLY: paw_xc_kinetic_init
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_grid_types,                   ONLY: pw_grid_type
   USE pw_methods,                      ONLY: pw_integrate_function,&
                                              pw_scale,&
                                              pw_transfer
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qs_collocate_density,            ONLY: calculate_rho_elec
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_integrate_potential_product,  ONLY: integrate_v_rspace
   USE qs_kind_types,                   ONLY: get_qs_kind,&
                                              qs_kind_type
   USE qs_kinetic,                      ONLY: build_kinetic_matrix
   USE qs_kpoint_density_state,         ONLY: kpoint_density_state_initialize,&
                                              kpoint_density_state_mulliken
   USE qs_kpoint_operators,             ONLY: kpoint_operator_set_native,&
                                              kpoint_slot_ks,&
                                              kpoint_slot_s,&
                                              kpoint_slot_t
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_did_change,&
                                              qs_ks_env_type,&
                                              set_ks_env
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_set,&
                                              qs_rho_type
   USE qs_upf_inverse,                  ONLY: qs_upf_inverse_atomic_operators,&
                                              qs_upf_reference_rotations
   USE qs_upf_inverse_admm,             ONLY: qs_upf_admm_add_exchange,&
                                              qs_upf_admm_fit,&
                                              qs_upf_admm_prepare_kpoints
   USE qs_upf_inverse_augmentation,     ONLY: qs_upf_inverse_augmentation_prepare
   USE qs_upf_inverse_core,             ONLY: qs_upf_inverse_core_collocate
   USE qs_upf_inverse_gaussian,         ONLY: gaussian_images,&
                                              qs_upf_inverse_background_collocate,&
                                              qs_upf_inverse_gaussian_kinetic,&
                                              qs_upf_inverse_gaussian_operator,&
                                              qs_upf_inverse_gaussian_response
   USE qs_upf_inverse_grid,             ONLY: qs_upf_inverse_grid_collocate,&
                                              qs_upf_inverse_grid_integrate,&
                                              qs_upf_inverse_grid_integrate_dense,&
                                              qs_upf_inverse_grid_metric,&
                                              qs_upf_inverse_grid_prepare,&
                                              qs_upf_inverse_grid_response,&
                                              qs_upf_inverse_matrix_gather,&
                                              qs_upf_inverse_matrix_scatter
   USE qs_upf_inverse_gth,              ONLY: qs_upf_inverse_gth_core_init,&
                                              qs_upf_inverse_gth_core_nonlocal,&
                                              qs_upf_inverse_gth_local_paw,&
                                              qs_upf_inverse_gth_nonlocal
   USE qs_upf_inverse_kpoints,          ONLY: qs_upf_inverse_kpoints_collocate,&
                                              qs_upf_inverse_kpoints_density,&
                                              qs_upf_inverse_kpoints_integrate,&
                                              qs_upf_inverse_kpoints_metric,&
                                              qs_upf_inverse_kpoints_prepare,&
                                              qs_upf_inverse_kpoints_release_operators
   USE qs_upf_inverse_paw,              ONLY: qs_upf_inverse_paw_core_prepare,&
                                              qs_upf_inverse_paw_evaluate,&
                                              qs_upf_inverse_paw_init,&
                                              qs_upf_inverse_paw_response
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_augmentation_type,&
                                              qs_upf_inverse_grid_type,&
                                              qs_upf_inverse_scf_release,&
                                              qs_upf_inverse_scf_type
   USE qs_uspp_types,                   ONLY: qs_uspp_init,&
                                              qs_uspp_release,&
                                              qs_uspp_type
   USE semilocal_ecp,                   ONLY: ecp_cache,&
                                              ecp_rule_cache
   USE skala_model_selection,           ONLY: xc_section_uses_native_skala_grid
   USE upf_inverse,                     ONLY: upf_inverse_fields_init,&
                                              upf_inverse_kinetic_init
   USE upf_local_integrals,             ONLY: upf_local_fourier,&
                                              upf_local_init
   USE upf_radial_fields,               ONLY: upf_radial_fields_type
   USE upf_types,                       ONLY: upf_nlcc_kinetic
   USE virial_types,                    ONLY: virial_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   PUBLIC :: qs_upf_inverse_scf_weighted_images
   PUBLIC :: qs_upf_inverse_scf_gth_ppl
   PUBLIC :: qs_upf_inverse_scf_prepare, qs_upf_inverse_scf_active
   PUBLIC :: qs_upf_inverse_scf_collocate, qs_upf_inverse_scf_integrate, qs_upf_inverse_scf_core
   PUBLIC :: qs_upf_inverse_scf_initialize, qs_upf_inverse_scf_reset
   PUBLIC :: qs_upf_inverse_scf_traces, qs_upf_inverse_scf_mulliken
   PUBLIC :: qs_upf_inverse_scf_paw_evaluate, qs_upf_inverse_scf_add_paw
   PUBLIC :: qs_upf_inverse_scf_core_response
   PUBLIC :: qs_upf_inverse_scf_response, qs_upf_inverse_scf_install_metric
   PUBLIC :: qs_upf_inverse_scf_add_coulomb, qs_upf_inverse_scf_integrate_background
CONTAINS

! **************************************************************************************************
!> \brief Evaluate Mulliken populations with the same metric and symmetry expansion as the SCF.
!>        Each spatial partner can associate a different orbital with a given atom.
!> \param ks_env Quickstep environment with the current Bloch density.
!> \param populations Spin-resolved AO populations before the caller's MPI reduction.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_mulliken(ks_env, populations)
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      REAL(dp), INTENT(OUT)                              :: populations(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: density(:, :, :)
      INTEGER                                            :: ik, spin
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      IF (.NOT. ANY(state%bloch%star%operation /= 0)) THEN
         CALL kpoint_density_state_mulliken(state%bloch%kpoints, populations)
         RETURN
      END IF

      populations = 0.0_dp
      DO spin = 1, SIZE(populations, 2)
         CALL qs_upf_inverse_kpoints_density(state%bloch, spin, density)
         ! The expanded density is replicated and the caller sums over all ranks.
         IF (.NOT. state%bloch%kpoints%para_env%is_source()) CYCLE
         DO ik = 1, SIZE(state%bloch%weights)
            populations(:, spin) = populations(:, spin) + state%bloch%weights(ik)* &
                                   SUM(REAL(density(:, :, ik)*CONJG(state%metric_k(:, :, ik)), dp), DIM=2)
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_scf_mulliken

! **************************************************************************************************
!> \brief Transform the native energy-weighted Bloch density into the ordinary image storage.
!>        Expand the same physical star used by the UPF force functional, then apply the
!>        original-coordinate image phases without changing any accepted density owner.
!> \param ks_env Prepared original-UPF environment with native W(k) already evaluated.
!> \param matrices Image-indexed energy-weighted density matrices for each spin.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_weighted_images(ks_env, matrices)
      TYPE(qs_ks_env_type), INTENT(IN), TARGET           :: ks_env
      TYPE(dbcsr_p_type), INTENT(INOUT)                  :: matrices(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: weighted(:, :, :)
      INTEGER                                            :: image, spin
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CPASSERT(ASSOCIATED(state%bloch%kpoints))
      CPASSERT(SIZE(matrices, 2) == SIZE(state%bloch%gaussian%density))
      DO spin = 1, SIZE(matrices, 1)
         CALL qs_upf_inverse_kpoints_density(state%bloch, spin, weighted, energy_weighted=.TRUE.)
         CALL gaussian_images(state%bloch%gaussian, weighted)
         DO image = 1, SIZE(state%bloch%gaussian%density)
            CALL dbcsr_copy(matrices(spin, image)%matrix, state%bloch%gaussian%density(image)%matrix)
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_scf_weighted_images

! **************************************************************************************************
!> \brief Explicitly install one inverse frame, its charge metric, and core operator in native KS.
!>        Never inferred from full-wave availability; caller supplies the fixed image set.
!> \param ks_env Prepared native KS environment.
!> \param grid Native physical-cell PW grid.
!> \param images Fixed physical-cell images for the Gaussian and radial fields.
!> \param info Factorization status; nonzero leaves the reference KS environment unchanged.
!> \param atom_local Optional nonoverlapping one-center inverse with native Gaussian kinetic integrals.
!> \param direct Use original projectors and soft orbitals without reconstruction.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_prepare(ks_env, grid, images, info, atom_local, direct)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env
      TYPE(pw_grid_type), POINTER                        :: grid
      INTEGER, INTENT(IN)                                :: images(:, :)
      INTEGER, INTENT(OUT)                               :: info
      LOGICAL, INTENT(IN), OPTIONAL                      :: atom_local, direct

      CHARACTER(LEN=256)                                 :: core_reason
      COMPLEX(dp), ALLOCATABLE                           :: gaussian_metric(:, :, :)
      INTEGER                                            :: degree, ikind, img
      LOGICAL                                            :: core_available, do_kpoints, has_gth, &
                                                            has_paw, has_uspp
      REAL(dp), ALLOCATABLE                              :: core_tau(:), rotations(:, :, :)
      TYPE(cell_type), POINTER                           :: cell, cell_ref
      TYPE(cp_cfm_type), ALLOCATABLE                     :: native_metric(:)
      TYPE(dbcsr_p_type), POINTER                        :: kinetic(:), metric(:), metric_k(:, :), &
                                                            overlap(:), overlap_k(:, :)
      TYPE(dbcsr_type)                                   :: imaginary
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(pw_r3d_rs_type)                               :: unit_potential
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: previous, state
      TYPE(qs_uspp_type), POINTER                        :: uspp

      CALL get_ks_env(ks_env, upf_inverse=previous, matrix_s_kp=overlap_k, uspp=uspp, &
                      dft_control=control, do_kpoints=do_kpoints, qs_kind_set=kinds)
      CPASSERT(.NOT. ASSOCIATED(previous))
      CPASSERT(ASSOCIATED(uspp) .AND. ASSOCIATED(grid))
      IF (.NOT. (control%qs_control%gpw .OR. control%qs_control%gapw_xc .OR. control%qs_control%gapw)) THEN
         CPABORT("Scalar UPF SCF requires GPW, GAPW_XC or GAPW")
      END IF
      IF (control%drho_by_collocation) THEN
         CPABORT("Inverse SCF needs spectral XC gradients")
      END IF
      IF (control%do_admm) THEN
         ASSOCIATE (admm => control%admm_control)
            IF (.NOT. control%do_admm_mo .OR. &
                .NOT. ANY(admm%method == [do_admm_basis_projection, do_admm_charge_constrained_projection])) THEN
               CPABORT("USPP and PAW ADMM requires basis or charge-constrained projection")
            END IF
            IF (admm%purification_method == do_admm_purify_mo_diag) THEN
               IF (do_kpoints .OR. admm%scaling_model /= do_admm_exch_scaling_none) THEN
                  CPABORT("USPP/PAW MO_DIAG needs real Gamma and EXCH_SCALING_MODEL NONE")
               END IF
            ELSE IF (admm%purification_method /= do_admm_purify_none) THEN
               CPABORT("USPP/PAW ADMM requires purification NONE or MO_DIAG")
            END IF
            IF (.NOT. ANY(admm%scaling_model == [do_admm_exch_scaling_none, do_admm_exch_scaling_merlot])) THEN
               CPABORT("Unsupported USPP and PAW ADMM scaling model")
            END IF
            IF (.NOT. ANY(admm%aux_exch_func == [do_admm_aux_exch_func_none, do_admm_aux_exch_func_pbex])) THEN
               CPABORT("USPP and PAW ADMM requires EXCH_CORRECTION_FUNC NONE or PBEX")
            END IF
         END ASSOCIATE
      END IF
      IF (control%do_sccs .OR. control%qs_control%cdft .OR. &
        control%qs_control%rigpw .OR. control%qs_control%lrigpw .OR. control%dft_plus_u .OR. control%sic_method_id /= sic_none) THEN
         CPABORT("Unsupported inverse SCF density consumer")
      END IF
      has_gth = .FALSE.
      has_paw = .FALSE.
      has_uspp = .FALSE.
      DO ikind = 1, SIZE(kinds)
         IF (kinds(ikind)%ghost) CYCLE
         IF (ASSOCIATED(kinds(ikind)%gth_potential)) THEN
            has_gth = .TRUE.
            CYCLE
         END IF
         CPASSERT(ASSOCIATED(kinds(ikind)%sgp_potential))
         CPASSERT(ALLOCATED(kinds(ikind)%sgp_potential%upf_data))
         ASSOCIATE (pot => kinds(ikind)%sgp_potential%upf_data)
            has_paw = has_paw .OR. pot%is_paw
            has_uspp = has_uspp .OR. (pot%is_ultrasoft .AND. .NOT. pot%is_paw)
         END ASSOCIATE
      END DO
      ALLOCATE (state)
      IF (control%do_admm) THEN
         state%charge_admm = control%admm_control%method == do_admm_charge_constrained_projection .OR. &
                             control%admm_control%scaling_model == do_admm_exch_scaling_merlot .OR. &
                             control%admm_control%aux_exch_func == do_admm_aux_exch_func_pbex
      END IF
      ! Full GAPW builds the DIRECT density from the soft grid and atomic corrections.
      IF (PRESENT(direct)) state%native_gaussian = direct .AND. .NOT. control%qs_control%gapw
      IF (state%native_gaussian .OR. has_gth) THEN
         CALL direct_prepare(ks_env, state)
      END IF
      state%has_gth = has_gth
      IF (has_paw) THEN
         CALL get_ks_env(ks_env, cell=cell, cell_ref=cell_ref)
         CALL qs_upf_reference_rotations(cell, cell_ref, control%qs_control%upf_angular_reference_cell, rotations)
         ALLOCATE (state%paw(SIZE(kinds)))
         CALL init_lebedev_grids()
         DO ikind = 1, SIZE(kinds)
            IF (kinds(ikind)%ghost .OR. .NOT. ASSOCIATED(kinds(ikind)%sgp_potential)) CYCLE
            ASSOCIATE (pot => kinds(ikind)%sgp_potential)
               IF (.NOT. pot%upf_data%is_paw) CYCLE
               CALL qs_upf_inverse_paw_init(pot%upf_data, pot%upf_projectors, kinds(ikind)%ngrid_ang, &
                                            state%paw(ikind), rotations)
               IF (control%use_kinetic_energy_density) THEN
                  CALL paw_xc_kinetic_init(pot%upf_data, state%paw(ikind)%xcgrid)
               END IF
            END ASSOCIATE
         END DO
         CALL deallocate_lebedev_grids()
      END IF
      IF (has_gth .AND. has_paw) THEN
         ALLOCATE (state%gth_paw_core(SIZE(kinds)))
         degree = -1
         DO ikind = 1, SIZE(kinds)
            IF (kinds(ikind)%ghost) CYCLE
            IF (.NOT. ASSOCIATED(kinds(ikind)%gth_potential)) CYCLE
            IF (kinds(ikind)%gth_potential%nppnl == 0) CYCLE
            degree = MAX(degree, kinds(ikind)%gth_potential%lprj_ppnl_max + 1)
         END DO
         IF (degree >= 0) THEN
            DO ikind = 1, SIZE(kinds)
               IF (.NOT. state%paw(ikind)%active) CYCLE
               CALL qs_upf_inverse_gth_core_init(kinds(ikind)%sgp_potential%upf_data, degree, &
                                                 state%gth_paw_core(ikind))
               IF (.NOT. state%gth_paw_core(ikind)%available) THEN
                  CPABORT(TRIM(state%gth_paw_core(ikind)%reason))
               END IF
            END DO
         END IF
      END IF
      IF (control%use_kinetic_energy_density) THEN
         IF (has_uspp) ALLOCATE (state%kinetic_cache(SIZE(kinds)))
         DO ikind = 1, SIZE(kinds)
            IF (kinds(ikind)%ghost .OR. .NOT. ASSOCIATED(kinds(ikind)%sgp_potential)) CYCLE
            ASSOCIATE (pot => kinds(ikind)%sgp_potential%upf_data)
               IF (pot%is_paw) CYCLE
               IF (.NOT. pot%is_ultrasoft .AND. .NOT. ALLOCATED(pot%tau_nlcc)) CYCLE
               CALL upf_nlcc_kinetic(pot, core_tau, core_available, core_reason)
               IF (.NOT. core_available) CPABORT(TRIM(core_reason))
               IF (pot%is_ultrasoft) CALL upf_inverse_kinetic_init(pot, state%kinetic_cache(ikind))
            END ASSOCIATE
         END DO
      END IF
      IF (do_kpoints) THEN
         CALL qs_upf_inverse_kpoints_prepare(ks_env, grid, images, state%bloch, info, atom_local, direct)
         IF (control%do_admm .AND. info == 0) THEN
            CALL qs_upf_admm_prepare_kpoints(ks_env, grid, images, state%bloch, info, atom_local, direct)
         END IF
         IF (info /= 0) THEN
            CALL qs_upf_inverse_scf_release(state)
            RETURN
         END IF
         CALL qs_upf_inverse_gaussian_kinetic(ks_env, state%bloch%gaussian, state%gaussian_kinetic_k)
         state%bloch%frames(:)%native_gaussian = state%native_gaussian
         CALL qs_upf_inverse_kpoints_metric(state%bloch, native_metric, dense=state%metric_k)
         CALL qs_upf_inverse_kpoints_release_operators(native_metric)
         IF (state%native_gaussian) THEN
            CALL unit_potential%create(grid)
            unit_potential%array = 1.0_dp
            CALL direct_integrate(ks_env, state, unit_potential)
            CALL direct_operator(state, gaussian_metric)
            state%metric_k(:, :, :) = state%metric_k + gaussian_metric
            CALL unit_potential%release()
         END IF
         ! The image-indexed matrix set is only the direct metric's source identity.
         ! Physical matrix values are the complete native Bloch matrices, never these zeros.
         NULLIFY (metric_k)
         CALL dbcsr_allocate_matrix_set(metric_k, 1, SIZE(overlap_k, 2))
         DO img = 1, SIZE(overlap_k, 2)
            ALLOCATE (metric_k(1, img)%matrix)
            CALL dbcsr_copy(metric_k(1, img)%matrix, overlap_k(1, img)%matrix)
            CALL dbcsr_set(metric_k(1, img)%matrix, 0.0_dp)
         END DO
         CALL set_2d_pointer(state%metric, metric_k)
         state%enabled = .TRUE.
         CALL set_ks_env(ks_env, upf_inverse=state)
         CALL qs_upf_inverse_core_collocate(ks_env)
         CALL register_bloch(state, metric_k, kpoint_slot_s, state%metric_k)
         CALL qs_upf_inverse_scf_core(ks_env)
         CALL kpoint_density_state_initialize(state%bloch%kpoints, control%qs_control%uspp_method)
         CALL qs_ks_did_change(ks_env, s_mstruct_changed=.TRUE., rho_changed=.TRUE., potential_changed=.TRUE.)
         RETURN
      END IF
      CPASSERT(control%nimages == 1)
      CALL get_ks_env(ks_env, matrix_s=overlap)
      CALL qs_upf_inverse_grid_prepare(ks_env, grid, images, [0.0_dp, 0.0_dp, 0.0_dp], state%frame, info, atom_local, direct)
      IF (info /= 0) THEN
         CALL qs_upf_inverse_scf_release(state)
         RETURN
      END IF
      IF (control%do_admm) THEN
         IF (state%charge_admm) THEN
            ALLOCATE (state%bloch%admm(1))
            CALL qs_upf_inverse_grid_prepare(ks_env, grid, images, [0.0_dp, 0.0_dp, 0.0_dp], &
                                             state%bloch%admm(1)%auxiliary, info, atom_local, direct, 'AUX_FIT')
            ! MO_DIAG builds the projection with the native ADMM orbital fit.
            IF (info == 0 .AND. control%admm_control%purification_method == do_admm_purify_none) THEN
               CALL qs_upf_admm_fit(state%frame, state%bloch%admm(1))
            END IF
         ELSE
            ALLOCATE (state%auxiliary)
            CALL qs_upf_inverse_grid_prepare(ks_env, grid, images, [0.0_dp, 0.0_dp, 0.0_dp], state%auxiliary, &
                                             info, atom_local, direct, 'AUX_FIT')
         END IF
         IF (info /= 0) THEN
            CALL qs_upf_inverse_scf_release(state)
            RETURN
         END IF
      END IF
      CALL get_ks_env(ks_env, kinetic=kinetic)
      CALL qs_upf_inverse_matrix_gather(state%frame%ao, kinetic(1)%matrix, state%gaussian_kinetic)
      CALL qs_upf_inverse_augmentation_prepare(ks_env, state%frame%ao, state%augmentation)
      ALLOCATE (metric(1))
      ALLOCATE (metric(1)%matrix)
      state%frame%native_gaussian = state%native_gaussian
      CALL qs_upf_inverse_grid_metric(state%frame, state%frame%ao%radial_q, overlap(1)%matrix, &
                                      metric(1)%matrix, imaginary)
      IF (state%native_gaussian) THEN
         CALL unit_potential%create(grid)
         unit_potential%array = 1.0_dp
         CALL direct_integrate(ks_env, state, unit_potential)
         CALL dbcsr_add(metric(1)%matrix, state%direct_potential(1)%matrix, 1.0_dp, 1.0_dp)
         CALL unit_potential%release()
      END IF
      CALL check_real(state, metric(1)%matrix, imaginary)
      CALL dbcsr_release(imaginary)
      CALL set_1d_pointer(state%metric, metric)
      ! Retain all inverse-mediated AO fill in native density/KS allocation as well as in M.
      CALL dbcsr_copy(uspp%ao_pattern, metric(1)%matrix)
      CALL dbcsr_set(uspp%ao_pattern, 0.0_dp)
      state%enabled = .TRUE.
      CALL set_ks_env(ks_env, upf_inverse=state)
      CALL qs_upf_inverse_core_collocate(ks_env)
      CALL qs_upf_inverse_scf_core(ks_env)
      CALL qs_ks_did_change(ks_env, s_mstruct_changed=.TRUE., rho_changed=.TRUE., potential_changed=.TRUE.)
   END SUBROUTINE qs_upf_inverse_scf_prepare

! **************************************************************************************************
!> \brief Evaluate the original PAW one-center functional from the accepted native Gaussian density.
!>        All spin densities enter the same atomic functional before differentiation.
!> \param ks_env Current inverse state and native density.
!> \param xc_section Activated native XC section, including its density and gradient cutoffs.
!> \param energies PAW Hartree, XC and frozen-core constant, each counted once per atom.
!> \param exchange Native exchange interactions, if active.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_paw_evaluate(ks_env, xc_section, energies, exchange)
      USE hfx_types, ONLY: hfx_type
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(section_vals_type), POINTER                   :: xc_section
      REAL(dp), INTENT(OUT)                              :: energies(3)
      TYPE(hfx_type), INTENT(IN), OPTIONAL               :: exchange(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: gamma(:, :), matrix(:, :, :)
      INTEGER                                            :: ikind, nao, nk, ns, spin
      REAL(dp)                                           :: density_cutoff, gradient_cutoff
      REAL(dp), ALLOCATABLE                              :: core_energy(:)
      TYPE(dbcsr_p_type), POINTER                        :: density(:, :)
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(paw_potential_type), ALLOCATABLE              :: core_potential(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(section_vals_type), POINTER                   :: functional

      energies = 0.0_dp
      CALL get_ks_env(ks_env, upf_inverse=state, rho=rho, dft_control=control)
      IF (.NOT. ASSOCIATED(state)) RETURN
      IF (.NOT. ALLOCATED(state%paw)) RETURN
      CALL check_geometry(ks_env, state)
      ns = control%nspins
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         nk = SIZE(state%bloch%weights)
         nao = state%bloch%nao
      ELSE
         nk = 1
         nao = SIZE(state%frame%ao%coefficients, 2)
         CALL qs_rho_get(rho, rho_ao_kp=density)
      END IF
      IF (ALLOCATED(state%paw_density)) DEALLOCATE (state%paw_density, state%paw_operator)
      ALLOCATE (state%paw_density(nao, nao, nk, ns), state%paw_operator(nao, nao, nk, ns))
      functional => section_vals_get_subs_vals(xc_section, "XC_FUNCTIONAL")
      CALL section_vals_val_get(xc_section, "DENSITY_CUTOFF", r_val=density_cutoff)
      CALL section_vals_val_get(xc_section, "GRADIENT_CUTOFF", r_val=gradient_cutoff)
      IF (PRESENT(exchange)) THEN
         CALL get_ks_env(ks_env, qs_kind_set=kinds, para_env=para_env)
         ALLOCATE (core_energy(SIZE(kinds)), SOURCE=0.0_dp)
         ALLOCATE (core_potential(SIZE(kinds)))
         DO ikind = 1, SIZE(kinds)
            IF (.NOT. state%paw(ikind)%active) CYCLE
            ASSOCIATE (source => kinds(ikind)%sgp_potential)
               ALLOCATE (core_potential(ikind)%matrix(source%upf_projectors%nproj, source%upf_projectors%nproj, 1))
               CALL qs_upf_inverse_paw_core_prepare(source, state%paw(ikind), exchange, ns, core_energy(ikind), &
                                                    core_potential(ikind)%matrix(:, :, 1), para_env, &
                                                    bloch=ASSOCIATED(state%bloch%kpoints))
            END ASSOCIATE
         END DO
      END IF
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         DO spin = 1, ns
            CALL qs_upf_inverse_kpoints_density(state%bloch, spin, matrix)
            state%paw_density(:, :, :, spin) = matrix
         END DO
         CALL qs_upf_inverse_paw_evaluate(state%paw, state%bloch%frames, state%paw_density, state%bloch%weights, &
                                          functional, density_cutoff, gradient_cutoff, energies, &
                                          state%paw_operator, state%paw_potential, &
                                          semilocal_xc=.NOT. xc_section_uses_native_skala_grid(xc_section), &
                                          core_energy=core_energy, core_potential=core_potential)
      ELSE
         DO spin = 1, ns
            CALL qs_upf_inverse_matrix_gather(state%frame%ao, density(spin, 1)%matrix, gamma)
            state%paw_density(:, :, 1, spin) = gamma
         END DO
         CALL qs_upf_inverse_paw_evaluate(state%paw, [state%frame], state%paw_density, [1.0_dp], &
                                          functional, density_cutoff, gradient_cutoff, energies, &
                                          state%paw_operator, state%paw_potential, &
                                          semilocal_xc=.NOT. xc_section_uses_native_skala_grid(xc_section), &
                                          core_energy=core_energy, core_potential=core_potential)
      END IF
      energies(3) = energies(3) + state%gth_paw_energy
      state%paw_density_evaluation = state%density_evaluations
   END SUBROUTINE qs_upf_inverse_scf_paw_evaluate

! **************************************************************************************************
!> \brief Add PAW operators once after the smooth operators have been assembled.
!> \param ks_env Current inverse state and newly assembled native spin Hamiltonians.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_add_paw(ks_env)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env

      INTEGER                                            :: spin
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state, matrix_ks_kp=source)
      IF (.NOT. ASSOCIATED(state)) RETURN
      IF (.NOT. ALLOCATED(state%paw_operator)) RETURN
      CALL check_geometry(ks_env, state)
      CPASSERT(state%paw_density_evaluation == state%density_evaluations)
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         state%ks_k(:, :, :, :) = state%ks_k + state%paw_operator
         CALL register_bloch_spin(state, source)
         RETURN
      END IF
      DO spin = 1, SIZE(source, 1)
         CALL qs_upf_inverse_matrix_scatter(state%frame%ao, state%paw_operator(:, :, 1, spin), &
                                            source(spin, 1)%matrix, real_part, imaginary)
         CALL check_real(state, real_part, imaginary)
         CALL dbcsr_add(source(spin, 1)%matrix, real_part, 1.0_dp, 1.0_dp)
         CALL dbcsr_release(real_part)
         CALL dbcsr_release(imaginary)
      END DO
   END SUBROUTINE qs_upf_inverse_scf_add_paw

! **************************************************************************************************
!> \brief Test explicit attachment; full-wave data alone never activates this representation.
!> \param ks_env ...
!> \return ...
! **************************************************************************************************
   LOGICAL FUNCTION qs_upf_inverse_scf_active(ks_env) RESULT(active)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env

      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      active = ASSOCIATED(state)
      IF (active) active = state%enabled
   END FUNCTION qs_upf_inverse_scf_active

! **************************************************************************************************
!> \brief Build the original short-range local, Dion and soft kinetic operator in the inverse frame.
!>        The long-range ionic/core Coulomb term remains in native Poisson energy accounting.
!> \param ks_env ...
!> \param symmetrize_guess Average the initial fixed-occupation OT Hamiltonian over the little group.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_core(ks_env, symmetrize_guess)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env
      LOGICAL, INTENT(IN), OPTIONAL                      :: symmetrize_guess

      COMPLEX(dp), ALLOCATABLE                           :: atomic_m(:, :), atomic_t(:, :), &
                                                            gth_operator(:, :, :)
      INTEGER                                            :: axis
      TYPE(dbcsr_p_type), POINTER                        :: h(:), kinetic(:), overlap(:)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_pool_type), POINTER                        :: pool
      TYPE(pw_r3d_rs_type)                               :: local_r, unit_tau, zeros(3)
      TYPE(pw_r3d_rs_type), ALLOCATABLE                  :: gth_r
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CALL core_bloch(ks_env, state, symmetrize_guess)
         RETURN
      END IF
      CALL get_ks_env(ks_env, upf_inverse=state, &
                      matrix_h=h, kinetic=kinetic, matrix_s=overlap, pw_env=pw_env)
      CPASSERT(ASSOCIATED(state))
      CALL check_geometry(ks_env, state)
      CALL pw_env_get(pw_env, auxbas_pw_pool=pool)
      grid => pool%pw_grid
      CALL local_r%create(grid)
      CALL unit_tau%create(grid)
      unit_tau%array = 0.0_dp
      DO axis = 1, 3
         CALL zeros(axis)%create(grid)
         zeros(axis)%array = 0.0_dp
      END DO
      CALL qs_upf_inverse_atomic_operators(state%frame%ao, state%frame%ao%radial_q, atomic_t, atomic_m)
      atomic_t(:, :) = atomic_t + state%gaussian_kinetic
      CALL qs_upf_inverse_matrix_scatter(state%frame%ao, atomic_t, overlap(1)%matrix, real_part, imaginary)
      CALL check_real(state, real_part, imaginary)
      CALL dbcsr_copy(kinetic(1)%matrix, real_part)
      CALL dbcsr_release(real_part)
      CALL dbcsr_release(imaginary)
      CALL local_potential(ks_env, grid, state%frame%ao%positions, local_r)
      IF (state%has_gth) THEN
         CALL qs_upf_inverse_scf_gth_ppl(ks_env, state, gth_operator)
         ALLOCATE (gth_r)
         CALL gth_r%create(grid)
         CALL local_potential(ks_env, grid, state%frame%ao%positions, gth_r, gth_only=.TRUE.)
      END IF
      IF (state%native_gaussian) CALL direct_integrate(ks_env, state, local_r)
      IF (state%has_gth) local_r%array = local_r%array + gth_r%array
      CALL qs_upf_inverse_grid_integrate_dense(state%frame, local_r, zeros, unit_tau, atomic_t, &
                                               projector_operator=state%frame%ao%dion, &
                                               augmentation=state%augmentation, fourier_charge=.TRUE., analytic_local=gth_r)
      IF (state%has_gth) THEN
         CALL gth_r%release()
         atomic_t(:, :) = atomic_t + gth_operator(:, :, 1)
         CALL gth_core_operator(ks_env, state, state%frame, OPERATOR=atomic_t)
         CALL gth_paw_core_energy(ks_env, state, state%frame, state%gth_paw_energy)
      END IF
      CALL qs_upf_inverse_matrix_scatter(state%frame%ao, atomic_t, overlap(1)%matrix, real_part, imaginary)
      CALL check_real(state, real_part, imaginary)
      IF (state%native_gaussian) THEN
         CALL dbcsr_add(real_part, state%direct_potential(1)%matrix, 1.0_dp, 1.0_dp)
      END IF
      CALL dbcsr_copy(h(1)%matrix, real_part)
      CALL dbcsr_add(h(1)%matrix, kinetic(1)%matrix, 1.0_dp, 1.0_dp)
      CALL dbcsr_release(real_part)
      CALL dbcsr_release(imaginary)
      CALL local_r%release()
      CALL unit_tau%release()
      DO axis = 1, 3
         CALL zeros(axis)%release()
      END DO
   END SUBROUTINE qs_upf_inverse_scf_core

! **************************************************************************************************
!> \brief Native spin density update with original Fourier Q and the same charge metric.
!> \param ks_env ...
!> \param rho_struct Native AO/grid density with occupations in its density matrices.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_collocate(ks_env, rho_struct)
      TYPE(qs_ks_env_type), INTENT(IN), TARGET           :: ks_env
      TYPE(qs_rho_type), INTENT(INOUT)                   :: rho_struct

      COMPLEX(dp), ALLOCATABLE                           :: gamma(:, :), matrix(:, :, :), p(:, :, :)
      INTEGER                                            :: axis, k, spin
      REAL(dp), POINTER                                  :: total(:)
      TYPE(dbcsr_p_type), POINTER                        :: density(:, :)
      TYPE(pw_c1d_gs_type), POINTER                      :: rho_g(:), tau_g(:)
      TYPE(pw_r3d_rs_type)                               :: gaussian_rho, gradient(3), tau
      TYPE(pw_r3d_rs_type), POINTER                      :: rho_r(:), tau_r(:)
      TYPE(qs_ks_env_type), POINTER                      :: native_ks
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CALL check_geometry(ks_env, state)
      CALL qs_rho_get(rho_struct, rho_ao_kp=density, rho_r=rho_r, rho_g=rho_g, tot_rho_r=total, tau_r=tau_r, tau_g=tau_g)
      CPASSERT(ASSOCIATED(tau_r) .EQV. ASSOCIATED(tau_g))
      IF (.NOT. ASSOCIATED(state%bloch%kpoints)) THEN
         CPASSERT(SIZE(density, 2) == 1)
      END IF
      IF (ASSOCIATED(state%coulomb)) THEN
         CPASSERT(state%coulomb%ready)
         native_ks => ks_env
         DO spin = 1, SIZE(density, 1)
            IF (ASSOCIATED(state%bloch%kpoints)) THEN
               CALL qs_upf_inverse_kpoints_density(state%bloch, spin, matrix)
            ELSE
               CALL qs_upf_inverse_matrix_gather(state%frame%ao, density(spin, 1)%matrix, gamma)
               ALLOCATE (matrix(SIZE(gamma, 1), SIZE(gamma, 2), 1))
               matrix(:, :, 1) = gamma
            END IF
            IF (ASSOCIATED(tau_r)) THEN
               CALL qs_upf_inverse_background_collocate(state%coulomb%background, native_ks, matrix, rho_r(spin), &
                                                        rho_g(spin), kinetic=tau_r(spin), kinetic_gspace=tau_g(spin))
            ELSE
               CALL qs_upf_inverse_background_collocate(state%coulomb%background, native_ks, matrix, rho_r(spin), rho_g(spin))
            END IF
            ! The center contributions are absent from the soft grid but included in the metric.
            total(spin) = 0.0_dp
            DO k = 1, SIZE(matrix, 3)
               total(spin) = total(spin) - state%coulomb%weights(k)* &
                             REAL(SUM(matrix(:, :, k)*CONJG(state%coulomb%metric(:, :, k))), dp)
            END DO
            DEALLOCATE (matrix)
         END DO
         CALL qs_rho_set(rho_struct, rho_r_valid=.TRUE., rho_g_valid=.TRUE.)
         IF (ASSOCIATED(tau_r)) CALL qs_rho_set(rho_struct, tau_r_valid=.TRUE., tau_g_valid=.TRUE.)
         state%density_evaluations = state%density_evaluations + 1
         RETURN
      END IF
      native_ks => ks_env
      IF (state%native_gaussian) CALL gaussian_rho%create(rho_r(1)%pw_grid)
      CALL tau%create(rho_r(1)%pw_grid)
      DO axis = 1, 3
         CALL gradient(axis)%create(rho_r(1)%pw_grid)
      END DO
      DO spin = 1, SIZE(density, 1)
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL qs_upf_inverse_kpoints_collocate(state%bloch, spin, rho_r(spin), gradient, tau, state%kinetic_cache)
         ELSE
            CALL qs_upf_inverse_grid_collocate(state%frame, density(spin, 1)%matrix, rho_r(spin), gradient, tau, &
                                               augmentation=state%augmentation, fourier_charge=.TRUE., &
                                               kinetic=state%kinetic_cache)
         END IF
         IF (state%native_gaussian) THEN
            IF (ASSOCIATED(state%bloch%kpoints)) THEN
               CALL qs_upf_inverse_kpoints_density(state%bloch, spin, p)
               CALL direct_set_density(state, p)
               DEALLOCATE (p)
            ELSE
               CALL dbcsr_copy(state%direct_density(1)%matrix, density(spin, 1)%matrix)
            END IF
            CALL calculate_rho_elec(matrix_p_kp=state%direct_density, rho=gaussian_rho, rho_gspace=rho_g(spin), &
                                    ks_env=native_ks, soft_valid=.FALSE.)
            rho_r(spin)%array = rho_r(spin)%array + gaussian_rho%array
            IF (ASSOCIATED(tau_r)) THEN
               CALL calculate_rho_elec(matrix_p_kp=state%direct_density, rho=gaussian_rho, rho_gspace=tau_g(spin), &
                                       ks_env=native_ks, soft_valid=.FALSE., compute_tau=.TRUE.)
               tau%array = tau%array + gaussian_rho%array
            END IF
         END IF
         IF (ASSOCIATED(tau_r)) THEN
            tau_r(spin)%array = tau%array
            CALL pw_transfer(tau_r(spin), tau_g(spin))
         END IF
         CALL pw_transfer(rho_r(spin), rho_g(spin))
         total(spin) = pw_integrate_function(rho_r(spin), isign=-1)
      END DO
      CALL qs_rho_set(rho_struct, rho_r_valid=.TRUE., rho_g_valid=.TRUE.)
      IF (state%native_gaussian) CALL gaussian_rho%release()
      IF (ASSOCIATED(tau_r)) CALL qs_rho_set(rho_struct, tau_r_valid=.TRUE., tau_g_valid=.TRUE.)
      CALL tau%release()
      DO axis = 1, 3
         CALL gradient(axis)%release()
      END DO
      state%density_evaluations = state%density_evaluations + 1
   END SUBROUTINE qs_upf_inverse_scf_collocate

! **************************************************************************************************
!> \brief Integrate the native folded Hartree/XC potential through the same inverse density adjoint.
!> \param ks_env ...
!> \param potential Native potential, already including the spectral XC gradient adjoint.
!> \param hamiltonian Native spin Hamiltonian, incremented.
!> \param weighted Whether potential already contains the native dvol factor.
!> \param spin ...
!> \param kinetic_potential Optional unweighted XC potentials conjugate to the valence kinetic density.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_integrate(ks_env, potential, hamiltonian, weighted, spin, kinetic_potential)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: potential
      TYPE(dbcsr_type), INTENT(INOUT)                    :: hamiltonian
      LOGICAL, INTENT(IN)                                :: weighted
      INTEGER, INTENT(IN), OPTIONAL                      :: spin
      TYPE(pw_r3d_rs_type), INTENT(IN), OPTIONAL         :: kinetic_potential(:)

      COMPLEX(dp), ALLOCATABLE                           :: dense(:, :, :), gaussian(:, :, :)
      INTEGER                                            :: axis
      TYPE(cp_cfm_type), ALLOCATABLE                     :: native(:)
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(pw_r3d_rs_type)                               :: unweighted, vtau, zeros(3)
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CALL check_geometry(ks_env, state)
      CALL unweighted%create(potential%pw_grid)
      unweighted%array = potential%array
      IF (weighted) CALL pw_scale(unweighted, 1.0_dp/potential%pw_grid%dvol)
      CALL vtau%create(potential%pw_grid)
      vtau%array = 0.0_dp
      IF (PRESENT(kinetic_potential)) THEN
         CPASSERT(PRESENT(spin))
         CPASSERT(ASSOCIATED(kinetic_potential(spin)%pw_grid, potential%pw_grid))
         vtau%array = kinetic_potential(spin)%array
      END IF
      DO axis = 1, 3
         CALL zeros(axis)%create(potential%pw_grid)
         zeros(axis)%array = 0.0_dp
      END DO
      IF (state%native_gaussian) THEN
         IF (PRESENT(kinetic_potential)) THEN
            CALL direct_integrate(ks_env, state, unweighted, vtau)
         ELSE
            CALL direct_integrate(ks_env, state, unweighted)
         END IF
      END IF
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CPASSERT(PRESENT(spin))
         CALL qs_upf_inverse_kpoints_integrate(state%bloch, unweighted, zeros, vtau, native, dense, state%kinetic_cache)
         CALL qs_upf_inverse_kpoints_release_operators(native)
         IF (state%native_gaussian) THEN
            CALL direct_operator(state, gaussian)
            dense(:, :, :) = dense + gaussian
         END IF
         CALL add_xc_operators(state, spin, dense)
         state%ks_k(:, :, :, spin) = state%core_k + dense
         CALL get_ks_env(ks_env, matrix_ks_kp=source)
         CALL register_bloch_spin(state, source)
      ELSE
         CALL qs_upf_inverse_grid_integrate(state%frame, unweighted, zeros, vtau, hamiltonian, &
                                            real_part, imaginary, augmentation=state%augmentation, fourier_charge=.TRUE., &
                                            kinetic=state%kinetic_cache)
         CALL check_real(state, real_part, imaginary)
         IF (state%native_gaussian) THEN
            CALL dbcsr_add(real_part, state%direct_potential(1)%matrix, 1.0_dp, 1.0_dp)
         END IF
         CALL dbcsr_add(hamiltonian, real_part, 1.0_dp, 1.0_dp)
         CALL dbcsr_release(real_part)
         CALL dbcsr_release(imaginary)
         IF (ALLOCATED(state%admm_operator)) THEN
            CPASSERT(PRESENT(spin))
            CALL qs_upf_inverse_matrix_scatter(state%frame%ao, state%admm_operator(:, :, 1, spin), &
                                               hamiltonian, real_part, imaginary)
            CALL check_real(state, real_part, imaginary)
            CALL dbcsr_add(hamiltonian, real_part, 1.0_dp, 1.0_dp)
            CALL dbcsr_release(real_part)
            CALL dbcsr_release(imaginary)
         END IF
         IF (ALLOCATED(state%xc%operators)) THEN
            CPASSERT(PRESENT(spin))
            CALL qs_upf_inverse_matrix_scatter(state%frame%ao, state%xc%operators(:, :, 1, spin), &
                                               hamiltonian, real_part, imaginary)
            CALL check_real(state, real_part, imaginary)
            CALL dbcsr_add(hamiltonian, real_part, 1.0_dp, 1.0_dp)
            CALL dbcsr_release(real_part)
            CALL dbcsr_release(imaginary)
         END IF
      END IF
      CALL unweighted%release()
      CALL vtau%release()
      DO axis = 1, 3
         CALL zeros(axis)%release()
      END DO
      state%operator_evaluations = state%operator_evaluations + 1
   END SUBROUTINE qs_upf_inverse_scf_integrate

! **************************************************************************************************
!> \brief Add the atom-grid XC and exchange operators to the smooth contribution.
!> \param state Inverse SCF state.
!> \param spin Spin channel.
!> \param dense Operator in the primary basis for each k-point.
! **************************************************************************************************
   SUBROUTINE add_xc_operators(state, spin, dense)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      INTEGER, INTENT(IN)                                :: spin
      COMPLEX(dp), INTENT(INOUT)                         :: dense(:, :, :)

      IF (ALLOCATED(state%xc%operators)) dense(:, :, :) = dense + state%xc%operators(:, :, :, spin)
      IF (ALLOCATED(state%admm_operator)) THEN
         dense(:, :, :) = dense + state%admm_operator(:, :, :, spin)
      ELSE IF (ASSOCIATED(state%bloch%kpoints) .AND. ALLOCATED(state%exchange_k)) THEN
         CALL qs_upf_admm_add_exchange(state%bloch, state%exchange_k(:, :, :, spin), dense)
      END IF
   END SUBROUTINE add_xc_operators

! **************************************************************************************************
!> \brief Joint geometry response of the inverse core Hamiltonian and its charge metric.
!>        Includes the reconstruction terms, original Dion and Q. Native integral routines
!>        differentiate the Gaussian kinetic and local GTH matrices against the accepted density.
!> \param ks_env Native kinds and their original radial potentials; geometry is not modified.
!> \param frame Prepared inverse fields at the geometry being differentiated.
!> \param augmentation Original charge kernels shared with the density map.
!> \param grid Native physical-cell grid of frame.
!> \param atom_response Cartesian response of every native atom.
!> \param cell_response Lattice-vector response, including its reciprocal and volume effects.
!> \param reduced_k_response Reduced Bloch-vector response, zero for cell stress.
!> \param core_response New replicated core-Hamiltonian response without occupation/k weights.
!> \param metric_response New response of the same radial-Q metric used by inverse SCF.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_core_response(ks_env, frame, augmentation, grid, atom_response, cell_response, &
                                               reduced_k_response, core_response, metric_response)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_grid_type), INTENT(IN)         :: frame
      TYPE(qs_upf_inverse_augmentation_type), &
         INTENT(INOUT)                                   :: augmentation
      TYPE(pw_grid_type), POINTER                        :: grid
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(3)
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: core_response(:, :), &
                                                            metric_response(:, :)

      COMPLEX(dp), ALLOCATABLE                           :: atomic_m(:, :), atomic_t(:, :), &
                                                            dm(:, :), dt(:, :), dw(:, :)
      INTEGER                                            :: axis, info
      REAL(dp)                                           :: cell_inverse(3, 3), strain(3, 3)
      TYPE(pw_r3d_rs_type)                               :: local_r, local_response, unit_tau, zero, &
                                                            zeros(3)
      TYPE(pw_r3d_rs_type), ALLOCATABLE                  :: gth_r, gth_response
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      cell_inverse = frame%ao%cell
      CALL invmat(cell_inverse, info)
      CPASSERT(info == 0)
      strain = MATMUL(cell_response, cell_inverse)
      CALL local_r%create(grid)
      CALL local_response%create(grid)
      CALL unit_tau%create(grid)
      CALL zero%create(grid)
      unit_tau%array = 0.0_dp

      zero%array = 0.0_dp
      DO axis = 1, 3
         CALL zeros(axis)%create(grid)
         zeros(axis)%array = 0.0_dp
      END DO
      CALL local_potential(ks_env, grid, frame%ao%positions, local_r, local_response, atom_response, strain)
      CALL get_ks_env(ks_env, upf_inverse=state)
      IF (state%has_gth) THEN
         ALLOCATE (gth_r, gth_response)
         CALL gth_r%create(grid)
         CALL gth_response%create(grid)
         CALL local_potential(ks_env, grid, frame%ao%positions, gth_r, gth_response, atom_response, strain, gth_only=.TRUE.)
         local_r%array = local_r%array + gth_r%array
         local_response%array = local_response%array + gth_response%array
      END IF
      CALL qs_upf_inverse_grid_response(frame, augmentation, frame%ao%radial_q, local_r, zeros, unit_tau, &
                                        atom_response, cell_response, reduced_k_response, local_response, zeros, zero, &
                                        core_response, metric_response, frame%ao%dion, dw, &
                                        analytic_local=gth_r, analytic_response=gth_response)
      CALL qs_upf_inverse_atomic_operators(frame%ao, frame%ao%radial_q, atomic_t, atomic_m, dt, dm, &
                                           atom_response, cell_response, reduced_k_response, dw)
      core_response(:, :) = core_response + dt
      IF (state%has_gth) THEN
         CALL gth_r%release()
         CALL gth_response%release()
         CALL gth_core_operator(ks_env, state, frame, response=core_response, coefficients_response=dw, &
                                atom_response=atom_response, cell_response=cell_response, reduced_k_response=reduced_k_response)
      END IF
      CALL local_r%release()
      CALL local_response%release()
      CALL unit_tau%release()
      CALL zero%release()
      DO axis = 1, 3
         CALL zeros(axis)%release()
      END DO
   END SUBROUTINE qs_upf_inverse_scf_core_response

! **************************************************************************************************
!> \brief Contract joint inverse operator and metric responses with native stationary P and W.
!>        W must have been prepared by the native energy-weighted-density service after SCF.
!>        Each k-point mesh weight is applied once, after replicated AO contractions.
!>        Ionic/core, Poisson-kernel and explicit XC measure responses remain separate energy terms.
!> \param ks_env Converged native inverse SCF state and prepared energy-weighted densities.
!> \param vdensity Unweighted primitive spin potentials conjugate to density.
!> \param vgradient Unweighted primitive spin potentials conjugate to Cartesian gradients.
!> \param vtau Unweighted primitive spin potentials conjugate to valence kinetic density.
!> \param atom_response Cartesian response of all native atoms.
!> \param cell_response Lattice-vector response, with fixed fractional grid rows.
!> \param reduced_k_response Response of all actual reduced k vectors, or one column at Gamma.
!> \param response Stationary electronic response, including the metric constraint.
!> \param metric_response Signed metric contribution, already included in response.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_response(ks_env, vdensity, vgradient, vtau, atom_response, cell_response, &
                                          reduced_k_response, response, metric_response)
      TYPE(qs_ks_env_type), INTENT(IN), TARGET           :: ks_env
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: vdensity(:), vgradient(:, :), vtau(:)
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(:, :)
      REAL(dp), INTENT(OUT)                              :: response, metric_response

      COMPLEX(dp), ALLOCATABLE :: core(:, :, :), density(:, :, :), energy_weighted(:, :, :), &
         matrix(:, :), metric(:, :, :), metric_part(:, :)
      INTEGER                                            :: axis, ik, inv_info, nk, nspin
      REAL(dp)                                           :: fixed_core, inverse_cell(3, 3), &
                                                            native_energy, native_metric, &
                                                            strain(3, 3), weight
      REAL(dp), ALLOCATABLE                              :: relative_motion(:, :)
      TYPE(dbcsr_p_type), POINTER                        :: density_gamma(:, :), energy_gamma(:)
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: zero, zeros(3)
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state, rho=rho)
      CPASSERT(ASSOCIATED(state))
      CALL check_geometry(ks_env, state)
      nspin = SIZE(vdensity)
      CPASSERT(ALL(SHAPE(vgradient) == [3, nspin]) .AND. SIZE(vtau) == nspin)
      grid => vdensity(1)%pw_grid
      CPASSERT(ASSOCIATED(grid))
      CALL zero%create(grid)
      zero%array = 0.0_dp
      DO axis = 1, 3
         CALL zeros(axis)%create(grid)
         zeros(axis)%array = 0.0_dp
      END DO
      nk = 1
      IF (ASSOCIATED(state%bloch%kpoints)) nk = SIZE(state%bloch%weights)
      CPASSERT(ALL(SHAPE(reduced_k_response) == [3, nk]))
      DO ik = 1, nk
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL qs_upf_inverse_scf_core_response(ks_env, state%bloch%frames(ik), state%bloch%augmentation, grid, &
                                                  atom_response, cell_response, reduced_k_response(:, ik), matrix, metric_part)
         ELSE
            CALL qs_upf_inverse_scf_core_response(ks_env, state%frame, state%augmentation, grid, atom_response, &
                                                  cell_response, reduced_k_response(:, ik), matrix, metric_part)
         END IF
         IF (ik == 1) ALLOCATE (core(SIZE(matrix, 1), SIZE(matrix, 2), nk), metric(SIZE(matrix, 1), SIZE(matrix, 2), nk))
         core(:, :, ik) = matrix
         metric(:, :, ik) = metric_part
      END DO
      IF (state%native_gaussian) THEN
         CPASSERT(ALL(reduced_k_response == 0.0_dp))
         ALLOCATE (relative_motion, MOLD=atom_response)
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            inverse_cell = state%bloch%frames(1)%ao%cell
         ELSE
            inverse_cell = state%frame%ao%cell
         END IF
         CALL invmat(inverse_cell, inv_info)
         CPASSERT(inv_info == 0)
         strain = MATMUL(cell_response, inverse_cell)
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            relative_motion(:, :) = atom_response - MATMUL(strain, state%bloch%frames(1)%ao%positions)
         ELSE
            relative_motion(:, :) = atom_response - MATMUL(strain, state%frame%ao%positions)
         END IF
      END IF
      response = 0.0_dp
      metric_response = 0.0_dp
      IF (.NOT. ASSOCIATED(state%bloch%kpoints)) THEN
         CALL qs_rho_get(rho, rho_ao_kp=density_gamma)
         CALL get_ks_env(ks_env, matrix_w=energy_gamma)
         CPASSERT(ASSOCIATED(density_gamma) .AND. ASSOCIATED(energy_gamma))
         CPASSERT(SIZE(density_gamma, 1) == nspin .AND. SIZE(energy_gamma) == nspin)
         ALLOCATE (density(SIZE(core, 1), SIZE(core, 2), 1), energy_weighted(SIZE(core, 1), SIZE(core, 2), 1))
      END IF
      DO axis = 1, nspin
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL qs_upf_inverse_kpoints_density(state%bloch, axis, density)
            CALL qs_upf_inverse_kpoints_density(state%bloch, axis, energy_weighted, energy_weighted=.TRUE.)
            CALL qs_upf_inverse_gaussian_response(ks_env, state%bloch%gaussian, density, atom_response, &
                                                  cell_response, reduced_k_response, weight)
            response = response + weight
         ELSE
            CALL qs_upf_inverse_matrix_gather(state%frame%ao, density_gamma(axis, 1)%matrix, matrix)
            density(:, :, 1) = matrix
            CALL qs_upf_inverse_matrix_gather(state%frame%ao, energy_gamma(axis)%matrix, matrix)
            energy_weighted(:, :, 1) = matrix
            CALL gaussian_kinetic_response(ks_env, density_gamma(axis, 1)%matrix, &
                                           atom_response, cell_response, weight)
            response = response + weight
         END IF
         ! The primary charge contributes +lambda Tr(P dS) to the metric derivative.
         IF (ALLOCATED(state%admm_lambda)) energy_weighted(:, :, :) = energy_weighted - state%admm_lambda(axis)*density
         IF (state%native_gaussian) THEN
            CALL native_grid_response(ks_env, state, density, energy_weighted, vdensity(axis), vgradient(:, axis), vtau(axis), &
                                      atom_response, strain, relative_motion, native_energy, native_metric)
            response = response + native_energy
            metric_response = metric_response + native_metric
         END IF
         DO ik = 1, nk
            weight = 1.0_dp
            IF (ASSOCIATED(state%bloch%kpoints)) THEN
               weight = state%bloch%weights(ik)
               CALL qs_upf_inverse_grid_response(state%bloch%frames(ik), state%bloch%augmentation, &
                                                 state%bloch%frames(ik)%ao%radial_q, &
                                                 vdensity(axis), vgradient(:, axis), vtau(axis), atom_response, cell_response, &
                                                 reduced_k_response(:, ik), zero, zeros, zero, matrix, metric_part, &
                                                 kinetic=state%kinetic_cache)
            ELSE
               CALL qs_upf_inverse_grid_response(state%frame, state%augmentation, state%frame%ao%radial_q, &
                                                 vdensity(axis), vgradient(:, axis), vtau(axis), atom_response, cell_response, &
                                                 reduced_k_response(:, ik), zero, zeros, zero, matrix, metric_part, &
                                                 kinetic=state%kinetic_cache)
            END IF
            response = response + weight*REAL(SUM(density(:, :, ik)*TRANSPOSE(core(:, :, ik) + matrix)), dp)
            metric_response = metric_response - weight*REAL(SUM(energy_weighted(:, :, ik)*TRANSPOSE(metric(:, :, ik))), dp)
         END DO
      END DO
      IF (ALLOCATED(state%paw_potential)) THEN
         CPASSERT(state%paw_density_evaluation == state%density_evaluations)
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL qs_upf_inverse_paw_response(state%bloch%frames, state%paw_density, state%bloch%weights, &
                                             state%paw_potential, atom_response, cell_response, reduced_k_response, weight)
         ELSE
            CALL qs_upf_inverse_paw_response([state%frame], state%paw_density, [1.0_dp], &
                                             state%paw_potential, atom_response, cell_response, reduced_k_response, weight)
         END IF
         response = response + weight
      END IF
      IF (ALLOCATED(state%gth_paw_core)) THEN
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL gth_paw_core_energy(ks_env, state, state%bloch%frames(1), fixed_core, weight, atom_response, cell_response)
         ELSE
            CALL gth_paw_core_energy(ks_env, state, state%frame, fixed_core, weight, atom_response, cell_response)
         END IF
         response = response + weight
      END IF
      response = response + metric_response
      CALL zero%release()
      DO axis = 1, 3
         CALL zeros(axis)%release()
      END DO
   END SUBROUTINE qs_upf_inverse_scf_response

! **************************************************************************************************
!> \brief Contract the native Gamma Gaussian kinetic derivative without modifying force owners.
!> \param ks_env Prepared native bases and neighbor lists.
!> \param density Accepted native AO occupations for one spin.
!> \param atom_response Cartesian displacement of every atom.
!> \param cell_response Lattice-vector response.
!> \param response Replicated kinetic energy response.
! **************************************************************************************************
   SUBROUTINE gaussian_kinetic_response(ks_env, density, atom_response, cell_response, response)
      TYPE(qs_ks_env_type), INTENT(IN), TARGET           :: ks_env
      TYPE(dbcsr_type), INTENT(IN), TARGET               :: density
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), cell_response(3, 3)
      REAL(dp), INTENT(OUT)                              :: response

      INTEGER                                            :: info
      REAL(dp)                                           :: cell_inverse(3, 3), strain(3, 3), &
                                                            virial(3, 3)
      REAL(dp), ALLOCATABLE                              :: gradients(:, :), relative_motion(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dbcsr_p_type), POINTER                        :: operators(:)
      TYPE(dbcsr_type), POINTER                          :: occupations
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), POINTER            :: sab(:)
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_ks_env_type), POINTER                      :: native_ks

      native_ks => ks_env
      occupations => density
      CALL get_ks_env(ks_env, cell=cell, particle_set=atoms, sab_orb=sab, para_env=para_env)
      CPASSERT(ASSOCIATED(sab))
      ALLOCATE (gradients(3, SIZE(atoms)), relative_motion(3, SIZE(atoms)))
      cell_inverse = cell%hmat
      CALL invmat(cell_inverse, info)
      CPASSERT(info == 0)
      strain = MATMUL(cell_response, cell_inverse)
      DO info = 1, SIZE(atoms)
         relative_motion(:, info) = atom_response(:, info) - MATMUL(strain, atoms(info)%r)
      END DO
      NULLIFY (operators)
      CALL build_kinetic_matrix(native_ks, matrix_t=operators, basis_type="ORB", sab_nl=sab, &
                                calculate_forces=.TRUE., matrix_p=occupations, &
                                force_response=gradients, virial_response=virial)
      CALL para_env%sum(gradients)
      CALL para_env%sum(virial)
      response = SUM(gradients*relative_motion) - SUM(virial*strain)
      CALL dbcsr_deallocate_matrix_set(operators)
   END SUBROUTINE gaussian_kinetic_response

! **************************************************************************************************
!> \brief Evaluate the local GTH potential between all Gaussian basis functions.
!>        Use the same image phases for the matrix and the spin-summed density. The native
!>        integral routine accumulates forces and the virial before the final reduction.
!> \param ks_env Quickstep orbital bases, lists and force owners.
!> \param state Image matrices and physical Bloch ordering shared with DIRECT.
!> \param operators Return the analytic matrices. If absent, accumulate the geometry derivatives.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_gth_ppl(ks_env, state, operators)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT), OPTIONAL    :: operators(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: component(:, :, :), total(:, :, :)
      INTEGER                                            :: image, nimages, spin
      INTEGER, POINTER                                   :: cell_to_index(:, :, :)
      LOGICAL                                            :: calculate_forces, use_virial
      TYPE(atomic_kind_type), POINTER                    :: atomic_kinds(:)
      TYPE(dbcsr_p_type), POINTER                        :: density(:, :), occupied(:, :), &
                                                            potential(:, :)
      TYPE(ecp_cache), ALLOCATABLE                       :: cache(:)
      TYPE(ecp_rule_cache), ALLOCATABLE                  :: rules(:)
      TYPE(neighbor_list_set_p_type), POINTER            :: centers(:), overlap(:)
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_force_type), POINTER                       :: force(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(virial_type), POINTER                         :: virial

      NULLIFY (force, virial, cell_to_index)
      CALL get_ks_env(ks_env, atomic_kind_set=atomic_kinds, qs_kind_set=kinds, particle_set=atoms, &
                      sab_orb=overlap, sac_ppl=centers)
      calculate_forces = .NOT. PRESENT(operators)
      use_virial = .FALSE.
      IF (calculate_forces) THEN
         CALL get_ks_env(ks_env, force=force, virial=virial, rho=rho)
         use_virial = virial%pv_availability .AND. .NOT. virial%pv_numer
         CALL qs_rho_get(rho, rho_ao_kp=occupied)
         IF (ASSOCIATED(state%bloch%kpoints)) THEN
            CALL qs_upf_inverse_kpoints_density(state%bloch, 1, total)
            DO spin = 2, SIZE(occupied, 1)
               CALL qs_upf_inverse_kpoints_density(state%bloch, spin, component)
               total(:, :, :) = total + component
            END DO
            CALL direct_set_density(state, total)
         ELSE
            CALL dbcsr_copy(state%direct_density(1)%matrix, occupied(1, 1)%matrix)
            DO spin = 2, SIZE(occupied, 1)
               CALL dbcsr_add(state%direct_density(1)%matrix, occupied(spin, 1)%matrix, 1.0_dp, 1.0_dp)
            END DO
         END IF
      END IF
      nimages = SIZE(state%direct_potential)
      ALLOCATE (potential(1, nimages), density(1, nimages))
      DO image = 1, nimages
         CALL dbcsr_set(state%direct_potential(image)%matrix, 0.0_dp)
         potential(1, image)%matrix => state%direct_potential(image)%matrix
         density(1, image)%matrix => state%direct_density(image)%matrix
      END DO
      IF (ASSOCIATED(state%bloch%kpoints)) cell_to_index => state%bloch%kpoints%cell_to_index
      IF (ASSOCIATED(centers)) THEN
         CALL build_core_ppl(potential, density, force, virial, calculate_forces, use_virial, MERGE(1, 0, calculate_forces), &
                             kinds, atomic_kinds, atoms, overlap, centers, nimages, cell_to_index, "ORB", &
                             cache=cache, rules=rules, gth_only=.TRUE.)
      END IF
      DEALLOCATE (potential, density)
      IF (PRESENT(operators)) CALL direct_operator(state, operators)
   END SUBROUTINE qs_upf_inverse_scf_gth_ppl

! **************************************************************************************************
!> \brief Original short-range ionic potential and its optional fixed-fractional-row response.
!>        The same Fourier-to-real projection is used for the core operator and its derivative.
!> \param ks_env Native kind mapping and prepared original UPF radial potentials.
!> \param grid Native physical-cell grid.
!> \param positions Cartesian centers at the current inverse geometry.
!> \param local_r Allocated unweighted scalar potential, overwritten.
!> \param local_response Optional allocated response, including the inverse-volume derivative.
!> \param atom_response Required with local_response, Cartesian center displacements.
!> \param strain Required with local_response, cell_response times inverse cell.
!> \param gth_only Select the GTH local potential instead of the UPF potentials.
! **************************************************************************************************
   SUBROUTINE local_potential(ks_env, grid, positions, local_r, local_response, atom_response, strain, gth_only)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(pw_grid_type), POINTER                        :: grid
      REAL(dp), INTENT(IN)                               :: positions(:, :)
      TYPE(pw_r3d_rs_type), INTENT(INOUT)                :: local_r
      TYPE(pw_r3d_rs_type), INTENT(INOUT), OPTIONAL      :: local_response
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), strain(3, 3)
      LOGICAL, INTENT(IN), OPTIONAL                      :: gth_only

      COMPLEX(dp), ALLOCATABLE                           :: center_derivative(:, :), ionic_g(:), &
                                                            reciprocal_derivative(:, :)
      INTEGER                                            :: atom, axis, ikind, ng
      LOGICAL                                            :: select_gth
      REAL(dp)                                           :: volume_response
      REAL(dp), ALLOCATABLE                              :: g_response(:, :)
      TYPE(gth_local_fields_type)                        :: gth_fields
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(pw_c1d_gs_type)                               :: local_g, response_g
      TYPE(qs_kind_type), POINTER                        :: kinds(:)

      CALL get_ks_env(ks_env, qs_kind_set=kinds, particle_set=atoms)
      CPASSERT(ALL(SHAPE(positions) == [3, SIZE(atoms)]))
      CPASSERT(ASSOCIATED(local_r%pw_grid, grid))
      select_gth = .FALSE.
      IF (PRESENT(gth_only)) select_gth = gth_only
      CALL local_g%create(grid)
      ng = SIZE(local_g%array)
      ALLOCATE (ionic_g(ng))
      local_g%array = CMPLX(0.0_dp, 0.0_dp, dp)
      IF (PRESENT(local_response)) THEN
         CPASSERT(PRESENT(atom_response) .AND. PRESENT(strain))
         CPASSERT(ALL(SHAPE(atom_response) == SHAPE(positions)))
         CPASSERT(ASSOCIATED(local_response%pw_grid, grid))
         CALL response_g%create(grid)
         response_g%array = CMPLX(0.0_dp, 0.0_dp, dp)
         ALLOCATE (center_derivative(3, ng), reciprocal_derivative(3, ng), g_response(3, ng))
         g_response(:, :) = -MATMUL(TRANSPOSE(strain), grid%g)
         volume_response = strain(1, 1) + strain(2, 2) + strain(3, 3)
      END IF
      DO atom = 1, SIZE(atoms)
         ikind = atoms(atom)%atomic_kind%kind_number
         IF (kinds(ikind)%ghost) CYCLE
         IF (ASSOCIATED(kinds(ikind)%gth_potential) .NEQV. select_gth) CYCLE
         IF (select_gth) THEN
            CALL gth_local_fields_init(kinds(ikind)%gth_potential, gth_fields)
            IF (PRESENT(local_response)) THEN
               CALL gth_local_fourier(gth_fields, grid%g, positions(:, atom), grid%vol, ionic_g, &
                                      center_derivative, reciprocal_derivative)
            ELSE
               CALL gth_local_fourier(gth_fields, grid%g, positions(:, atom), grid%vol, ionic_g)
            END IF
         ELSE
            ASSOCIATE (potential => kinds(ikind)%sgp_potential)
               IF (potential%upf_local%radial%degree < 0) THEN
                  CALL upf_local_init(potential%upf_data, potential%alpha_core_charge, 0, potential%upf_local)
               END IF
               IF (PRESENT(local_response)) THEN
                  CALL upf_local_fourier(potential%upf_local, grid%g, positions(:, atom), grid%vol, ionic_g, &
                                         center_derivative, reciprocal_derivative)
               ELSE
                  CALL upf_local_fourier(potential%upf_local, grid%g, positions(:, atom), grid%vol, ionic_g)
               END IF
            END ASSOCIATE
         END IF
         IF (PRESENT(local_response)) THEN
            response_g%array = response_g%array - volume_response*ionic_g
            DO axis = 1, 3
               response_g%array = response_g%array + atom_response(axis, atom)*center_derivative(axis, :) + &
                                  g_response(axis, :)*reciprocal_derivative(axis, :)
            END DO
         END IF
         local_g%array = local_g%array + ionic_g
      END DO
      CALL pw_transfer(local_g, local_r)
      IF (PRESENT(local_response)) THEN
         CALL pw_transfer(response_g, local_response)
         CALL response_g%release()
      END IF
      CALL local_g%release()
   END SUBROUTINE local_potential

! **************************************************************************************************
!> \brief Add the native GTH operator or its derivative on the same orbitals as the UPF operator.
!> \param ks_env ...
!> \param state ...
!> \param frame ...
!> \param OPERATOR ...
!> \param response ...
!> \param coefficients_response ...
!> \param atom_response ...
!> \param cell_response ...
!> \param reduced_k_response ...
! **************************************************************************************************
   SUBROUTINE gth_core_operator(ks_env, state, frame, OPERATOR, response, coefficients_response, &
                                atom_response, cell_response, reduced_k_response)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(qs_upf_inverse_grid_type), INTENT(IN)         :: frame
      COMPLEX(dp), INTENT(INOUT), OPTIONAL               :: operator(:, :), response(:, :)
      COMPLEX(dp), INTENT(IN), OPTIONAL                  :: coefficients_response(:, :)
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), &
                                                            cell_response(3, 3), &
                                                            reduced_k_response(3)

      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)

      CALL get_ks_env(ks_env, qs_kind_set=kinds, particle_set=atoms)
      CALL qs_upf_inverse_gth_nonlocal(frame%ao, kinds, atoms, OPERATOR, response, coefficients_response, &
                                       atom_response, cell_response, reduced_k_response)
      IF (ALLOCATED(state%paw)) THEN
         CALL qs_upf_inverse_gth_local_paw(frame%ao, kinds, atoms, state%paw, OPERATOR, response=response, &
                                           coefficients_response=coefficients_response, &
                                           atom_response=atom_response, cell_response=cell_response)
      END IF
   END SUBROUTINE gth_core_operator

! **************************************************************************************************
!> \brief Foreign local and nonlocal frozen-core expectations, counted once outside spin/k loops.
!> \param ks_env Native environment with original kinds and atoms.
!> \param state Accepted inverse state and fixed-core data.
!> \param frame Defining inverse map.
!> \param energy Original foreign-field frozen-core energy.
!> \param response Optional complete energy response.
!> \param atom_response Atomic motion.
!> \param cell_response Lattice motion.
! **************************************************************************************************
   SUBROUTINE gth_paw_core_energy(ks_env, state, frame, energy, response, atom_response, cell_response)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(qs_upf_inverse_grid_type), INTENT(IN)         :: frame
      REAL(dp), INTENT(OUT)                              :: energy
      REAL(dp), INTENT(OUT), OPTIONAL                    :: response
      REAL(dp), INTENT(IN), OPTIONAL                     :: atom_response(:, :), cell_response(3, 3)

      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(qs_kind_type), POINTER                        :: kinds(:)

      energy = 0.0_dp
      IF (PRESENT(response)) response = 0.0_dp
      IF (.NOT. ALLOCATED(state%gth_paw_core)) RETURN
      CALL get_ks_env(ks_env, qs_kind_set=kinds, particle_set=atoms)
      CALL qs_upf_inverse_gth_local_paw(frame%ao, kinds, atoms, state%paw, core_energy=energy, core_response=response, &
                                        atom_response=atom_response, cell_response=cell_response)
      CALL qs_upf_inverse_gth_core_nonlocal(frame%ao, kinds, atoms, state%gth_paw_core, energy, response, &
                                            atom_response, cell_response)
   END SUBROUTINE gth_paw_core_energy

! **************************************************************************************************
!> \brief Reject a stale inverse geometry instead of mixing it with rebuilt Gaussian operators.
!> \param ks_env ...
!> \param state ...
! **************************************************************************************************
   SUBROUTINE check_geometry(ks_env, state)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state

      INTEGER                                            :: atom
      TYPE(cell_type), POINTER                           :: cell
      TYPE(particle_type), POINTER                       :: atoms(:)

      CALL get_ks_env(ks_env, cell=cell, particle_set=atoms)
      CPASSERT(state%enabled)
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         ASSOCIATE (ao => state%bloch%frames(1)%ao)
            CPASSERT(ALL(cell%hmat == ao%cell))
            DO atom = 1, SIZE(atoms)
               CPASSERT(ALL(atoms(atom)%r == ao%positions(:, atom)))
            END DO
         END ASSOCIATE
      ELSE
         CPASSERT(ALL(cell%hmat == state%frame%ao%cell))
         DO atom = 1, SIZE(atoms)
            CPASSERT(ALL(atoms(atom)%r == state%frame%ao%positions(:, atom)))
         END DO
      END IF
   END SUBROUTINE check_geometry

! **************************************************************************************************
!> \brief Verify that the Gamma operator can be stored in the real native KS representation.
!> \param state ...
!> \param real_part ...
!> \param imaginary ...
! **************************************************************************************************
   SUBROUTINE check_real(state, real_part, imaginary)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(dbcsr_type), INTENT(IN)                       :: real_part, imaginary

      COMPLEX(dp), ALLOCATABLE                           :: dense(:, :)
      REAL(dp)                                           :: defect, tolerance

      CALL qs_upf_inverse_matrix_gather(state%frame%ao, real_part, dense, imaginary)
      defect = MAXVAL(ABS(AIMAG(dense)))
      tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(dense)))
      CPASSERT(defect <= tolerance)
   END SUBROUTINE check_real

! **************************************************************************************************
!> \brief Install spin-free complete Bloch operators through the direct native provider.
!> \param state ...
!> \param source Image-indexed source identity, not physical matrix values.
!> \param slot ...
!> \param dense ...
! **************************************************************************************************
   SUBROUTINE register_bloch(state, source, slot, dense)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      INTEGER, INTENT(IN)                                :: slot
      COMPLEX(dp), INTENT(IN)                            :: dense(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: reduced(:, :, :)
      INTEGER                                            :: col, ik, local, row
      TYPE(cp_cfm_type), ALLOCATABLE                     :: native(:, :)
      TYPE(cp_fm_struct_type), POINTER                   :: layout

      CPASSERT(SIZE(source, 1) == 1)
      CALL kpoint_star_operator(state%bloch%star, dense, reduced)
      ALLOCATE (native(SIZE(state%bloch%kpoints%kp_env), 1))
      DO local = 1, SIZE(native, 1)
         ik = state%bloch%kp_range(1) + local - 1
         layout => state%bloch%kpoints%kp_env(local)%density_struct
         CALL cp_cfm_create(native(local, 1), layout)
         native(local, 1)%local_data = CMPLX(0.0_dp, 0.0_dp, dp)
         DO col = 1, SIZE(layout%col_indices)
            DO row = 1, SIZE(layout%row_indices)
               native(local, 1)%local_data(row, col) = reduced(layout%row_indices(row), layout%col_indices(col), ik)
            END DO
         END DO
      END DO
      CALL kpoint_operator_set_native(state%bloch%kpoints, source, slot, native)
      DO local = 1, SIZE(native, 1)
         CALL cp_cfm_release(native(local, 1))
      END DO
   END SUBROUTINE register_bloch

! **************************************************************************************************
!> \brief Refresh the complete spin-resolved native KS provider after folding Hartree/XC.
!> \param state ...
!> \param source ...
!> \param symmetrize_guess Average the initial fixed-occupation OT Hamiltonian over the little group.
! **************************************************************************************************
   SUBROUTINE register_bloch_spin(state, source, symmetrize_guess)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      LOGICAL, INTENT(IN), OPTIONAL                      :: symmetrize_guess

      COMPLEX(dp), ALLOCATABLE                           :: reduced(:, :, :)
      INTEGER                                            :: col, ik, local, row, spin
      TYPE(cp_cfm_type), ALLOCATABLE                     :: native(:, :)
      TYPE(cp_fm_struct_type), POINTER                   :: layout

      CPASSERT(SIZE(source, 1) == SIZE(state%ks_k, 4))
      ALLOCATE (native(SIZE(state%bloch%kpoints%kp_env), SIZE(source, 1)))
      DO spin = 1, SIZE(source, 1)
         CALL kpoint_star_operator(state%bloch%star, state%ks_k(:, :, :, spin), reduced)
         DO local = 1, SIZE(native, 1)
            ik = state%bloch%kp_range(1) + local - 1
            IF (PRESENT(symmetrize_guess)) THEN
               IF (symmetrize_guess) CALL kpoint_star_symmetrize_guess(state%bloch%star, ik, reduced(:, :, ik))
            END IF
            layout => state%bloch%kpoints%kp_env(local)%density_struct
            CALL cp_cfm_create(native(local, spin), layout)
            native(local, spin)%local_data = CMPLX(0.0_dp, 0.0_dp, dp)
            DO col = 1, SIZE(layout%col_indices)
               DO row = 1, SIZE(layout%row_indices)
                  native(local, spin)%local_data(row, col) = &
                     reduced(layout%row_indices(row), layout%col_indices(col), ik)
               END DO
            END DO
         END DO
      END DO
      CALL kpoint_operator_set_native(state%bloch%kpoints, source, kpoint_slot_ks, native)
      DO spin = 1, SIZE(native, 2)
         DO local = 1, SIZE(native, 1)
            CALL cp_cfm_release(native(local, spin))
         END DO
      END DO
   END SUBROUTINE register_bloch_spin

! **************************************************************************************************
!> \brief Build fixed original core/kinetic Bloch operators on the native physical-cell grid.
!> \param ks_env ...
!> \param state ...
!> \param symmetrize_guess Average the initial fixed-occupation OT Hamiltonian over the little group.
! **************************************************************************************************
   SUBROUTINE core_bloch(ks_env, state, symmetrize_guess)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state
      LOGICAL, INTENT(IN), OPTIONAL                      :: symmetrize_guess

      COMPLEX(dp), ALLOCATABLE                           :: atomic_m(:, :), gaussian(:, :, :), &
                                                            gth_operator(:, :, :), matrix(:, :)
      INTEGER                                            :: axis, ik, n, nk, spin
      TYPE(dbcsr_p_type), POINTER                        :: kinetic(:, :), source(:, :)
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_pool_type), POINTER                        :: pool
      TYPE(pw_r3d_rs_type)                               :: local_r, unit_tau, zero, zeros(3)
      TYPE(pw_r3d_rs_type), ALLOCATABLE                  :: gth_r

      CALL check_geometry(ks_env, state)
      CALL get_ks_env(ks_env, dft_control=control, pw_env=pw_env, kinetic_kp=kinetic, matrix_ks_kp=source)
      ! KS storage is recreated after the core step when the AO structure changes.
      ! Do not retain an operator provider tied to that released source identity.
      IF (.NOT. ASSOCIATED(source)) THEN
         CALL kpoint_native_operator_clear(state%bloch%kpoints%native_operators(kpoint_slot_ks))
      END IF
      CALL pw_env_get(pw_env, auxbas_pw_pool=pool)
      grid => pool%pw_grid
      CALL local_r%create(grid)
      CALL zero%create(grid)
      CALL unit_tau%create(grid)
      zero%array = 0.0_dp
      unit_tau%array = 0.0_dp
      DO axis = 1, 3
         CALL zeros(axis)%create(grid)
         zeros(axis)%array = 0.0_dp
      END DO
      CALL local_potential(ks_env, grid, state%bloch%frames(1)%ao%positions, local_r)
      n = state%bloch%nao
      nk = SIZE(state%bloch%weights)
      IF (.NOT. ALLOCATED(state%core_k)) THEN
         ALLOCATE (state%core_k(n, n, nk), state%kinetic_k(n, n, nk), state%ks_k(n, n, nk, control%nspins))
      END IF
      IF (state%native_gaussian) THEN
         CALL direct_integrate(ks_env, state, local_r)
         CALL direct_operator(state, gaussian)
      END IF
      IF (state%has_gth) THEN
         CALL qs_upf_inverse_scf_gth_ppl(ks_env, state, gth_operator)
         ALLOCATE (gth_r)
         CALL gth_r%create(grid)
         CALL local_potential(ks_env, grid, state%bloch%frames(1)%ao%positions, gth_r, gth_only=.TRUE.)
         local_r%array = local_r%array + gth_r%array
      END IF
      DO ik = 1, nk
         CALL qs_upf_inverse_atomic_operators(state%bloch%frames(ik)%ao, state%bloch%frames(ik)%ao%radial_q, &
                                              matrix, atomic_m)
         matrix(:, :) = matrix + state%gaussian_kinetic_k(:, :, ik)
         state%kinetic_k(:, :, ik) = matrix
         CALL qs_upf_inverse_grid_integrate_dense(state%bloch%frames(ik), local_r, zeros, unit_tau, matrix, &
                                                  projector_operator=state%bloch%frames(ik)%ao%dion, &
                                                  augmentation=state%bloch%augmentation, fourier_charge=.TRUE., &
                                                  analytic_local=gth_r)
         IF (state%has_gth) THEN
            matrix(:, :) = matrix + gth_operator(:, :, ik)
            CALL gth_core_operator(ks_env, state, state%bloch%frames(ik), OPERATOR=matrix)
         END IF
         state%core_k(:, :, ik) = matrix
         state%core_k(:, :, ik) = state%core_k(:, :, ik) + state%kinetic_k(:, :, ik)
         IF (state%native_gaussian) state%core_k(:, :, ik) = state%core_k(:, :, ik) + gaussian(:, :, ik)
      END DO
      IF (state%has_gth) THEN
         CALL gth_r%release()
         CALL gth_paw_core_energy(ks_env, state, state%bloch%frames(1), state%gth_paw_energy)
      END IF
      DO spin = 1, SIZE(state%ks_k, 4)
         state%ks_k(:, :, :, spin) = state%core_k
      END DO
      CALL register_bloch(state, kinetic, kpoint_slot_t, state%kinetic_k)
      IF (ASSOCIATED(source)) CALL register_bloch_spin(state, source, symmetrize_guess)
      CALL local_r%release()
      CALL zero%release()
      CALL unit_tau%release()
      DO axis = 1, 3
         CALL zeros(axis)%release()
      END DO
   END SUBROUTINE core_bloch

! **************************************************************************************************
!> \brief Trace fixed core and kinetic operators against the same accepted inverse Bloch density.
!> \param ks_env ...
!> \param core ...
!> \param kinetic ...
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_traces(ks_env, core, kinetic)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      REAL(dp), INTENT(OUT)                              :: core, kinetic

      COMPLEX(dp), ALLOCATABLE                           :: density(:, :, :)
      INTEGER                                            :: ik, spin
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CALL check_geometry(ks_env, state)
      CPASSERT(ASSOCIATED(state%bloch%kpoints))
      core = 0.0_dp
      kinetic = 0.0_dp
      DO spin = 1, SIZE(state%bloch%kpoints%native_density, 2)
         CALL qs_upf_inverse_kpoints_density(state%bloch, spin, density)
         DO ik = 1, SIZE(state%bloch%weights)
            core = core + state%bloch%weights(ik)*REAL(SUM(density(:, :, ik)*TRANSPOSE(state%core_k(:, :, ik))), dp)
            kinetic = kinetic + state%bloch%weights(ik)*REAL(SUM(density(:, :, ik)*TRANSPOSE(state%kinetic_k(:, :, ik))), dp)
         END DO
      END DO
   END SUBROUTINE qs_upf_inverse_scf_traces

! **************************************************************************************************
!> \brief Drop the metric, fields and allocation pattern together before a native geometry rebuild.
!> \param ks_env Native environment. The input kind selection remains available for rebuilding.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_reset(ks_env)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env

      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(qs_uspp_type), POINTER                        :: uspp

      CALL get_ks_env(ks_env, upf_inverse=state, uspp=uspp)
      CALL qs_upf_inverse_scf_release(state)
      CALL qs_uspp_release(uspp)
      CALL set_ks_env(ks_env, upf_inverse=state, uspp=uspp)
   END SUBROUTINE qs_upf_inverse_scf_reset

! **************************************************************************************************
!> \brief Activate the scalar inverse USPP representation before allocating SCF matrices.
!>        Image bounds cover the native basis radii and original radial support on the current cell.
!>        A geometry update rebuilds both the charge metric and all density/operator fields.
!> \param ks_env Ordinary Gaussian core and PW environment at the new geometry.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_initialize(ks_env)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env

      INTEGER                                            :: atom, axis, ikind, image, info, ix, iy, &
                                                            iz, lower(3), upper(3)
      INTEGER, ALLOCATABLE                               :: images(:, :)
      REAL(dp) :: domain_lower(3), domain_upper(3), fractional(3), lower_real(3), radius, reach, &
         reciprocal_norm(3), upper_real(3)
      REAL(dp), ALLOCATABLE                              :: radial_radius(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(gto_basis_set_type), POINTER                  :: basis
      TYPE(particle_type), POINTER                       :: atoms(:)
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: pool
      TYPE(qs_kind_type), POINTER                        :: kinds(:)
      TYPE(qs_uspp_type), POINTER                        :: uspp
      TYPE(upf_radial_fields_type)                       :: beta, delta

      CALL get_ks_env(ks_env, qs_kind_set=kinds, particle_set=atoms, cell=cell, pw_env=pw_env, dft_control=control)
      CALL get_ks_env(ks_env, uspp=uspp)
      CALL qs_uspp_init(uspp, kinds, atoms)
      CALL set_ks_env(ks_env, uspp=uspp)
      IF (.NOT. ASSOCIATED(uspp)) RETURN
      ALLOCATE (radial_radius(SIZE(kinds)))
      radial_radius = 0.0_dp
      DO ikind = 1, SIZE(kinds)
         IF (kinds(ikind)%ghost) CYCLE
         IF (ASSOCIATED(kinds(ikind)%gth_potential)) THEN
            ASSOCIATE (pot => kinds(ikind)%gth_potential)
               IF (pot%soc .OR. pot%lsdpot) THEN
                  CPABORT("Mixed UPF needs scalar GTH")
               END IF
            END ASSOCIATE
            CYCLE
         END IF
         IF (.NOT. ASSOCIATED(kinds(ikind)%sgp_potential)) THEN
            CPABORT("Augmented UPF SCF requires UPF or GTH potentials")
         END IF
         IF (.NOT. ALLOCATED(kinds(ikind)%sgp_potential%upf_data)) THEN
            CPABORT("Augmented UPF SCF requires UPF or GTH potentials")
         END IF
         ASSOCIATE (pot => kinds(ikind)%sgp_potential%upf_data)
            IF (pot%has_so) CPABORT("Mixed UPF requires scalar datasets")
            IF (.NOT. (pot%is_paw .OR. pot%is_ultrasoft .OR. TRIM(pot%pseudo_type) == "NC")) THEN
               CPABORT("Augmented UPF SCF supports scalar NC, ultrasoft and PAW datasets")
            END IF
            IF (pot%number_of_proj == 0) CYCLE
            ! DIRECT uses the wave-difference support for kinetic augmentation only.
            CALL upf_inverse_fields_init(pot, beta, delta, control%qs_control%uspp_method == uspp_method_direct .AND. &
                                         (.NOT. control%use_kinetic_energy_density .OR. pot%is_paw))
         END ASSOCIATE
         radial_radius(ikind) = MAX(beta%radius, delta%radius)
      END DO
      IF (ANY(cell%perd == 0)) CPABORT("Augmented UPF requires a fully periodic cell")
      reciprocal_norm = SQRT(SUM(cell%h_inv**2, DIM=2))
      domain_lower = 0.0_dp
      domain_upper = 1.0_dp
      IF (control%qs_control%uspp_method == uspp_method_inverse) THEN
         DO atom = 1, SIZE(atoms)
            radius = radial_radius(atoms(atom)%atomic_kind%kind_number)
            fractional = MATMUL(cell%h_inv, atoms(atom)%r)
            domain_lower = MIN(domain_lower, fractional - radius*reciprocal_norm)
            domain_upper = MAX(domain_upper, fractional + radius*reciprocal_norm)
         END DO
      END IF
      lower_real = 0.0_dp
      upper_real = 0.0_dp
      DO atom = 1, SIZE(atoms)
         ikind = atoms(atom)%atomic_kind%kind_number
         CALL get_qs_kind(kinds(ikind), basis_set=basis, basis_type='ORB')
         radius = basis%kind_radius
         IF (control%do_admm) THEN
            CALL get_qs_kind(kinds(ikind), basis_set=basis, basis_type='AUX_FIT')
            IF (.NOT. ASSOCIATED(basis)) CPABORT("Missing AUX_FIT basis")
            radius = MAX(radius, basis%kind_radius)
         END IF
         IF (.NOT. kinds(ikind)%ghost) THEN
            radius = MAX(radius, radial_radius(ikind))
         END IF
         fractional = MATMUL(cell%h_inv, atoms(atom)%r)
         DO axis = 1, 3
            reach = radius*reciprocal_norm(axis)
            ! One additional cell keeps exponentially small Gaussian tails away from image boundaries.
            lower_real(axis) = MIN(lower_real(axis), domain_lower(axis) - fractional(axis) - reach - 1.0_dp)
            upper_real(axis) = MAX(upper_real(axis), domain_upper(axis) - fractional(axis) + reach + 1.0_dp)
         END DO
      END DO
      lower = FLOOR(lower_real)
      upper = CEILING(upper_real)
      ALLOCATE (images(3, PRODUCT(upper - lower + 1)))
      image = 0
      DO iz = lower(3), upper(3)
         DO iy = lower(2), upper(2)
            DO ix = lower(1), upper(1)
               image = image + 1
               images(:, image) = [ix, iy, iz]
            END DO
         END DO
      END DO
      CALL pw_env_get(pw_env, auxbas_pw_pool=pool)
      SELECT CASE (control%qs_control%uspp_method)
      CASE (uspp_method_direct, uspp_method_inverse, uspp_method_inverse_1c)
         CALL qs_upf_inverse_scf_prepare(ks_env, pool%pw_grid, images, info, &
                                         control%qs_control%uspp_method /= uspp_method_inverse, &
                                         control%qs_control%uspp_method == uspp_method_direct)
      CASE DEFAULT
         CPABORT("Unknown USPP orbital representation")
      END SELECT
      IF (info == -2) THEN
         CPABORT("Overlapping USPP reconstruction regions. Use USPP_METHOD INVERSE")
      END IF
      IF (info /= 0) CPABORT("Inverse USPP reconstruction is singular or ill-conditioned")
   END SUBROUTINE qs_upf_inverse_scf_initialize

! **************************************************************************************************
!> \brief Allocate native matrix workspaces on the Gaussian overlap sparsity pattern.
!> \param ks_env Quickstep environment owning the overlap matrices.
!> \param state Gaussian density and potential workspaces for DIRECT and the local GTH integrals.
! **************************************************************************************************
   SUBROUTINE direct_prepare(ks_env, state)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state

      INTEGER                                            :: i
      TYPE(dbcsr_p_type), POINTER                        :: overlap(:, :)

      CALL get_ks_env(ks_env, matrix_s_kp=overlap)
      ALLOCATE (state%direct_density(SIZE(overlap, 2)), state%direct_potential(SIZE(overlap, 2)))
      DO i = 1, SIZE(overlap, 2)
         ALLOCATE (state%direct_density(i)%matrix, state%direct_potential(i)%matrix)
         CALL dbcsr_copy(state%direct_density(i)%matrix, overlap(1, i)%matrix)
         CALL dbcsr_copy(state%direct_potential(i)%matrix, overlap(1, i)%matrix)
      END DO
   END SUBROUTINE direct_prepare

! **************************************************************************************************
!> \brief Copy the spin density into the real-space Gaussian matrix blocks.
!> \param state DIRECT matrix workspace.
!> \param matrix Density matrices in the original AO order.
! **************************************************************************************************
   SUBROUTINE direct_set_density(state, matrix)
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state
      COMPLEX(dp), INTENT(IN)                            :: matrix(:, :, :)

      INTEGER                                            :: i
      TYPE(dbcsr_type)                                   :: imaginary, real_part

      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CALL gaussian_images(state%bloch%gaussian, matrix)
         DO i = 1, SIZE(state%direct_density)
            CALL dbcsr_copy(state%direct_density(i)%matrix, state%bloch%gaussian%density(i)%matrix)
         END DO
         RETURN
      END IF

      CALL qs_upf_inverse_matrix_scatter(state%frame%ao, matrix(:, :, 1), state%direct_density(1)%matrix, real_part, imaginary)
      CALL dbcsr_copy(state%direct_density(1)%matrix, real_part)
      CALL dbcsr_release(real_part)
      CALL dbcsr_release(imaginary)
   END SUBROUTINE direct_set_density

! **************************************************************************************************
!> \brief Gather native Gaussian potential matrices in the orbital representation.
!> \param state DIRECT matrix workspace.
!> \param operators Dense potential matrices in the original AO order.
! **************************************************************************************************
   SUBROUTINE direct_operator(state, operators)
      TYPE(qs_upf_inverse_scf_type), INTENT(IN)          :: state
      COMPLEX(dp), ALLOCATABLE, INTENT(OUT)              :: operators(:, :, :)

      COMPLEX(dp), ALLOCATABLE                           :: gamma(:, :)

      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CALL qs_upf_inverse_gaussian_operator(state%direct_potential, state%bloch%gaussian, operators)
         RETURN
      END IF

      CALL qs_upf_inverse_matrix_gather(state%frame%ao, state%direct_potential(1)%matrix, gamma)
      ALLOCATE (operators(SIZE(gamma, 1), SIZE(gamma, 2), 1))
      operators(:, :, 1) = gamma
   END SUBROUTINE direct_operator

! **************************************************************************************************
!> \brief Apply the adjoint of the Gaussian density collocation to a scalar potential.
!> \param ks_env Quickstep environment owning the grid task lists.
!> \param state DIRECT matrix workspace for the result.
!> \param potential Scalar potential before multiplication by the integration measure.
!> \param vtau Unweighted potential conjugate to the Gaussian kinetic energy density.
! **************************************************************************************************
   SUBROUTINE direct_integrate(ks_env, state, potential, vtau)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: potential
      TYPE(pw_r3d_rs_type), INTENT(IN), OPTIONAL         :: vtau

      INTEGER                                            :: i

      DO i = 1, SIZE(state%direct_potential)
         CALL dbcsr_set(state%direct_potential(i)%matrix, 0.0_dp)
      END DO
      CALL integrate_v_rspace(potential, hmat_kp=state%direct_potential, calculate_forces=.FALSE., ks_env_external=ks_env)
      IF (PRESENT(vtau)) THEN
         CALL integrate_v_rspace(vtau, hmat_kp=state%direct_potential, calculate_forces=.FALSE., &
                                 ks_env_external=ks_env, compute_tau=.TRUE.)
      END IF
      DO i = 1, SIZE(state%direct_potential)
         CALL dbcsr_scale(state%direct_potential(i)%matrix, potential%pw_grid%dvol)
      END DO
   END SUBROUTINE direct_integrate

! **************************************************************************************************
!> \brief Differentiate the native DIRECT Gaussian density map and its unit-potential metric.
!>        Native grid kernels supply the field derivatives. Include the integration measure and
!>        the explicit local-potential response before subtracting the normalization constraint.
!> \param ks_env Native owner of the same full Gaussian task lists used during SCF.
!> \param state Prepared DIRECT state with separate Gaussian and original augmentation maps.
!> \param density Accepted spin occupations, without k-point weights.
!> \param weighted Matching energy-weighted occupations, without k-point weights.
!> \param vdensity Folded density potential, including the spectral gradient adjoint.
!> \param vgradient Must be zero because native integration consumes the folded scalar potential.
!> \param vtau Potential conjugate to Gaussian kinetic density.
!> \param atom_response Cartesian displacements of the original atoms.
!> \param strain Physical deformation gradient of the cell.
!> \param relative_motion Atomic displacement relative to the moving fractional grid.
!> \param response Gaussian local and XC response, without the metric constraint.
!> \param metric_response Signed Gaussian normalization response.
! **************************************************************************************************
   SUBROUTINE native_grid_response(ks_env, state, density, weighted, vdensity, vgradient, vtau, &
                                   atom_response, strain, relative_motion, response, metric_response)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state
      COMPLEX(dp), INTENT(IN)                            :: density(:, :, :), weighted(:, :, :)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: vdensity, vgradient(3), vtau
      REAL(dp), INTENT(IN)                               :: atom_response(:, :), strain(3, 3), &
                                                            relative_motion(:, :)
      REAL(dp), INTENT(OUT)                              :: response, metric_response

      COMPLEX(dp), ALLOCATABLE                           :: operators(:, :, :)
      INTEGER                                            :: axis, ik
      REAL(dp)                                           :: energy, trace_strain, virial(3, 3), &
                                                            weights(SIZE(density, 3))
      REAL(dp), ALLOCATABLE                              :: forces(:, :)
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(pw_grid_type), POINTER                        :: grid
      TYPE(pw_r3d_rs_type)                               :: explicit_response, potential

      weights = 1.0_dp
      IF (ASSOCIATED(state%bloch%kpoints)) weights = state%bloch%weights
      CPASSERT(state%native_gaussian)
      DO axis = 1, 3
         CPASSERT(ALL(vgradient(axis)%array == 0.0_dp))
      END DO
      grid => vdensity%pw_grid
      CALL potential%create(grid)
      CALL explicit_response%create(grid)
      ! Positions belong to the original AO ordering, including translated Bloch atoms.
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CALL local_potential(ks_env, grid, state%bloch%frames(1)%ao%positions, potential, explicit_response, &
                              atom_response, strain)
      ELSE
         CALL local_potential(ks_env, grid, state%frame%ao%positions, potential, explicit_response, atom_response, strain)
      END IF
      potential%array = potential%array + vdensity%array
      ALLOCATE (forces(3, SIZE(atom_response, 2)))
      trace_strain = strain(1, 1) + strain(2, 2) + strain(3, 3)
      CALL get_ks_env(ks_env, dft_control=control)
      IF (control%use_kinetic_energy_density) THEN
         CALL direct_geometry(ks_env, state, density, potential, forces, virial, vtau)
      ELSE
         CALL direct_geometry(ks_env, state, density, potential, forces, virial)
      END IF
      CALL direct_operator(state, operators)
      energy = 0.0_dp
      DO ik = 1, SIZE(density, 3)
         energy = energy + weights(ik)*REAL(SUM(density(:, :, ik)*CONJG(operators(:, :, ik))), dp)
      END DO
      response = -SUM(forces*relative_motion) - SUM(virial*strain) + trace_strain*energy
      CALL direct_integrate(ks_env, state, explicit_response)
      CALL direct_operator(state, operators)
      DO ik = 1, SIZE(density, 3)
         response = response + weights(ik)*REAL(SUM(density(:, :, ik)*CONJG(operators(:, :, ik))), dp)
      END DO
      potential%array = 1.0_dp
      CALL direct_geometry(ks_env, state, weighted, potential, forces, virial)
      CALL direct_operator(state, operators)
      energy = 0.0_dp
      DO ik = 1, SIZE(density, 3)
         energy = energy + weights(ik)*REAL(SUM(weighted(:, :, ik)*CONJG(operators(:, :, ik))), dp)
      END DO
      metric_response = SUM(forces*relative_motion) + SUM(virial*strain) - trace_strain*energy
      CALL potential%release()
      CALL explicit_response%release()
   END SUBROUTINE native_grid_response

! **************************************************************************************************
!> \brief Differentiate the Gaussian potential integral at fixed density.
!> \param ks_env Quickstep environment owning the grid task lists.
!> \param state DIRECT matrix workspace.
!> \param density Density matrices in the original AO order.
!> \param potential Scalar potential on the density grid.
!> \param forces Cartesian forces.
!> \param virial Cell virial.
!> \param vtau Unweighted potential conjugate to the Gaussian kinetic energy density.
! **************************************************************************************************
   SUBROUTINE direct_geometry(ks_env, state, density, potential, forces, virial, vtau)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      TYPE(qs_upf_inverse_scf_type), INTENT(INOUT)       :: state
      COMPLEX(dp), INTENT(IN)                            :: density(:, :, :)
      TYPE(pw_r3d_rs_type), INTENT(IN)                   :: potential
      REAL(dp), INTENT(OUT)                              :: forces(:, :), virial(3, 3)
      TYPE(pw_r3d_rs_type), INTENT(IN), OPTIONAL         :: vtau

      INTEGER                                            :: i
      REAL(dp)                                           :: tau_virial(3, 3), &
                                                            tau_forces(3, SIZE(forces, 2))
      TYPE(pw_r3d_rs_type)                               :: weighted

      CALL direct_set_density(state, density)
      DO i = 1, SIZE(state%direct_potential)
         CALL dbcsr_set(state%direct_potential(i)%matrix, 0.0_dp)
      END DO
      CALL weighted%create(potential%pw_grid)
      weighted%array = potential%pw_grid%dvol*potential%array
      CALL integrate_v_rspace(weighted, hmat_kp=state%direct_potential, pmat_kp=state%direct_density, ks_env_external=ks_env, &
                              calculate_forces=.TRUE., force_response=forces, virial_response=virial)
      IF (PRESENT(vtau)) THEN
         weighted%array = potential%pw_grid%dvol*vtau%array
         CALL integrate_v_rspace(weighted, hmat_kp=state%direct_potential, pmat_kp=state%direct_density, &
                                 ks_env_external=ks_env, calculate_forces=.TRUE., compute_tau=.TRUE., &
                                 force_response=tau_forces, virial_response=tau_virial)
         forces = forces + tau_forces
         virial = virial + tau_virial
      END IF
      CALL potential%pw_grid%para%group%sum(forces)
      CALL potential%pw_grid%para%group%sum(virial)
      forces = -forces
      CALL weighted%release()
   END SUBROUTINE direct_geometry

! **************************************************************************************************
!> \brief Install the charge metric of a supplied density functional before native SCF starts.
!>        The same AO order and global k order as the defining inverse frames are required.
!>        Geometry changes must rebuild the functional, metric and allocation pattern together.
!> \param ks_env Freshly prepared inverse environment, before density or operator evaluations.
!> \param dense Hermitian per-k unit-potential adjoints of the complete electronic density.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_install_metric(ks_env, dense)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env
      COMPLEX(dp), INTENT(IN)                            :: dense(:, :, :)

      INTEGER                                            :: k, n
      REAL(dp)                                           :: defect, tolerance
      TYPE(dbcsr_p_type), POINTER                        :: metric(:), metric_k(:, :)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state
      TYPE(qs_uspp_type), POINTER                        :: uspp

      CALL get_ks_env(ks_env, upf_inverse=state, uspp=uspp)
      CPASSERT(ASSOCIATED(state) .AND. ASSOCIATED(uspp))
      CALL check_geometry(ks_env, state)
      CPASSERT(state%density_evaluations == 0 .AND. state%operator_evaluations == 0)
      n = SIZE(dense, 1)
      CPASSERT(n > 0 .AND. SIZE(dense, 2) == n .AND. SIZE(dense, 3) > 0)
      DO k = 1, SIZE(dense, 3)
         tolerance = 128.0_dp*EPSILON(1.0_dp)*MAX(1.0_dp, MAXVAL(ABS(dense(:, :, k))))
         defect = MAXVAL(ABS(dense(:, :, k) - CONJG(TRANSPOSE(dense(:, :, k)))))
         CPASSERT(defect <= tolerance)
      END DO
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CPASSERT(ALL(SHAPE(dense) == SHAPE(state%metric_k)))
         state%metric_k(:, :, :) = dense
         CALL get_ks_env(ks_env, matrix_metric_kp=metric_k)
         CALL register_bloch(state, metric_k, kpoint_slot_s, state%metric_k)
      ELSE
         CPASSERT(SIZE(dense, 3) == 1)
         CALL get_ks_env(ks_env, matrix_metric=metric)
         CALL qs_upf_inverse_matrix_scatter(state%frame%ao, dense(:, :, 1), metric(1)%matrix, real_part, imaginary)
         CALL check_real(state, real_part, imaginary)
         CALL dbcsr_copy(metric(1)%matrix, real_part)
         CALL dbcsr_add(uspp%ao_pattern, real_part, 1.0_dp, 1.0_dp)
         CALL dbcsr_set(uspp%ao_pattern, 0.0_dp)
         CALL dbcsr_release(real_part)
         CALL dbcsr_release(imaginary)
      END IF
      CALL qs_ks_did_change(ks_env, s_mstruct_changed=.TRUE., rho_changed=.TRUE., potential_changed=.TRUE.)
   END SUBROUTINE qs_upf_inverse_scf_install_metric

! **************************************************************************************************
!> \brief Add the complete common Coulomb AO operator once after fresh core and XC assembly.
!>        The caller must exclude the earlier PW/one-center Hartree operators from that assembly.
!>        Stored Coulomb operators must come from the current accepted native density evaluation.
!> \param ks_env Current native inverse state and newly assembled spin Hamiltonians.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_add_coulomb(ks_env)
      TYPE(qs_ks_env_type), INTENT(INOUT)                :: ks_env

      INTEGER                                            :: spin
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state, matrix_ks_kp=source)
      CPASSERT(ASSOCIATED(state) .AND. ASSOCIATED(source))
      CALL check_geometry(ks_env, state)
      CPASSERT(ASSOCIATED(state%coulomb))
      CPASSERT(state%coulomb%ready .AND. ALLOCATED(state%hartree_k))
      CPASSERT(state%coulomb_density_evaluation == state%density_evaluations)
      CPASSERT(state%coulomb_operator_evaluation < state%operator_evaluations)
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CPASSERT(ALL(SHAPE(state%hartree_k) == SHAPE(state%core_k)))
         DO spin = 1, SIZE(state%ks_k, 4)
            state%ks_k(:, :, :, spin) = state%ks_k(:, :, :, spin) + state%hartree_k
         END DO
         CALL register_bloch_spin(state, source)
      ELSE
         CPASSERT(SIZE(source, 2) == 1 .AND. SIZE(state%hartree_k, 3) == 1)
         DO spin = 1, SIZE(source, 1)
            CALL qs_upf_inverse_matrix_scatter(state%frame%ao, state%hartree_k(:, :, 1), &
                                               source(spin, 1)%matrix, real_part, imaginary)
            CALL check_real(state, real_part, imaginary)
            CALL dbcsr_add(source(spin, 1)%matrix, real_part, 1.0_dp, 1.0_dp)
            CALL dbcsr_release(real_part)
            CALL dbcsr_release(imaginary)
         END DO
      END IF
      state%coulomb_operator_evaluation = state%operator_evaluations
   END SUBROUTINE qs_upf_inverse_scf_add_coulomb

! **************************************************************************************************
!> \brief Insert the Gaussian soft-grid XC adjoint and the matching direct atomic XC operator.
!>        Dense per-k operators contain neither mesh weights nor a Hartree contribution.
!> \param ks_env Current inverse native environment.
!> \param dense Gaussian background transpose of the folded XC potential.
!> \param hamiltonian Native Gamma spin matrix, incremented; Bloch values use the direct provider.
!> \param spin Native spin index.
! **************************************************************************************************
   SUBROUTINE qs_upf_inverse_scf_integrate_background(ks_env, dense, hamiltonian, spin)
      TYPE(qs_ks_env_type), INTENT(IN)                   :: ks_env
      COMPLEX(dp), INTENT(IN)                            :: dense(:, :, :)
      TYPE(dbcsr_type), INTENT(INOUT)                    :: hamiltonian
      INTEGER, INTENT(IN)                                :: spin

      COMPLEX(dp), ALLOCATABLE                           :: operator(:, :, :)
      TYPE(dbcsr_p_type), POINTER                        :: source(:, :)
      TYPE(dbcsr_type)                                   :: imaginary, real_part
      TYPE(qs_upf_inverse_scf_type), POINTER             :: state

      CALL get_ks_env(ks_env, upf_inverse=state)
      CPASSERT(ASSOCIATED(state))
      CPASSERT(ASSOCIATED(state%coulomb))
      CALL check_geometry(ks_env, state)
      ALLOCATE (OPERATOR, SOURCE=dense)
      CALL add_xc_operators(state, spin, OPERATOR)
      IF (ASSOCIATED(state%bloch%kpoints)) THEN
         CPASSERT(ALL(SHAPE(OPERATOR) == SHAPE(state%core_k)))
         state%ks_k(:, :, :, spin) = state%core_k + OPERATOR
         CALL get_ks_env(ks_env, matrix_ks_kp=source)
         CALL register_bloch_spin(state, source)
      ELSE
         CPASSERT(SIZE(OPERATOR, 3) == 1)
         CALL qs_upf_inverse_matrix_scatter(state%frame%ao, OPERATOR(:, :, 1), hamiltonian, real_part, imaginary)
         CALL check_real(state, real_part, imaginary)
         CALL dbcsr_add(hamiltonian, real_part, 1.0_dp, 1.0_dp)
         CALL dbcsr_release(real_part)
         CALL dbcsr_release(imaginary)
      END IF
      state%operator_evaluations = state%operator_evaluations + 1
   END SUBROUTINE qs_upf_inverse_scf_integrate_background

END MODULE qs_upf_inverse_scf
