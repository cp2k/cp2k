!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief routines that build the Kohn-Sham matrix (i.e calculate the coulomb
!>        and xc parts
!> \author Fawzi Mohamed
!> \par History
!>      - 05.2002 moved from qs_scf (see there the history) [fawzi]
!>      - JGH [30.08.02] multi-grid arrays independent from density and potential
!>      - 10.2002 introduced pools, uses updated rho as input,
!>                removed most temporary variables, renamed may vars,
!>                began conversion to LSD [fawzi]
!>      - 10.2004 moved calculate_w_matrix here [Joost VandeVondele]
!>                introduced energy derivative wrt MOs [Joost VandeVondele]
!>      - SCCS implementation (16.10.2013,MK)
! **************************************************************************************************
MODULE qs_ks_methods
   USE accint_weights_forces,           ONLY: accint_weight_force
   USE admm_dm_methods,                 ONLY: admm_dm_calc_rho_aux,&
                                              admm_dm_merge_ks_matrix
   USE admm_methods,                    ONLY: admm_mo_calc_rho_aux,&
                                              admm_mo_calc_rho_aux_kp,&
                                              admm_mo_merge_ks_matrix,&
                                              admm_update_ks_atom,&
                                              calc_admm_mo_derivatives,&
                                              calc_admm_ovlp_forces,&
                                              calc_admm_ovlp_forces_kp
   USE admm_types,                      ONLY: admm_type,&
                                              admm_xc_factors,&
                                              get_admm_env
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE cell_types,                      ONLY: cell_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: &
        dbcsr_add, dbcsr_copy, dbcsr_create, dbcsr_filter, dbcsr_get_info, dbcsr_multiply, &
        dbcsr_p_type, dbcsr_release, dbcsr_set, dbcsr_type, dbcsr_type_antisymmetric, &
        dbcsr_type_symmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl,&
                                              dbcsr_nbl_pattern_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_allocate_matrix_set,&
                                              dbcsr_copy_columns_hack
   USE cp_ddapc,                        ONLY: qs_ks_ddapc
   USE cp_fm_types,                     ONLY: cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_p_file,&
                                              cp_print_key_should_output
   USE dft_plus_u,                      ONLY: plus_u
   USE gapw_gspace_reconstruction,      ONLY: integrate_gapw_composite_vxc_gspace
   USE gce_methods,                     ONLY: planar_averaged_v_hartree_3d,&
                                              planar_counter_charge
   USE hartree_local_methods,           ONLY: Vh_1c_gg_integrals
   USE hartree_local_types,             ONLY: ecoul_1center_type
   USE hfx_ace_methods,                 ONLY: hfx_ace_ks_matrix
   USE hfx_admm_utils,                  ONLY: hfx_admm_init,&
                                              hfx_ks_matrix,&
                                              hfx_ks_matrix_kp
   USE hfx_types,                       ONLY: hfx_type
   USE input_constants,                 ONLY: do_admm_purify_none,&
                                              do_potential_id,&
                                              do_potential_short,&
                                              do_ppl_grid,&
                                              outer_scf_becke_constraint,&
                                              outer_scf_hirshfeld_constraint,&
                                              smeagol_runtype_emtransport
   USE input_cp2k_hfx,                  ONLY: ri_pmat
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get
   USE kg_correction,                   ONLY: kg_ekin_subset
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_type
   USE lri_environment_methods,         ONLY: v_int_ppl_energy
   USE lri_environment_types,           ONLY: lri_density_type,&
                                              lri_environment_type,&
                                              lri_kind_type
   USE mathlib,                         ONLY: abnormal_value
   USE message_passing,                 ONLY: mp_para_env_type
   USE particle_types,                  ONLY: particle_type
   USE pw_env_types,                    ONLY: pw_env_get,&
                                              pw_env_type
   USE pw_methods,                      ONLY: pw_axpy,&
                                              pw_copy,&
                                              pw_integral_ab,&
                                              pw_integrate_function,&
                                              pw_scale,&
                                              pw_transfer,&
                                              pw_zero
   USE pw_poisson_methods,              ONLY: pw_poisson_solve
   USE pw_poisson_types,                ONLY: pw_poisson_implicit,&
                                              pw_poisson_type
   USE pw_pool_types,                   ONLY: pw_pool_type
   USE pw_types,                        ONLY: pw_c1d_gs_type,&
                                              pw_r3d_rs_type
   USE qmmm_image_charge,               ONLY: add_image_pot_to_hartree_pot,&
                                              calculate_image_pot,&
                                              integrate_potential_devga_rspace
   USE qs_cdft_types,                   ONLY: cdft_control_type
   USE qs_cdft_utils,                   ONLY: cdft_constraint_print
   USE qs_charges_types,                ONLY: qs_charges_type
   USE qs_core_energies,                ONLY: calculate_ptrace
   USE qs_dftb_matrices,                ONLY: build_dftb_ks_matrix
   USE qs_efield_berry,                 ONLY: qs_efield_berry_phase
   USE qs_efield_local,                 ONLY: qs_efield_local_operator
   USE qs_energy_types,                 ONLY: qs_energy_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_force_types,                  ONLY: qs_force_type
   USE qs_gapw_densities,               ONLY: prepare_gapw_den
   USE qs_harris_types,                 ONLY: harris_type
   USE qs_harris_utils,                 ONLY: harris_set_potentials
   USE qs_integrate_potential,          ONLY: integrate_ppl_rspace,&
                                              integrate_rho_nlcc,&
                                              integrate_v_core_rspace,&
                                              integrate_v_rspace
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_ks_apply_restraints,          ONLY: qs_ks_cdft_constraint,&
                                              qs_ks_mulliken_restraint,&
                                              qs_ks_s2_restraint
   USE qs_ks_atom,                      ONLY: update_ks_atom
   USE qs_ks_qmmm_methods,              ONLY: qmmm_calculate_energy,&
                                              qmmm_modify_hartree_pot
   USE qs_ks_types,                     ONLY: get_ks_env,&
                                              qs_ks_env_type,&
                                              set_ks_env
   USE qs_ks_utils,                     ONLY: &
        calc_v_sic_rspace, calculate_zmp_potential, check_sum_energies, compute_matrix_vxc, &
        get_embed_potential_energy, low_spin_roks, print_densities, print_detailed_energy, &
        sic_explicit_orbitals, sum_up_and_integrate
   USE qs_local_rho_types,              ONLY: local_rho_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_rho0_ggrid,                   ONLY: integrate_vhg0_rspace
   USE qs_rho_types,                    ONLY: qs_rho_get,&
                                              qs_rho_type
   USE qs_sccs,                         ONLY: sccs,&
                                              sccs_core_fill_coefficients
   USE qs_scf_types,                    ONLY: qs_scf_env_type
   USE qs_upf_inverse_admm_charge,      ONLY: qs_upf_admm_finish,&
                                              qs_upf_admm_project
   USE qs_upf_inverse_core,             ONLY: qs_upf_inverse_core_force
   USE qs_upf_inverse_coulomb,          ONLY: qs_upf_inverse_coulomb_update
   USE qs_upf_inverse_scf,              ONLY: qs_upf_inverse_scf_active,&
                                              qs_upf_inverse_scf_add_paw,&
                                              qs_upf_inverse_scf_paw_evaluate,&
                                              qs_upf_inverse_scf_traces
   USE qs_upf_inverse_types,            ONLY: qs_upf_inverse_scf_type
   USE qs_vxc,                          ONLY: qs_vxc_create
   USE qs_vxc_atom,                     ONLY: calculate_vxc_atom,&
                                              gapw_cdft_one_center
   USE rtp_admm_methods,                ONLY: rtp_admm_calc_rho_aux,&
                                              rtp_admm_merge_ks_matrix
   USE se_fock_matrix,                  ONLY: build_se_fock_matrix
   USE skala_gpw_functional,            ONLY: ensure_native_skala_grid_scope,&
                                              skala_execution_use_cuda
   USE skala_model_selection,           ONLY: gauxc_model_none_selected,&
                                              get_gauxc_section,&
                                              skala_backend_native,&
                                              skala_model_for_section,&
                                              skala_model_info_type
   USE smeagol_interface,               ONLY: smeagol_shift_v_hartree
   USE surface_dipole,                  ONLY: calc_dipsurf_potential
   USE tblite_ks_matrix,                ONLY: build_tblite_ks_matrix
   USE virial_types,                    ONLY: virial_type
   USE xc_gauxc_functional,             ONLY: apply_gauxc,&
                                              gauxc_gapw_all_all_electron,&
                                              gauxc_gapw_all_pseudopotentials,&
                                              gauxc_gapw_has_paw_pseudopotentials
   USE xc_input_constants,              ONLY: skala_gapw_direct_valence,&
                                              skala_gapw_paw_one_center
   USE xtb_ks_matrix,                   ONLY: build_xtb_ks_matrix
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   LOGICAL, PARAMETER :: debug_this_module = .TRUE.
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_ks_methods'

   PUBLIC :: init_projected_response
   PUBLIC :: calc_rho_tot_gspace, qs_ks_update_qs_env, qs_ks_build_kohn_sham_matrix, &
             qs_ks_allocate_basics, evaluate_core_matrix_traces, rebuild_ks_matrix

CONTAINS

! **************************************************************************************************
!> \brief Read the fixed fractional Fourier basis and field vectors before the reference SCF.
!> \param qs_env Quickstep environment
! **************************************************************************************************
   SUBROUTINE init_projected_response(qs_env)
      USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite, ieee_quiet_nan, ieee_value
      USE cp_files, ONLY: open_file, close_file
      USE input_cp2k_as, ONLY: ao_export, ao_force
      USE kinds, ONLY: default_path_length
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=default_path_length)                 :: filename
      CHARACTER(LEN=default_string_length)               :: expression, tag
      INTEGER                                            :: ios, iu, m, n, task
      LOGICAL                                            :: active, analytic, hybrid, requested
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(section_vals_type), POINTER                   :: as_input, hf, section

      section => section_vals_get_subs_vals(qs_env%input, "DFT%AO_RESPONSE")
      CALL section_vals_val_get(section, "FIELD_FILE_NAME", c_val=filename, explicit=requested)
      IF (.NOT. requested) RETURN
      CALL get_qs_env(qs_env, dft_control=control, para_env=para_env)
      CALL section_vals_val_get(section, "TASK", i_val=task)
      CALL section_vals_val_get(qs_env%input, "DFT%XC%2ND_DERIV_ANALYTICAL", l_val=analytic)
      hf => section_vals_get_subs_vals(qs_env%input, "DFT%XC%HF")
      CALL section_vals_get(hf, explicit=hybrid)
      as_input => section_vals_get_subs_vals(qs_env%input, "DFT%ACTIVE_SPACE")
      CALL section_vals_get(as_input, explicit=active)
      IF (active .OR. hybrid .OR. .NOT. analytic .OR. control%nspins /= 1 .OR. .NOT. control%qs_control%gpw) THEN
         CALL cp_abort(__LOCATION__, &
                       "Projected response requires paired GPW, analytic semilocal XC and no ACTIVE_SPACE")
      END IF
      IF (.NOT. control%apply_external_potential) THEN
         CALL cp_abort(__LOCATION__, &
                       "FIELD_FILE_NAME requires EXTERNAL_POTENTIAL with FUNCTION 0*X")
      END IF
      IF (control%expot_control%read_from_cube .OR. control%expot_control%maxwell_solver) THEN
         CALL cp_abort(__LOCATION__, &
                       "Cannot combine projected response with a cube or Maxwell field")
      END IF
      CALL section_vals_val_get(qs_env%input, "DFT%EXTERNAL_POTENTIAL%FUNCTION", c_val=expression)
      IF (TRIM(expression) /= "0*X") THEN
         CALL cp_abort(__LOCATION__, &
                       "Use FUNCTION 0*X to avoid overwriting a nonzero external potential")
      END IF
      IF (ALLOCATED(qs_env%projected_response)) THEN
         CALL cp_abort(__LOCATION__, &
                       "Use a fresh single point for each projected response request")
      END IF

      IF (para_env%is_source()) THEN
         CALL open_file(filename, unit_number=iu, file_status="OLD", file_action="READ")
         tag = ""
         n = 0
         m = -1
         READ (iu, *, IOSTAT=ios) tag, n, m
         IF (ios /= 0 .OR. tag /= "CP2K_FIELD_V1" .OR. n < 1 .OR. m < 0) THEN
            CALL cp_abort(__LOCATION__, &
                          "Expected CP2K_FIELD_V1 followed by the mode and probe counts")
         END IF
         IF ((task == ao_export .AND. m /= 0) .OR. (task /= ao_export .AND. m < 2) .OR. &
             (task == ao_force .AND. m /= 2)) THEN
            CALL cp_abort(__LOCATION__, &
                          "Use zero probes for EXPORT, at least two for FOCK and exactly two for FORCE")
         END IF
      END IF
      CALL para_env%bcast(n, para_env%source)
      CALL para_env%bcast(m, para_env%source)
      ALLOCATE (qs_env%projected_response)
      ASSOCIATE (r => qs_env%projected_response)
         ALLOCATE (r%modes(4, n), r%coefficients(n, 0:m))
         IF (para_env%is_source()) THEN
            r%modes = ieee_value(0.0_dp, ieee_quiet_nan)
            r%coefficients = ieee_value(0.0_dp, ieee_quiet_nan)
            READ (iu, *, IOSTAT=ios) r%modes
            IF (ios /= 0 .OR. .NOT. ALL(ieee_is_finite(r%modes))) THEN
               CALL cp_abort(__LOCATION__, &
                             "Incomplete or nonfinite Fourier mode data")
            END IF
            IF (ANY(ABS(r%modes(:3, :) - ANINT(r%modes(:3, :))) > 0.0_dp) .OR. &
                ANY(MAXVAL(ABS(r%modes(:3, :)), DIM=1) < 1.0_dp)) THEN
               CALL cp_abort(__LOCATION__, &
                             "Expected nonzero reciprocal lattice vectors in integer coordinates")
            END IF
            READ (iu, *, IOSTAT=ios) r%coefficients
            IF (ios /= 0 .OR. .NOT. ALL(ieee_is_finite(r%coefficients))) THEN
               CALL cp_abort(__LOCATION__, &
                             "Incomplete or nonfinite field coefficients")
            END IF
            IF (m > 0) THEN
               IF (ANY(ABS(r%coefficients(:, 0) - r%coefficients(:, 1)) > 1.0E-12_dp)) THEN
                  CALL cp_abort(__LOCATION__, &
                                "The first density must use the reference field")
               END IF
            END IF
            READ (iu, *, IOSTAT=ios) tag
            IF (.NOT. IS_IOSTAT_END(ios)) THEN
               CALL cp_abort(__LOCATION__, &
                             "Unexpected data following field coefficients")
            END IF
            CALL close_file(iu)
         END IF
         CALL para_env%bcast(r%modes, para_env%source)
         CALL para_env%bcast(r%coefficients, para_env%source)
      END ASSOCIATE
   END SUBROUTINE init_projected_response

! **************************************************************************************************
!> \brief Evaluate the field on each rank's portion of the global real-space grid.
!> \param qs_env Quickstep environment
!> \param vee Electrostatic potential with the sign convention for electrons
! **************************************************************************************************
   SUBROUTINE projected_field(qs_env, vee)
      USE mathconstants, ONLY: twopi
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(pw_r3d_rs_type), POINTER                      :: vee

      INTEGER                                            :: i, j, k, l
      REAL(dp)                                           :: angle(3), step(3)

      step = twopi/REAL(vee%pw_grid%npts, dp)
      ASSOCIATE (r => qs_env%projected_response)
         DO k = LBOUND(vee%array, 3), UBOUND(vee%array, 3)
            DO j = LBOUND(vee%array, 2), UBOUND(vee%array, 2)
               DO i = LBOUND(vee%array, 1), UBOUND(vee%array, 1)
                  angle = step*REAL([i, j, k] - vee%pw_grid%bounds(1, :), dp)
                  vee%array(i, j, k) = 0.0_dp
                  DO l = 1, SIZE(r%modes, 2)
                     vee%array(i, j, k) = vee%array(i, j, k) - r%coefficients(l, r%slot)* &
                                          COS(DOT_PRODUCT(r%modes(1:3, l), angle) + r%modes(4, l))
                  END DO
               END DO
            END DO
         END DO
      END ASSOCIATE
   END SUBROUTINE projected_field

! **************************************************************************************************
!> \brief Store the first density and evaluate v_xc[rho_0] + f_xc[rho_0] (rho - rho_0) thereafter.
!> \param qs_env Quickstep environment
!> \param rho Current probe density
!> \param xc_section Exchange-correlation settings
!> \param pool Plane-wave memory pool
!> \param v Exchange-correlation potential to linearize
! **************************************************************************************************
   SUBROUTINE projected_xc(qs_env, rho, xc_section, pool, v)
      USE qs_rho_types, ONLY: qs_rho_create, qs_rho_release
      USE qs_rho_methods, ONLY: qs_rho_copy, qs_rho_scale_and_add
      USE qs_rho_atom_types, ONLY: rho_atom_type
      USE qs_fxc, ONLY: qs_fxc_create
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(pw_pool_type), POINTER                        :: pool
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: v

      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: kernel, tau
      TYPE(qs_rho_type), POINTER                         :: direction
      TYPE(rho_atom_type), DIMENSION(:), POINTER         :: a0, a1

      ASSOCIATE (r => qs_env%projected_response)
         IF (r%slot == 0) RETURN
         IF (.NOT. ASSOCIATED(v)) THEN
            CALL cp_abort(__LOCATION__, &
                          "Projected response requires a semilocal XC potential")
         END IF
         IF (r%slot == 1) THEN
            CPASSERT(.NOT. ASSOCIATED(r%reference))
            ALLOCATE (r%reference)
            CALL qs_rho_create(r%reference)
            CALL qs_rho_copy(rho, r%reference, pool, 1, factor=1.0_dp)
            ALLOCATE (r%vxc, source=v(1)%array)
            RETURN
         END IF
         CPASSERT(ASSOCIATED(r%reference))
         ALLOCATE (direction)
         CALL qs_rho_create(direction)
         CALL qs_rho_copy(rho, direction, pool, 1, factor=1.0_dp)
         CALL qs_rho_scale_and_add(direction, r%reference, 1.0_dp, -1.0_dp)
         NULLIFY (a0, a1, kernel, tau)
         CALL qs_fxc_create(qs_env, r%reference, direction, a0, xc_section, .FALSE., kernel, tau, a1, &
                            dispersion_env=qs_env%dispersion_env)
         IF (ASSOCIATED(tau)) THEN
            CALL cp_abort(__LOCATION__, &
                          "Kinetic energy density response is not supported")
         END IF
         v(1)%array = r%vxc + kernel(1)%array
         CALL pool%give_back_pw(kernel(1))
         DEALLOCATE (kernel)
         CALL qs_rho_release(direction)
         DEALLOCATE (direction)
      END ASSOCIATE
   END SUBROUTINE projected_xc

! **************************************************************************************************
!> \brief routine where the real calculations are made: the
!>      KS matrix is calculated
!> \param qs_env the qs_env to update
!> \param calculate_forces if true calculate the quantities needed
!>        to calculate the forces. Defaults to false.
!> \param just_energy if true updates the energies but not the
!>        ks matrix. Defaults to false
!> \param print_active ...
!> \param ext_ks_matrix ...
!> \param ext_xc_section ...
!> \par History
!>      06.2002 moved from qs_scf to qs_ks_methods, use of ks_env
!>              new did_change scheme [fawzi]
!>      10.2002 introduced pools, uses updated rho as input, LSD [fawzi]
!>      10.2004 build_kohn_sham matrix now also computes the derivatives
!>              of the total energy wrt to the MO coefs, if instructed to
!>              do so. This appears useful for orbital dependent functionals
!>              where the KS matrix alone (however this might be defined)
!>               does not contain the info to construct this derivative.
!> \author Matthias Krack
!> \note
!>      make rho, energy and qs_charges optional, defaulting
!>      to qs_env components?
! **************************************************************************************************
   SUBROUTINE qs_ks_build_kohn_sham_matrix(qs_env, calculate_forces, just_energy, &
                                           print_active, ext_ks_matrix, ext_xc_section)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: calculate_forces, just_energy
      LOGICAL, INTENT(IN), OPTIONAL                      :: print_active
      TYPE(dbcsr_p_type), DIMENSION(:), OPTIONAL, &
         POINTER                                         :: ext_ks_matrix
      TYPE(section_vals_type), OPTIONAL, POINTER         :: ext_xc_section

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_ks_build_kohn_sham_matrix'

      CHARACTER(LEN=default_string_length)               :: name
      INTEGER :: ace_rebuild_frequency, atom_a, contribution, gapw_representation, handle, iatom, &
         ikind, img, ispin, natom, nimages, nspins, output_unit
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: atom_of_kind, kind_of
      LOGICAL :: ace_active, do_adiabatic_rescaling, do_ddapc, do_hfx, do_kpoints, do_ppl, gapw, &
         gapw_all_all_electron, gapw_all_pseudopotentials, gapw_mixed_core_representations, &
         gapw_xc, gauxc_model_none, inverse_coulomb, just_energy_xc, lrigpw, my_print, &
         native_direct_valence_atom_composite, native_gapw_all_electron_atom_composite, &
         native_gapw_atom_composite_reference, native_gapw_atom_composite_requested, &
         native_gapw_composite_direct_ao, native_gapw_composite_reference, &
         native_gapw_periodic_atom_composite, native_grid_diagnostics, native_grid_use_cuda, &
         native_skala_evaluator
      LOGICAL :: native_skala_restore_exc, paw_composite_representation, rigpw, upf_charge_admm, &
         upf_density_projection, use_gauxc_matrix, use_virial
      LOGICAL, SAVE :: native_grid_cpu_kpoints_warned = .FALSE.
      REAL(KIND=dp) :: ecore_ppl, edisp, ee_ener, ekin_mol, mulliken_order_p, &
         native_skala_composite_contraction, native_skala_composite_rho_contraction, &
         native_skala_composite_tau_contraction, native_skala_exc_scf, native_skala_total_scf, &
         paw_energies(3), vscale(2)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: cdft_gapw_values
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: cdft_charge_correction, &
                                                            cdft_electronic_charge, &
                                                            native_skala_atom_force
      REAL(KIND=dp), DIMENSION(3, 3)                     :: h_stress, native_skala_composite_virial, &
                                                            pv_loc, pv_overlap_before
      TYPE(admm_type), POINTER                           :: admm_env
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cdft_control_type), POINTER                   :: cdft_control
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: ksmat, matrix_vhxc, mo_derivs
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: ks_matrix, ks_matrix_im, matrix_h, &
                                                            matrix_h_im, matrix_s, matrix_vxc, &
                                                            my_rho, rho_ao
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(ecoul_1center_type), DIMENSION(:), POINTER    :: ecoul_1c
      TYPE(harris_type), POINTER                         :: harris_env
      TYPE(hfx_type), POINTER                            :: exchange(:, :)
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(local_rho_type), POINTER                      :: local_rho_set
      TYPE(lri_density_type), POINTER                    :: lri_density
      TYPE(lri_environment_type), POINTER                :: lri_env
      TYPE(lri_kind_type), DIMENSION(:), POINTER         :: lri_v_int
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(pw_c1d_gs_type)                               :: rho_tot_gspace, v_hartree_gspace
      TYPE(pw_c1d_gs_type), POINTER                      :: rho_core
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_poisson_type), POINTER                     :: poisson_env
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type), DIMENSION(2)                 :: v_hxc_rspace
      TYPE(pw_r3d_rs_type), DIMENSION(:), POINTER        :: rho_r, v_rspace_embed, v_rspace_new, &
                                                            v_rspace_new_aux_fit, v_tau_rspace, &
                                                            v_tau_rspace_aux_fit
      TYPE(pw_r3d_rs_type), POINTER :: rho0_s_rs, rho_nlcc, rhoz_cneo_s_rs, v_hartree_rspace, &
         v_sccs_rspace, v_sic_rspace, v_spin_ddapc_rest_r, vee, vppl_rspace
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: force
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho, rho1, rho_struct, rho_xc
      TYPE(qs_upf_inverse_scf_type), POINTER             :: inverse, upf_state
      TYPE(section_vals_type), POINTER                   :: ace_section, &
                                                            adiabatic_rescaling_section, &
                                                            gauxc_section, hfx_sections, input, &
                                                            scf_section, xc_section
      TYPE(skala_model_info_type)                        :: model_info
      TYPE(virial_type), POINTER                         :: virial

      CALL timeset(routineN, handle)
      NULLIFY (admm_env, atomic_kind_set, cell, dft_control, force, logger, mo_derivs, my_rho, &
               rho_struct, para_env, pw_env, virial, vppl_rspace, &
               ace_section, &
               adiabatic_rescaling_section, hfx_sections, input, scf_section, &
               xc_section, gauxc_section, matrix_h, matrix_h_im, matrix_s, &
               auxbas_pw_pool, poisson_env, &
               v_rspace_new, v_rspace_new_aux_fit, v_tau_rspace, v_tau_rspace_aux_fit, matrix_vxc, &
               matrix_vhxc, &
               vee, rho_nlcc, ks_env, ks_matrix, ks_matrix_im, rho, energy, rho_xc, rho_r, rho_ao, &
               rho_core, sab_orb, particle_set, qs_kind_set, kpoints)

      CPASSERT(ASSOCIATED(qs_env))

      logger => cp_get_default_logger()
      my_print = .TRUE.
      IF (PRESENT(print_active)) my_print = print_active
      use_gauxc_matrix = .FALSE.
      native_gapw_atom_composite_reference = .FALSE.
      native_gapw_atom_composite_requested = .FALSE.
      native_gapw_all_electron_atom_composite = .FALSE.
      native_direct_valence_atom_composite = .FALSE.
      gapw_all_all_electron = .FALSE.
      gapw_all_pseudopotentials = .FALSE.
      gapw_mixed_core_representations = .FALSE.
      native_gapw_composite_direct_ao = .FALSE.
      native_gapw_composite_reference = .FALSE.
      native_gapw_periodic_atom_composite = .FALSE.
      native_grid_diagnostics = .FALSE.
      native_skala_composite_contraction = 0.0_dp
      native_skala_composite_rho_contraction = 0.0_dp
      native_skala_composite_tau_contraction = 0.0_dp
      native_skala_restore_exc = .FALSE.

      CALL get_qs_env(qs_env, &
                      ks_env=ks_env, &
                      dft_control=dft_control, &
                      matrix_h_kp=matrix_h, &
                      matrix_h_im_kp=matrix_h_im, &
                      matrix_s_kp=matrix_s, &
                      matrix_ks_kp=ks_matrix, &
                      matrix_ks_im_kp=ks_matrix_im, &
                      matrix_vhxc=matrix_vhxc, &
                      matrix_vxc_kp=matrix_vxc, &
                      pw_env=pw_env, &
                      cell=cell, &
                      atomic_kind_set=atomic_kind_set, &
                      para_env=para_env, &
                      input=input, &
                      virial=virial, &
                      v_hartree_rspace=v_hartree_rspace, &
                      vee=vee, &
                      rho_nlcc=rho_nlcc, &
                      rho=rho, &
                      rho_core=rho_core, &
                      rho_xc=rho_xc, &
                      sab_orb=sab_orb, &
                      energy=energy, &
                      force=force, &
                      kpoints=kpoints, &
                      do_kpoints=do_kpoints, &
                      particle_set=particle_set, &
                      qs_kind_set=qs_kind_set, &
                      natom=natom)

      ! Reject force/stress requests before assembling even the baseline KS matrix.
      IF (dft_control%low_spin_roks .AND. dft_control%qs_control%gapw) THEN
         IF (.NOT. virial%pv_numer .AND. &
             (virial%pv_calculate .OR. (virial%pv_availability .AND. calculate_forces))) THEN
            CALL cp_abort(__LOCATION__, "GAPW low spin ROKS stress is not implemented.")
         END IF
         IF (calculate_forces) THEN
            CALL cp_abort(__LOCATION__, "GAPW low spin ROKS forces are not implemented.")
         END IF
      END IF

      CALL qs_rho_get(rho, rho_r=rho_r, rho_ao_kp=rho_ao)

      nimages = dft_control%nimages
      nspins = dft_control%nspins

      ! remap pointer to allow for non-kpoint external ks matrix
      IF (PRESENT(ext_ks_matrix)) ks_matrix(1:nspins, 1:1) => ext_ks_matrix(1:nspins)

      use_virial = virial%pv_availability .AND. (.NOT. virial%pv_numer)

      adiabatic_rescaling_section => section_vals_get_subs_vals(input, "DFT%XC%ADIABATIC_RESCALING")
      CALL section_vals_get(adiabatic_rescaling_section, explicit=do_adiabatic_rescaling)
      just_energy_xc = just_energy
      IF (do_adiabatic_rescaling) THEN
         !! If we perform adiabatic rescaling, the xc potential has to be scaled by the xc- and
         !! HFX-energy. Thus, let us first calculate the energy
         just_energy_xc = .TRUE.
      END IF

      CPASSERT(ASSOCIATED(matrix_h))
      CPASSERT(ASSOCIATED(matrix_s))
      CPASSERT(ASSOCIATED(rho))
      CPASSERT(ASSOCIATED(pw_env))
      CPASSERT(SIZE(ks_matrix, 1) > 0)

      ! Setup the possible usage of DDAPC charges
      do_ddapc = dft_control%qs_control%ddapc_restraint .OR. &
                 qs_env%cp_ddapc_ewald%do_decoupling .OR. &
                 qs_env%cp_ddapc_ewald%do_qmmm_periodic_decpl .OR. &
                 qs_env%cp_ddapc_ewald%do_solvation

      ! Check if LRIGPW is used
      lrigpw = dft_control%qs_control%lrigpw
      rigpw = dft_control%qs_control%rigpw
      IF (rigpw) THEN
         CPASSERT(nimages == 1)
      END IF
      IF (lrigpw .AND. rigpw) THEN
         CPABORT(" LRI and RI are not compatible")
      END IF

      ! Check for GAPW method : additional terms for local densities
      gapw = dft_control%qs_control%gapw
      gapw_xc = dft_control%qs_control%gapw_xc
      CALL get_ks_env(ks_env, upf_inverse=inverse)
      inverse_coulomb = .FALSE.
      IF (ASSOCIATED(inverse)) inverse_coulomb = ASSOCIATED(inverse%coulomb)
      IF (inverse_coulomb) THEN
         IF (do_ddapc .OR. dft_control%do_pcc .OR. dft_control%correct_surf_dip .OR. &
             dft_control%apply_external_potential .OR. qs_env%qmmm) THEN
            CPABORT("Complete inverse GAPW external density operators are not implemented yet")
         END IF
         ! The complete Coulomb functional replaces the native one-center Hartree contributions.
         gapw = .FALSE.
      END IF
      ! Inverse GAPW_XC has its own density and atom operators, assembled with the native PW XC.
      upf_charge_admm = .FALSE.
      upf_density_projection = .FALSE.
      IF (qs_upf_inverse_scf_active(ks_env)) THEN
         gapw_xc = .FALSE.
         CALL get_ks_env(ks_env, upf_inverse=upf_state)
         upf_charge_admm = upf_state%charge_admm
         IF (upf_charge_admm) upf_density_projection = dft_control%admm_control%purification_method == do_admm_purify_none
      END IF
      IF (gapw_xc .AND. gapw) THEN
         CPABORT(" GAPW and GAPW_XC are not compatible")
      END IF
      IF ((gapw .AND. lrigpw) .OR. (gapw_xc .AND. lrigpw)) THEN
         CPABORT(" GAPW/GAPW_XC and LRIGPW are not compatible")
      END IF
      IF ((gapw .AND. rigpw) .OR. (gapw_xc .AND. rigpw)) THEN
         CPABORT(" GAPW/GAPW_XC and RIGPW are not compatible")
      END IF

      do_ppl = dft_control%qs_control%do_ppl_method == do_ppl_grid
      IF (do_ppl) THEN
         CPASSERT(.NOT. gapw)
         CALL get_qs_env(qs_env=qs_env, vppl=vppl_rspace)
      END IF

      IF (gapw_xc) THEN
         CPASSERT(ASSOCIATED(rho_xc))
      END IF

      ! gets the tmp grids
      CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool, poisson_env=poisson_env)

      IF (gapw .AND. (poisson_env%parameters%solver == pw_poisson_implicit)) THEN
         CPABORT("The implicit Poisson solver cannot be used in conjunction with GAPW.")
      END IF

      ! ***  Prepare densities for gapw ***
      IF (gapw .OR. gapw_xc) THEN
         CALL prepare_gapw_den(qs_env, do_rho0=(.NOT. gapw_xc))
      END IF

      ! Calculate the Hartree potential
      CALL auxbas_pw_pool%create_pw(v_hartree_gspace)
      CALL auxbas_pw_pool%create_pw(rho_tot_gspace)

      scf_section => section_vals_get_subs_vals(input, "DFT%SCF")
      IF (BTEST(cp_print_key_should_output(logger%iter_info, scf_section, &
                                           "PRINT%DETAILED_ENERGY"), &
                cp_p_file) .AND. &
          (.NOT. gapw) .AND. (.NOT. gapw_xc) .AND. (.NOT. inverse_coulomb) .AND. &
          (.NOT. (poisson_env%parameters%solver == pw_poisson_implicit))) THEN
         CALL pw_zero(rho_tot_gspace)
         CALL calc_rho_tot_gspace(rho_tot_gspace, qs_env, rho, skip_nuclear_density=.TRUE.)
         CALL pw_poisson_solve(poisson_env, rho_tot_gspace, energy%e_hartree, &
                               v_hartree_gspace)
         CALL pw_zero(rho_tot_gspace)
         CALL pw_zero(v_hartree_gspace)
      END IF

      ! Get the total density in g-space [ions + electrons]
      IF (inverse_coulomb) THEN
         CALL pw_zero(rho_tot_gspace)
      ELSE
         CALL calc_rho_tot_gspace(rho_tot_gspace, qs_env, rho)
      END IF

      IF (qs_env%scf_control%gce%do_gce .AND. .NOT. dft_control%do_pcc) THEN
         CPABORT("GCE requires DFT%PLANAR_COUNTER_CHARGE to define the countercharge plane.")
      END IF

      ! Add the planar counter charge density
      IF (dft_control%do_pcc) THEN
         CALL planar_counter_charge(rho_tot_gspace, dft_control%pcc_control, auxbas_pw_pool)
      END IF

      IF (my_print) THEN
         CALL print_densities(qs_env, rho)
      END IF

      IF (inverse_coulomb) THEN
         CALL qs_upf_inverse_coulomb_update(qs_env, energy%hartree, electronic_energy=energy%e_hartree)
         CALL pw_copy(inverse%coulomb%potential_g, v_hartree_gspace)
      ELSE IF (dft_control%do_sccs) THEN
         ! Self-consistent continuum solvation (SCCS) model
         NULLIFY (v_sccs_rspace)
         ALLOCATE (v_sccs_rspace)
         CALL auxbas_pw_pool%create_pw(v_sccs_rspace)

         IF (poisson_env%parameters%solver == pw_poisson_implicit) THEN
            CPABORT("The implicit Poisson solver cannot be used together with SCCS.")
         END IF

         IF (use_virial .AND. calculate_forces) THEN
            CALL sccs(qs_env, rho_tot_gspace, v_hartree_gspace, v_sccs_rspace, &
                      h_stress=h_stress)
            virial%pv_ehartree = virial%pv_ehartree + h_stress/REAL(para_env%num_pe, dp)
            virial%pv_virial = virial%pv_virial + h_stress/REAL(para_env%num_pe, dp)
         ELSE
            CALL sccs(qs_env, rho_tot_gspace, v_hartree_gspace, v_sccs_rspace)
         END IF
      ELSE
         ! Getting the Hartree energy and Hartree potential.  Also getting the stress tensor
         ! from the Hartree term if needed.  No nuclear force information here
         IF (use_virial .AND. calculate_forces) THEN
            h_stress(:, :) = 0.0_dp
            CALL pw_poisson_solve(poisson_env, rho_tot_gspace, energy%hartree, &
                                  v_hartree_gspace, h_stress=h_stress, &
                                  rho_core=rho_core)
            virial%pv_ehartree = virial%pv_ehartree + h_stress/REAL(para_env%num_pe, dp)
            virial%pv_virial = virial%pv_virial + h_stress/REAL(para_env%num_pe, dp)
         ELSE
            CALL pw_poisson_solve(poisson_env, rho_tot_gspace, energy%hartree, &
                                  v_hartree_gspace, rho_core=rho_core)
         END IF
      END IF

      IF (dft_control%do_paep .OR. qs_env%scf_control%gce%do_gce) THEN
         CALL pw_transfer(v_hartree_gspace, v_hartree_rspace)
         CALL planar_averaged_v_hartree_3d(v_hartree_rspace, dft_control, qs_env%scf_control%gce%do_gce, &
                                           qs_env%scf_control%gce%ref_esp, para_env)
      END IF

      ! In case decouple periodic images and/or apply restraints to charges
      IF (do_ddapc) THEN
         CALL qs_ks_ddapc(qs_env, auxbas_pw_pool, rho_tot_gspace, v_hartree_gspace, &
                          v_spin_ddapc_rest_r, energy, calculate_forces, ks_matrix, &
                          just_energy)
      ELSE
         dft_control%qs_control%ddapc_explicit_potential = .FALSE.
         dft_control%qs_control%ddapc_restraint_is_spin = .FALSE.
         IF (.NOT. just_energy) THEN
            CALL pw_transfer(v_hartree_gspace, v_hartree_rspace)
            CALL pw_scale(v_hartree_rspace, v_hartree_rspace%pw_grid%dvol)
         END IF
      END IF
      CALL auxbas_pw_pool%give_back_pw(v_hartree_gspace)

      IF (dft_control%correct_surf_dip) THEN
         IF (dft_control%surf_dip_correct_switch) THEN
            CALL calc_dipsurf_potential(qs_env, energy)
            energy%hartree = energy%hartree + energy%surf_dipole
         END IF
      END IF

      ! SIC
      CALL calc_v_sic_rspace(v_sic_rspace, energy, qs_env, dft_control, rho, poisson_env, &
                             just_energy, calculate_forces, auxbas_pw_pool)

      ! Check if CDFT constraint is needed
      CALL qs_ks_cdft_constraint(qs_env, auxbas_pw_pool, calculate_forces, cdft_control)

      ! Adds the External Potential if requested
      IF (dft_control%apply_external_potential) THEN
         IF (ALLOCATED(qs_env%projected_response)) CALL projected_field(qs_env, vee)
         ! Compute the energy due to the external potential
         ee_ener = 0.0_dp
         DO ispin = 1, nspins
            ee_ener = ee_ener + pw_integral_ab(rho_r(ispin), vee)
         END DO
         IF (.NOT. just_energy) THEN
            IF (gapw) THEN
               CALL get_qs_env(qs_env=qs_env, &
                               rho0_s_rs=rho0_s_rs, &
                               rhoz_cneo_s_rs=rhoz_cneo_s_rs)
               CPASSERT(ASSOCIATED(rho0_s_rs))
               IF (ASSOCIATED(rhoz_cneo_s_rs)) THEN
                  CALL pw_axpy(rhoz_cneo_s_rs, rho0_s_rs)
               END IF
               ee_ener = ee_ener + pw_integral_ab(rho0_s_rs, vee)
               IF (ASSOCIATED(rhoz_cneo_s_rs)) THEN
                  CALL pw_axpy(rhoz_cneo_s_rs, rho0_s_rs, -1.0_dp)
               END IF
            END IF
         END IF
         ! the sign accounts for the charge of the electrons
         energy%ee = -ee_ener
      END IF

      ! Adds the QM/MM potential
      IF (qs_env%qmmm) THEN
         CALL qmmm_calculate_energy(qs_env=qs_env, &
                                    rho=rho_r, &
                                    v_qmmm=qs_env%ks_qmmm_env%v_qmmm_rspace, &
                                    qmmm_energy=energy%qmmm_el)
         IF (qs_env%qmmm_env_qm%image_charge) THEN
            CALL calculate_image_pot(v_hartree_rspace=v_hartree_rspace, &
                                     rho_hartree_gspace=rho_tot_gspace, &
                                     energy=energy, &
                                     qmmm_env=qs_env%qmmm_env_qm, &
                                     qs_env=qs_env)
            IF (.NOT. just_energy) THEN
               CALL add_image_pot_to_hartree_pot(v_hartree=v_hartree_rspace, &
                                                 v_metal=qs_env%ks_qmmm_env%v_metal_rspace, &
                                                 qs_env=qs_env)
               IF (calculate_forces) THEN
                  CALL integrate_potential_devga_rspace( &
                     potential=v_hartree_rspace, coeff=qs_env%image_coeff, &
                     forces=qs_env%qmmm_env_qm%image_charge_pot%image_forcesMM, &
                     qmmm_env=qs_env%qmmm_env_qm, qs_env=qs_env)
               END IF
            END IF
            CALL qs_env%ks_qmmm_env%v_metal_rspace%release()
            DEALLOCATE (qs_env%ks_qmmm_env%v_metal_rspace)
         END IF
         IF (.NOT. just_energy) THEN
            CALL qmmm_modify_hartree_pot(v_hartree=v_hartree_rspace, &
                                         v_qmmm=qs_env%ks_qmmm_env%v_qmmm_rspace, scale=1.0_dp)
         END IF
      END IF
      CALL auxbas_pw_pool%give_back_pw(rho_tot_gspace)

      ! SMEAGOL interface
      IF (dft_control%smeagol_control%smeagol_enabled .AND. &
          dft_control%smeagol_control%run_type == smeagol_runtype_emtransport) THEN
         CPASSERT(ASSOCIATED(dft_control%smeagol_control%aux))
         CALL smeagol_shift_v_hartree(v_hartree_rspace, cell, &
                                      dft_control%smeagol_control%aux%HartreeLeadsLeft, &
                                      dft_control%smeagol_control%aux%HartreeLeadsRight, &
                                      dft_control%smeagol_control%aux%HartreeLeadsBottom, &
                                      dft_control%smeagol_control%aux%VBias, &
                                      dft_control%smeagol_control%aux%minL, &
                                      dft_control%smeagol_control%aux%maxR, &
                                      dft_control%smeagol_control%aux%isexplicit_maxR, &
                                      dft_control%smeagol_control%aux%isexplicit_HartreeLeadsBottom)
      END IF

      ! calculate the density matrix for the fitted mo_coeffs
      IF (dft_control%do_admm) THEN
         IF (PRESENT(ext_xc_section)) THEN
            CALL hfx_admm_init(qs_env, calculate_forces, ext_xc_section)
         ELSE
            CALL hfx_admm_init(qs_env, calculate_forces)
         END IF

         IF (upf_density_projection) THEN
            CALL qs_upf_admm_project(qs_env, upf_state, nspins)
         ELSE IF (dft_control%do_admm_mo) THEN
            IF (qs_env%run_rtp) THEN
               CALL rtp_admm_calc_rho_aux(qs_env)
            ELSE
               IF (do_kpoints) THEN
                  ! The UPF exchange path projects the expanded Bloch density directly.
                  IF (.NOT. qs_upf_inverse_scf_active(ks_env)) CALL admm_mo_calc_rho_aux_kp(qs_env)
               ELSE
                  CALL admm_mo_calc_rho_aux(qs_env)
               END IF
            END IF
         ELSE IF (dft_control%do_admm_dm) THEN
            CALL admm_dm_calc_rho_aux(qs_env)
         END IF
      END IF

      ! only activate stress calculation if
      IF (use_virial .AND. calculate_forces) virial%pv_calculate = .TRUE.

      ! *** calculate the xc potential on the pw density ***
      ! *** associates v_rspace_new if the xc potential needs to be computed.
      ! If we do wavefunction fitting, we need the vxc_potential in the auxiliary basis set
      vscale = 1.0_dp
      IF (upf_charge_admm) THEN
         CALL get_qs_env(qs_env, admm_env=admm_env)
         xc_section => admm_env%xc_section_primary
         energy%exc_aux_fit = 0.0_dp
         energy%exc1_aux_fit = 0.0_dp
      ELSE IF (dft_control%do_admm) THEN
         CALL get_qs_env(qs_env, admm_env=admm_env)
         xc_section => admm_env%xc_section_aux
         CALL get_admm_env(admm_env, rho_aux_fit=rho_struct)

         ! here we ignore a possible vdW section in admm_env%xc_section_aux
         vscale = admm_xc_factors(admm_env)
         CALL qs_vxc_create(ks_env=ks_env, rho_struct=rho_struct, xc_section=xc_section, &
                            vxc_rho=v_rspace_new_aux_fit, vxc_tau=v_tau_rspace_aux_fit, exc=energy%exc_aux_fit, &
                            just_energy=just_energy_xc, exchange_virial_scale=vscale)

         IF (admm_env%do_gapw) THEN
            !compute the potential due to atomic densities
            CALL calculate_vxc_atom(qs_env, energy_only=just_energy_xc, exc1=energy%exc1_aux_fit, &
                                    kind_set_external=admm_env%admm_gapw_env%admm_kind_set, &
                                    xc_section_external=xc_section, &
                                    rho_atom_set_external=admm_env%admm_gapw_env%local_rho_set%rho_atom_set, &
                                    calculate_forces=calculate_forces)

         END IF

         NULLIFY (rho_struct)

         IF (use_virial .AND. calculate_forces) THEN
            virial%pv_exc = virial%pv_exc - virial%pv_xc
            virial%pv_virial = virial%pv_virial - virial%pv_xc
            ! virial%pv_xc will be zeroed in the xc routines
         END IF
         xc_section => admm_env%xc_section_primary
      ELSE
         xc_section => section_vals_get_subs_vals(input, "DFT%XC")
         ! build ks matrix with an xc section potentially different from the one defined in input
         IF (PRESENT(ext_xc_section)) xc_section => ext_xc_section
      END IF

      model_info = skala_model_for_section(xc_section, qs_env%skala)
      native_skala_evaluator = model_info%kind == skala_backend_native
      IF (dft_control%use_model_backend .AND. .NOT. native_skala_evaluator .AND. &
          use_virial .AND. calculate_forces) THEN
         CALL cp_abort(__LOCATION__, &
                       "Analytical stress is not supported for GauXC. GauXC uses a molecular "// &
                       "quadrature restricted to non-periodic/isolated systems and cannot provide "// &
                       "the stress tensor. Use STRESS_TENSOR NUMERICAL or the native SKALA "// &
                       "implementation (SKALA_NATIVE) for analytical stress, or disable the "// &
                       "stress tensor.")
      END IF

      IF (gapw_xc) THEN
         CALL get_qs_env(qs_env=qs_env, rho_xc=rho_struct)
      ELSE
         CALL get_qs_env(qs_env=qs_env, rho=rho_struct)
      END IF

      ! zmp
      IF (dft_control%apply_external_density .OR. dft_control%apply_external_vxc) THEN
         energy%exc = 0.0_dp
         CALL calculate_zmp_potential(qs_env, v_rspace_new, rho, exc=energy%exc)
      ELSE
         ! Embedding potential (runs regardless of XC method)
         IF (dft_control%apply_embed_pot) THEN
            NULLIFY (v_rspace_embed)
            energy%embed_corr = 0.0_dp
            CALL get_embed_potential_energy(qs_env, rho, v_rspace_embed, dft_control, &
                                            energy%embed_corr, just_energy)
         END IF

         ! Everything else, either via GauXC or manual XC computation
         paw_composite_representation = .FALSE.
         IF (gapw .OR. gapw_xc) THEN
            paw_composite_representation = native_skala_evaluator .AND. &
                                           model_info%gapw_representation == skala_gapw_paw_one_center .AND. &
                                           gauxc_gapw_has_paw_pseudopotentials(qs_kind_set)
         END IF
         IF (dft_control%use_model_backend) THEN
            IF (native_skala_evaluator) THEN
               IF (gapw .AND. dft_control%low_spin_roks) THEN
                  CALL cp_abort(__LOCATION__, &
                                "GAPW low spin ROKS requires the molecular GauXC grid, not native Skala grids.")
               END IF
               CALL ensure_native_skala_grid_scope(xc_section)
               gapw_representation = model_info%gapw_representation
               IF (gapw .OR. gapw_xc) THEN
                  gapw_all_all_electron = gauxc_gapw_all_all_electron(qs_kind_set)
                  gapw_all_pseudopotentials = gauxc_gapw_all_pseudopotentials(qs_kind_set)
                  gapw_mixed_core_representations = &
                     .NOT. gapw_all_all_electron .AND. .NOT. gapw_all_pseudopotentials
               END IF
               ! Augmented UPFs assemble their atom fields and AO response in qs_vxc_create.
               native_direct_valence_atom_composite = .NOT. qs_upf_inverse_scf_active(ks_env) .AND. &
                                                      native_skala_evaluator .AND. &
                                                      model_info%uses_atom_composite_grid .AND. &
                                                      ((.NOT. gapw .AND. .NOT. gapw_xc) .OR. &
                                                       (gapw_representation == skala_gapw_direct_valence .AND. &
                                                        gapw_all_pseudopotentials))
               native_gapw_composite_reference = &
                  model_info%gapw_composite_reference .AND. (gapw .OR. gapw_xc)
               native_gapw_atom_composite_requested = &
                  model_info%gapw_atom_composite_reference .AND. &
                  (gapw .OR. gapw_xc)
               native_gapw_atom_composite_reference = &
                  native_gapw_atom_composite_requested .OR. paw_composite_representation
               native_gapw_periodic_atom_composite = &
                  model_info%uses_atom_composite_grid
               IF (gapw_mixed_core_representations .AND. &
                   .NOT. native_gapw_periodic_atom_composite) THEN
                  CALL cp_abort(__LOCATION__, &
                                "Mixed all-electron and pseudopotential GAPW kinds require "// &
                                "LAYOUT ATOM_COMPOSITE so that their primitive "// &
                                "fields are combined before Skala feature construction.")
               END IF
               native_gapw_atom_composite_reference = &
                  native_gapw_atom_composite_reference .OR. &
                  (gapw_mixed_core_representations .AND. &
                   native_gapw_periodic_atom_composite)
               native_gapw_all_electron_atom_composite = &
                  (gapw .OR. gapw_xc) .AND. &
                  gapw_all_all_electron .AND. &
                  (.NOT. native_gapw_composite_reference) .AND. &
                  native_gapw_periodic_atom_composite
               native_gapw_atom_composite_reference = &
                  native_gapw_atom_composite_reference .OR. &
                  native_gapw_all_electron_atom_composite
               IF (paw_composite_representation) THEN
                  IF (ANY(cell%perd /= 0)) THEN
                     native_gapw_composite_reference = &
                        .NOT. native_gapw_periodic_atom_composite
                     native_gapw_atom_composite_reference = &
                        native_gapw_periodic_atom_composite
                  ELSE
                     native_gapw_composite_reference = .FALSE.
                     native_gapw_atom_composite_reference = .TRUE.
                  END IF
               END IF
               IF (native_gapw_composite_reference .AND. native_gapw_atom_composite_reference) THEN
                  CALL cp_abort(__LOCATION__, &
                                "Select only one native-grid GAPW composite reference route.")
               END IF
               native_gapw_composite_direct_ao = native_gapw_composite_reference .AND. &
                                                 model_info%gapw_composite_direct_ao
               native_grid_diagnostics = model_info%diagnostics
               IF ((.NOT. do_kpoints) .AND. nimages /= 1) THEN
                  CALL cp_abort(__LOCATION__, &
                                "Native SKALA grid evaluation supports multiple images only "// &
                                "for k-point calculations.")
               END IF
               IF (do_kpoints) THEN
                  CPASSERT(ASSOCIATED(kpoints))
                  native_grid_use_cuda = skala_execution_use_cuda(xc_section, skala_state=qs_env%skala)
                  IF (.NOT. native_grid_use_cuda) THEN
                     IF (para_env%mepos == 0 .AND. .NOT. native_grid_cpu_kpoints_warned) THEN
                        CALL cp_warn(__LOCATION__, &
                                     "Native SKALA grid evaluation with k-points is using the CPU TorchScript "// &
                                     "path. Use a mutually compatible BLAS, ScaLAPACK, OpenMP, and LibTorch "// &
                                     "runtime stack, or select USE_GPU GPU.")
                        native_grid_cpu_kpoints_warned = .TRUE.
                     END IF
                  END IF
               END IF
               IF (dft_control%roks) THEN
                  CPABORT("Native SKALA grid evaluation does not support ROKS.")
               END IF
               IF (dft_control%do_admm) THEN
                  CPABORT("Native SKALA grid evaluation does not support ADMM.")
               END IF
               ! Force and stress rebuilds re-enter this path for derivatives and VXC only. The
               ! autograd virial already contains the rebuilt XC volume term when qs_vxc_create
               ! returns, so the externally reported energy must be restored to its SCF value.
               native_skala_restore_exc = calculate_forces
               IF (native_skala_restore_exc) THEN
                  native_skala_exc_scf = energy%exc
                  native_skala_total_scf = energy%total
               END IF
               IF (calculate_forces) THEN
                  ALLOCATE (native_skala_atom_force(3, natom))
                  native_skala_atom_force = 0.0_dp
                  IF (native_gapw_atom_composite_reference .OR. &
                      native_direct_valence_atom_composite) THEN
                     CALL qs_vxc_create(ks_env=ks_env, rho_struct=rho_struct, xc_section=xc_section, &
                                        vxc_rho=v_rspace_new, vxc_tau=v_tau_rspace, exc=energy%exc, &
                                        edisp=edisp, dispersion_env=qs_env%dispersion_env, &
                                        just_energy=just_energy_xc, qs_env_external=qs_env, &
                                        native_gapw_composite_override=native_gapw_composite_reference, &
                                        native_skala_defer_to_atom_composite=.TRUE.)
                  ELSE
                     CALL qs_vxc_create(ks_env=ks_env, rho_struct=rho_struct, xc_section=xc_section, &
                                        vxc_rho=v_rspace_new, vxc_tau=v_tau_rspace, exc=energy%exc, &
                                        edisp=edisp, dispersion_env=qs_env%dispersion_env, &
                                        just_energy=just_energy_xc, &
                                        native_skala_atom_force=native_skala_atom_force, &
                                        qs_env_external=qs_env, &
                                        native_gapw_composite_override=native_gapw_composite_reference)
                  END IF
                  IF (native_gapw_composite_reference .AND. .NOT. native_gapw_composite_direct_ao .AND. &
                      ASSOCIATED(v_rspace_new) .AND. ASSOCIATED(v_tau_rspace)) THEN
                     IF (native_grid_diagnostics .AND. para_env%mepos == 0) THEN
                        output_unit = cp_logger_get_default_io_unit()
                        IF (output_unit > 0) THEN
                           DO iatom = 1, natom
                              WRITE (UNIT=output_unit, FMT="(T2,A,1X,I0,3(1X,ES20.12))") &
                                 "SKALA_GPW| Native regular-grid atom force", iatom, &
                                 native_skala_atom_force(:, iatom)
                           END DO
                        END IF
                     END IF
                     IF (use_virial) THEN
                        native_skala_composite_virial = 0.0_dp
                        CALL integrate_gapw_composite_vxc_gspace( &
                           qs_env, auxbas_pw_pool, v_rspace_new, v_tau_rspace, &
                           atom_force=native_skala_atom_force, &
                           strain_virial=native_skala_composite_virial, &
                           one_center_contraction=native_skala_composite_contraction, &
                           one_center_rho_contraction=native_skala_composite_rho_contraction, &
                           one_center_tau_contraction=native_skala_composite_tau_contraction)
                        IF (native_grid_diagnostics .AND. para_env%mepos == 0) THEN
                           output_unit = cp_logger_get_default_io_unit()
                           IF (output_unit > 0) THEN
                              WRITE (UNIT=output_unit, FMT="(T2,A)") &
                                 "SKALA_GPW| Composite-direction one-center virial"
                              DO iatom = 1, 3
                                 WRITE (UNIT=output_unit, FMT="(T2,A,1X,3ES20.10)") &
                                    "SKALA_GPW|", native_skala_composite_virial(iatom, :)
                              END DO
                           END IF
                        END IF
                        virial%pv_xc = virial%pv_xc + native_skala_composite_virial
                     ELSE
                        CALL integrate_gapw_composite_vxc_gspace( &
                           qs_env, auxbas_pw_pool, v_rspace_new, v_tau_rspace, &
                           atom_force=native_skala_atom_force, &
                           one_center_contraction=native_skala_composite_contraction, &
                           one_center_rho_contraction=native_skala_composite_rho_contraction, &
                           one_center_tau_contraction=native_skala_composite_tau_contraction)
                     END IF
                  END IF
                  IF (native_grid_diagnostics .AND. para_env%mepos == 0) THEN
                     output_unit = cp_logger_get_default_io_unit()
                     IF (output_unit > 0) THEN
                        WRITE (UNIT=output_unit, FMT="(T2,A,1X,ES20.10)") &
                           "SKALA_GPW| Composite-direction one-center VXC contraction", &
                           native_skala_composite_contraction
                        WRITE (UNIT=output_unit, FMT="(T2,A,1X,ES20.10)") &
                           "SKALA_GPW| Composite-direction one-center rho contraction", &
                           native_skala_composite_rho_contraction
                        WRITE (UNIT=output_unit, FMT="(T2,A,1X,ES20.10)") &
                           "SKALA_GPW| Composite-direction one-center tau contraction", &
                           native_skala_composite_tau_contraction
                        DO iatom = 1, natom
                           WRITE (UNIT=output_unit, FMT="(T2,A,1X,I0,3(1X,ES20.12))") &
                              "SKALA_GPW| Native atom force", iatom, native_skala_atom_force(:, iatom)
                        END DO
                     END IF
                  END IF
                  CPASSERT(ASSOCIATED(force))
                  CPASSERT(ASSOCIATED(atomic_kind_set))
                  CALL get_atomic_kind_set(atomic_kind_set, atom_of_kind=atom_of_kind, kind_of=kind_of)
                  DO iatom = 1, natom
                     ikind = kind_of(iatom)
                     atom_a = atom_of_kind(iatom)
                     force(ikind)%rho_elec(:, atom_a) = force(ikind)%rho_elec(:, atom_a) + &
                                                        native_skala_atom_force(:, iatom)
                  END DO
                  DEALLOCATE (atom_of_kind, kind_of, native_skala_atom_force)
               ELSE
                  CALL qs_vxc_create(ks_env=ks_env, rho_struct=rho_struct, xc_section=xc_section, &
                                     vxc_rho=v_rspace_new, vxc_tau=v_tau_rspace, exc=energy%exc, &
                                     edisp=edisp, dispersion_env=qs_env%dispersion_env, &
                                     just_energy=just_energy_xc, qs_env_external=qs_env, &
                                     native_gapw_composite_override=native_gapw_composite_reference, &
                                     native_skala_defer_to_atom_composite= &
                                     (native_gapw_atom_composite_reference .OR. &
                                      native_direct_valence_atom_composite))
                  IF (native_gapw_composite_reference .AND. .NOT. native_gapw_composite_direct_ao .AND. &
                      ASSOCIATED(v_rspace_new) .AND. ASSOCIATED(v_tau_rspace)) THEN
                     CALL integrate_gapw_composite_vxc_gspace( &
                        qs_env, auxbas_pw_pool, v_rspace_new, v_tau_rspace, &
                        one_center_contraction=native_skala_composite_contraction, &
                        one_center_rho_contraction=native_skala_composite_rho_contraction, &
                        one_center_tau_contraction=native_skala_composite_tau_contraction)
                     IF (native_grid_diagnostics .AND. para_env%mepos == 0) THEN
                        output_unit = cp_logger_get_default_io_unit()
                        IF (output_unit > 0) THEN
                           WRITE (UNIT=output_unit, FMT="(T2,A,1X,ES20.10)") &
                              "SKALA_GPW| Composite-direction one-center VXC contraction", &
                              native_skala_composite_contraction
                           WRITE (UNIT=output_unit, FMT="(T2,A,1X,ES20.10)") &
                              "SKALA_GPW| Composite-direction one-center rho contraction", &
                              native_skala_composite_rho_contraction
                           WRITE (UNIT=output_unit, FMT="(T2,A,1X,ES20.10)") &
                              "SKALA_GPW| Composite-direction one-center tau contraction", &
                              native_skala_composite_tau_contraction
                        END IF
                     END IF
                  END IF
               END IF
               IF (native_skala_restore_exc) energy%exc = native_skala_exc_scf
               IF (native_direct_valence_atom_composite) THEN
                  CPASSERT(ASSOCIATED(v_rspace_new))
                  CPASSERT(ASSOCIATED(v_tau_rspace))
                  CALL calculate_vxc_atom( &
                     qs_env, just_energy_xc, energy%exc1, xc_section_external=xc_section, &
                     calculate_forces=calculate_forces, composite_vxc_rho=v_rspace_new, &
                     composite_vxc_tau=v_tau_rspace, direct_valence_atom_grid=.TRUE.)
                  energy%exc = 0.0_dp
               ELSE IF ((gapw .OR. gapw_xc) .AND. .NOT. native_gapw_composite_reference) THEN
                  IF (native_gapw_atom_composite_reference) THEN
                     CPASSERT(ASSOCIATED(v_rspace_new))
                     CPASSERT(ASSOCIATED(v_tau_rspace))
                     CALL calculate_vxc_atom( &
                        qs_env, just_energy_xc, energy%exc1, xc_section_external=xc_section, &
                        calculate_forces=calculate_forces, composite_vxc_rho=v_rspace_new, &
                        composite_vxc_tau=v_tau_rspace, atom_composite_grid=.TRUE.)
                     energy%exc = 0.0_dp
                  ELSE
                     CALL calculate_vxc_atom(qs_env, just_energy_xc, energy%exc1, &
                                             xc_section_external=xc_section, &
                                             calculate_forces=calculate_forces)
                  END IF
               END IF
               IF (edisp /= 0.0_dp) energy%dispersion = edisp
               IF (qs_env%requires_matrix_vxc .AND. ASSOCIATED(v_rspace_new)) THEN
                  CALL compute_matrix_vxc(qs_env=qs_env, v_rspace=v_rspace_new, &
                                          matrix_vxc=matrix_vxc, &
                                          gapw_full_basis=native_gapw_composite_direct_ao)
                  CALL set_ks_env(ks_env, matrix_vxc_kp=matrix_vxc)
               END IF
            ELSE
               IF (qs_upf_inverse_scf_active(ks_env)) THEN
                  CPABORT("Inverse USPP GaussXC AO operators are not implemented")
               END IF
               BLOCK
                  TYPE(pw_c1d_gs_type), POINTER :: core_tau_g
                  CALL get_ks_env(ks_env, rho_nlcc_tau_g=core_tau_g)
                  IF (ASSOCIATED(core_tau_g)) THEN
                     CPABORT("Explicit UPF core tau requires native Quickstep XC evaluation")
                  END IF
               END BLOCK
               use_gauxc_matrix = .TRUE.
               CALL apply_gauxc(qs_env, xc_section, calculate_forces)
               IF (gapw_xc .OR. (gapw .AND. gauxc_gapw_has_paw_pseudopotentials(qs_kind_set))) THEN
                  CALL calculate_vxc_atom(qs_env, just_energy_xc, energy%exc1, &
                                          xc_section_external=xc_section, &
                                          calculate_forces=calculate_forces)
               END IF
            END IF
         ELSE
            CALL qs_vxc_create(ks_env=ks_env, rho_struct=rho_struct, xc_section=xc_section, &
                               vxc_rho=v_rspace_new, vxc_tau=v_tau_rspace, exc=energy%exc, &
                               edisp=edisp, dispersion_env=qs_env%dispersion_env, &
                               just_energy=just_energy_xc)
            IF (edisp /= 0.0_dp) energy%dispersion = edisp
            IF (qs_env%requires_matrix_vxc .AND. ASSOCIATED(v_rspace_new)) THEN
               CALL compute_matrix_vxc(qs_env=qs_env, v_rspace=v_rspace_new, matrix_vxc=matrix_vxc)
               CALL set_ks_env(ks_env, matrix_vxc_kp=matrix_vxc)
            END IF

            IF (gapw .OR. gapw_xc) THEN
               CALL calculate_vxc_atom(qs_env, just_energy_xc, energy%exc1, &
                                       xc_section_external=xc_section, &
                                       calculate_forces=calculate_forces)
            END IF
         END IF
      END IF

      IF (gapw .AND. dft_control%qs_control%cdft) THEN
         ALLOCATE (cdft_gapw_values(SIZE(cdft_control%group)))
         IF (cdft_control%atomic_charges) THEN
            ALLOCATE (cdft_charge_correction(natom, nspins), &
                      cdft_electronic_charge(cdft_control%natoms, nspins))
            CALL gapw_cdft_one_center(qs_env, just_energy, calculate_forces, &
                                      cdft_gapw_values, cdft_charge_correction)
            DO ispin = 1, nspins
               DO iatom = 1, cdft_control%natoms
                  cdft_electronic_charge(iatom, ispin) = &
                     pw_integral_ab(cdft_control%charge(iatom), rho_r(ispin), local_only=.TRUE.)
               END DO
            END DO
            CALL para_env%sum(cdft_electronic_charge)
            DO ispin = 1, nspins
               DO iatom = 1, cdft_control%natoms
                  cdft_electronic_charge(iatom, ispin) = &
                     cdft_electronic_charge(iatom, ispin) + &
                     cdft_charge_correction(cdft_control%atoms(iatom), ispin)
               END DO
            END DO
         ELSE
            CALL gapw_cdft_one_center(qs_env, just_energy, calculate_forces, cdft_gapw_values)
         END IF
         cdft_control%value = cdft_control%value + cdft_gapw_values
         energy%cdft = energy%cdft + DOT_PRODUCT(cdft_control%strength, cdft_gapw_values)
         IF (cdft_control%atomic_charges) THEN
            CALL cdft_constraint_print(qs_env, cdft_electronic_charge)
            DEALLOCATE (cdft_charge_correction, cdft_electronic_charge)
         ELSE
            CALL cdft_constraint_print(qs_env, cdft_electronic_charge)
         END IF
         DEALLOCATE (cdft_gapw_values)
      END IF

      IF (dft_control%mtlr%ikind > 0 .AND. .NOT. just_energy) THEN
         IF (do_adiabatic_rescaling .OR. use_gauxc_matrix) THEN
            CPABORT("MTLR requires an XC potential on the real-space grid.")
         END IF
         IF (.NOT. ASSOCIATED(matrix_vhxc)) THEN
            ALLOCATE (matrix_vhxc(nspins))
            DO ispin = 1, nspins
               NULLIFY (matrix_vhxc(ispin)%matrix)
               ALLOCATE (matrix_vhxc(ispin)%matrix)
               CALL dbcsr_create(matrix_vhxc(ispin)%matrix, &
                                 template=ks_matrix(1, 1)%matrix)
               CALL cp_dbcsr_alloc_block_from_nbl(matrix_vhxc(ispin)%matrix, sab_orb)
               CALL dbcsr_set(matrix_vhxc(ispin)%matrix, 0.0_dp)
            END DO
            CALL set_ks_env(ks_env, matrix_vhxc=matrix_vhxc)
         ELSE
            CPASSERT(SIZE(matrix_vhxc) == nspins)
            DO ispin = 1, nspins
               CPASSERT(ASSOCIATED(matrix_vhxc(ispin)%matrix))
            END DO
         END IF
         DO ispin = 1, nspins
            CALL auxbas_pw_pool%create_pw(v_hxc_rspace(ispin))
            CALL pw_zero(v_hxc_rspace(ispin))
            CALL pw_axpy(v_hartree_rspace, v_hxc_rspace(ispin))
            IF (ASSOCIATED(v_rspace_new)) THEN
               CALL pw_axpy(v_rspace_new(ispin), &
                            v_hxc_rspace(ispin), &
                            v_rspace_new(ispin)%pw_grid%dvol)
            END IF
            CALL dbcsr_set(matrix_vhxc(ispin)%matrix, 0.0_dp)
            CALL integrate_v_rspace(v_hxc_rspace(ispin), &
                                    hmat=matrix_vhxc(ispin), &
                                    qs_env=qs_env, &
                                    calculate_forces=.FALSE.)
            CALL auxbas_pw_pool%give_back_pw(v_hxc_rspace(ispin))
         END DO
      END IF

      ! set hartree and xc potentials for use in Harris method
      IF (qs_env%harris_method) THEN
         CALL get_qs_env(qs_env, harris_env=harris_env)
         CALL harris_set_potentials(harris_env, v_hartree_rspace, v_rspace_new)
      END IF

      hfx_sections => section_vals_get_subs_vals(xc_section, "HF")
      CALL section_vals_get(hfx_sections, explicit=do_hfx)
      IF (do_hfx .AND. qs_upf_inverse_scf_active(ks_env)) THEN
         IF (do_kpoints) THEN
            ! All HF contributions accumulate in the same Bloch operator for this SCF step.
            CALL get_ks_env(ks_env, upf_inverse=upf_state)
            IF (ALLOCATED(upf_state%exchange_k)) upf_state%exchange_k = CMPLX(0.0_dp, 0.0_dp, dp)
         END IF
         CALL get_qs_env(qs_env, x_data=exchange)
         CPASSERT(ASSOCIATED(exchange))
         DO contribution = 1, SIZE(exchange, 1)
            IF (exchange(contribution, 1)%do_hfx_ri_rs .OR. exchange(contribution, 1)%do_hfx_ri_rs_gamma) THEN
               IF (dft_control%do_admm) THEN
                  CPABORT("USPP and PAW RI-RS exchange with ADMM is not implemented")
               END IF
               IF (calculate_forces) THEN
                  CPABORT("USPP and PAW RI-RS exchange derivatives are not implemented")
               END IF
               CYCLE
            END IF
            IF (.NOT. exchange(contribution, 1)%do_hfx_ri) THEN
               CPABORT("USPP and PAW exchange requires RI or RI_RS")
            END IF
            ASSOCIATE (ri => exchange(contribution, 1)%ri_data)
               IF (ri%input_flavor /= ri_pmat .OR. &
                   ri%orb_basis_type /= MERGE('AUX_FIT', 'ORB    ', dft_control%do_admm)) THEN
                  CPABORT("USPP and PAW exchange requires RI-RHO with the selected exchange basis")
               END IF
               SELECT CASE (ri%ri_metric%potential_type)
               CASE (do_potential_short)
                  IF (ri%ri_metric%omega <= 0.0_dp) THEN
                     CPABORT("RI_METRIC SHORTRANGE requires positive OMEGA")
                  END IF
               CASE (do_potential_id)
                  CONTINUE
               CASE DEFAULT
                  CPABORT("USPP and PAW exchange requires RI_METRIC IDENTITY or SHORTRANGE")
               END SELECT
            END ASSOCIATE
         END DO
         CALL qs_upf_inverse_scf_paw_evaluate(ks_env, xc_section, paw_energies, exchange)
      ELSE
         CALL qs_upf_inverse_scf_paw_evaluate(ks_env, xc_section, paw_energies)
      END IF
      energy%paw_hartree = paw_energies(1)
      energy%paw_xc = paw_energies(2)
      energy%paw_core = paw_energies(3)

      NULLIFY (rho_struct)
      IF (use_virial .AND. calculate_forces) THEN
         virial%pv_exc = virial%pv_exc - virial%pv_xc
         virial%pv_virial = virial%pv_virial - virial%pv_xc
      END IF

      ! *** Add Hartree-Fock contribution if required ***
      ace_active = .FALSE.
      ace_rebuild_frequency = 1

      IF (do_hfx) THEN
         ace_section => section_vals_get_subs_vals(hfx_sections, "ACE")
         IF (ASSOCIATED(ace_section)) THEN
            CALL section_vals_val_get(ace_section, "ACTIVE", l_val=ace_active)
            CALL section_vals_val_get(ace_section, "REBUILD_FREQUENCY", i_val=ace_rebuild_frequency)
         END IF
      END IF

      IF (do_hfx) THEN
         IF (ace_active .AND. qs_upf_inverse_scf_active(ks_env)) THEN
            ! Rebuild on entry and as the density approaches convergence.
            IF (ASSOCIATED(qs_env%scf_env)) THEN
               IF (qs_env%scf_env%iter_count <= 1 .OR. &
                   qs_env%scf_env%iter_delta < SQRT(qs_env%scf_control%eps_scf)) ace_rebuild_frequency = 1
            END IF
         END IF
         IF (do_kpoints) THEN
            IF (ace_active) THEN
               CPABORT("ACE-HFX for k-points is not implemented yet")
            ELSE
               CALL hfx_ks_matrix_kp(qs_env, ks_matrix, energy, calculate_forces)
            END IF

         ELSE
            ! ext_xc_section may contain a hfx section
            IF (ace_active) THEN
               BLOCK
                  LOGICAL :: ace_compressed

                  CALL hfx_ace_ks_matrix(qs_env, ks_matrix, rho, energy, calculate_forces, &
                                         just_energy, v_rspace_new, v_tau_rspace, &
                                         ace_rebuild_frequency, ext_xc_section=xc_section, compressed=ace_compressed)
                  IF (qs_upf_inverse_scf_active(ks_env) .AND. ASSOCIATED(qs_env%scf_env)) THEN
                     qs_env%scf_env%ace_compressed = ace_compressed
                  END IF
               END BLOCK
            ELSE
               CALL hfx_ks_matrix(qs_env, ks_matrix, rho, energy, calculate_forces, &
                                  just_energy, v_rspace_new, v_tau_rspace, ext_xc_section=xc_section)
            END IF
         END IF
         IF (upf_charge_admm) THEN
            CALL qs_upf_admm_finish(qs_env, upf_state, calculate_forces, energy%exc_aux_fit, energy%exc1_aux_fit)
            IF (calculate_forces .AND. dft_control%qs_control%gapw_xc) THEN
               CALL get_qs_env(qs_env, rho=rho_struct)
               NULLIFY (rho1)
               CALL accint_weight_force(qs_env, rho_struct, rho1, 0, xc_section, model_info=model_info)
               NULLIFY (rho_struct)
            END IF
         END IF
      END IF !do_hfx

      IF (do_ppl .AND. calculate_forces) THEN
         CPASSERT(.NOT. gapw)
         DO ispin = 1, nspins
            CALL integrate_ppl_rspace(rho_r(ispin), qs_env)
         END DO
      END IF

      ! The atom-composite evaluator differentiates its atom-centered NLCC field directly.
      IF (ASSOCIATED(rho_nlcc) .AND. calculate_forces .AND. &
          .NOT. native_gapw_atom_composite_reference .AND. &
          .NOT. native_direct_valence_atom_composite) THEN
         IF (qs_upf_inverse_scf_active(ks_env)) THEN
            CALL qs_upf_inverse_core_force(qs_env, v_rspace_new)
            IF (ASSOCIATED(v_tau_rspace)) CALL qs_upf_inverse_core_force(qs_env, v_tau_rspace, kinetic=.TRUE.)
         ELSE
            DO ispin = 1, nspins
               CALL integrate_rho_nlcc(v_rspace_new(ispin), qs_env)
               IF (dft_control%do_admm) THEN
                  CALL integrate_rho_nlcc(v_rspace_new_aux_fit(ispin), qs_env, force_scale=vscale(ispin))
               END IF
            END DO
         END IF
      END IF

      IF (calculate_forces .AND. .NOT. qs_upf_inverse_scf_active(ks_env)) THEN
         IF (ASSOCIATED(v_tau_rspace)) CALL qs_upf_inverse_core_force(qs_env, v_tau_rspace, kinetic=.TRUE.)
         IF (ASSOCIATED(v_tau_rspace_aux_fit)) CALL qs_upf_inverse_core_force(qs_env, v_tau_rspace_aux_fit, kinetic=.TRUE.)
      END IF

      ! calculate KG correction
      IF (dft_control%qs_control%do_kg .AND. just_energy) THEN

         CPASSERT(nimages == 1)
         ksmat => ks_matrix(:, 1)
         CALL kg_ekin_subset(qs_env, ksmat, ekin_mol, calculate_forces, do_kernel=.FALSE.)

         ! subtract kg corr from the total energy
         energy%exc = energy%exc - ekin_mol

      END IF

      ! ***  Single atom contributions ***
      IF (.NOT. just_energy) THEN
         IF (calculate_forces .AND. .NOT. inverse_coulomb) THEN
            ! Getting nuclear force contribution from the core charge density
            IF ((poisson_env%parameters%solver == pw_poisson_implicit) .AND. &
                (poisson_env%parameters%dielectric_params%dielec_core_correction)) THEN
               BLOCK
                  TYPE(pw_r3d_rs_type) :: v_minus_veps
                  CALL auxbas_pw_pool%create_pw(v_minus_veps)
                  CALL pw_axpy(v_minus_veps, v_hartree_rspace, poisson_env%implicit_env%v_eps, &
                               alpha=-v_hartree_rspace%pw_grid%dvol)
                  CALL integrate_v_core_rspace(v_minus_veps, qs_env)
                  CALL auxbas_pw_pool%give_back_pw(v_minus_veps)
               END BLOCK
            ELSE
               CALL integrate_v_core_rspace(v_hartree_rspace, qs_env)
            END IF
            ! SCCS with core fill: the dielectric function depends on rho_elec + rho_fill(R),
            ! which yields an additional nuclear force contribution from v_sccs. The fill
            ! Gaussians enter integrate_v_core_rspace with the sign convention of rho_core
            ! (-ccore*exp(-calpha*r**2)), hence the negated potential
            IF (dft_control%do_sccs) THEN
               IF (dft_control%sccs_control%core_fill) THEN
                  BLOCK
                     REAL(KIND=dp), DIMENSION(:), ALLOCATABLE           :: calpha, ccore
                     TYPE(pw_r3d_rs_type)                               :: v_minus_vsccs
                     CALL sccs_core_fill_coefficients(qs_env, calpha, ccore)
                     CALL auxbas_pw_pool%create_pw(v_minus_vsccs)
                     CALL pw_axpy(v_sccs_rspace, v_minus_vsccs, alpha=-1.0_dp, beta=0.0_dp)
                     CALL integrate_v_core_rspace(v_minus_vsccs, qs_env, calpha=calpha, ccore=ccore)
                     CALL auxbas_pw_pool%give_back_pw(v_minus_vsccs)
                     DEALLOCATE (calpha, ccore)
                  END BLOCK
               END IF
            END IF
         END IF

         IF (.NOT. do_hfx) THEN
            ! Initialize the Kohn-Sham matrix with the core Hamiltonian matrix
            ! (sets ks sparsity equal to matrix_h sparsity)
            DO ispin = 1, nspins
               DO img = 1, nimages
                  CALL dbcsr_get_info(ks_matrix(ispin, img)%matrix, name=name) ! keep the name
                  CALL dbcsr_copy(ks_matrix(ispin, img)%matrix, matrix_h(1, img)%matrix, name=name)
               END DO
            END DO
            ! imaginary part if required
            IF (qs_env%run_rtp) THEN
               IF (dft_control%rtp_control%velocity_gauge) THEN
                  CPASSERT(ASSOCIATED(matrix_h_im))
                  CPASSERT(ASSOCIATED(ks_matrix_im))
                  DO ispin = 1, nspins
                     DO img = 1, nimages
                        CALL dbcsr_get_info(ks_matrix_im(ispin, img)%matrix, name=name) ! keep the name
                        CALL dbcsr_copy(ks_matrix_im(ispin, img)%matrix, matrix_h_im(1, img)%matrix, name=name)
                     END DO
                  END DO
               END IF
            END IF
         END IF

         IF (use_virial .AND. calculate_forces) THEN
            pv_loc = virial%pv_virial
            pv_overlap_before = virial%pv_overlap
         END IF
         ! sum up potentials and integrate
         ! Pointing my_rho to the density matrix rho_ao
         my_rho => rho_ao

         IF (ALLOCATED(qs_env%projected_response)) THEN
            CALL projected_xc(qs_env, rho, xc_section, auxbas_pw_pool, v_rspace_new)
         END IF
         CALL sum_up_and_integrate(qs_env, ks_matrix, rho, my_rho, vppl_rspace, &
                                   v_rspace_new, v_rspace_new_aux_fit, v_tau_rspace, v_tau_rspace_aux_fit, &
                                   v_sic_rspace, v_spin_ddapc_rest_r, v_sccs_rspace, v_rspace_embed, &
                                   cdft_control, calculate_forces)
         CALL qs_upf_inverse_scf_add_paw(ks_env)

         IF (use_gauxc_matrix) THEN
            CALL get_qs_env(qs_env=qs_env, matrix_vxc_kp=matrix_vxc)
            CPASSERT(ASSOCIATED(matrix_vxc))
            DO ispin = 1, nspins
               DO img = 1, nimages
                  CALL dbcsr_add(ks_matrix(ispin, img)%matrix, matrix_vxc(ispin, img)%matrix, &
                                 1.0_dp, 1.0_dp)
               END DO
            END DO
         END IF

         IF (gapw .OR. gapw_xc) THEN
            IF (calculate_forces) THEN
               IF (gapw_xc) THEN
                  CALL get_qs_env(qs_env=qs_env, rho_xc=rho_struct)
               ELSE
                  CALL get_qs_env(qs_env=qs_env, rho=rho_struct)
               END IF
               NULLIFY (rho1)
               IF (dft_control%use_model_backend .AND. (gapw .OR. gapw_xc) .AND. &
                   .NOT. native_skala_evaluator) THEN
                  gauxc_model_none = .FALSE.
                  gauxc_section => get_gauxc_section(xc_section)
                  IF (ASSOCIATED(gauxc_section)) THEN
                     gauxc_model_none = gauxc_model_none_selected(gauxc_section)
                  END IF
                  IF (gauxc_model_none .AND. &
                      (gapw_xc .OR. gauxc_gapw_has_paw_pseudopotentials(qs_kind_set))) THEN
                     CALL accint_weight_force(qs_env, rho_struct, rho1, 0, xc_section, &
                                              model_info=model_info)
                  END IF
               ELSE
                  CALL accint_weight_force(qs_env, rho_struct, rho1, 0, xc_section, &
                                           model_info=model_info)
               END IF
               !
               IF (dft_control%do_admm) THEN
                  CALL get_qs_env(qs_env, admm_env=admm_env)
                  xc_section => admm_env%xc_section_aux
                  CALL get_admm_env(admm_env, rho_aux_fit=rho_struct)
                  CALL accint_weight_force(qs_env, rho_struct, rho1, 0, xc_section, force_scale=vscale)
               END IF
            END IF
         END IF

         IF (use_virial .AND. calculate_forces) THEN
            ! The USPP and PAW metric response is already counted in the overlap stress.
            virial%pv_ehartree = virial%pv_ehartree + (virial%pv_virial - pv_loc) - &
                                 (virial%pv_overlap - pv_overlap_before)
         END IF
         IF (dft_control%qs_control%do_kg) THEN
            CPASSERT(nimages == 1)
            ksmat => ks_matrix(:, 1)

            IF (use_virial .AND. calculate_forces) THEN
               pv_loc = virial%pv_virial
            END IF

            CALL kg_ekin_subset(qs_env, ksmat, ekin_mol, calculate_forces, do_kernel=.FALSE.)
            ! subtract kg corr from the total energy
            energy%exc = energy%exc - ekin_mol

            ! virial corrections
            IF (use_virial .AND. calculate_forces) THEN

               ! Integral contribution
               virial%pv_ehartree = virial%pv_ehartree + (virial%pv_virial - pv_loc)

               ! GGA contribution
               virial%pv_exc = virial%pv_exc + virial%pv_xc
               virial%pv_virial = virial%pv_virial + virial%pv_xc
               virial%pv_xc = 0.0_dp
            END IF
         END IF

      ELSE
         ! Atom-composite XC also creates potential buffers for energy-only calls.
         ! These calls skip sum_up_and_integrate, which normally returns the buffers.
         IF (ASSOCIATED(v_rspace_new)) THEN
            DO ispin = 1, SIZE(v_rspace_new)
               CALL auxbas_pw_pool%give_back_pw(v_rspace_new(ispin))
            END DO
            DEALLOCATE (v_rspace_new)
         END IF
         IF (ASSOCIATED(v_tau_rspace)) THEN
            DO ispin = 1, SIZE(v_tau_rspace)
               CALL auxbas_pw_pool%give_back_pw(v_tau_rspace(ispin))
            END DO
            DEALLOCATE (v_tau_rspace)
         END IF
         IF (do_hfx) THEN
            IF (.FALSE.) THEN
               CPWARN("KS matrix no longer correct. Check possible problems with property calculations!")
            END IF
         END IF
      END IF ! .NOT. just energy
      IF (dft_control%qs_control%ddapc_explicit_potential) THEN
         CALL auxbas_pw_pool%give_back_pw(v_spin_ddapc_rest_r)
         DEALLOCATE (v_spin_ddapc_rest_r)
      END IF

      IF (calculate_forces .AND. dft_control%qs_control%cdft) THEN
         IF (.NOT. cdft_control%transfer_pot) THEN
            DO iatom = 1, SIZE(cdft_control%group)
               CALL auxbas_pw_pool%give_back_pw(cdft_control%group(iatom)%weight)
               DEALLOCATE (cdft_control%group(iatom)%weight)
            END DO
            IF (cdft_control%atomic_charges) THEN
               DO iatom = 1, cdft_control%natoms
                  CALL auxbas_pw_pool%give_back_pw(cdft_control%charge(iatom))
               END DO
               DEALLOCATE (cdft_control%charge)
            END IF
            IF (cdft_control%type == outer_scf_becke_constraint .AND. &
                cdft_control%becke_control%cavity_confine) THEN
               IF (.NOT. ASSOCIATED(cdft_control%becke_control%cavity_mat)) THEN
                  CALL auxbas_pw_pool%give_back_pw(cdft_control%becke_control%cavity)
               ELSE
                  DEALLOCATE (cdft_control%becke_control%cavity_mat)
               END IF
            ELSE IF (cdft_control%type == outer_scf_hirshfeld_constraint) THEN
               IF (ASSOCIATED(cdft_control%hirshfeld_control%hirshfeld_env%fnorm)) THEN
                  CALL auxbas_pw_pool%give_back_pw(cdft_control%hirshfeld_control%hirshfeld_env%fnorm)
               END IF
            END IF
            IF (ASSOCIATED(cdft_control%charges_fragment)) DEALLOCATE (cdft_control%charges_fragment)
            cdft_control%save_pot = .FALSE.
            cdft_control%need_pot = .TRUE.
            cdft_control%external_control = .FALSE.
         END IF
      END IF

      IF (dft_control%do_sccs) THEN
         CALL auxbas_pw_pool%give_back_pw(v_sccs_rspace)
         DEALLOCATE (v_sccs_rspace)
      END IF

      IF (gapw) THEN
         IF (dft_control%apply_external_potential) THEN
            ! Integrals of the Hartree potential with g0_soft
            CALL qmmm_modify_hartree_pot(v_hartree=v_hartree_rspace, &
                                         v_qmmm=vee, scale=-1.0_dp)
         END IF
         CALL integrate_vhg0_rspace(qs_env, v_hartree_rspace, para_env, calculate_forces)
         ! Place Vh_1c_gg_integrals after integrate_vhg0_rspace for CNEO calculations
         ! because vhg0 integral is needed to build the complete nuclear equation
         CALL get_qs_env(qs_env, ecoul_1c=ecoul_1c, local_rho_set=local_rho_set)
         CALL Vh_1c_gg_integrals(qs_env, energy%hartree_1c, ecoul_1c, local_rho_set, para_env, tddft=.FALSE., &
                                 core_2nd=.FALSE.)
         ! CNEO quantum nuclear core energy (kinetic + Z*erfc(r)/r potential from classical nuclei)
         energy%core_cneo = 0.0_dp
         IF (ASSOCIATED(local_rho_set%rhoz_cneo_set)) THEN
            DO iatom = 1, SIZE(local_rho_set%rhoz_cneo_set)
               energy%core_cneo = energy%core_cneo + local_rho_set%rhoz_cneo_set(iatom)%e_core
            END DO
         END IF
      END IF

      IF (gapw .OR. gapw_xc) THEN
         ! Single atom contributions in the KS matrix ***
         CALL update_ks_atom(qs_env, ks_matrix, rho_ao, calculate_forces)
         IF (dft_control%do_admm) THEN
            !Single atom contribution to the AUX matrices
            !Note: also update ks_aux_fit matrix in case of rtp
            CALL admm_update_ks_atom(qs_env, calculate_forces)
         END IF
      END IF

      !Calculation of Mulliken restraint, if requested
      CALL qs_ks_mulliken_restraint(energy, dft_control, just_energy, para_env, &
                                    ks_matrix, matrix_s, rho, mulliken_order_p)

      ! Add DFT+U contribution, if requested
      IF (dft_control%dft_plus_u) THEN
         IF (just_energy) THEN
            CALL plus_u(qs_env=qs_env)
         ELSE
            CALL plus_u(qs_env=qs_env, matrix_h=ks_matrix)
         END IF
      ELSE
         energy%dft_plus_u = 0.0_dp
      END IF

      ! At this point the ks matrix should be up to date, filter it if requested
      DO ispin = 1, nspins
         DO img = 1, nimages
            CALL dbcsr_filter(ks_matrix(ispin, img)%matrix, &
                              dft_control%qs_control%eps_filter_matrix)
         END DO
      END DO

      !** merge the auxiliary KS matrix and the primary one
      IF (dft_control%do_admm_mo) THEN
         IF (qs_env%run_rtp) THEN
            CALL rtp_admm_merge_ks_matrix(qs_env)
         ELSE
            IF (.NOT. upf_charge_admm .AND. .NOT. (do_kpoints .AND. qs_upf_inverse_scf_active(ks_env))) THEN
               CALL admm_mo_merge_ks_matrix(qs_env)
            END IF
         END IF
      ELSE IF (dft_control%do_admm_dm) THEN
         CALL admm_dm_merge_ks_matrix(qs_env)
      END IF

      ! External field (nonperiodic case)
      CALL qs_efield_local_operator(qs_env, just_energy, calculate_forces)

      ! Right now we can compute the orbital derivative here, as it depends currently only on the available
      ! Kohn-Sham matrix. This might change in the future, in which case more pieces might need to be assembled
      ! from this routine, notice that this part of the calculation in not linear scaling
      ! right now this operation is only non-trivial because of occupation numbers and the restricted keyword
      IF (qs_env%requires_mo_derivs .AND. .NOT. just_energy .AND. .NOT. qs_env%run_rtp) THEN
         CALL get_qs_env(qs_env, mo_derivs=mo_derivs)
         CPASSERT(nimages == 1)
         ksmat => ks_matrix(:, 1)
         CALL calc_mo_derivatives(qs_env, ksmat, mo_derivs)
      END IF

      ! ADMM overlap forces
      IF (calculate_forces .AND. dft_control%do_admm .AND. .NOT. upf_density_projection) THEN
         IF (do_kpoints) THEN
            CALL calc_admm_ovlp_forces_kp(qs_env)
         ELSE
            CALL calc_admm_ovlp_forces(qs_env)
         END IF
      END IF

      ! deal with low spin roks
      CALL low_spin_roks(energy, qs_env, dft_control, do_hfx, just_energy, &
                         calculate_forces, auxbas_pw_pool)

      ! deal with sic on explicit orbitals
      CALL sic_explicit_orbitals(energy, qs_env, dft_control, poisson_env, just_energy, &
                                 calculate_forces, auxbas_pw_pool)

      ! Periodic external field
      CALL qs_efield_berry_phase(qs_env, just_energy, calculate_forces)

      ! adds s2_restraint energy and orbital derivatives
      CALL qs_ks_s2_restraint(dft_control, qs_env, matrix_s, &
                              energy, calculate_forces, just_energy)

      IF (do_ppl) THEN
         ! update core energy for grid based local pseudopotential
         ecore_ppl = 0._dp
         DO ispin = 1, nspins
            ecore_ppl = ecore_ppl + pw_integral_ab(vppl_rspace, rho_r(ispin))
         END DO
         energy%core = energy%core + ecore_ppl
      END IF

      IF (lrigpw) THEN
         ! update core energy for ppl_ri method
         CALL get_qs_env(qs_env, lri_env=lri_env, lri_density=lri_density)
         IF (lri_env%ppl_ri) THEN
            ecore_ppl = 0._dp
            DO ispin = 1, nspins
               lri_v_int => lri_density%lri_coefs(ispin)%lri_kinds
               CALL v_int_ppl_energy(qs_env, lri_v_int, ecore_ppl)
            END DO
            energy%core = energy%core + ecore_ppl
         END IF
      END IF

      ! Sum all energy terms to obtain the total energy
      IF (native_skala_restore_exc) THEN
         energy%total = native_skala_total_scf
         IF (abnormal_value(energy%total)) THEN
            CALL cp_abort(__LOCATION__, &
                          "SCF energy restored by native Skala is an abnormal value (NaN/Inf).")
         END IF
      ELSE
         CALL check_sum_energies(energy)
      END IF

      ! Print detailed energy
      IF (my_print) THEN
         CALL print_detailed_energy(qs_env, dft_control, input, energy, mulliken_order_p)
      END IF

      CALL timestop(handle)

   END SUBROUTINE qs_ks_build_kohn_sham_matrix

! **************************************************************************************************
!> \brief ...
!> \param rho_tot_gspace ...
!> \param qs_env ...
!> \param rho ...
!> \param skip_nuclear_density ...
! **************************************************************************************************
   SUBROUTINE calc_rho_tot_gspace(rho_tot_gspace, qs_env, rho, skip_nuclear_density)
      TYPE(pw_c1d_gs_type), INTENT(INOUT)                :: rho_tot_gspace
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(qs_rho_type), POINTER                         :: rho
      LOGICAL, INTENT(IN), OPTIONAL                      :: skip_nuclear_density

      INTEGER                                            :: ispin
      LOGICAL                                            :: my_skip
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(pw_c1d_gs_type), DIMENSION(:), POINTER        :: rho_g
      TYPE(pw_c1d_gs_type), POINTER                      :: rho0_s_gs, rho_core, rhoz_cneo_s_gs
      TYPE(qs_charges_type), POINTER                     :: qs_charges

      my_skip = .FALSE.
      IF (PRESENT(skip_nuclear_density)) my_skip = skip_nuclear_density

      CALL qs_rho_get(rho, rho_g=rho_g)
      CALL get_qs_env(qs_env=qs_env, dft_control=dft_control)

      IF (.NOT. my_skip) THEN
         NULLIFY (rho_core)
         CALL get_qs_env(qs_env=qs_env, rho_core=rho_core)
         IF (dft_control%qs_control%gapw) THEN
            NULLIFY (rho0_s_gs, rhoz_cneo_s_gs)
            CALL get_qs_env(qs_env=qs_env, rho0_s_gs=rho0_s_gs, rhoz_cneo_s_gs=rhoz_cneo_s_gs)
            CPASSERT(ASSOCIATED(rho0_s_gs))
            CALL pw_copy(rho0_s_gs, rho_tot_gspace)
            IF (ASSOCIATED(rhoz_cneo_s_gs)) THEN
               CALL pw_axpy(rhoz_cneo_s_gs, rho_tot_gspace)
            END IF
            IF (dft_control%qs_control%gapw_control%nopaw_as_gpw) THEN
               CALL pw_axpy(rho_core, rho_tot_gspace)
            END IF
         ELSE
            CALL pw_copy(rho_core, rho_tot_gspace)
         END IF
         DO ispin = 1, dft_control%nspins
            CALL pw_axpy(rho_g(ispin), rho_tot_gspace)
         END DO
         CALL get_qs_env(qs_env=qs_env, qs_charges=qs_charges)
         qs_charges%total_rho_gspace = pw_integrate_function(rho_tot_gspace, isign=-1)
      ELSE
         DO ispin = 1, dft_control%nspins
            CALL pw_axpy(rho_g(ispin), rho_tot_gspace)
         END DO
      END IF

   END SUBROUTINE calc_rho_tot_gspace

! **************************************************************************************************
!> \brief compute MO derivatives
!> \param qs_env the qs_env to update
!> \param ks_matrix ...
!> \param mo_derivs ...
!> \par History
!>      01.2014 created, transferred from qs_ks_build_kohn_sham_matrix in
!>      separate subroutine
!> \author Dorothea Golze
! **************************************************************************************************
   SUBROUTINE calc_mo_derivatives(qs_env, ks_matrix, mo_derivs)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: ks_matrix, mo_derivs

      INTEGER                                            :: ispin
      LOGICAL                                            :: uniform_occupation
      REAL(KIND=dp), DIMENSION(:), POINTER               :: occupation_numbers
      TYPE(cp_fm_type), POINTER                          :: mo_coeff
      TYPE(dbcsr_type)                                   :: mo_derivs2_tmp1, mo_derivs2_tmp2
      TYPE(dbcsr_type), POINTER                          :: mo_coeff_b
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mo_array

      NULLIFY (dft_control, mo_array, mo_coeff, mo_coeff_b, occupation_numbers)

      CALL get_qs_env(qs_env, &
                      dft_control=dft_control, &
                      mos=mo_array)

      DO ispin = 1, SIZE(mo_derivs)

         CALL get_mo_set(mo_set=mo_array(ispin), mo_coeff=mo_coeff, &
                         mo_coeff_b=mo_coeff_b, occupation_numbers=occupation_numbers)
         CALL dbcsr_multiply('n', 'n', 1.0_dp, ks_matrix(ispin)%matrix, mo_coeff_b, &
                             0.0_dp, mo_derivs(ispin)%matrix)

         IF (dft_control%restricted) THEN
            ! only the first mo_set are actual variables, but we still need both
            CPASSERT(ispin == 1)
            CPASSERT(SIZE(mo_array) == 2)
            ! use a temporary array with the same size as the first spin for the second spin

            ! uniform_occupation is needed for this case, otherwise we can not
            ! reconstruct things in ot, since we irreversibly sum
            CALL get_mo_set(mo_set=mo_array(1), uniform_occupation=uniform_occupation)
            CPASSERT(uniform_occupation)
            CALL get_mo_set(mo_set=mo_array(2), uniform_occupation=uniform_occupation)
            CPASSERT(uniform_occupation)

            ! The beta-spin might have fewer orbitals than alpa-spin...
            ! create temporary matrices with beta_nmo columns
            CALL get_mo_set(mo_set=mo_array(2), mo_coeff_b=mo_coeff_b)
            CALL dbcsr_create(mo_derivs2_tmp1, template=mo_coeff_b)

            ! calculate beta derivatives
            CALL dbcsr_multiply('n', 'n', 1.0_dp, ks_matrix(2)%matrix, mo_coeff_b, 0.0_dp, mo_derivs2_tmp1)

            ! create larger matrix with alpha_nmo columns
            CALL dbcsr_create(mo_derivs2_tmp2, template=mo_derivs(1)%matrix)
            CALL dbcsr_set(mo_derivs2_tmp2, 0.0_dp)

            ! copy into larger matrix, fills the first beta_nmo columns
            CALL dbcsr_copy_columns_hack(mo_derivs2_tmp2, mo_derivs2_tmp1, &
                                         mo_array(2)%nmo, 1, 1, &
                                         para_env=mo_array(1)%mo_coeff%matrix_struct%para_env, &
                                         blacs_env=mo_array(1)%mo_coeff%matrix_struct%context)

            ! add beta contribution to alpa mo_derivs
            CALL dbcsr_add(mo_derivs(1)%matrix, mo_derivs2_tmp2, 1.0_dp, 1.0_dp)
            CALL dbcsr_release(mo_derivs2_tmp1)
            CALL dbcsr_release(mo_derivs2_tmp2)
         END IF
      END DO

      IF (dft_control%do_admm_mo) THEN
         CALL calc_admm_mo_derivatives(qs_env, mo_derivs)
      END IF

   END SUBROUTINE calc_mo_derivatives

! **************************************************************************************************
!> \brief updates the Kohn Sham matrix of the given qs_env (facility method)
!> \param qs_env the qs_env to update
!> \param calculate_forces if true calculate the quantities needed
!>        to calculate the forces. Defaults to false.
!> \param just_energy if true updates the energies but not the
!>        ks matrix. Defaults to false
!> \param print_active ...
!> \par History
!>      4.2002 created [fawzi]
!>      8.2014 kpoints [JGH]
!>     10.2014 refractored [Ole Schuett]
!> \author Fawzi Mohamed
! **************************************************************************************************
   SUBROUTINE qs_ks_update_qs_env(qs_env, calculate_forces, just_energy, &
                                  print_active)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN), OPTIONAL                      :: calculate_forces, just_energy, &
                                                            print_active

      CHARACTER(LEN=*), PARAMETER :: routineN = 'qs_ks_update_qs_env'

      INTEGER                                            :: handle, unit_nr
      LOGICAL                                            :: c_forces, do_rebuild, energy_only, &
                                                            forces_up_to_date, potential_changed, &
                                                            rho_changed, s_mstruct_changed
      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      NULLIFY (ks_env)
      unit_nr = cp_logger_get_default_io_unit()

      c_forces = .FALSE.
      energy_only = .FALSE.
      IF (PRESENT(just_energy)) energy_only = just_energy
      IF (PRESENT(calculate_forces)) c_forces = calculate_forces

      IF (c_forces) THEN
         CALL timeset(routineN//'_forces', handle)
      ELSE
         CALL timeset(routineN, handle)
      END IF

      CPASSERT(ASSOCIATED(qs_env))

      CALL get_qs_env(qs_env, &
                      ks_env=ks_env, &
                      rho_changed=rho_changed, &
                      s_mstruct_changed=s_mstruct_changed, &
                      potential_changed=potential_changed, &
                      forces_up_to_date=forces_up_to_date)

      do_rebuild = .FALSE.
      do_rebuild = do_rebuild .OR. rho_changed
      do_rebuild = do_rebuild .OR. s_mstruct_changed
      do_rebuild = do_rebuild .OR. potential_changed
      do_rebuild = do_rebuild .OR. (c_forces .AND. .NOT. forces_up_to_date)

      IF (do_rebuild) THEN
         CALL evaluate_core_matrix_traces(qs_env)

         ! the ks matrix will be rebuilt so this is fine now
         CALL set_ks_env(ks_env, potential_changed=.FALSE.)

         CALL rebuild_ks_matrix(qs_env, &
                                calculate_forces=c_forces, &
                                just_energy=energy_only, &
                                print_active=print_active)

         IF (.NOT. energy_only) THEN
            CALL set_ks_env(ks_env, &
                            rho_changed=.FALSE., &
                            s_mstruct_changed=.FALSE., &
                            forces_up_to_date=forces_up_to_date .OR. c_forces)
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE qs_ks_update_qs_env

! **************************************************************************************************
!> \brief Calculates the traces of the core matrices and the density matrix.
!> \param qs_env ...
!> \param rho_ao_ext ...
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE evaluate_core_matrix_traces(qs_env, rho_ao_ext)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(dbcsr_p_type), DIMENSION(:, :), OPTIONAL, &
         POINTER                                         :: rho_ao_ext

      CHARACTER(LEN=*), PARAMETER :: routineN = 'evaluate_core_matrix_traces'

      INTEGER                                            :: handle
      LOGICAL                                            :: do_kpoints
      REAL(KIND=dp)                                      :: energy_core_im
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrixkp_h, matrixkp_t, rho_ao_kp
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL timeset(routineN, handle)
      NULLIFY (energy, rho, dft_control, rho_ao_kp, matrixkp_t, matrixkp_h)

      CALL get_qs_env(qs_env, &
                      rho=rho, ks_env=ks_env, do_kpoints=do_kpoints, &
                      energy=energy, &
                      dft_control=dft_control, &
                      kinetic_kp=matrixkp_t, &
                      matrix_h_kp=matrixkp_h)

      IF (qs_upf_inverse_scf_active(ks_env) .AND. do_kpoints) THEN
         CPASSERT(.NOT. PRESENT(rho_ao_ext))
         CALL qs_upf_inverse_scf_traces(ks_env, energy%core, energy%kinetic)
         CALL timestop(handle)
         RETURN
      END IF

      IF (PRESENT(rho_ao_ext)) THEN
         rho_ao_kp => rho_ao_ext
      ELSE
         CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
      END IF

      CALL calculate_ptrace(matrixkp_h, rho_ao_kp, energy%core, dft_control%nspins)

      ! kinetic energy
      IF (ASSOCIATED(matrixkp_t)) THEN
         CALL calculate_ptrace(matrixkp_t, rho_ao_kp, energy%kinetic, dft_control%nspins)
      END IF

      ! Add the imaginary part in the RTP case: Re Tr(P*H) = P_re.H_re + P_im.H_im
      IF (qs_env%run_rtp) THEN
         IF (dft_control%rtp_control%velocity_gauge) THEN
            CALL get_qs_env(qs_env, matrix_h_im_kp=matrixkp_h)
            CALL qs_rho_get(rho, rho_ao_im_kp=rho_ao_kp)
            CALL calculate_ptrace(matrixkp_h, rho_ao_kp, energy_core_im, dft_control%nspins)
            energy%core = energy%core + energy_core_im
         END IF
      END IF

      CALL timestop(handle)
   END SUBROUTINE evaluate_core_matrix_traces

! **************************************************************************************************
!> \brief Constructs a new Khon-Sham matrix
!> \param qs_env ...
!> \param calculate_forces ...
!> \param just_energy ...
!> \param print_active ...
!> \author Ole Schuett
! **************************************************************************************************
   SUBROUTINE rebuild_ks_matrix(qs_env, calculate_forces, just_energy, print_active)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: calculate_forces, just_energy
      LOGICAL, INTENT(IN), OPTIONAL                      :: print_active

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'rebuild_ks_matrix'

      INTEGER                                            :: handle
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(qs_scf_env_type), POINTER                     :: scf_env

      CALL timeset(routineN, handle)
      NULLIFY (dft_control, scf_env)

      CALL get_qs_env(qs_env, dft_control=dft_control, scf_env=scf_env)
      IF (.NOT. just_energy .AND. ASSOCIATED(scf_env)) scf_env%ot_ks_valid = .FALSE.

      IF (dft_control%qs_control%semi_empirical) THEN
         CALL build_se_fock_matrix(qs_env, &
                                   calculate_forces=calculate_forces, &
                                   just_energy=just_energy)

      ELSE IF (dft_control%qs_control%dftb) THEN
         CALL build_dftb_ks_matrix(qs_env, &
                                   calculate_forces=calculate_forces, &
                                   just_energy=just_energy)

      ELSE IF (dft_control%qs_control%xtb) THEN
         IF (dft_control%qs_control%xtb_control%do_tblite) THEN
            CALL build_tblite_ks_matrix(qs_env, &
                                        calculate_forces=calculate_forces, &
                                        just_energy=just_energy)
         ELSE
            CALL build_xtb_ks_matrix(qs_env, &
                                     calculate_forces=calculate_forces, &
                                     just_energy=just_energy)
         END IF
      ELSE
         CALL qs_ks_build_kohn_sham_matrix(qs_env, &
                                           calculate_forces=calculate_forces, &
                                           just_energy=just_energy, &
                                           print_active=print_active)
      END IF

      CALL timestop(handle)

   END SUBROUTINE rebuild_ks_matrix

! **************************************************************************************************
!> \brief Allocate ks_matrix if necessary, take current overlap matrix as template
!> \param qs_env ...
!> \param is_complex ...
!> \par History
!>    refactoring 04.03.2011 [MI]
!> \author
! **************************************************************************************************

   SUBROUTINE qs_ks_allocate_basics(qs_env, is_complex)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: is_complex

      CHARACTER(LEN=default_string_length)               :: headline
      INTEGER                                            :: ic, ispin, nimages, nspins
      LOGICAL                                            :: do_kpoints
      TYPE(dbcsr_nbl_pattern_type)                       :: pattern
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s_kp, matrixkp_im_ks, matrixkp_ks
      TYPE(dbcsr_type), POINTER                          :: refmatrix
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb
      TYPE(qs_ks_env_type), POINTER                      :: ks_env

      NULLIFY (dft_control, ks_env, matrix_s_kp, sab_orb, matrixkp_ks, refmatrix, matrixkp_im_ks, kpoints)

      CALL get_qs_env(qs_env, &
                      dft_control=dft_control, &
                      matrix_s_kp=matrix_s_kp, &
                      ks_env=ks_env, &
                      kpoints=kpoints, &
                      do_kpoints=do_kpoints, &
                      matrix_ks_kp=matrixkp_ks, &
                      matrix_ks_im_kp=matrixkp_im_ks)

      IF (do_kpoints) THEN
         CALL get_kpoint_info(kpoints, sab_nl=sab_orb)
      ELSE
         CALL get_qs_env(qs_env, sab_orb=sab_orb)
      END IF

      nspins = dft_control%nspins
      nimages = dft_control%nimages

      IF (.NOT. ASSOCIATED(matrixkp_ks)) THEN
         CALL dbcsr_allocate_matrix_set(matrixkp_ks, nspins, nimages)
         refmatrix => matrix_s_kp(1, 1)%matrix
         DO ispin = 1, nspins
            DO ic = 1, nimages
               IF (nspins > 1) THEN
                  IF (ispin == 1) THEN
                     headline = "KOHN-SHAM MATRIX FOR ALPHA SPIN"
                  ELSE
                     headline = "KOHN-SHAM MATRIX FOR BETA SPIN"
                  END IF
               ELSE
                  headline = "KOHN-SHAM MATRIX"
               END IF
               ALLOCATE (matrixkp_ks(ispin, ic)%matrix)
               CALL dbcsr_create(matrix=matrixkp_ks(ispin, ic)%matrix, template=refmatrix, &
                                 name=TRIM(headline), matrix_type=dbcsr_type_symmetric)
               CALL cp_dbcsr_alloc_block_from_nbl(matrixkp_ks(ispin, ic)%matrix, sab_orb, pattern)
            END DO
         END DO
         CALL set_ks_env(ks_env, matrix_ks_kp=matrixkp_ks)
      END IF

      IF (is_complex) THEN
         IF (.NOT. ASSOCIATED(matrixkp_im_ks)) THEN
            CPASSERT(nspins == SIZE(matrixkp_ks, 1))
            CPASSERT(nimages == SIZE(matrixkp_ks, 2))
            CALL dbcsr_allocate_matrix_set(matrixkp_im_ks, nspins, nimages)
            DO ispin = 1, nspins
               DO ic = 1, nimages
                  IF (nspins > 1) THEN
                     IF (ispin == 1) THEN
                        headline = "IMAGINARY KOHN-SHAM MATRIX FOR ALPHA SPIN"
                     ELSE
                        headline = "IMAGINARY KOHN-SHAM MATRIX FOR BETA SPIN"
                     END IF
                  ELSE
                     headline = "IMAGINARY KOHN-SHAM MATRIX"
                  END IF
                  ALLOCATE (matrixkp_im_ks(ispin, ic)%matrix)
                  refmatrix => matrixkp_ks(ispin, ic)%matrix  ! base on real part, but anti-symmetric
                  CALL dbcsr_create(matrix=matrixkp_im_ks(ispin, ic)%matrix, template=refmatrix, &
                                    name=TRIM(headline), matrix_type=dbcsr_type_antisymmetric)
                  CALL cp_dbcsr_alloc_block_from_nbl(matrixkp_im_ks(ispin, ic)%matrix, sab_orb, pattern)
               END DO
            END DO
            CALL set_ks_env(ks_env, matrix_ks_im_kp=matrixkp_im_ks)
         END IF
      END IF

   END SUBROUTINE qs_ks_allocate_basics

END MODULE qs_ks_methods
