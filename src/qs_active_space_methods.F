!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Determine active space Hamiltonian
!> \par History
!>      04.2016 created [JGH]
!> \author JGH
! **************************************************************************************************
MODULE qs_active_space_methods
   USE admm_types, ONLY: admm_type, &
                         get_admm_env, &
                         admm_env_release
   USE atomic_kind_types, ONLY: atomic_kind_type
   USE cell_types, ONLY: cell_type, plane_distance, use_perd_none, use_perd_xyz
   USE cell_methods, ONLY: init_cell, set_cell_param, write_cell_low
   USE cp_blacs_env, ONLY: cp_blacs_env_type, cp_blacs_env_create, cp_blacs_env_release, BLACS_GRID_SQUARE
   USE cp_control_types, ONLY: dft_control_type, qs_control_type
   USE cp_dbcsr_operations, ONLY: copy_dbcsr_to_local, &
                                  cp_dbcsr_plus_fm_fm_t, &
                                  cp_dbcsr_sm_fm_multiply, &
                                  dbcsr_allocate_matrix_set, &
                                  cp_dbcsr_m_by_n_from_template, copy_dbcsr_to_fm
   USE cp_dbcsr_output, ONLY: cp_dbcsr_write_sparse_matrix
   USE cp_files, ONLY: close_file, &
                       file_exists, &
                       open_file
   USE cp_fm_basic_linalg, ONLY: cp_fm_column_scale
   USE cp_fm_struct, ONLY: cp_fm_struct_create, &
                           cp_fm_struct_release, &
                           cp_fm_struct_type
   USE cp_fm_types, ONLY: &
      cp_fm_create, cp_fm_get_element, cp_fm_get_info, cp_fm_init_random, cp_fm_release, &
      cp_fm_set_all, cp_fm_set_element, cp_fm_to_fm, cp_fm_type, cp_fm_write_formatted
   USE cp_log_handling, ONLY: cp_get_default_logger, &
                              cp_logger_get_default_io_unit, &
                              cp_logger_type
   USE cp_output_handling, ONLY: &
      cp_p_file, cp_print_key_finished_output, cp_print_key_should_output, cp_print_key_unit_nr, &
      debug_print_level, high_print_level, low_print_level, medium_print_level, &
      silent_print_level
   USE cp_realspace_grid_cube, ONLY: cp_pw_to_cube
   USE cp_dbcsr_api, ONLY: &
      dbcsr_copy, dbcsr_p_type, dbcsr_type, dbcsr_release, &
      dbcsr_type_no_symmetry, dbcsr_create, dbcsr_set, dbcsr_multiply, dbcsr_iterator_next_block, &
      dbcsr_iterator_start, dbcsr_iterator_stop, dbcsr_iterator_blocks_left, &
      dbcsr_iterator_type, dbcsr_type_symmetric, dbcsr_get_occupation, dbcsr_get_info
   USE cp_dbcsr_csr, ONLY: dbcsr_csr_create, dbcsr_csr_type
   USE erf_complex, ONLY: erfz_fast
   USE group_dist_types, ONLY: get_group_dist, release_group_dist, group_dist_d1_type
   USE input_constants, ONLY: &
      avas_selection, iao_projection, casci_canonical, eri_method_full_gpw, eri_method_gpw_ht, eri_operator_coulomb, &
      eri_operator_erf, eri_operator_erfc, eri_operator_gaussian, eri_operator_yukawa, &
      eri_operator_trunc, eri_operator_lr_trunc, &
      fci_solver, manual_selection, mao_projection, no_solver, socket_solver, wannier_projection, &
      eri_poisson_analytic, eri_poisson_periodic, eri_poisson_mt, high_spin_roks, &
      ot_precond_full_single_inverse, ot_precond_solver_default
   USE kpoint_types, ONLY: get_kpoint_info, kpoint_type
   USE input_cp2k_as, ONLY: ao_export, ao_fock, ao_force
   USE input_section_types, ONLY: section_vals_get, section_vals_get_subs_vals, &
                                  section_vals_set_subs_vals, section_vals_type, &
                                  section_vals_val_get, &
                                  section_vals_val_set
   USE ISO_C_BINDING, ONLY: c_null_char
   USE kinds, ONLY: default_path_length, &
                    default_string_length, &
                    dp, &
                    int_8
   USE hfx_types, ONLY: hfx_create, hfx_release
   USE machine, ONLY: m_walltime, m_flush
   USE mathlib, ONLY: diamat_all
   USE mathconstants, ONLY: fourpi, twopi, pi, rootpi
   USE memory_utilities, ONLY: reallocate
   USE molden_utils, ONLY: write_mos_molden
   USE message_passing, ONLY: mp_comm_type, &
                              mp_para_env_type, &
                              mp_para_env_release
   USE mp2_gpw, ONLY: create_mat_munu, grep_rows_in_subgroups, build_dbcsr_from_rows
   USE mt_util, ONLY: MT0D
   USE parallel_gemm_api, ONLY: parallel_gemm
   USE particle_list_types, ONLY: particle_list_type
   USE particle_types, ONLY: particle_type
   USE physcon, ONLY: angstrom, bohr
   USE preconditioner, ONLY: make_preconditioner
   USE preconditioner_types, ONLY: destroy_preconditioner, &
                                   init_preconditioner, &
                                   preconditioner_type
   USE pw_env_methods, ONLY: pw_env_create, &
                             pw_env_rebuild
   USE pw_env_types, ONLY: pw_env_get, &
                           pw_env_release, &
                           pw_env_type
   USE pw_methods, ONLY: pw_integrate_function, &
                         pw_multiply, &
                         pw_multiply_with, &
                         pw_transfer, &
                         pw_zero, pw_integral_ab, pw_scale, &
                         pw_gauss_damp, pw_compl_gauss_damp
   USE pw_poisson_methods, ONLY: pw_poisson_rebuild, &
                                 pw_poisson_solve
   USE pw_poisson_types, ONLY: ANALYTIC0D, &
                               PERIODIC3D, &
                               greens_fn_type, &
                               pw_poisson_analytic, &
                               pw_poisson_periodic, &
                               pw_poisson_type
   USE pw_pool_types, ONLY: &
      pw_pool_type
   USE pw_types, ONLY: &
      pw_c1d_gs_type, &
      pw_r3d_rs_type
   USE qcschema, ONLY: qcschema_env_create, &
                       qcschema_env_release, &
                       qcschema_to_hdf5, &
                       qcschema_type
   USE qs_active_space_fci, ONLY: solve_active_space_fci, solve_fci_ensemble, release_fci_ensemble, fci_ensemble_type
   USE qs_active_space_types, ONLY: active_space_type, &
                                    create_active_space_type, &
                                    release_active_space_type, &
                                    csr_idx_from_combined, &
                                    csr_idx_to_combined, &
                                    eri_type, &
                                    eri_type_eri_element_func
   USE qs_active_space_mixing, ONLY: active_space_mixing_label, &
                                     initialize_active_space_mixing, &
                                     update_active_density
   USE qs_active_space_projection, ONLY: project_active_space
   USE qs_active_space_utils, ONLY: eri_to_array, &
                                    find_degenerate_splits, &
                                    subspace_matrix_to_array
   USE qs_collocate_density, ONLY: calculate_wavefunction, collocate_function
   USE qs_density_matrices, ONLY: calculate_density_matrix
   USE qs_energy_types, ONLY: qs_energy_type
   USE qs_environment_types, ONLY: get_qs_env, &
                                   qs_environment_type, &
                                   set_qs_env
   USE qs_integrate_potential, ONLY: integrate_v_rspace
   USE qs_kind_types, ONLY: qs_kind_type
   USE qs_ks_methods, ONLY: qs_ks_update_qs_env, qs_ks_build_kohn_sham_matrix, &
                            evaluate_core_matrix_traces
   USE qs_ks_types, ONLY: qs_ks_did_change, &
                          qs_ks_env_type, set_ks_env
   USE qs_mo_io, ONLY: write_mo_set_to_output_unit
   USE qs_mo_methods, ONLY: calculate_orbital_fock_elements, &
                            calculate_subspace_eigenvalues, &
                            make_mo_set_canonical
   USE qs_mo_types, ONLY: allocate_mo_set, &
                          deallocate_mo_set, &
                          get_mo_set, &
                          init_mo_set, &
                          mo_set_type
   USE qs_neighbor_list_types, ONLY: neighbor_list_set_p_type, release_neighbor_list_sets
   USE qs_ot_eigensolver, ONLY: ot_eigensolver
   USE qs_rho_methods, ONLY: qs_rho_update_rho
   USE qs_rho_types, ONLY: qs_rho_get, &
                           qs_rho_type
   USE qs_subsys_types, ONLY: qs_subsys_get, &
                              qs_subsys_type
   USE qs_scf_post_scf, ONLY: qs_scf_compute_properties
   USE scf_control_types, ONLY: scf_control_type
#ifndef __NO_SOCKETS
   USE sockets_interface, ONLY: accept_socket, &
                                close_socket, &
                                listen_socket, &
                                open_bind_socket, &
                                readbuffer, &
                                remove_socket_file, &
                                writebuffer
#endif
   USE task_list_methods, ONLY: generate_qs_task_list
   USE task_list_types, ONLY: allocate_task_list, &
                              deallocate_task_list, &
                              task_list_type
   USE util, ONLY: get_limit
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_active_space_methods'

   PUBLIC :: active_space_main, ao_response
   CHARACTER(LEN=*), PARAMETER :: ao_fmt = "(4(ES26.17E3,1X))"

   TYPE, EXTENDS(eri_type_eri_element_func) :: eri_fcidump_print
      INTEGER :: unit_nr = -1, bra_start = -1, ket_start = -1
      INTEGER :: nalpha = 0, nbeta = 0
      REAL(KIND=dp) :: determinant_energy = 0.0_dp
   CONTAINS
      PROCEDURE :: func => eri_fcidump_print_func
   END TYPE eri_fcidump_print

   TYPE, EXTENDS(eri_type_eri_element_func) :: eri_fcidump_checksum
      INTEGER :: bra_start = 0, ket_start = 0
      REAL(KIND=dp) :: checksum = 0.0_dp
   CONTAINS
      PROCEDURE, PASS :: set => eri_fcidump_set
      PROCEDURE :: func => eri_fcidump_checksum_func
   END TYPE eri_fcidump_checksum

CONTAINS

! **************************************************************************************************
!> \brief Sets the starting indices of the bra and ket.
!> \param this object reference
!> \param bra_start starting index of the bra
!> \param ket_start starting index of the ket
! **************************************************************************************************
   SUBROUTINE eri_fcidump_set(this, bra_start, ket_start)
      CLASS(eri_fcidump_checksum)                        :: this
      INTEGER, INTENT(IN)                                :: bra_start, ket_start

      this%bra_start = bra_start
      this%ket_start = ket_start
   END SUBROUTINE eri_fcidump_set

! **************************************************************************************************
!> \brief Main method for determining the active space Hamiltonian
!> \param qs_env ...
! **************************************************************************************************
   SUBROUTINE active_space_main(qs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'active_space_main'

      CHARACTER(LEN=default_path_length)                 :: qcschema_filename
      CHARACTER(LEN=default_string_length)               :: basis_type, kp_scheme
      INTEGER :: as_solver, eri_method, eri_operator, eri_print, group_size, handle, i, isp, &
         ispin, iw, j, jm, m, max_orb_ind, mselect, n1, n2, nao, nel, nelec_active, &
         nelec_inactive, nelec_total, nkp, nmo, nmo_active, nmo_available, nmo_inactive, &
         nmo_inactive_remaining, nmo_occ, nmo_virtual, nn1, nn2, nrow_global, nspins
      INTEGER, DIMENSION(:), POINTER                     :: invals
      LOGICAL :: do_ddapc, do_kpoints, ensemble, ex_omega, ex_operator, ex_perd, ex_rcut, &
         explicit, stop_after_print, store_wfn, use_real_wfn
      REAL(KIND=dp) :: eri_eps_filter, eri_eps_grid, eri_eps_int, eri_gpw_cutoff, eri_op_omega, &
         eri_rcut, eri_rel_cutoff, fel, focc, max_offdiag, maxocc, nze_percentage
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eigenvalues
      REAL(KIND=dp), DIMENSION(:), POINTER               :: evals_virtual
      TYPE(active_space_type), POINTER                   :: active_space_env
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_blacs_env_type), POINTER                   :: context
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct_tmp
      TYPE(cp_fm_type)                                   :: mo_virtual
      TYPE(cp_fm_type), ALLOCATABLE, TARGET              :: projected(:)
      TYPE(cp_fm_type), POINTER                          :: fm_target_active, fm_target_inactive, &
                                                            fmat, mo_coeff, mo_ref, mo_target
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_csr_type), POINTER                      :: eri_mat
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: ks_matrix, rho_ao, s_matrix
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: ks_matrix_kp, rho_ao_kp, s_matrix_kp
      TYPE(dbcsr_type), POINTER                          :: denmat
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mo_set_type), POINTER                         :: mo_set, mo_set_active, mo_set_inactive
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(preconditioner_type), POINTER                 :: local_preconditioner
      TYPE(qcschema_type)                                :: qcschema_env
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(scf_control_type), POINTER                    :: scf_control
      TYPE(section_vals_type), POINTER                   :: adiabatic_rescaling, as_input, &
                                                            hfx_section, input, print_orb, &
                                                            xc_section

      !--------------------------------------------------------------------------------------------!

      CALL get_qs_env(qs_env, input=input)
      as_input => section_vals_get_subs_vals(input, "DFT%ACTIVE_SPACE")
      CALL section_vals_get(as_input, explicit=explicit)
      IF (.NOT. explicit) RETURN
      CALL timeset(routineN, handle)

      logger => cp_get_default_logger()
      iw = cp_logger_get_default_io_unit(logger)

      IF (iw > 0) THEN
         WRITE (iw, '(/,T2,A)') &
            '!-----------------------------------------------------------------------------!'
         WRITE (iw, '(T26,A)') "Active Space Embedding Module"
         WRITE (iw, '(T2,A)') &
            '!-----------------------------------------------------------------------------!'
      END IF

      ! k-points?
      NULLIFY (kpoints)
      CALL get_qs_env(qs_env, do_kpoints=do_kpoints, dft_control=dft_control, kpoints=kpoints)
      IF (do_kpoints) THEN
         IF (.NOT. ASSOCIATED(kpoints)) THEN
            CALL cp_abort(__LOCATION__, "Missing Gamma-point environment for active space module")
         END IF
         CALL get_kpoint_info(kpoints, kp_scheme=kp_scheme, nkp=nkp, use_real_wfn=use_real_wfn)
         IF (TRIM(kp_scheme) /= "GAMMA" .OR. nkp /= 1 .OR. .NOT. use_real_wfn) THEN
            CALL cp_abort(__LOCATION__, &
                          "Only Gamma-point DFT%KPOINTS are supported in the active space module")
         END IF
         IF (.NOT. ASSOCIATED(kpoints%kp_env)) THEN
            CALL cp_abort(__LOCATION__, "Missing Gamma-point environment for active space module")
         END IF
         IF (.NOT. ASSOCIATED(kpoints%kp_env(1)%mos)) THEN
            CALL cp_abort(__LOCATION__, "Missing Gamma-point MOs for active space module")
         END IF
      END IF

      ! adiabatic rescaling?
      adiabatic_rescaling => section_vals_get_subs_vals(input, "DFT%XC%ADIABATIC_RESCALING")
      CALL section_vals_get(adiabatic_rescaling, explicit=explicit)
      IF (explicit) THEN
         CALL cp_abort(__LOCATION__, "Adiabatic rescaling not supported in active space module")
      END IF

      ! Setup the possible usage of DDAPC charges
      do_ddapc = dft_control%qs_control%ddapc_restraint .OR. &
                 qs_env%cp_ddapc_ewald%do_decoupling .OR. &
                 qs_env%cp_ddapc_ewald%do_qmmm_periodic_decpl .OR. &
                 qs_env%cp_ddapc_ewald%do_solvation
      IF (do_ddapc) THEN
         CALL cp_abort(__LOCATION__, "DDAPC charges are not supported in the active space module")
      END IF
      IF (dft_control%do_sccs) THEN
         CALL cp_abort(__LOCATION__, "SCCS is not supported in the active space module")
      END IF
      IF (dft_control%correct_surf_dip) THEN
         IF (dft_control%surf_dip_correct_switch) THEN
            CALL cp_abort(__LOCATION__, "Surface dipole correction not supported in the AS module")
         END IF
      END IF
      IF (dft_control%smeagol_control%smeagol_enabled) THEN
         CALL cp_abort(__LOCATION__, "SMEAGOL is not supported in the active space module")
      END IF
      IF (dft_control%qs_control%do_kg) THEN
         CALL cp_abort(__LOCATION__, "KG correction not supported in the active space module")
      END IF

      NULLIFY (active_space_env)
      CALL create_active_space_type(active_space_env)
      active_space_env%energy_total = 0.0_dp
      active_space_env%energy_ref = 0.0_dp
      active_space_env%energy_inactive = 0.0_dp
      active_space_env%energy_active = 0.0_dp

      ! input options

      CALL section_vals_val_get(as_input, "EPS_FCI", r_val=active_space_env%eps_fci)
      IF (.NOT. (active_space_env%eps_fci > 0.0_dp)) THEN
         CPABORT("ACTIVE_SPACE%EPS_FCI must be positive.")
      END IF

      ! figure out what needs to be printed/stored
      IF (BTEST(cp_print_key_should_output(logger%iter_info, as_input, "FCIDUMP"), cp_p_file)) THEN
         active_space_env%fcidump = .TRUE.
      END IF

      CALL section_vals_val_get(as_input, "QCSCHEMA", c_val=qcschema_filename, explicit=explicit)
      IF (explicit) THEN
         active_space_env%qcschema = .TRUE.
         active_space_env%qcschema_filename = qcschema_filename
      END IF

      CALL section_vals_val_get(as_input, "ORBITAL_SELECTION", i_val=mselect)
      SELECT CASE (mselect)
      CASE (avas_selection, wannier_projection, mao_projection, iao_projection)
         IF (do_kpoints) CPABORT("Omit KPOINTS for projection-based orbital selection.")
         CALL project_active_space(qs_env, as_input, mselect, iw, projected, nelec_active, nmo_active)
      CASE DEFAULT
         CALL section_vals_val_get(as_input, "ACTIVE_ELECTRONS", i_val=nelec_active)
         CALL section_vals_val_get(as_input, "ACTIVE_ORBITALS", explicit=explicit, i_val=nmo_active)
         IF (.NOT. explicit) CPABORT("Number of Active Orbitals has to be specified.")
      END SELECT
      CALL get_qs_env(qs_env, nelectron_total=nelec_total)

      IF (nelec_active <= 0) CPABORT("Specify a positive number of active electrons.")
      IF (nelec_active > nelec_total) CPABORT("More active electrons than total electrons.")

      nelec_inactive = nelec_total - nelec_active
      IF (MOD(nelec_inactive, 2) /= 0) THEN
         CPABORT("The remaining number of inactive electrons has to be even.")
      END IF

      IF (iw > 0) THEN
         WRITE (iw, '(T3,A,T70,I10)') "Total number of electrons", nelec_total
         WRITE (iw, '(T3,A,T70,I10)') "Number of inactive electrons", nelec_inactive
         WRITE (iw, '(T3,A,T70,I10)') "Number of active electrons", nelec_active
      END IF

      CALL get_qs_env(qs_env, dft_control=dft_control)
      nspins = dft_control%nspins

      active_space_env%nelec_active = nelec_active
      active_space_env%nelec_inactive = nelec_inactive
      active_space_env%nelec_total = nelec_total
      active_space_env%nspins = nspins
      active_space_env%multiplicity = dft_control%multiplicity
      active_space_env%restricted_orbitals = dft_control%roks

      ! define the active/inactive space orbitals
      active_space_env%nmo_active = nmo_active
      ! this is safe because nelec_inactive is always even
      nmo_inactive = nelec_inactive/2
      active_space_env%nmo_inactive = nmo_inactive

      CALL section_vals_val_get(as_input, "AS_SOLVER", i_val=as_solver)
      CALL section_vals_val_get(as_input, "FCI_ENSEMBLE", l_val=ensemble)
      IF (ensemble) THEN
         IF (as_solver /= fci_solver) THEN
            CPABORT("FCI_ENSEMBLE requires AS_SOLVER FCI.")
         END IF
         ASSOCIATE (ms2 => active_space_env%multiplicity - 1)
            IF (dft_control%roks .AND. (nspins /= 2 .OR. ms2 <= 0)) THEN
               CPABORT("FCI_ENSEMBLE supports only high-spin ROKS.")
            END IF
            IF ((nspins == 1 .AND. ms2 /= 0) .OR. ms2 < 0 .OR. ms2 > nelec_active .OR. &
                MOD(nelec_active + ms2, 2) /= 0 .OR. nelec_active + ms2 > 2*nmo_active .OR. &
                nelec_active <= 0 .OR. nelec_active >= 2*nmo_active .OR. nmo_active < 2) THEN
               CALL cp_abort(__LOCATION__, &
                             "FCI_ENSEMBLE: incompatible active electron count, orbital count or multiplicity.")
            END IF
         END ASSOCIATE
         CALL section_vals_val_get(as_input, "SCF_EMBEDDING", l_val=active_space_env%do_scf_embedding)
         IF (.NOT. active_space_env%do_scf_embedding) THEN
            CPABORT("FCI_ENSEMBLE requires SCF_EMBEDDING T.")
         END IF
      END IF
      CALL initialize_active_space_mixing(active_space_env, as_input)

      IF (iw > 0) THEN
         SELECT CASE (mselect)
         CASE DEFAULT
            CPABORT("Unknown orbital selection method")
         CASE (casci_canonical)
            WRITE (iw, '(/,T3,A)') &
               "Active space orbitals selected using energy ordered canonical orbitals"
         CASE (avas_selection)
            WRITE (iw, '(/,T3,A)') "Atomic valence active space (AVAS)"
         CASE (iao_projection)
            WRITE (iw, '(/,T3,A)') "Active space selected using intrinsic atomic orbitals (IAO)"
         CASE (wannier_projection)
            WRITE (iw, '(/,T3,A)') &
               "Active space orbitals selected using projected Wannier orbitals"
         CASE (mao_projection)
            WRITE (iw, '(/,T3,A)') &
               "Active space orbitals selected using modified atomic orbitals (MAO)"
         CASE (manual_selection)
            WRITE (iw, '(/,T3,A)') &
               "Active space orbitals selected manually"
         END SELECT

         WRITE (iw, '(T3,A,T70,I10)') "Number of inactive orbitals", nmo_inactive
         WRITE (iw, '(T3,A,T70,I10)') "Number of active orbitals", nmo_active
      END IF

      ! generate orbitals
      SELECT CASE (mselect)
      CASE DEFAULT
         CPABORT("Unknown orbital selection method")
      CASE (casci_canonical, avas_selection, wannier_projection, mao_projection, iao_projection)
         IF (do_kpoints) THEN
            mos => kpoints%kp_env(1)%mos(:)
         ELSE
            CALL get_qs_env(qs_env, mos=mos)
         END IF

         ! total number of occupied orbitals, i.e. inactive plus active MOs
         nmo_occ = nmo_inactive + nmo_active

         ! set inactive orbital indices, these are trivially 1...nmo_inactive
         ALLOCATE (active_space_env%inactive_orbitals(nmo_inactive, nspins))
         DO ispin = 1, nspins
            DO i = 1, nmo_inactive
               active_space_env%inactive_orbitals(i, ispin) = i
            END DO
         END DO

         ! set active orbital indices, these are shifted by nmo_inactive
         ALLOCATE (active_space_env%active_orbitals(nmo_active, nspins))
         DO ispin = 1, nspins
            DO i = 1, nmo_active
               active_space_env%active_orbitals(i, ispin) = nmo_inactive + i
            END DO
         END DO

         ! allocate and initialize inactive and active mo coefficients.
         ! These are stored in a data structure for the full occupied space:
         ! for inactive mos, the active subset is set to zero, vice versa for the active mos
         ! TODO: allocate data structures only for the eaxct number MOs
         maxocc = 2.0_dp
         IF (nspins > 1) maxocc = 1.0_dp
         ALLOCATE (active_space_env%mos_active(nspins))
         ALLOCATE (active_space_env%mos_inactive(nspins))
         DO ispin = 1, nspins
            CALL get_mo_set(mos(ispin), mo_coeff=mo_ref, nao=nao)
            CALL cp_fm_get_info(mo_ref, context=context, para_env=para_env, nrow_global=nrow_global)
            ! the right number of active electrons per spin channel is initialized further down
            CALL allocate_mo_set(active_space_env%mos_active(ispin), nao, nmo_occ, 0, 0.0_dp, maxocc, 0.0_dp)
            CALL cp_fm_struct_create(fm_struct_tmp, para_env=para_env, context=context, &
                                     nrow_global=nrow_global, ncol_global=nmo_occ)
            CALL init_mo_set(active_space_env%mos_active(ispin), fm_struct=fm_struct_tmp, name="Active Space MO")
            CALL cp_fm_struct_release(fm_struct_tmp)
            IF (nspins == 2) THEN
               nel = nelec_inactive/2
            ELSE
               nel = nelec_inactive
            END IF
            CALL allocate_mo_set(active_space_env%mos_inactive(ispin), nao, nmo_occ, nel, &
                                 REAL(nel, KIND=dp), maxocc, 0.0_dp)
            CALL cp_fm_struct_create(fm_struct_tmp, para_env=para_env, context=context, &
                                     nrow_global=nrow_global, ncol_global=nmo_occ)
            CALL init_mo_set(active_space_env%mos_inactive(ispin), fm_struct=fm_struct_tmp, name="Inactive Space MO")
            CALL cp_fm_struct_release(fm_struct_tmp)
         END DO

         ! create canonical orbitals
         CALL get_qs_env(qs_env, scf_control=scf_control)
         IF (dft_control%roks .AND. scf_control%roks_scheme /= high_spin_roks) THEN
            CALL cp_abort(__LOCATION__, &
                          "Only high-spin ROKS is supported for ACTIVE_SPACE FCI; "// &
                          "general ROKS MO definitions are not implemented.")
         ELSE
            IF (dft_control%do_admm) THEN
               IF (dft_control%do_admm_mo) THEN
                  CPABORT("ADMM currently possible only with purification none_dm")
               END IF
            END IF

            ALLOCATE (eigenvalues(nmo_occ, nspins))
            eigenvalues = 0.0_dp
            IF (do_kpoints) THEN
               CALL get_qs_env(qs_env, matrix_ks_kp=ks_matrix_kp, matrix_s_kp=s_matrix_kp, &
                               scf_control=scf_control)
               ks_matrix => ks_matrix_kp(:, 1)
               s_matrix => s_matrix_kp(:, 1)
            ELSE
               CALL get_qs_env(qs_env, matrix_ks=ks_matrix, matrix_s=s_matrix, scf_control=scf_control)
            END IF

            ! calculate virtual MOs and copy inactive and active orbitals
            IF (iw > 0 .AND. .NOT. ALLOCATED(projected)) WRITE (iw, '(/,T3,A)') "Calculating virtual MOs..."
            DO ispin = 1, nspins
               IF (ALLOCATED(projected)) THEN
                  mo_ref => projected(ispin)
                  nmo_available = nmo_occ
               ELSE
                  ! the selection needs canonical SCF orbitals (e.g. not after OT)
                  CALL ensure_canonical_orbitals(qs_env, mos(ispin), ks_matrix(ispin)%matrix, ispin, &
                                                 .FALSE., do_kpoints, iw)
                  ! nmo_available is the number of MOs available from the SCF calculation:
                  ! this is at least the number of occupied orbitals in the SCF, plus
                  ! any number of added MOs (virtuals) requested in the SCF section
                  CALL get_mo_set(mos(ispin), mo_coeff=mo_ref, nmo=nmo_available)

                  ! calculate how many extra MOs we still have to compute
                  nmo_virtual = nmo_occ - nmo_available
                  nmo_virtual = MAX(nmo_virtual, 0)

                  NULLIFY (evals_virtual)
                  ALLOCATE (evals_virtual(nmo_virtual))

                  CALL cp_fm_get_info(mo_ref, context=context, para_env=para_env, &
                                      nrow_global=nrow_global)

                  CALL cp_fm_struct_create(fm_struct_tmp, para_env=para_env, context=context, &
                                           nrow_global=nrow_global, ncol_global=nmo_virtual)
                  CALL cp_fm_create(mo_virtual, fm_struct_tmp, name="virtual")
                  CALL cp_fm_struct_release(fm_struct_tmp)
                  CALL cp_fm_init_random(mo_virtual, nmo_virtual)

                  ! compute missing virtual MOs
                  CALL virtual_orbital_preconditioner(local_preconditioner, mos(ispin), ks_matrix(ispin)%matrix, &
                                                      s_matrix(1)%matrix, nmo_virtual, para_env, context)
                  CALL ot_eigensolver(matrix_h=ks_matrix(ispin)%matrix, matrix_s=s_matrix(1)%matrix, &
                                      matrix_c_fm=mo_virtual, matrix_orthogonal_space_fm=mo_ref, &
                                      eps_gradient=scf_control%eps_lumos, &
                                      preconditioner=local_preconditioner, &
                                      iter_max=scf_control%max_iter_lumos, &
                                      size_ortho_space=nmo_available)
                  IF (ASSOCIATED(local_preconditioner)) THEN
                     CALL destroy_preconditioner(local_preconditioner)
                     DEALLOCATE (local_preconditioner)
                  END IF

                  ! get the eigenvalues
                  CALL calculate_subspace_eigenvalues(mo_virtual, ks_matrix(ispin)%matrix, evals_virtual)
               END IF

               ! Diagonal Fock elements in the selected basis
               CALL calculate_orbital_fock_elements(mo_ref, ks_matrix(ispin)%matrix, &
                                                    eigenvalues(:, ispin), max_offdiag)

               ! copy inactive orbitals
               mo_set => active_space_env%mos_inactive(ispin)
               CALL get_mo_set(mo_set, mo_coeff=mo_target)
               DO i = 1, SIZE(active_space_env%inactive_orbitals, 1)
                  m = active_space_env%inactive_orbitals(i, ispin)
                  CALL cp_fm_to_fm(mo_ref, mo_target, 1, m, m)
                  mo_set%eigenvalues(m) = eigenvalues(m, ispin)
                  IF (nspins > 1) THEN
                     mo_set%occupation_numbers(m) = 1.0_dp
                  ELSE
                     mo_set%occupation_numbers(m) = 2.0_dp
                  END IF
               END DO

               ! copy active orbitals
               mo_set => active_space_env%mos_active(ispin)
               CALL get_mo_set(mo_set, mo_coeff=mo_target)
               ! for mult > 1, put the polarized electrons in the alpha channel
               IF (nspins == 2) THEN
                  IF (ispin == 1) THEN
                     nel = (nelec_active + active_space_env%multiplicity - 1)/2
                  ELSE
                     nel = (nelec_active - active_space_env%multiplicity + 1)/2
                  END IF
               ELSE
                  nel = nelec_active
               END IF
               mo_set%nelectron = nel
               mo_set%n_el_f = REAL(nel, KIND=dp)
               DO i = 1, nmo_active
                  m = active_space_env%active_orbitals(i, ispin)
                  IF (m > nmo_available) THEN
                     CALL cp_fm_to_fm(mo_virtual, mo_target, 1, m - nmo_available, m)
                     eigenvalues(m, ispin) = evals_virtual(m - nmo_available)
                     mo_set%occupation_numbers(m) = 0.0_dp
                  ELSE
                     CALL cp_fm_to_fm(mo_ref, mo_target, 1, m, m)
                     IF (ALLOCATED(projected)) THEN
                        mo_set%occupation_numbers(m) = MERGE(maxocc, 0.0_dp, (i - 1)*NINT(maxocc) < nel)
                     ELSE
                        mo_set%occupation_numbers(m) = mos(ispin)%occupation_numbers(m)
                     END IF
                  END IF
                  mo_set%eigenvalues(m) = eigenvalues(m, ispin)
               END DO
               ! Release
               IF (.NOT. ALLOCATED(projected)) THEN
                  DEALLOCATE (evals_virtual)
                  CALL cp_fm_release(mo_virtual)
               END IF
            END DO

            IF (iw > 0) THEN
               DO ispin = 1, nspins
                  WRITE (iw, '(/,T3,A,I3,T66,A)') MERGE("Projected", "Canonical", ALLOCATED(projected))// &
                     " Orbital Selection for spin", ispin, "[atomic units]"
                  DO i = 1, nmo_inactive, 4
                     jm = MIN(3, nmo_inactive - i)
                     WRITE (iw, '(T3,4(F14.6,A5))') (eigenvalues(i + j, ispin), " [I]", j=0, jm)
                  END DO
                  DO i = nmo_inactive + 1, nmo_inactive + nmo_active, 4
                     jm = MIN(3, nmo_inactive + nmo_active - i)
                     WRITE (iw, '(T3,4(F14.6,A5))') (eigenvalues(i + j, ispin), " [A]", j=0, jm)
                  END DO
                  IF (ALLOCATED(projected)) THEN
                     WRITE (iw, '(/,T3,A,I3)') "Active orbital indices in the projected basis for spin", ispin
                  ELSE
                     WRITE (iw, '(/,T3,A,I3)') "Active Orbital Indices for spin", ispin
                  END IF
                  DO i = 1, SIZE(active_space_env%active_orbitals, 1), 4
                     jm = MIN(3, SIZE(active_space_env%active_orbitals, 1) - i)
                     WRITE (iw, '(T3,4(I4))') (active_space_env%active_orbitals(i + j, ispin), j=0, jm)
                  END DO
               END DO
            END IF
            DEALLOCATE (eigenvalues)
         END IF

      CASE (manual_selection)
         ! create canonical orbitals
         IF (dft_control%roks) THEN
            CALL cp_abort(__LOCATION__, &
                          "Manual ACTIVE_SPACE orbital selection is not supported for ROKS; "// &
                          "use canonical high-spin ROKS.")
         ELSE
            IF (dft_control%do_admm) THEN
               ! For admm_mo, the auxiliary density is computed from the MOs, which never change
               ! in the rs-dft embedding, therefore the energy is wrong as the LR HFX never changes.
               ! For admm_dm, the auxiliary density is computed from the density matrix, which is
               ! updated at each iteration and therefore works.
               IF (dft_control%do_admm_mo) THEN
                  CPABORT("ADMM currently possible only with purification none_dm")
               END IF
            END IF

            CALL section_vals_val_get(as_input, "ACTIVE_ORBITAL_INDICES", explicit=explicit, i_vals=invals)
            IF (.NOT. explicit) THEN
               CALL cp_abort(__LOCATION__, "Manual orbital selection requires to explicitly "// &
                             "set the active orbital indices via ACTIVE_ORBITAL_INDICES")
            END IF

            IF (nspins == 1) THEN
               CPASSERT(SIZE(invals) == nmo_active)
            ELSE
               CPASSERT(SIZE(invals) == 2*nmo_active)
            END IF
            ALLOCATE (active_space_env%inactive_orbitals(nmo_inactive, nspins))
            ALLOCATE (active_space_env%active_orbitals(nmo_active, nspins))

            DO ispin = 1, nspins
               DO i = 1, nmo_active
                  active_space_env%active_orbitals(i, ispin) = invals(i + (ispin - 1)*nmo_active)
               END DO
            END DO

            IF (do_kpoints) THEN
               mos => kpoints%kp_env(1)%mos(:)
            ELSE
               CALL get_qs_env(qs_env, mos=mos)
            END IF

            ! include MOs up to the largest index in the list
            max_orb_ind = MAXVAL(invals)
            maxocc = 2.0_dp
            IF (nspins > 1) maxocc = 1.0_dp
            ALLOCATE (active_space_env%mos_active(nspins))
            ALLOCATE (active_space_env%mos_inactive(nspins))
            DO ispin = 1, nspins
               ! init active orbitals
               CALL get_mo_set(mos(ispin), mo_coeff=mo_ref, nao=nao)
               CALL cp_fm_get_info(mo_ref, context=context, para_env=para_env, nrow_global=nrow_global)
               CALL allocate_mo_set(active_space_env%mos_active(ispin), nao, max_orb_ind, 0, 0.0_dp, maxocc, 0.0_dp)
               CALL cp_fm_struct_create(fm_struct_tmp, para_env=para_env, context=context, &
                                        nrow_global=nrow_global, ncol_global=max_orb_ind)
               CALL init_mo_set(active_space_env%mos_active(ispin), fm_struct=fm_struct_tmp, name="Active Space MO")
               CALL cp_fm_struct_release(fm_struct_tmp)

               ! init inactive orbitals
               IF (nspins == 2) THEN
                  nel = nelec_inactive/2
               ELSE
                  nel = nelec_inactive
               END IF
               CALL allocate_mo_set(active_space_env%mos_inactive(ispin), nao, max_orb_ind, nel, REAL(nel, KIND=dp), maxocc, 0.0_dp)
               CALL cp_fm_struct_create(fm_struct_tmp, para_env=para_env, context=context, &
                                        nrow_global=nrow_global, ncol_global=max_orb_ind)
               CALL init_mo_set(active_space_env%mos_inactive(ispin), fm_struct=fm_struct_tmp, name="Inactive Space MO")
               ! small hack: set the correct inactive occupations down below
               active_space_env%mos_inactive(ispin)%occupation_numbers = 0.0_dp
               CALL cp_fm_struct_release(fm_struct_tmp)
            END DO

            ALLOCATE (eigenvalues(max_orb_ind, nspins))
            eigenvalues = 0.0_dp
            IF (do_kpoints) THEN
               CALL get_qs_env(qs_env, matrix_ks_kp=ks_matrix_kp, matrix_s_kp=s_matrix_kp, &
                               scf_control=scf_control)
               ks_matrix => ks_matrix_kp(:, 1)
               s_matrix => s_matrix_kp(:, 1)
            ELSE
               CALL get_qs_env(qs_env, matrix_ks=ks_matrix, matrix_s=s_matrix, scf_control=scf_control)
            END IF

            ! calculate virtual MOs and copy inactive and active orbitals
            IF (iw > 0) THEN
               WRITE (iw, '(/,T3,A)') "Calculating virtual MOs..."
            END IF
            DO ispin = 1, nspins
               ! the orbital indices refer to canonical SCF orbitals (e.g. not after OT)
               CALL ensure_canonical_orbitals(qs_env, mos(ispin), ks_matrix(ispin)%matrix, ispin, &
                                              .TRUE., do_kpoints, iw)
               CALL get_mo_set(mos(ispin), mo_coeff=mo_ref, nmo=nmo_available)
               nmo_virtual = max_orb_ind - nmo_available
               nmo_virtual = MAX(nmo_virtual, 0)

               NULLIFY (evals_virtual)
               ALLOCATE (evals_virtual(nmo_virtual))

               CALL cp_fm_get_info(mo_ref, context=context, para_env=para_env, &
                                   nrow_global=nrow_global)

               CALL cp_fm_struct_create(fm_struct_tmp, para_env=para_env, context=context, &
                                        nrow_global=nrow_global, ncol_global=nmo_virtual)
               CALL cp_fm_create(mo_virtual, fm_struct_tmp, name="virtual")
               CALL cp_fm_struct_release(fm_struct_tmp)
               CALL cp_fm_init_random(mo_virtual, nmo_virtual)

               CALL virtual_orbital_preconditioner(local_preconditioner, mos(ispin), ks_matrix(ispin)%matrix, &
                                                   s_matrix(1)%matrix, nmo_virtual, para_env, context)
               CALL ot_eigensolver(matrix_h=ks_matrix(ispin)%matrix, matrix_s=s_matrix(1)%matrix, &
                                   matrix_c_fm=mo_virtual, matrix_orthogonal_space_fm=mo_ref, &
                                   eps_gradient=scf_control%eps_lumos, &
                                   preconditioner=local_preconditioner, &
                                   iter_max=scf_control%max_iter_lumos, &
                                   size_ortho_space=nmo_available)
               IF (ASSOCIATED(local_preconditioner)) THEN
                  CALL destroy_preconditioner(local_preconditioner)
                  DEALLOCATE (local_preconditioner)
               END IF

               CALL calculate_subspace_eigenvalues(mo_virtual, ks_matrix(ispin)%matrix, &
                                                   evals_virtual)

               ! orbital energies <i|F|i> of the SCF orbitals, which are used unchanged
               CALL calculate_orbital_fock_elements(mo_ref, ks_matrix(ispin)%matrix, &
                                                    eigenvalues(:, ispin), max_offdiag)

               mo_set_active => active_space_env%mos_active(ispin)
               CALL get_mo_set(mo_set_active, mo_coeff=fm_target_active)
               mo_set_inactive => active_space_env%mos_inactive(ispin)
               CALL get_mo_set(mo_set_inactive, mo_coeff=fm_target_inactive)

               ! copy orbitals
               nmo_inactive_remaining = nmo_inactive
               DO i = 1, max_orb_ind
                  ! case for i being an active orbital
                  IF (ANY(active_space_env%active_orbitals(:, ispin) == i)) THEN
                     IF (i > nmo_available) THEN
                        CALL cp_fm_to_fm(mo_virtual, fm_target_active, 1, i - nmo_available, i)
                        eigenvalues(i, ispin) = evals_virtual(i - nmo_available)
                        mo_set_active%occupation_numbers(i) = 0.0_dp
                     ELSE
                        CALL cp_fm_to_fm(mo_ref, fm_target_active, 1, i, i)
                        mo_set_active%occupation_numbers(i) = mos(ispin)%occupation_numbers(i)
                     END IF
                     mo_set_active%eigenvalues(i) = eigenvalues(i, ispin)
                     ! if it was not an active orbital, check whether it is an inactive orbital
                  ELSE IF (nmo_inactive_remaining > 0) THEN
                     CALL cp_fm_to_fm(mo_ref, fm_target_inactive, 1, i, i)
                     ! store on the fly the mapping of inactive orbitals
                     active_space_env%inactive_orbitals(nmo_inactive - nmo_inactive_remaining + 1, ispin) = i
                     mo_set_inactive%eigenvalues(i) = eigenvalues(i, ispin)
                     mo_set_inactive%occupation_numbers(i) = mos(ispin)%occupation_numbers(i)
                     ! hack: set homo and lumo manually
                     IF (nmo_inactive_remaining == 1) THEN
                        mo_set_inactive%homo = i
                        mo_set_inactive%lfomo = i + 1
                     END IF
                     nmo_inactive_remaining = nmo_inactive_remaining - 1
                  ELSE
                     CYCLE
                  END IF
               END DO

               ! Release
               DEALLOCATE (evals_virtual)
               CALL cp_fm_release(mo_virtual)
            END DO

            IF (iw > 0) THEN
               DO ispin = 1, nspins
                  WRITE (iw, '(/,T3,A,I3,T66,A)') "Orbital Energies and Selection for spin", ispin, "[atomic units]"

                  DO i = 1, max_orb_ind, 4
                     jm = MIN(3, max_orb_ind - i)
                     WRITE (iw, '(T4)', advance="no")
                     DO j = 0, jm
                        IF (ANY(active_space_env%active_orbitals(:, ispin) == i + j)) THEN
                           WRITE (iw, '(T3,F12.6,A5)', advance="no") eigenvalues(i + j, ispin), " [A]"
                        ELSE IF (ANY(active_space_env%inactive_orbitals(:, ispin) == i + j)) THEN
                           WRITE (iw, '(T3,F12.6,A5)', advance="no") eigenvalues(i + j, ispin), " [I]"
                        ELSE
                           WRITE (iw, '(T3,F12.6,A5)', advance="no") eigenvalues(i + j, ispin), " [V]"
                        END IF
                     END DO
                     WRITE (iw, *)
                  END DO
                  WRITE (iw, '(/,T3,A,I3)') "Active Orbital Indices for spin", ispin
                  DO i = 1, SIZE(active_space_env%active_orbitals, 1), 4
                     jm = MIN(3, SIZE(active_space_env%active_orbitals, 1) - i)
                     WRITE (iw, '(T3,4(I4))') (active_space_env%active_orbitals(i + j, ispin), j=0, jm)
                  END DO
               END DO
            END IF
            DEALLOCATE (eigenvalues)
         END IF

      END SELECT

      IF (ALLOCATED(projected)) THEN
         CALL cp_fm_release(projected)
      ELSE
         CALL check_active_space_degeneracy(active_space_env, mos)
      END IF

      ! Print orbitals on Cube files
      print_orb => section_vals_get_subs_vals(as_input, "PRINT_ORBITAL_CUBES")
      CALL section_vals_get(print_orb, explicit=explicit)
      CALL section_vals_val_get(print_orb, "STOP_AFTER_CUBES", l_val=stop_after_print)
      IF (explicit) THEN
         !
         CALL print_orbital_cubes(print_orb, qs_env, active_space_env%mos_active)
         !
         IF (stop_after_print) THEN

            IF (iw > 0) THEN
               WRITE (iw, '(/,T2,A)') &
                  '!----------------- Early End of Active Space Interface -----------------------!'
            END IF

            CALL release_active_space_type(active_space_env)
            CALL timestop(handle)

            RETURN
         END IF
      END IF

      ! calculate inactive density matrix
      CALL get_qs_env(qs_env, rho=rho)
      IF (do_kpoints) THEN
         CALL qs_rho_get(rho, rho_ao_kp=rho_ao_kp)
         rho_ao => rho_ao_kp(:, 1)
      ELSE
         CALL qs_rho_get(rho, rho_ao=rho_ao)
      END IF
      CPASSERT(ASSOCIATED(rho_ao))
      CALL dbcsr_allocate_matrix_set(active_space_env%pmat_inactive, nspins)
      DO ispin = 1, nspins
         ALLOCATE (denmat)
         CALL dbcsr_copy(denmat, rho_ao(ispin)%matrix)
         mo_set => active_space_env%mos_inactive(ispin)
         CALL calculate_density_matrix(mo_set, denmat)
         active_space_env%pmat_inactive(ispin)%matrix => denmat
      END DO

      ! read in ERI parameters
      CALL section_vals_val_get(as_input, "ERI%METHOD", i_val=eri_method)
      active_space_env%eri%method = eri_method
      CALL section_vals_val_get(as_input, "ERI%OPERATOR", i_val=eri_operator, explicit=ex_operator)
      active_space_env%eri%operator = eri_operator
      CALL section_vals_val_get(as_input, "ERI%OMEGA", r_val=eri_op_omega, explicit=ex_omega)
      active_space_env%eri%omega = eri_op_omega
      CALL section_vals_val_get(as_input, "ERI%CUTOFF_RADIUS", r_val=eri_rcut, explicit=ex_rcut)
      active_space_env%eri%cutoff_radius = eri_rcut  ! this is already converted to bohr!
      CALL section_vals_val_get(as_input, "ERI%PERIODICITY", i_vals=invals, explicit=ex_perd)
      CALL section_vals_val_get(as_input, "ERI%EPS_INTEGRAL", r_val=eri_eps_int)
      active_space_env%eri%eps_integral = eri_eps_int
      ! if eri periodicity is explicitly set, we use it, otherwise we use the cell periodicity
      IF (ex_perd) THEN
         IF (SIZE(invals) == 1) THEN
            active_space_env%eri%periodicity(1:3) = invals(1)
         ELSE
            active_space_env%eri%periodicity(1:3) = invals(1:3)
         END IF
      ELSE
         CALL get_qs_env(qs_env, cell=cell)
         active_space_env%eri%periodicity(1:3) = cell%perd(1:3)
      END IF
      IF (iw > 0) THEN
         WRITE (iw, '(/,T3,A)') "Calculation of Electron Repulsion Integrals"

         SELECT CASE (eri_method)
         CASE (eri_method_full_gpw)
            WRITE (iw, '(T3,A,T50,A)') "Integration method", "GPW Fourier transform over MOs"
         CASE (eri_method_gpw_ht)
            WRITE (iw, '(T3,A,T44,A)') "Integration method", "Half transformed integrals from GPW"
         CASE DEFAULT
            CPABORT("Unknown ERI method")
         END SELECT

         SELECT CASE (eri_operator)
         CASE (eri_operator_coulomb)
            WRITE (iw, '(T3,A,T73,A)') "ERI operator", "Coulomb"

         CASE (eri_operator_yukawa)
            WRITE (iw, '(T3,A,T74,A)') "ERI operator", "Yukawa"
            IF (.NOT. ex_omega) CALL cp_abort(__LOCATION__, &
                                              "Yukawa operator requires OMEGA to be explicitly set")
            WRITE (iw, '(T3,A,T66,F14.3)') "ERI operator parameter OMEGA", eri_op_omega

         CASE (eri_operator_erf)
            WRITE (iw, '(T3,A,T63,A)') "ERI operator", "Longrange Coulomb"
            IF (.NOT. ex_omega) CALL cp_abort(__LOCATION__, &
                                              "Longrange operator requires OMEGA to be explicitly set")
            WRITE (iw, '(T3,A,T66,F14.3)') "ERI operator parameter OMEGA", eri_op_omega

         CASE (eri_operator_erfc)
            WRITE (iw, '(T3,A,T62,A)') "ERI operator", "Shortrange Coulomb"
            IF (.NOT. ex_omega) CALL cp_abort(__LOCATION__, &
                                              "Shortrange operator requires OMEGA to be explicitly set")
            WRITE (iw, '(T3,A,T66,F14.3)') "ERI operator parameter OMEGA", eri_op_omega

         CASE (eri_operator_trunc)
            WRITE (iw, '(T3,A,T63,A)') "ERI operator", "Truncated Coulomb"
            IF (.NOT. ex_rcut) CALL cp_abort(__LOCATION__, &
                                             "Cutoff radius not specified for trunc. Coulomb operator")
            WRITE (iw, '(T3,A,T66,F14.3)') "ERI operator cutoff radius (au)", eri_rcut

         CASE (eri_operator_lr_trunc)
            WRITE (iw, '(T3,A,T53,A)') "ERI operator", "Longrange truncated Coulomb"
            IF (.NOT. ex_rcut) CALL cp_abort(__LOCATION__, &
                                             "Cutoff radius not specified for trunc. longrange operator")
            WRITE (iw, '(T3,A,T66,F14.3)') "ERI operator cutoff radius (au)", eri_rcut
            IF (.NOT. ex_omega) CALL cp_abort(__LOCATION__, &
                                              "LR truncated operator requires OMEGA to be explicitly set")
            WRITE (iw, '(T3,A,T66,F14.3)') "ERI operator parameter OMEGA", eri_op_omega
            IF (eri_op_omega < 0.01_dp) THEN
               CPABORT("LR truncated operator requires OMEGA >= 0.01 to be stable")
            END IF

         CASE DEFAULT
            CPABORT("Unknown ERI operator")

         END SELECT

         WRITE (iw, '(T3,A,T68,E12.4)') "Accuracy of ERIs", eri_eps_int
         WRITE (iw, '(T3,A,T71,3I3)') "Periodicity", active_space_env%eri%periodicity(1:3)

         ! TODO: should be moved after ERI calculation, as it depends on screening
         IF (nspins < 2) THEN
            WRITE (iw, '(T3,A,T68,I12)') "Total Number of ERI", (nmo_active**4)/8
         ELSE
            WRITE (iw, '(T3,A,T68,I12)') "Total Number of ERI (aa|aa)", (nmo_active**4)/8
            WRITE (iw, '(T3,A,T68,I12)') "Total Number of ERI (bb|bb)", (nmo_active**4)/8
            WRITE (iw, '(T3,A,T68,I12)') "Total Number of ERI (aa|bb)", (nmo_active**4)/4
         END IF
      END IF

      ! allocate container for integrals (CSR matrix)
      CALL get_qs_env(qs_env, para_env=para_env)
      m = (nspins*(nspins + 1))/2
      ! With ROHF/ROKS, we need ERIs from only a single set of orbitals
      IF (dft_control%roks) m = 1
      ALLOCATE (active_space_env%eri%eri(m))
      DO i = 1, m
         CALL get_mo_set(active_space_env%mos_active(1), nmo=nmo)
         ALLOCATE (active_space_env%eri%eri(i)%csr_mat)
         eri_mat => active_space_env%eri%eri(i)%csr_mat
         IF (i == 1) THEN
            n1 = nmo
            n2 = nmo
         ELSE IF (i == 2) THEN
            n1 = nmo
            n2 = nmo
         ELSE
            n1 = nmo
            n2 = nmo
         END IF
         nn1 = (n1*(n1 + 1))/2
         nn2 = (n2*(n2 + 1))/2
         CALL dbcsr_csr_create(eri_mat, nn1, nn2, 0_int_8, 0, 0, para_env%get_handle())
         active_space_env%eri%norb = nmo
      END DO

      SELECT CASE (eri_method)
      CASE (eri_method_full_gpw, eri_method_gpw_ht)
         CALL section_vals_val_get(as_input, "ERI_GPW%EPS_GRID", r_val=eri_eps_grid)
         active_space_env%eri%eri_gpw%eps_grid = eri_eps_grid
         CALL section_vals_val_get(as_input, "ERI_GPW%EPS_FILTER", r_val=eri_eps_filter)
         active_space_env%eri%eri_gpw%eps_filter = eri_eps_filter
         CALL section_vals_val_get(as_input, "ERI_GPW%CUTOFF", r_val=eri_gpw_cutoff)
         active_space_env%eri%eri_gpw%cutoff = eri_gpw_cutoff
         CALL section_vals_val_get(as_input, "ERI_GPW%REL_CUTOFF", r_val=eri_rel_cutoff)
         active_space_env%eri%eri_gpw%rel_cutoff = eri_rel_cutoff
         CALL section_vals_val_get(as_input, "ERI_GPW%PRINT_LEVEL", i_val=eri_print)
         active_space_env%eri%eri_gpw%print_level = eri_print
         CALL section_vals_val_get(as_input, "ERI_GPW%STORE_WFN", l_val=store_wfn)
         active_space_env%eri%eri_gpw%store_wfn = store_wfn
         CALL section_vals_val_get(as_input, "ERI_GPW%GROUP_SIZE", i_val=group_size)
         active_space_env%eri%eri_gpw%group_size = group_size
         ! Always redo Poisson solver for now
         active_space_env%eri%eri_gpw%redo_poisson = .TRUE.
         ! active_space_env%eri%eri_gpw%redo_poisson = (ex_operator .OR. ex_perd)
         IF (iw > 0) THEN
            WRITE (iw, '(/,T2,A,T71,F10.1)') "ERI_GPW| Energy cutoff [Ry]", eri_gpw_cutoff
            WRITE (iw, '(T2,A,T71,F10.1)') "ERI_GPW| Relative energy cutoff [Ry]", eri_rel_cutoff
         END IF
         !
         CALL calculate_eri_gpw(active_space_env%mos_active, active_space_env%active_orbitals, active_space_env%eri, qs_env, iw, &
                                dft_control%roks)
         !
      CASE DEFAULT
         CPABORT("Unknown ERI method")
      END SELECT
      IF (iw > 0) THEN
         DO isp = 1, SIZE(active_space_env%eri%eri)
            eri_mat => active_space_env%eri%eri(isp)%csr_mat
            nze_percentage = 100.0_dp*(REAL(eri_mat%nze_total, KIND=dp) &
                                       /REAL(eri_mat%nrows_total, KIND=dp))/REAL(eri_mat%ncols_total, KIND=dp)
            WRITE (iw, '(/,T2,A,I2,T30,A,T68,I12)') "ERI_GPW| Spinmatrix:", isp, &
               "Number of  CSR non-zero elements:", eri_mat%nze_total
            WRITE (iw, '(T2,A,I2,T30,A,T68,F12.4)') "ERI_GPW| Spinmatrix:", isp, &
               "Percentage CSR non-zero elements:", nze_percentage
            WRITE (iw, '(T2,A,I2,T30,A,T68,I12)') "ERI_GPW| Spinmatrix:", isp, &
               "nrows_total", eri_mat%nrows_total
            WRITE (iw, '(T2,A,I2,T30,A,T68,I12)') "ERI_GPW| Spinmatrix:", isp, &
               "ncols_total", eri_mat%ncols_total
            WRITE (iw, '(T2,A,I2,T30,A,T68,I12)') "ERI_GPW| Spinmatrix:", isp, &
               "nrows_local", eri_mat%nrows_local
         END DO
         CALL m_flush(iw)
      END IF
      CALL para_env%sync()

      ! set the reference active space density matrix
      nspins = active_space_env%nspins
      ALLOCATE (active_space_env%p_active(nspins))
      DO isp = 1, nspins
         mo_set => active_space_env%mos_active(isp)
         CALL get_mo_set(mo_set, mo_coeff=mo_coeff, nmo=nmo)
         CALL create_subspace_matrix(mo_coeff, active_space_env%p_active(isp), nmo)
      END DO
      focc = 2.0_dp
      IF (nspins == 2) focc = 1.0_dp
      DO isp = 1, nspins
         fmat => active_space_env%p_active(isp)
         CALL cp_fm_set_all(fmat, alpha=0.0_dp)
         IF (nspins == 2) THEN
            IF (isp == 1) THEN
               nel = (active_space_env%nelec_active + active_space_env%multiplicity - 1)/2
            ELSE
               nel = (active_space_env%nelec_active - active_space_env%multiplicity + 1)/2
            END IF
         ELSE
            nel = active_space_env%nelec_active
         END IF
         DO i = 1, nmo_active
            m = active_space_env%active_orbitals(i, isp)
            fel = MIN(focc, REAL(nel, KIND=dp))
            CALL cp_fm_set_element(fmat, m, m, fel)
            nel = nel - NINT(fel)
            nel = MAX(nel, 0)
         END DO
      END DO

      ! compute alpha-beta overlap matrix in case of spin-polarized calculation
      CALL calculate_spin_pol_overlap(active_space_env%mos_active, qs_env, active_space_env)

      ! figure out if we have a new xc section for the AS
      xc_section => section_vals_get_subs_vals(input, "DFT%ACTIVE_SPACE%XC")
      explicit = .FALSE.
      IF (ASSOCIATED(xc_section)) CALL section_vals_get(xc_section, explicit=explicit)

      ! rebuild KS matrix if needed
      IF (explicit) THEN
         ! release the hfx data if it was part of the SCF functional
         IF (ASSOCIATED(qs_env%x_data)) CALL hfx_release(qs_env%x_data)
         ! also release the admm environment in case we are using admm
         IF (ASSOCIATED(qs_env%admm_env)) CALL admm_env_release(qs_env%admm_env)

         CALL get_qs_env(qs_env, atomic_kind_set=atomic_kind_set, qs_kind_set=qs_kind_set, &
                         particle_set=particle_set, cell=cell, ks_env=ks_env)
         IF (dft_control%do_admm) THEN
            basis_type = 'AUX_FIT'
         ELSE
            basis_type = 'ORB'
         END IF
         hfx_section => section_vals_get_subs_vals(xc_section, "HF")
         CALL hfx_create(qs_env%x_data, para_env, hfx_section, atomic_kind_set, &
                         qs_kind_set, particle_set, dft_control, cell, orb_basis=basis_type, &
                         nelectron_total=nelec_total)

         qs_env%requires_matrix_vxc = .TRUE.  ! needs to be set only once

         ! a bit of a hack: this forces a new re-init of HFX
         CALL set_ks_env(ks_env, s_mstruct_changed=.TRUE.)
         CALL qs_ks_build_kohn_sham_matrix(qs_env, calculate_forces=.FALSE., &
                                           just_energy=.FALSE., &
                                           ext_xc_section=xc_section)
         ! we need to reset it to false
         CALL set_ks_env(ks_env, s_mstruct_changed=.FALSE.)
      ELSE
         xc_section => section_vals_get_subs_vals(input, "DFT%XC")
      END IF
      ! set the xc_section
      active_space_env%xc_section => xc_section

      CALL get_qs_env(qs_env, energy=energy)
      ! transform KS/Fock, Vxc and Hcore to AS MO basis
      CALL calculate_operators(active_space_env%mos_active, qs_env, active_space_env)
      ! set the reference energy in the active space
      active_space_env%energy_ref = energy%total
      ! calculate inactive energy and embedding potential
      CALL subspace_fock_matrix(active_space_env, dft_control%roks)

      ! associate the active space environment with the qs environment
      CALL set_qs_env(qs_env, active_space=active_space_env)

      ! Perform the embedding calculation when an active-space solver is specified
      SELECT CASE (as_solver)
      CASE (no_solver)
         IF (iw > 0) THEN
            WRITE (iw, '(/,T3,A)') "No active space solver specified, skipping embedding calculation"
            CALL m_flush(iw)
         END IF
         CALL para_env%sync()
      CASE (socket_solver)
         CALL rsdft_embedding(qs_env, active_space_env, as_input)
         CALL qs_scf_compute_properties(qs_env, wf_type="MC-DFT", do_mp2=.FALSE.)
      CASE (fci_solver)
         CALL local_fci_embedding(qs_env, active_space_env, as_input)
         CALL qs_scf_compute_properties(qs_env, wf_type="MC-DFT", do_mp2=.FALSE.)
      CASE DEFAULT
         CPABORT("Unknown active space solver")
      END SELECT

      ! Output a FCIDUMP file if requested
      IF (active_space_env%fcidump) THEN
         CALL fcidump(active_space_env, as_input, dft_control%roks, &
                      dft_control%roks .AND. mselect /= manual_selection .AND. as_solver == no_solver)
      END IF

      ! Output the inactive and active orbitals in FCIDUMP order as a Molden file if requested
      IF (BTEST(cp_print_key_should_output(logger%iter_info, as_input, "MOLDEN"), cp_p_file)) THEN
         CALL write_active_space_molden(qs_env, active_space_env, as_input)
      END IF

      ! Output a QCSchema file if requested
      IF (active_space_env%qcschema) THEN
         CALL qcschema_env_create(qcschema_env, qs_env)
         IF (para_env%is_source()) THEN
            CALL qcschema_to_hdf5(qcschema_env, active_space_env%qcschema_filename)
         END IF
         CALL qcschema_env_release(qcschema_env)
      END IF

      IF (iw > 0) THEN
         WRITE (iw, '(/,T2,A)') &
            '!-------------------- End of Active Space Interface --------------------------!'
         CALL m_flush(iw)
      END IF
      CALL para_env%sync()

      CALL timestop(handle)

   END SUBROUTINE active_space_main

! **************************************************************************************************
!> \brief Export the reference or evaluate nonstationary AO response terms after SCF.
!> \param qs_env Quickstep environment
!> \param calc_forces Whether the caller will evaluate forces
! **************************************************************************************************
   SUBROUTINE ao_response(qs_env, calc_forces)
      USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite, ieee_quiet_nan, ieee_value
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: calc_forces

      CHARACTER(LEN=default_path_length)                 :: input_file, output_file
      CHARACTER(LEN=default_string_length)               :: tag
      INTEGER                                            :: i, ios, iu, iw, k, m, n, ns, ou, task, &
                                                            method, op, selection, dims(2)
      INTEGER, DIMENSION(:), POINTER                     :: sizes
      LOGICAL                                            :: active, enabled, grid, has_input, &
                                                            has_output, ionode, kpoints
      REAL(dp)                                           :: electrons
      REAL(dp), ALLOCATABLE                              :: a(:, :), overlap(:, :)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: f, p, s, w
      TYPE(dft_control_type), POINTER                    :: control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(section_vals_type), POINTER                   :: section, as_input

      section => section_vals_get_subs_vals(qs_env%input, "DFT%AO_RESPONSE")
      CALL section_vals_get(section, explicit=enabled)
      IF (.NOT. enabled) RETURN
      CALL get_qs_env(qs_env, para_env=para_env, rho=rho, matrix_s=s, matrix_ks=f, &
                      dft_control=control, do_kpoints=kpoints, cell=cell)
      CALL section_vals_val_get(section, "TASK", i_val=task)
      CALL section_vals_val_get(section, "INPUT_FILE_NAME", c_val=input_file, explicit=has_input)
      CALL section_vals_val_get(section, "OUTPUT_FILE_NAME", c_val=output_file, explicit=has_output)
      CALL section_vals_val_get(section, "GRID_FILE_NAME", explicit=grid)
      as_input => section_vals_get_subs_vals(qs_env%input, "DFT%ACTIVE_SPACE")
      CALL section_vals_get(as_input, explicit=active)
      IF (.NOT. qs_env%single_point_run .OR. (calc_forces .NEQV. (task == ao_force))) THEN
         CALL cp_abort(__LOCATION__, &
                       "AO_RESPONSE needs ENERGY for EXPORT or FOCK and ENERGY_FORCE for FORCE")
      END IF
      IF (kpoints .OR. ANY(cell%perd /= 0) .OR. .NOT. (control%qs_control%gpw .OR. control%qs_control%gapw)) THEN
         CALL cp_abort(__LOCATION__, &
                       "AO_RESPONSE requires a nonperiodic GPW or GAPW reference without KPOINTS")
      END IF
      IF (.NOT. has_output .OR. (has_input .NEQV. (task /= ao_export))) THEN
         CALL cp_abort(__LOCATION__, &
                       "Specify OUTPUT_FILE_NAME for all tasks and INPUT_FILE_NAME only for FOCK or FORCE")
      END IF
      IF (task /= ao_export .AND. active) THEN
         CALL cp_abort(__LOCATION__, &
                       "Remove ACTIVE_SPACE for fixed-density probes")
      END IF
      IF (grid) THEN
         IF (.NOT. active .OR. para_env%num_pe /= 1) THEN
            CALL cp_abort(__LOCATION__, &
                          "Grid export requires ACTIVE_SPACE and one MPI rank")
         END IF
         CALL section_vals_val_get(as_input, "ERI%METHOD", i_val=method)
         CALL section_vals_val_get(as_input, "ERI%OPERATOR", i_val=op)
         CALL section_vals_val_get(as_input, "ORBITAL_SELECTION", i_val=selection)
         IF (method /= eri_method_full_gpw .OR. op /= eri_operator_coulomb .OR. selection /= manual_selection) THEN
            CALL cp_abort(__LOCATION__, &
                          "Grid export requires FULL_GPW, COULOMB and ORBITAL_SELECTION MANUAL")
         END IF
      END IF

      ionode = para_env%is_source()
      logger => cp_get_default_logger()
      iw = cp_logger_get_default_io_unit(logger)
      CALL qs_rho_get(rho, rho_ao=p)
      CALL dbcsr_get_info(s(1)%matrix, row_blk_size=sizes)
      n = SUM(sizes)
      ns = SIZE(p)
      ALLOCATE (a(n, n))
      IF (ionode) CALL open_file(output_file, unit_number=ou, file_status="NEW", file_action="WRITE")
      IF (task == ao_export) THEN
         IF (ionode) THEN
            WRITE (ou, '(A,3(1X,I0))') "CP2K_AO_V1", n, ns, SIZE(sizes)
            WRITE (ou, *) sizes
         END IF
         CALL write_matrix(s(1)%matrix)
         ALLOCATE (overlap(n, n), source=a)
         electrons = 0.0_dp
         DO i = 1, ns
            CALL write_matrix(f(i)%matrix)
            CALL write_matrix(p(i)%matrix)
            electrons = electrons + SUM(a*overlap)
         END DO
         IF (iw > 0) WRITE (iw, '(T2,A,ES24.15)') "AO_RESPONSE| Tr(P S) ", electrons
      ELSE
         IF (iw > 0) WRITE (iw, '(T2,A)') "AO_RESPONSE| Nonstationary probe. Do not use total energies or forces as observables."
         IF (ionode) THEN
            CALL open_file(input_file, unit_number=iu, file_status="OLD", file_action="READ")
            tag = ""
            dims = 0
            m = 0
            READ (iu, *, IOSTAT=ios) tag, dims, m
            IF (ios /= 0 .OR. tag /= "CP2K_DENSITY_V1" .OR. ANY(dims /= [n, ns]) .OR. m < 1) THEN
               CALL cp_abort(__LOCATION__, &
                             "Expected CP2K_DENSITY_V1 with matching AO and spin dimensions and a positive batch size")
            END IF
            WRITE (ou, '(A,3(1X,I0))') "CP2K_FOCK_V1", n, ns, m
         END IF
         CALL para_env%bcast(m, para_env%source)
         IF (ALLOCATED(qs_env%projected_response)) THEN
            IF (m /= UBOUND(qs_env%projected_response%coefficients, 2)) THEN
               CALL cp_abort(__LOCATION__, &
                             "Mismatched field and density counts for projected response")
            END IF
         ELSE IF (task == ao_force .AND. m /= 1) THEN
            CALL cp_abort(__LOCATION__, &
                          "FORCE requires exactly one density")
         END IF
         DO k = 1, m
            IF (ALLOCATED(qs_env%projected_response)) qs_env%projected_response%slot = k
            DO i = 1, ns
               CALL read_matrix(p(i)%matrix)
            END DO
            CALL qs_rho_update_rho(rho, qs_env=qs_env)
            CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)
            CALL evaluate_core_matrix_traces(qs_env)
            CALL qs_ks_build_kohn_sham_matrix(qs_env, calculate_forces=.FALSE., just_energy=.FALSE.)
            CALL get_qs_env(qs_env, matrix_ks=f)
            DO i = 1, ns
               CALL write_matrix(f(i)%matrix)
            END DO
         END DO
         IF (task == ao_force) THEN
            CALL get_qs_env(qs_env, matrix_w=w)
            DO i = 1, ns
               CALL read_matrix(w(i)%matrix)
            END DO
         END IF
         IF (ionode) THEN
            READ (iu, *, IOSTAT=ios) tag
            IF (.NOT. IS_IOSTAT_END(ios)) THEN
               CALL cp_abort(__LOCATION__, &
                             "Unexpected data following density matrices")
            END IF
            CALL close_file(iu)
         END IF
      END IF
      IF (ionode) CALL close_file(ou)

   CONTAINS

! **************************************************************************************************
!> \brief Collect one distributed matrix, including its symmetric counterpart.
!> \param matrix Matrix to export
! **************************************************************************************************
      SUBROUTINE write_matrix(matrix)
         TYPE(dbcsr_type), INTENT(IN)                       :: matrix

         CALL copy_dbcsr_to_local(matrix, a)
         CALL para_env%sum(a)
         IF (ionode) WRITE (ou, ao_fmt) a
      END SUBROUTINE write_matrix

! **************************************************************************************************
!> \brief Populate existing density blocks and reject data lost to sparsity.
!> \param matrix Distributed AO density or energy-weighted density
! **************************************************************************************************
      SUBROUTINE read_matrix(matrix)
         TYPE(dbcsr_type), INTENT(INOUT)                    :: matrix

         INTEGER                                            :: col, nc, nr, row
         LOGICAL                                            :: transposed
         REAL(dp), ALLOCATABLE                              :: check(:, :)
         REAL(dp), POINTER                                  :: block(:, :)
         TYPE(dbcsr_iterator_type)                          :: iter

         IF (ionode) THEN
            a = ieee_value(0.0_dp, ieee_quiet_nan)
            READ (iu, *, IOSTAT=ios) a
            IF (ios /= 0 .OR. .NOT. ALL(ieee_is_finite(a))) THEN
               CALL cp_abort(__LOCATION__, &
                             "Incomplete or nonfinite AO density")
            END IF
            IF (MAXVAL(ABS(a - TRANSPOSE(a))) > 1.0E-10_dp) THEN
               CALL cp_abort(__LOCATION__, &
                             "AO density must be symmetric")
            END IF
         END IF
         CALL para_env%bcast(a, para_env%source)
         CALL dbcsr_iterator_start(iter, matrix)
         DO WHILE (dbcsr_iterator_blocks_left(iter))
            CALL dbcsr_iterator_next_block(iter, block=block, transposed=transposed, &
                                           row_size=nr, col_size=nc, row_offset=row, col_offset=col)
            ASSOCIATE (tile => a(row:row + nr - 1, col:col + nc - 1))
               IF (transposed) THEN
                  block = TRANSPOSE(tile)
               ELSE
                  block = tile
               END IF
            END ASSOCIATE
         END DO
         CALL dbcsr_iterator_stop(iter)
         ALLOCATE (check(n, n))
         CALL copy_dbcsr_to_local(matrix, check)
         CALL para_env%sum(check)
         IF (MAXVAL(ABS(check - a)) > 1.0E-10_dp) THEN
            CALL cp_abort(__LOCATION__, &
                          "Density outside the available AO block pattern")
         END IF
      END SUBROUTINE read_matrix

   END SUBROUTINE ao_response

! **************************************************************************************************
!> \brief Makes sure that the SCF orbitals used for the orbital selection are canonical. Orbitals
!>        of a diagonalization SCF are left unchanged; non-canonical orbitals (OT) are rotated in
!>        place once, separately within the occupied and the virtual orbitals (determinant
!>        unchanged), together with the DBCSR copy and the OT orbital derivatives, so that later
!>        users of the SCF orbitals see the same orbitals. The orbitals are left untouched for
!>        k-points and ROKS (diagonalization only) and for orbitals localized on the fly in OT
!>        (ON_THE_FLY_LOC), where MANUAL indices refer to the localized orbitals.
!> \param qs_env the QS environment
!> \param mo_set the SCF orbitals of one spin
!> \param ks_matrix Kohn-Sham or Fock matrix of that spin
!> \param ispin spin index
!> \param manual MANUAL orbital selection (else CANONICAL)
!> \param do_kpoints k-point calculation
!> \param iw output unit (> 0 on the I/O node)
! **************************************************************************************************
   SUBROUTINE ensure_canonical_orbitals(qs_env, mo_set, ks_matrix, ispin, manual, do_kpoints, iw)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mo_set_type), INTENT(INOUT)                   :: mo_set
      TYPE(dbcsr_type), POINTER                          :: ks_matrix
      INTEGER, INTENT(IN)                                :: ispin
      LOGICAL, INTENT(IN)                                :: manual, do_kpoints
      INTEGER, INTENT(IN)                                :: iw

      LOGICAL                                            :: on_the_fly_loc, rotated
      REAL(KIND=dp)                                      :: eps_canonical, max_offdiag
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: energies
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: mo_derivs
      TYPE(dbcsr_type), POINTER                          :: mo_deriv
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(scf_control_type), POINTER                    :: scf_control
      TYPE(section_vals_type), POINTER                   :: input

      ! k-point SCF and ROKS use diagonalization; ROKS orbitals are canonical with respect to the
      ! ROKS Fock matrix and not to the spin Fock matrices, so the test below does not apply
      IF (do_kpoints) RETURN
      NULLIFY (dft_control, input, mo_derivs, mo_deriv, scf_control)
      CALL get_qs_env(qs_env, dft_control=dft_control, scf_control=scf_control, input=input, &
                      mo_derivs=mo_derivs)
      IF (dft_control%roks) RETURN

      ! a converged diagonalization SCF leaves off-diagonal elements of the order of EPS_SCF
      eps_canonical = MAX(1.0E-4_dp, 100.0_dp*scf_control%eps_scf)
      IF (mo_set%use_mo_coeff_b) CALL copy_dbcsr_to_fm(mo_set%mo_coeff_b, mo_set%mo_coeff)
      ALLOCATE (energies(mo_set%nmo))
      CALL calculate_orbital_fock_elements(mo_set%mo_coeff, ks_matrix, energies, max_offdiag)
      DEALLOCATE (energies)
      IF (max_offdiag <= eps_canonical) THEN
         IF (iw > 0) WRITE (iw, '(/,T3,A,I0,A,ES9.2,A)') "SCF orbitals of spin ", ispin, &
            " are canonical (max |<i|F|j>| = ", max_offdiag, ")"
         RETURN
      END IF

      on_the_fly_loc = .FALSE.
      IF (scf_control%use_ot) CALL section_vals_val_get(input, "DFT%SCF%OT%ON_THE_FLY_LOC", l_val=on_the_fly_loc)
      IF (on_the_fly_loc) THEN
         IF (.NOT. manual) THEN
            CALL cp_abort(__LOCATION__, &
                          "ORBITAL_SELECTION CANONICAL needs canonical orbitals, but the "// &
                          "SCF orbitals are localized (ON_THE_FLY_LOC). Use ORBITAL_SELECTION MANUAL "// &
                          "to select localized orbitals, or switch off ON_THE_FLY_LOC.")
         END IF
         IF (iw > 0) WRITE (iw, '(/,T3,A,I0,A)') "SCF orbitals of spin ", ispin, &
            " are localized (ON_THE_FLY_LOC): ACTIVE_ORBITAL_INDICES refer to the localized orbitals"
         RETURN
      END IF

      IF (ASSOCIATED(mo_derivs)) THEN
         IF (SIZE(mo_derivs) >= ispin) mo_deriv => mo_derivs(ispin)%matrix
      END IF
      CALL make_mo_set_canonical(mo_set, ks_matrix, eps_canonical, rotated, max_offdiag, mo_deriv)
      IF (iw > 0) THEN
         WRITE (iw, '(/,T3,A,I0,A,ES9.2,A)') "SCF orbitals of spin ", ispin, &
            " are not canonical (max |<i|F|j>| = ", max_offdiag, ")"
         WRITE (iw, '(T3,A)') "Rotated into canonical orbitals, separately for occupied and virtual orbitals"
      END IF

   END SUBROUTINE ensure_canonical_orbitals

! **************************************************************************************************
!> \brief Preconditioner (FULL_SINGLE_INVERSE) for the OT eigensolver that computes the virtual
!>        orbitals not available from the SCF; without it the eigensolver hardly converges.
!> \param preconditioner the preconditioner, not associated if no virtual orbitals are needed
!> \param mo_set the SCF orbitals of one spin
!> \param ks_matrix Kohn-Sham or Fock matrix of that spin
!> \param s_matrix overlap matrix
!> \param nmo_virtual number of virtual orbitals to compute
!> \param para_env ...
!> \param blacs_env ...
! **************************************************************************************************
   SUBROUTINE virtual_orbital_preconditioner(preconditioner, mo_set, ks_matrix, s_matrix, nmo_virtual, &
                                             para_env, blacs_env)
      TYPE(preconditioner_type), POINTER                 :: preconditioner
      TYPE(mo_set_type), INTENT(IN)                      :: mo_set
      TYPE(dbcsr_type), POINTER                          :: ks_matrix, s_matrix
      INTEGER, INTENT(IN)                                :: nmo_virtual
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env

      NULLIFY (preconditioner)
      IF (nmo_virtual <= 0) RETURN
      ALLOCATE (preconditioner)
      CALL init_preconditioner(preconditioner, para_env=para_env, blacs_env=blacs_env)
      CALL make_preconditioner(preconditioner, precon_type=ot_precond_full_single_inverse, &
                               solver_type=ot_precond_solver_default, matrix_h=ks_matrix, &
                               matrix_s=s_matrix, convert_precond_to_dbcsr=.TRUE., &
                               mo_set=mo_set, energy_gap=0.2_dp)

   END SUBROUTINE virtual_orbital_preconditioner

! **************************************************************************************************
!> \brief Warns if active and non-active orbitals are degenerate, i.e. if the active space
!>        splits a set of degenerate orbitals. The orbitals of such a set are only defined up
!>        to rotations within the set, so the active space is not uniquely defined.
!> \param active_space_env the active space environment
!> \param mos the SCF orbitals with their eigenvalues
! **************************************************************************************************
   SUBROUTINE check_active_space_degeneracy(active_space_env, mos)
      TYPE(active_space_type), POINTER                   :: active_space_env
      TYPE(mo_set_type), DIMENSION(:), INTENT(IN)        :: mos

      REAL(KIND=dp), PARAMETER                           :: eps_degenerate = 1.0E-5_dp

      CHARACTER(LEN=200)                                 :: message
      INTEGER                                            :: first_active, first_other, ispin, mspin, &
                                                            nmo, npairs
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues

      DO ispin = 1, SIZE(active_space_env%active_orbitals, 2)
         mspin = MIN(ispin, SIZE(mos))
         CALL get_mo_set(mos(mspin), nmo=nmo, eigenvalues=eigenvalues)
         ! no orbital energies available
         IF (.NOT. ASSOCIATED(eigenvalues)) CYCLE
         IF (ALL(ABS(eigenvalues(1:nmo)) < EPSILON(1.0_dp))) CYCLE
         CALL find_degenerate_splits(eigenvalues(1:nmo), active_space_env%active_orbitals(:, ispin), &
                                     eps_degenerate, npairs, first_active, first_other)
         IF (npairs > 0) THEN
            WRITE (message, '(A,I0,A,I0,A,I0,A,I0,A)') &
               "The active space splits a set of degenerate orbitals: active orbital ", first_active, &
               " and inactive/virtual orbital ", first_other, " (spin ", ispin, ", ", npairs, &
               " degenerate pairs in total)."
            CPWARN(TRIM(message))
         END IF
      END DO

   END SUBROUTINE check_active_space_degeneracy

! **************************************************************************************************
!> \brief Writes the orbitals of the active space Hamiltonian to a Molden file: the inactive
!>        orbitals first, then the active orbitals in the order of the active orbital list,
!>        i.e. the orbital order of the FCIDUMP file.
!> \param qs_env the QS environment
!> \param active_space_env the active space environment
!> \param as_input the ACTIVE_SPACE input section
! **************************************************************************************************
   SUBROUTINE write_active_space_molden(qs_env, active_space_env, as_input)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(active_space_type), POINTER                   :: active_space_env
      TYPE(section_vals_type), POINTER                   :: as_input

      INTEGER                                            :: i, iorb, ispin, m, nao, nmo_active, &
                                                            nmo_inactive, nmo_out, nspins
      REAL(KIND=dp)                                      :: maxocc
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type), POINTER                          :: mo_coeff_active, mo_coeff_inactive
      TYPE(mo_set_type), ALLOCATABLE, DIMENSION(:)       :: mos_out
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(section_vals_type), POINTER                   :: molden_section

      NULLIFY (cell, fm_struct, mo_coeff_active, mo_coeff_inactive, particle_set, qs_kind_set)
      CALL get_qs_env(qs_env, cell=cell, particle_set=particle_set, qs_kind_set=qs_kind_set)
      molden_section => section_vals_get_subs_vals(as_input, "MOLDEN")

      nspins = SIZE(active_space_env%mos_active)
      nmo_active = SIZE(active_space_env%active_orbitals, 1)
      nmo_inactive = SIZE(active_space_env%inactive_orbitals, 1)
      nmo_out = nmo_inactive + nmo_active
      ALLOCATE (mos_out(nspins))
      DO ispin = 1, nspins
         CALL get_mo_set(active_space_env%mos_active(ispin), nao=nao, maxocc=maxocc, &
                         mo_coeff=mo_coeff_active)
         CALL get_mo_set(active_space_env%mos_inactive(ispin), mo_coeff=mo_coeff_inactive)
         CALL allocate_mo_set(mos_out(ispin), nao, nmo_out, 0, 0.0_dp, maxocc, 0.0_dp)
         CALL cp_fm_struct_create(fm_struct, nrow_global=nao, ncol_global=nmo_out, &
                                  template_fmstruct=mo_coeff_active%matrix_struct)
         CALL init_mo_set(mos_out(ispin), fm_struct=fm_struct, name="active space orbitals")
         CALL cp_fm_struct_release(fm_struct)
         ! the MO sets of the active space store each orbital in the column of its MO index
         DO i = 1, nmo_inactive
            m = active_space_env%inactive_orbitals(i, ispin)
            CALL cp_fm_to_fm(mo_coeff_inactive, mos_out(ispin)%mo_coeff, 1, m, i)
            mos_out(ispin)%eigenvalues(i) = active_space_env%mos_inactive(ispin)%eigenvalues(m)
            mos_out(ispin)%occupation_numbers(i) = active_space_env%mos_inactive(ispin)%occupation_numbers(m)
         END DO
         DO i = 1, nmo_active
            m = active_space_env%active_orbitals(i, ispin)
            iorb = nmo_inactive + i
            CALL cp_fm_to_fm(mo_coeff_active, mos_out(ispin)%mo_coeff, 1, m, iorb)
            mos_out(ispin)%eigenvalues(iorb) = active_space_env%mos_active(ispin)%eigenvalues(m)
            mos_out(ispin)%occupation_numbers(iorb) = active_space_env%mos_active(ispin)%occupation_numbers(m)
         END DO
      END DO

      CALL write_mos_molden(mos_out, qs_kind_set, particle_set, molden_section, cell=cell)

      DO ispin = 1, nspins
         CALL deallocate_mo_set(mos_out(ispin))
      END DO
      DEALLOCATE (mos_out)

   END SUBROUTINE write_active_space_molden

! **************************************************************************************************
!> \brief computes the alpha-beta overlap within the active subspace
!> \param mos the molecular orbital set within the active subspace
!> \param qs_env ...
!> \param active_space_env ...
!> \par History
!>      04.2016 created [JGH]
! **************************************************************************************************
   SUBROUTINE calculate_spin_pol_overlap(mos, qs_env, active_space_env)

      TYPE(mo_set_type), DIMENSION(:), INTENT(IN)        :: mos
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(active_space_type), POINTER                   :: active_space_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calculate_spin_pol_overlap'

      INTEGER                                            :: handle, nmo, nspins
      LOGICAL                                            :: do_kpoints
      TYPE(cp_fm_type), POINTER                          :: mo_coeff_a, mo_coeff_b
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: s_matrix
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: s_matrix_kp

      CALL timeset(routineN, handle)

      nspins = active_space_env%nspins

      ! overlap in AO
      IF (nspins > 1) THEN
         CALL get_qs_env(qs_env, do_kpoints=do_kpoints)
         IF (do_kpoints) THEN
            CALL get_qs_env(qs_env, matrix_s_kp=s_matrix_kp)
            s_matrix => s_matrix_kp(:, 1)
         ELSE
            CALL get_qs_env(qs_env, matrix_s=s_matrix)
         END IF
         ALLOCATE (active_space_env%sab_sub(1))

         CALL get_mo_set(mo_set=mos(1), mo_coeff=mo_coeff_a, nmo=nmo)
         CALL get_mo_set(mo_set=mos(2), mo_coeff=mo_coeff_b, nmo=nmo)
         CALL subspace_operator(mo_coeff_a, nmo, s_matrix(1)%matrix, active_space_env%sab_sub(1), mo_coeff_b)
      END IF

      CALL timestop(handle)

   END SUBROUTINE calculate_spin_pol_overlap

! **************************************************************************************************
!> \brief computes the one-electron operators in the subspace of the provided orbital set
!> \param mos the molecular orbital set within the active subspace
!> \param qs_env ...
!> \param active_space_env ...
!> \par History
!>      04.2016 created [JGH]
! **************************************************************************************************
   SUBROUTINE calculate_operators(mos, qs_env, active_space_env)

      TYPE(mo_set_type), DIMENSION(:), INTENT(IN)        :: mos
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(active_space_type), POINTER                   :: active_space_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'calculate_operators'

      INTEGER                                            :: handle, ispin, nmo, nspins
      TYPE(cp_fm_type), POINTER                          :: mo_coeff
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: h_matrix, ks_matrix

      CALL timeset(routineN, handle)

      nspins = active_space_env%nspins

      ! Kohn-Sham / Fock operator
      CALL cp_fm_release(active_space_env%ks_sub)
      CALL get_qs_env(qs_env, matrix_ks_kp=ks_matrix)
      ALLOCATE (active_space_env%ks_sub(nspins))
      DO ispin = 1, nspins
         CALL get_mo_set(mo_set=mos(ispin), mo_coeff=mo_coeff, nmo=nmo)
         CALL subspace_operator(mo_coeff, nmo, ks_matrix(ispin, 1)%matrix, active_space_env%ks_sub(ispin))
      END DO

      ! Core Hamiltonian
      CALL cp_fm_release(active_space_env%h_sub)

      NULLIFY (h_matrix)
      CALL get_qs_env(qs_env=qs_env, matrix_h_kp=h_matrix)
      ALLOCATE (active_space_env%h_sub(nspins))
      DO ispin = 1, nspins
         CALL get_mo_set(mo_set=mos(ispin), mo_coeff=mo_coeff, nmo=nmo)
         CALL subspace_operator(mo_coeff, nmo, h_matrix(1, 1)%matrix, active_space_env%h_sub(ispin))
      END DO

      CALL timestop(handle)

   END SUBROUTINE calculate_operators

! **************************************************************************************************
!> \brief computes a one-electron operator in the subspace of the provided orbital set
!> \param mo_coeff the orbital coefficient matrix
!> \param nmo the number of subspace orbitals
!> \param op_matrix operator matrix in AO basis
!> \param op_sub operator in orbital basis
!> \param mo_coeff_b the beta orbital coefficients
!> \par History
!>      04.2016 created [JGH]
! **************************************************************************************************
   SUBROUTINE subspace_operator(mo_coeff, nmo, op_matrix, op_sub, mo_coeff_b)

      TYPE(cp_fm_type), INTENT(IN)                       :: mo_coeff
      INTEGER, INTENT(IN)                                :: nmo
      TYPE(dbcsr_type), POINTER                          :: op_matrix
      TYPE(cp_fm_type), INTENT(INOUT)                    :: op_sub
      TYPE(cp_fm_type), INTENT(IN), OPTIONAL             :: mo_coeff_b

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'subspace_operator'

      INTEGER                                            :: handle, ncol, nrow
      TYPE(cp_fm_type)                                   :: vectors

      CALL timeset(routineN, handle)

      CALL cp_fm_get_info(matrix=mo_coeff, ncol_global=ncol, nrow_global=nrow)
      CPASSERT(nmo <= ncol)

      IF (nmo > 0) THEN
         CALL cp_fm_create(vectors, mo_coeff%matrix_struct, "vectors")
         CALL create_subspace_matrix(mo_coeff, op_sub, nmo)

         IF (PRESENT(mo_coeff_b)) THEN
            ! if beta orbitals are present, compute the cross alpha_beta term
            CALL cp_dbcsr_sm_fm_multiply(op_matrix, mo_coeff_b, vectors, nmo)
         ELSE
            ! otherwise the same spin, whatever that is
            CALL cp_dbcsr_sm_fm_multiply(op_matrix, mo_coeff, vectors, nmo)
         END IF

         CALL parallel_gemm('T', 'N', nmo, nmo, nrow, 1.0_dp, mo_coeff, vectors, 0.0_dp, op_sub)
         CALL cp_fm_release(vectors)
      END IF

      CALL timestop(handle)

   END SUBROUTINE subspace_operator

! **************************************************************************************************
!> \brief creates a matrix of subspace size
!> \param orbitals the orbital coefficient matrix
!> \param op_sub operator in orbital basis
!> \param n the number of orbitals
!> \par History
!>      04.2016 created [JGH]
! **************************************************************************************************
   SUBROUTINE create_subspace_matrix(orbitals, op_sub, n)

      TYPE(cp_fm_type), INTENT(IN)                       :: orbitals
      TYPE(cp_fm_type), INTENT(OUT)                      :: op_sub
      INTEGER, INTENT(IN)                                :: n

      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct

      IF (n > 0) THEN

         NULLIFY (fm_struct)
         CALL cp_fm_struct_create(fm_struct, nrow_global=n, ncol_global=n, &
                                  para_env=orbitals%matrix_struct%para_env, &
                                  context=orbitals%matrix_struct%context)
         CALL cp_fm_create(op_sub, fm_struct, name="Subspace operator")
         CALL cp_fm_struct_release(fm_struct)

      END IF

   END SUBROUTINE create_subspace_matrix

! **************************************************************************************************
!> \brief computes the electron repulsion integrals using the GPW technology
!> \param mos the molecular orbital set within the active subspace
!> \param orbitals ...
!> \param eri_env ...
!> \param qs_env ...
!> \param iw ...
!> \param restricted ...
!> \par History
!>      04.2016 created [JGH]
! **************************************************************************************************
   SUBROUTINE calculate_eri_gpw(mos, orbitals, eri_env, qs_env, iw, restricted)

      TYPE(mo_set_type), DIMENSION(:), INTENT(IN)        :: mos
      INTEGER, DIMENSION(:, :), POINTER                  :: orbitals
      TYPE(eri_type)                                     :: eri_env
      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER, INTENT(IN)                                :: iw
      LOGICAL, INTENT(IN)                                :: restricted

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'calculate_eri_gpw'

      CHARACTER(LEN=default_path_length)                 :: grid_file
      INTEGER :: axis, col_local, color, grid_unit, handle, i1, i2, i3, i4, i_multigrid, icount2, &
         intcount, isp, isp1, isp2, ispin, iwa1, iwa12, iwa2, iwb1, iwb12, iwb2, iwbs, iwbt, iwfn, &
         mu, n_multigrid, nao, ncol_global, ncol_local, nmm, nmo, nmo1, nmo2, nrow_global, &
         nrow_local, nspins, number_of_subgroups, nx, row_local, stored_integrals
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: eri_index
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: export_grid, print1, print2, &
                                                            skip_load_balance_distributed
      REAL(KIND=dp)                                      :: dvol, erint, pair_int, &
                                                            progression_factor, rsize, t1, t2
      REAL(KIND=dp), ALLOCATABLE                         :: ao(:)
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eri
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env, blacs_env_sub
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: fm_matrix_pq_rnu, fm_matrix_pq_rs, &
                                                            fm_mo_coeff_as
      TYPE(cp_fm_type), POINTER                          :: mo_coeff
      TYPE(dbcsr_p_type)                                 :: mat_munu
      TYPE(dbcsr_type), ALLOCATABLE, DIMENSION(:)        :: matrix_pq_rnu, mo_coeff_as
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_orb_sub
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(pw_c1d_gs_type)                               :: pot_g, rho_g
      TYPE(pw_env_type), POINTER                         :: pw_env_sub
      TYPE(pw_poisson_type), POINTER                     :: poisson_env
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type)                               :: rho_r, wfn_r
      TYPE(pw_r3d_rs_type), ALLOCATABLE, &
         DIMENSION(:, :), TARGET                         :: wfn_a
      TYPE(pw_r3d_rs_type), POINTER                      :: wfn1, wfn2, wfn3, wfn4
      TYPE(qs_control_type), POINTER                     :: qs_control, qs_control_old
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(task_list_type), POINTER                      :: task_list_sub

      CALL timeset(routineN, handle)

      IF (iw > 0) t1 = m_walltime()

      ! print levels
      SELECT CASE (eri_env%eri_gpw%print_level)
      CASE (silent_print_level)
         print1 = .FALSE.
         print2 = .FALSE.
      CASE (low_print_level)
         print1 = .FALSE.
         print2 = .FALSE.
      CASE (medium_print_level)
         print1 = .TRUE.
         print2 = .FALSE.
      CASE (high_print_level)
         print1 = .TRUE.
         print2 = .TRUE.
      CASE (debug_print_level)
         print1 = .TRUE.
         print2 = .TRUE.
      CASE DEFAULT
         ! do nothing
      END SELECT

      ! Check the input group
      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env)
      IF (eri_env%eri_gpw%group_size < 1) eri_env%eri_gpw%group_size = para_env%num_pe
      IF (MOD(para_env%num_pe, eri_env%eri_gpw%group_size) /= 0) THEN
         CPABORT("Group size must be a divisor of the total number of processes!")
      END IF
      ! Create a new para_env or reuse the old one
      IF (eri_env%eri_gpw%group_size == para_env%num_pe) THEN
         eri_env%para_env_sub => para_env
         CALL eri_env%para_env_sub%retain()
         blacs_env_sub => blacs_env
         CALL blacs_env_sub%retain()
         number_of_subgroups = 1
         color = 0
      ELSE
         number_of_subgroups = para_env%num_pe/eri_env%eri_gpw%group_size
         color = para_env%mepos/eri_env%eri_gpw%group_size
         ALLOCATE (eri_env%para_env_sub)
         CALL eri_env%para_env_sub%from_split(para_env, color)
         NULLIFY (blacs_env_sub)
         CALL cp_blacs_env_create(blacs_env_sub, eri_env%para_env_sub, BLACS_GRID_SQUARE, .TRUE.)
      END IF
      CALL eri_env%comm_exchange%from_split(para_env, eri_env%para_env_sub%mepos)

      ! This should be done differently! Copied from MP2 code
      CALL get_qs_env(qs_env, dft_control=dft_control)
      ALLOCATE (qs_control)
      qs_control_old => dft_control%qs_control
      qs_control = qs_control_old
      dft_control%qs_control => qs_control
      progression_factor = qs_control%progression_factor
      n_multigrid = SIZE(qs_control%e_cutoff)
      nspins = SIZE(mos)
      ! In case of ROHF/ROKS, we assume the orbital coefficients in both spin channels to be the same
      ! and save operations by calculating ERIs from only one spin channel
      IF (restricted) nspins = 1
      ! Allocate new cutoffs (just in private qs_control, not in qs_control_old)
      ALLOCATE (qs_control%e_cutoff(n_multigrid))

      qs_control%cutoff = eri_env%eri_gpw%cutoff*0.5_dp
      qs_control%e_cutoff(1) = qs_control%cutoff
      DO i_multigrid = 2, n_multigrid
         qs_control%e_cutoff(i_multigrid) = qs_control%e_cutoff(i_multigrid - 1) &
                                            /progression_factor
      END DO
      qs_control%relative_cutoff = eri_env%eri_gpw%rel_cutoff*0.5_dp

      ! For now, we will distribute neighbor lists etc. within the global communicator
      CALL get_qs_env(qs_env, ks_env=ks_env)
      CALL create_mat_munu(mat_munu, qs_env, eri_env%eri_gpw%eps_grid, blacs_env_sub, sab_orb_sub=sab_orb_sub, &
                           do_alloc_blocks_from_nbl=.TRUE., dbcsr_sym_type=dbcsr_type_symmetric)
      CALL dbcsr_set(mat_munu%matrix, 0.0_dp)

      ! Generate the appropriate pw_env
      NULLIFY (pw_env_sub)
      CALL pw_env_create(pw_env_sub)
      CALL pw_env_rebuild(pw_env_sub, qs_env, external_para_env=eri_env%para_env_sub)
      CALL pw_env_get(pw_env_sub, auxbas_pw_pool=auxbas_pw_pool, poisson_env=poisson_env)

      ! TODO: maybe we can let `pw_env_rebuild` do what we manually overwrite here?
      IF (eri_env%eri_gpw%redo_poisson) THEN
         ! We need to rebuild the Poisson solver on the fly
         IF (SUM(eri_env%periodicity) /= 0) THEN
            poisson_env%parameters%solver = pw_poisson_periodic
         ELSE
            poisson_env%parameters%solver = pw_poisson_analytic
         END IF
         poisson_env%parameters%periodic = eri_env%periodicity

         ! Rebuilds the poisson green (influence) function according
         ! to the poisson solver and parameters set so far.
         ! Also sets the variable poisson_env%rebuild to .FALSE.
         CALL pw_poisson_rebuild(poisson_env)

         ! set the cutoff radius for the Greens function in case we use ANALYTIC Poisson solver
         CALL get_qs_env(qs_env, cell=cell)
         ! largest sphere inside the cell
         poisson_env%green_fft%radius = 0.5_dp*MIN(plane_distance(1, 0, 0, cell), plane_distance(0, 1, 0, cell), &
                                                   plane_distance(0, 0, 1, cell))

         ! Overwrite the Greens function with the one we want
         CALL pw_eri_green_create(poisson_env%green_fft, eri_env)

         IF (iw > 0) THEN
            CALL get_qs_env(qs_env, cell=cell)
            IF (SUM(cell%perd) /= SUM(eri_env%periodicity)) THEN
               IF (SUM(eri_env%periodicity) /= 0) THEN
                  WRITE (UNIT=iw, FMT="(/,T2,A,T51,A30)") &
                     "ERI_GPW| Switching Poisson solver to", "PERIODIC"
               ELSE
                  WRITE (UNIT=iw, FMT="(/,T2,A,T51,A30)") &
                     "ERI_GPW| Switching Poisson solver to", "ANALYTIC"
               END IF
            END IF
            ! print out the Greens function to check it matches the Poisson solver
            SELECT CASE (poisson_env%green_fft%method)
            CASE (PERIODIC3D)
               WRITE (UNIT=iw, FMT="(T2,A,T51,A30)") &
                  "ERI_GPW| Poisson Greens function", "PERIODIC"
            CASE (ANALYTIC0D)
               WRITE (UNIT=iw, FMT="(T2,A,T51,A30)") &
                  "ERI_GPW| Poisson Greens function", "ANALYTIC"
               WRITE (UNIT=iw, FMT="(T2,A,T71,F10.4)") "ERI_GPW| Poisson cutoff radius", &
                  poisson_env%green_fft%radius*angstrom
            CASE DEFAULT
               CPABORT("Wrong Greens function setup")
            END SELECT
         END IF
      END IF

      ALLOCATE (mo_coeff_as(nspins), fm_mo_coeff_as(nspins))
      DO ispin = 1, nspins
         BLOCK
            REAL(KIND=dp), DIMENSION(:, :), ALLOCATABLE :: C, C_active
            INTEGER :: nmo
            TYPE(group_dist_d1_type) :: gd_array
            TYPE(cp_fm_type), POINTER :: mo_coeff
            CALL get_mo_set(mos(ispin), mo_coeff=mo_coeff, nmo=nmo)
            CALL grep_rows_in_subgroups(para_env, eri_env%para_env_sub, mo_coeff, gd_array, C)

            ALLOCATE (C_active(SIZE(C, 1), SIZE(orbitals, 1)))
            DO i1 = 1, SIZE(orbitals, 1)
               C_active(:, i1) = C(:, orbitals(i1, ispin))
            END DO
            CALL build_dbcsr_from_rows(eri_env%para_env_sub, mo_coeff_as(ispin), &
                                       C_active, mat_munu%matrix, gd_array, eri_env%eri_gpw%eps_filter)
            CALL release_group_dist(gd_array)
            DEALLOCATE (C, C_active)
         END BLOCK

         CALL dbcsr_get_info(mo_coeff_as(ispin), nfullrows_total=nrow_global, nfullcols_total=ncol_global)

         NULLIFY (fm_struct)
         CALL cp_fm_struct_create(fm_struct, context=blacs_env_sub, para_env=eri_env%para_env_sub, &
                                  nrow_global=nrow_global, ncol_global=ncol_global)
         CALL cp_fm_create(fm_mo_coeff_as(ispin), fm_struct)
         CALL cp_fm_struct_release(fm_struct)

         CALL copy_dbcsr_to_fm(mo_coeff_as(ispin), fm_mo_coeff_as(ispin))
      END DO

      IF (eri_env%method == eri_method_gpw_ht) THEN
         ! We need a task list
         NULLIFY (task_list_sub)
         skip_load_balance_distributed = dft_control%qs_control%skip_load_balance_distributed
         CALL allocate_task_list(task_list_sub)
         CALL generate_qs_task_list(ks_env, task_list_sub, basis_type="ORB", &
                                    reorder_rs_grid_ranks=.TRUE., &
                                    skip_load_balance_distributed=skip_load_balance_distributed, &
                                    pw_env_external=pw_env_sub, sab_orb_external=sab_orb_sub)

         ! Create sparse matrices carrying the matrix products, Code borrowed from the MP2 GPW method
         ! Create equal distributions for them (no sparsity present)
         ! We use the routines from mp2 suggesting that one may replicate the grids later for better performance
         ALLOCATE (matrix_pq_rnu(nspins), fm_matrix_pq_rnu(nspins), fm_matrix_pq_rs(nspins))
         DO ispin = 1, nspins
            CALL dbcsr_create(matrix_pq_rnu(ispin), template=mo_coeff_as(ispin))
            CALL dbcsr_set(matrix_pq_rnu(ispin), 0.0_dp)

            CALL dbcsr_get_info(matrix_pq_rnu(ispin), nfullrows_total=nrow_global, nfullcols_total=ncol_global)

            NULLIFY (fm_struct)
            CALL cp_fm_struct_create(fm_struct, context=blacs_env_sub, para_env=eri_env%para_env_sub, &
                                     nrow_global=nrow_global, ncol_global=ncol_global)
            CALL cp_fm_create(fm_matrix_pq_rnu(ispin), fm_struct)
            CALL cp_fm_struct_release(fm_struct)

            NULLIFY (fm_struct)
            CALL cp_fm_struct_create(fm_struct, context=blacs_env_sub, para_env=eri_env%para_env_sub, &
                                     nrow_global=ncol_global, ncol_global=ncol_global)
            CALL cp_fm_create(fm_matrix_pq_rs(ispin), fm_struct)
            CALL cp_fm_struct_release(fm_struct)
         END DO

         ! Copy the active space of the MOs into DBCSR matrices
      END IF

      CALL auxbas_pw_pool%create_pw(wfn_r)
      CALL auxbas_pw_pool%create_pw(rho_g)
      CALL get_qs_env(qs_env, qs_kind_set=qs_kind_set, cell=cell, &
                      particle_set=particle_set, atomic_kind_set=atomic_kind_set)

      ! pre-calculate wavefunctions on reals space grid
      nspins = SIZE(mos)
      ! In case of ROHF/ROKS, we assume the orbital coefficients in both spin channels to be the same
      ! and save operations by calculating ERIs from only one spin channel
      IF (restricted) nspins = 1
      IF (eri_env%eri_gpw%store_wfn) THEN
         ! pre-calculate wavefunctions on reals space grid
         rsize = 0.0_dp
         nmo = 0
         DO ispin = 1, nspins
            CALL get_mo_set(mo_set=mos(ispin), nmo=nx)
            nmo = MAX(nmo, nx)
            rsize = REAL(SIZE(wfn_r%array), KIND=dp)*nx
         END DO
         IF (print1 .AND. iw > 0) THEN
            rsize = rsize*8._dp/1000000._dp
            WRITE (iw, "(T2,'ERI_GPW|',' Store active orbitals on real space grid ',T66,F12.3,' MB')") rsize
         END IF
         ALLOCATE (wfn_a(nmo, nspins))
         DO ispin = 1, nspins
            CALL get_mo_set(mo_set=mos(ispin), mo_coeff=mo_coeff, nmo=nmo)
            DO i1 = 1, SIZE(orbitals, 1)
               iwfn = orbitals(i1, ispin)
               CALL auxbas_pw_pool%create_pw(wfn_a(iwfn, ispin))
               CALL calculate_wavefunction(mo_coeff, iwfn, wfn_a(iwfn, ispin), rho_g, atomic_kind_set, &
                                           qs_kind_set, cell, dft_control, particle_set, pw_env_sub)
               IF (print2 .AND. iw > 0) THEN
                  WRITE (iw, "(T2,'ERI_GPW|',' Orbital stored ',I4,'  Spin ',i1)") iwfn, ispin
               END IF
            END DO
         END DO
      ELSE
         ! Even if we do not store all WFNs, we still need containers for the functions to store
         ALLOCATE (wfn1, wfn2)
         CALL auxbas_pw_pool%create_pw(wfn1)
         CALL auxbas_pw_pool%create_pw(wfn2)
         IF (eri_env%method /= eri_method_gpw_ht) THEN
            ALLOCATE (wfn3, wfn4)
            CALL auxbas_pw_pool%create_pw(wfn3)
            CALL auxbas_pw_pool%create_pw(wfn4)
         END IF
      END IF

      ! get some of the grids ready
      CALL auxbas_pw_pool%create_pw(rho_r)
      CALL auxbas_pw_pool%create_pw(pot_g)

      ! run the FFT once, to set up buffers and to take into account the memory
      CALL pw_zero(rho_r)
      CALL pw_transfer(rho_r, rho_g)
      dvol = rho_r%pw_grid%dvol
      CALL section_vals_val_get(qs_env%input, "DFT%AO_RESPONSE%GRID_FILE_NAME", c_val=grid_file, explicit=export_grid)
      IF (export_grid) THEN
         CALL get_mo_set(mo_set=mos(1), mo_coeff=mo_coeff)
         CALL cp_fm_get_info(mo_coeff, nrow_global=nao)
         ALLOCATE (ao(nao))
         CALL open_file(grid_file, unit_number=grid_unit, file_status="NEW", file_action="WRITE")
         WRITE (grid_unit, '(A,4(1X,I0),1X,ES26.17E3)') "CP2K_GRID_V1", SIZE(rho_r%array), nspins, SIZE(orbitals, 1), nao, dvol
         DO ispin = 1, nspins
            CALL get_mo_set(mo_set=mos(ispin), mo_coeff=mo_coeff)
            DO i1 = 1, SIZE(orbitals, 1)
               DO mu = 1, nao
                  CALL cp_fm_get_element(mo_coeff, mu, orbitals(i1, ispin), ao(mu))
               END DO
               WRITE (grid_unit, ao_fmt) ao
            END DO
         END DO
         DO mu = 1, nao
            ao = 0.0_dp
            ao(mu) = 1.0_dp
            DO axis = 0, 3
               CALL collocate_function(ao, rho_r, rho_g, atomic_kind_set, qs_kind_set, cell, &
                                       particle_set, pw_env_sub, dft_control%qs_control%eps_rho_rspace, axis=axis)
               WRITE (grid_unit, ao_fmt) rho_r%array
            END DO
         END DO
         DEALLOCATE (ao)
      END IF

      IF (iw > 0) THEN
         CALL m_flush(iw)
      END IF
      ! calculate the integrals
      stored_integrals = 0
      DO isp1 = 1, nspins
         CALL get_mo_set(mo_set=mos(isp1), nmo=nmo1)
         nmm = (nmo1*(nmo1 + 1))/2
         DO i1 = 1, SIZE(orbitals, 1)
            iwa1 = orbitals(i1, isp1)
            IF (eri_env%eri_gpw%store_wfn) THEN
               wfn1 => wfn_a(iwa1, isp1)
            ELSE
               CALL calculate_wavefunction(fm_mo_coeff_as(isp1), iwa1, wfn1, rho_g, atomic_kind_set, &
                                           qs_kind_set, cell, dft_control, particle_set, pw_env_sub)
            END IF
            DO i2 = i1, SIZE(orbitals, 1)
               iwa2 = orbitals(i2, isp1)
               iwa12 = csr_idx_to_combined(iwa1, iwa2, nmo1)
               ! Skip calculation directly if the pair is not part of our subgroup
               IF (MOD(iwa12 - 1, eri_env%comm_exchange%num_pe) /= eri_env%comm_exchange%mepos) CYCLE
               iwa12 = (iwa12 - 1)/eri_env%comm_exchange%num_pe + 1
               IF (eri_env%eri_gpw%store_wfn) THEN
                  wfn2 => wfn_a(iwa2, isp1)
               ELSE
                  CALL calculate_wavefunction(fm_mo_coeff_as(isp1), iwa2, wfn2, rho_g, atomic_kind_set, &
                                              qs_kind_set, cell, dft_control, particle_set, pw_env_sub)
               END IF
               ! calculate charge distribution and potential
               CALL pw_zero(rho_r)
               CALL pw_multiply(rho_r, wfn1, wfn2)
               CALL pw_transfer(rho_r, rho_g)
               CALL pw_poisson_solve(poisson_env, rho_g, pair_int, pot_g)

               ! screening using pair_int
               IF (pair_int < eri_env%eps_integral) CYCLE
               CALL pw_transfer(pot_g, rho_r)
               IF (export_grid) THEN
                  WRITE (grid_unit, '(3(I0,1X))') isp1, i1, i2
                  WRITE (grid_unit, ao_fmt) rho_r%array
               END IF
               !
               IF (eri_env%method == eri_method_gpw_ht) THEN
                  CALL pw_scale(rho_r, dvol)
                  DO isp2 = isp1, nspins
                     CALL get_mo_set(mo_set=mos(isp2), nmo=nmo2)
                     nx = (nmo2*(nmo2 + 1))/2
                     ALLOCATE (eri(nx), eri_index(nx))
                     CALL dbcsr_set(mat_munu%matrix, 0.0_dp)
                     CALL integrate_v_rspace(rho_r, hmat=mat_munu, qs_env=qs_env, &
                                             calculate_forces=.FALSE., compute_tau=.FALSE., gapw=.FALSE., &
                                             pw_env_external=pw_env_sub, task_list_external=task_list_sub)

                     CALL dbcsr_multiply("N", "N", 1.0_dp, mat_munu%matrix, mo_coeff_as(isp2), &
                                         0.0_dp, matrix_pq_rnu(isp2), filter_eps=eri_env%eri_gpw%eps_filter)
                     CALL copy_dbcsr_to_fm(matrix_pq_rnu(isp2), fm_matrix_pq_rnu(isp2))

                     CALL cp_fm_get_info(fm_matrix_pq_rnu(isp2), ncol_global=ncol_global, nrow_global=nrow_global)

                     CALL parallel_gemm("T", "N", ncol_global, ncol_global, nrow_global, 0.5_dp, &
                                        fm_matrix_pq_rnu(isp2), fm_mo_coeff_as(isp2), &
                                        0.0_dp, fm_matrix_pq_rs(isp2))
                     CALL parallel_gemm("T", "N", ncol_global, ncol_global, nrow_global, 0.5_dp, &
                                        fm_mo_coeff_as(isp2), fm_matrix_pq_rnu(isp2), &
                                        1.0_dp, fm_matrix_pq_rs(isp2))

                     CALL cp_fm_get_info(fm_matrix_pq_rs(isp2), ncol_local=ncol_local, nrow_local=nrow_local, &
                                         col_indices=col_indices, row_indices=row_indices)

                     icount2 = 0
                     DO col_local = 1, ncol_local
                        iwb1 = orbitals(col_indices(col_local), isp2)
                        IF (isp1 == isp2 .AND. iwb1 < iwa1) CYCLE
                        DO row_local = 1, nrow_local
                           iwb2 = orbitals(row_indices(row_local), isp2)
                           IF (iwb2 < iwb1) CYCLE
                           IF (isp1 == isp2 .AND. iwa1 == iwb1 .AND. iwb2 < iwa2) CYCLE

                           iwb12 = csr_idx_to_combined(iwb1, iwb2, nmo2)
                           erint = fm_matrix_pq_rs(isp2)%local_data(row_local, col_local)
                           IF (ABS(erint) > eri_env%eps_integral) THEN
                              icount2 = icount2 + 1
                              eri(icount2) = erint
                              eri_index(icount2) = iwb12
                           END IF
                        END DO
                     END DO
                     stored_integrals = stored_integrals + icount2
                     !
                     isp = (isp1 - 1)*isp2 + (isp2 - isp1 + 1)
                     CALL update_csr_matrix(eri_env%eri(isp)%csr_mat, icount2, eri, eri_index, iwa12)
                     !
                     DEALLOCATE (eri, eri_index)
                  END DO
               ELSE IF (eri_env%method == eri_method_full_gpw) THEN
                  DO isp2 = isp1, nspins
                     CALL get_mo_set(mo_set=mos(isp2), nmo=nmo2)
                     nx = (nmo2*(nmo2 + 1))/2
                     ALLOCATE (eri(nx), eri_index(nx))
                     icount2 = 0
                     iwbs = 1
                     IF (isp1 == isp2) iwbs = i1
                     isp = (isp1 - 1)*isp2 + (isp2 - isp1 + 1)
                     DO i3 = iwbs, SIZE(orbitals, 1)
                        iwb1 = orbitals(i3, isp2)
                        IF (eri_env%eri_gpw%store_wfn) THEN
                           wfn3 => wfn_a(iwb1, isp2)
                        ELSE
                           CALL calculate_wavefunction(fm_mo_coeff_as(isp1), iwb1, wfn3, rho_g, atomic_kind_set, &
                                                       qs_kind_set, cell, dft_control, particle_set, pw_env_sub)
                        END IF
                        CALL pw_zero(wfn_r)
                        CALL pw_multiply(wfn_r, rho_r, wfn3)
                        iwbt = i3
                        IF (isp1 == isp2 .AND. i1 == i3) iwbt = i2
                        DO i4 = iwbt, SIZE(orbitals, 1)
                           iwb2 = orbitals(i4, isp2)
                           IF (eri_env%eri_gpw%store_wfn) THEN
                              wfn4 => wfn_a(iwb2, isp2)
                           ELSE
                              CALL calculate_wavefunction(fm_mo_coeff_as(isp1), iwb2, wfn4, rho_g, atomic_kind_set, &
                                                          qs_kind_set, cell, dft_control, particle_set, pw_env_sub)
                           END IF
                           ! We reduce the amount of communication by collecting the local sums first and sum globally later
                           erint = pw_integral_ab(wfn_r, wfn4, local_only=.TRUE.)
                           icount2 = icount2 + 1
                           eri(icount2) = erint
                           eri_index(icount2) = csr_idx_to_combined(iwb1, iwb2, nmo2)
                        END DO
                     END DO
                     ! Now, we sum the integrals globally
                     CALL eri_env%para_env_sub%sum(eri)
                     ! and we reorder the integrals to prevent storing too small integrals
                     intcount = 0
                     icount2 = 0
                     iwbs = 1
                     IF (isp1 == isp2) iwbs = i1
                     isp = (isp1 - 1)*isp2 + (isp2 - isp1 + 1)
                     DO i3 = iwbs, SIZE(orbitals, 1)
                        iwb1 = orbitals(i3, isp2)
                        iwbt = i3
                        IF (isp1 == isp2 .AND. i1 == i3) iwbt = i2
                        DO i4 = iwbt, SIZE(orbitals, 1)
                           iwb2 = orbitals(i4, isp2)
                           intcount = intcount + 1
                           erint = eri(intcount)
                           IF (ABS(erint) > eri_env%eps_integral) THEN
                              IF (MOD(intcount, eri_env%para_env_sub%num_pe) == eri_env%para_env_sub%mepos) THEN
                                 icount2 = icount2 + 1
                                 eri(icount2) = erint
                                 eri_index(icount2) = eri_index(intcount)
                              END IF
                           END IF
                        END DO
                     END DO
                     stored_integrals = stored_integrals + icount2
                     !
                     CALL update_csr_matrix(eri_env%eri(isp)%csr_mat, icount2, eri, eri_index, iwa12)
                     !
                     DEALLOCATE (eri, eri_index)
                  END DO
               ELSE
                  CPABORT("Unknown option")
               END IF
            END DO
         END DO
      END DO

      IF (print1 .AND. iw > 0) THEN
         WRITE (iw, "(T2,'ERI_GPW|',' Number of Integrals stored locally',T71,I10)") stored_integrals
      END IF

      IF (eri_env%eri_gpw%store_wfn) THEN
         DO ispin = 1, nspins
            DO i1 = 1, SIZE(orbitals, 1)
               iwfn = orbitals(i1, ispin)
               CALL wfn_a(iwfn, ispin)%release()
            END DO
         END DO
         DEALLOCATE (wfn_a)
      ELSE
         CALL wfn1%release()
         CALL wfn2%release()
         DEALLOCATE (wfn1, wfn2)
         IF (eri_env%method /= eri_method_gpw_ht) THEN
            CALL wfn3%release()
            CALL wfn4%release()
            DEALLOCATE (wfn3, wfn4)
         END IF
      END IF
      CALL auxbas_pw_pool%give_back_pw(wfn_r)
      CALL auxbas_pw_pool%give_back_pw(rho_g)
      CALL auxbas_pw_pool%give_back_pw(rho_r)
      CALL auxbas_pw_pool%give_back_pw(pot_g)

      IF (eri_env%method == eri_method_gpw_ht) THEN
         DO ispin = 1, nspins
            CALL dbcsr_release(mo_coeff_as(ispin))
            CALL dbcsr_release(matrix_pq_rnu(ispin))
            CALL cp_fm_release(fm_matrix_pq_rnu(ispin))
            CALL cp_fm_release(fm_matrix_pq_rs(ispin))
         END DO
         DEALLOCATE (matrix_pq_rnu, fm_matrix_pq_rnu, fm_matrix_pq_rs)
         CALL deallocate_task_list(task_list_sub)
      END IF
      DO ispin = 1, nspins
         CALL dbcsr_release(mo_coeff_as(ispin))
         CALL cp_fm_release(fm_mo_coeff_as(ispin))
      END DO
      DEALLOCATE (mo_coeff_as, fm_mo_coeff_as)
      CALL release_neighbor_list_sets(sab_orb_sub)
      CALL dbcsr_release(mat_munu%matrix)
      DEALLOCATE (mat_munu%matrix)
      CALL cp_blacs_env_release(blacs_env_sub)
      CALL pw_env_release(pw_env_sub)
      ! Return to the old qs_control
      dft_control%qs_control => qs_control_old
      DEALLOCATE (qs_control%e_cutoff)
      DEALLOCATE (qs_control)

      ! print out progress
      IF (iw > 0) THEN
         t2 = m_walltime()
         WRITE (iw, '(/,T2,A,T66,F14.2)') "ERI_GPW| ERI calculation took (sec)", t2 - t1
         CALL m_flush(iw)
      END IF

      CALL timestop(handle)

      IF (export_grid) THEN
         WRITE (grid_unit, '(A)') "END"
         CALL close_file(grid_unit)
      END IF
   END SUBROUTINE calculate_eri_gpw

! **************************************************************************************************
!> \brief Sets the Green's function for the ERI calculation. Here we deal with the G=0 case!
!> \param green ...
!> \param eri_env ...
!> \par History
!>      04.2016 created [JGH]
!>      08.2025 added support for the LR truncation [SB]
! **************************************************************************************************
   SUBROUTINE pw_eri_green_create(green, eri_env)

      TYPE(greens_fn_type), INTENT(INOUT)                :: green
      TYPE(eri_type)                                     :: eri_env

      COMPLEX(KIND=dp)                                   :: erf_fac_p, z_p
      INTEGER                                            :: ig
      REAL(KIND=dp)                                      :: cossin_fac, ea, erfcos_fac, exp_prefac, &
                                                            g, G0, g2, g3d, ga, Ginf, omega, &
                                                            omega2, Rc, Rc2

      ! initialize influence function
      ASSOCIATE (gf => green%influence_fn, grid => green%influence_fn%pw_grid)
         SELECT CASE (green%method)
         CASE (PERIODIC3D)

            SELECT CASE (eri_env%operator)
            CASE (eri_operator_coulomb)
               DO ig = grid%first_gne0, grid%ngpts_cut_local
                  g2 = grid%gsq(ig)
                  gf%array(ig) = fourpi/g2
               END DO
               IF (grid%have_g0) gf%array(1) = 0.0_dp

            CASE (eri_operator_yukawa)
               CALL cp_warn(__LOCATION__, "Yukawa operator has not been tested")
               omega2 = eri_env%omega**2
               DO ig = grid%first_gne0, grid%ngpts_cut_local
                  g2 = grid%gsq(ig)
                  gf%array(ig) = fourpi/(omega2 + g2)
               END DO
               IF (grid%have_g0) gf%array(1) = fourpi/omega2

            CASE (eri_operator_erf)
               omega2 = eri_env%omega**2
               DO ig = grid%first_gne0, grid%ngpts_cut_local
                  g2 = grid%gsq(ig)
                  gf%array(ig) = fourpi/g2*EXP(-0.25_dp*g2/omega2)
               END DO
               IF (grid%have_g0) gf%array(1) = 0.0_dp

            CASE (eri_operator_erfc)
               omega2 = eri_env%omega**2
               DO ig = grid%first_gne0, grid%ngpts_cut_local
                  g2 = grid%gsq(ig)
                  gf%array(ig) = fourpi/g2*(1.0_dp - EXP(-0.25_dp*g2/omega2))
               END DO
               IF (grid%have_g0) gf%array(1) = pi/omega2

            CASE (eri_operator_trunc)
               Rc = eri_env%cutoff_radius
               DO ig = grid%first_gne0, grid%ngpts_cut_local
                  g2 = grid%gsq(ig)
                  g = SQRT(g2)
                  ! Taylor expansion around zero
                  IF (g*Rc >= 0.005_dp) THEN
                     gf%array(ig) = fourpi/g2*(1.0_dp - COS(g*Rc))
                  ELSE
                     gf%array(ig) = fourpi/g2*(g*Rc)**2/2.0_dp*(1.0_dp - (g*Rc)**2/12.0_dp)
                  END IF
               END DO
               IF (grid%have_g0) gf%array(1) = twopi*Rc**2

            CASE (eri_operator_lr_trunc)
               omega = eri_env%omega
               omega2 = omega**2
               Rc = eri_env%cutoff_radius
               Rc2 = Rc**2
               G0 = 0.001_dp ! threshold for the G=0 case
               Ginf = 20.0_dp  ! threshold for the Taylor exapnsion arounf G=∞
               DO ig = grid%first_gne0, grid%ngpts_cut_local
                  g2 = grid%gsq(ig)
                  g = SQRT(g2)
                  IF (g <= 2.0_dp*G0) THEN
                     gf%array(ig) = -pi/omega2*erf(omega*Rc) &
                                    + twopi*Rc2*erf(omega*Rc) &
                                    + 2*rootpi*Rc*EXP(-omega2*Rc2)/omega
                  ELSE IF (g >= 2.0_dp*Ginf*omega) THEN
                     ! exponential prefactor
                     exp_prefac = EXP(-omega2*Rc2)/(rootpi*(omega2*Rc2 + 0.25_dp*g2/omega2))
                     ! cos sin factor
                     cossin_fac = omega*Rc*COS(g*Rc) - 0.5_dp*g/omega*SIN(g*Rc)
                     ! real erf term with cosine
                     erfcos_fac = ERF(omega*Rc)*COS(g*Rc)
                     ! Combine terms
                     gf%array(ig) = fourpi/g2*(-exp_prefac*cossin_fac - erfcos_fac)
                  ELSE
                     ! exponential prefactor
                     exp_prefac = twopi/g2*EXP(-0.25_dp*g2/omega2)
                     ! Compute complex arguments for erf
                     z_p = CMPLX(omega*Rc, 0.5_dp*g/omega, KIND=dp)
                     ! Evaluate complex error functions
                     erf_fac_p = 2.0_dp*REAL(erfz_fast(z_p))
                     ! Real erf term with cosine
                     erfcos_fac = fourpi/g2*ERF(omega*Rc)*COS(g*Rc)
                     ! Combine terms
                     gf%array(ig) = exp_prefac*erf_fac_p - erfcos_fac
                  END IF
               END DO
               IF (grid%have_g0) THEN
                  gf%array(1) = -pi/omega2*ERF(omega*Rc) &
                                + twopi*Rc2*ERF(omega*Rc) &
                                + 2*rootpi*Rc*EXP(-omega2*Rc2)/omega
               END IF

            CASE DEFAULT
               CPABORT("Please specify a valid operator for the periodic Poisson solver")
            END SELECT

            ! The analytic Poisson solver simply limits the domain of integration
            ! of the Fourier transform to a sphere of radius Rc, rather than integrating
            ! over all space (-∞,∞)
         CASE (ANALYTIC0D)

            SELECT CASE (eri_env%operator)
               ! This is identical to the truncated Coulomb operator integrated
               ! over all space, when the truncation radius is equal to the radius of
               ! the Poisson solver
            CASE (eri_operator_coulomb, eri_operator_trunc)
               IF (eri_env%operator == eri_operator_coulomb) THEN
                  Rc = green%radius
               ELSE
                  Rc = eri_env%cutoff_radius
               END IF
               DO ig = grid%first_gne0, grid%ngpts_cut_local
                  g2 = grid%gsq(ig)
                  g = SQRT(g2)
                  ! Taylor expansion around zero
                  IF (g*Rc >= 0.005_dp) THEN
                     gf%array(ig) = fourpi/g2*(1.0_dp - COS(g*Rc))
                  ELSE
                     gf%array(ig) = fourpi/g2*(g*Rc)**2/2.0_dp*(1.0_dp - (g*Rc)**2/12.0_dp)
                  END IF
               END DO
               IF (grid%have_g0) gf%array(1) = twopi*Rc**2

               ! Not tested
            CASE (eri_operator_yukawa)
               CALL cp_warn(__LOCATION__, "Yukawa operator has not been tested")
               Rc = green%radius
               omega = eri_env%omega
               ea = EXP(-omega*Rc)
               DO ig = grid%first_gne0, grid%ngpts_cut_local
                  g2 = grid%gsq(ig)
                  g = SQRT(g2)
                  g3d = fourpi/(omega**2 + g2)
                  gf%array(ig) = g3d*(1.0_dp - ea*(COS(g*Rc) + omega/g*SIN(g*Rc)))
               END DO
               IF (grid%have_g0) gf%array(1) = fourpi/(omega**2)*(1.0_dp - ea*(1.0_dp + omega*Rc))

               ! Long-range Coulomb
               ! TODO: this should be equivalent to LR truncated Coulomb from above!
            CASE (eri_operator_erf, eri_operator_lr_trunc)
               IF (eri_env%operator == eri_operator_erf) THEN
                  Rc = green%radius
               ELSE
                  Rc = eri_env%cutoff_radius
               END IF
               omega2 = eri_env%omega**2
               DO ig = grid%first_gne0, grid%ngpts_cut_local
                  g2 = grid%gsq(ig)
                  g = SQRT(g2)
                  ga = -0.25_dp*g2/omega2
                  gf%array(ig) = fourpi/g2*EXP(ga)*(1.0_dp - COS(g*Rc))
               END DO
               IF (grid%have_g0) gf%array(1) = twopi*Rc**2

               ! Short-range Coulomb
               ! TODO: this should actually be properly derived and see whether it is correct
            CASE (eri_operator_erfc)
               CALL cp_warn(__LOCATION__, &
                            "Short-range Coulomb operator may be incorrect with ANALYTIC0D Poisson solver")
               Rc = green%radius
               omega2 = eri_env%omega**2
               DO ig = grid%first_gne0, grid%ngpts_cut_local
                  g2 = grid%gsq(ig)
                  g = SQRT(g2)
                  ga = -0.25_dp*g2/omega2
                  gf%array(ig) = fourpi/g2*(1.0_dp - EXP(ga))*(1.0_dp - COS(g*Rc))
               END DO
               IF (grid%have_g0) gf%array(1) = pi/omega2

            CASE DEFAULT
               CPABORT("Unsupported operator")
            END SELECT

         CASE DEFAULT
            CPABORT("Unsupported Poisson solver")
         END SELECT
      END ASSOCIATE

   END SUBROUTINE pw_eri_green_create

! **************************************************************************************************
!> \brief Adds data for a new row to the csr matrix
!> \param csr_mat ...
!> \param nnz ...
!> \param rdat ...
!> \param rind ...
!> \param irow ...
!> \par History
!>      04.2016 created [JGH]
! **************************************************************************************************
   SUBROUTINE update_csr_matrix(csr_mat, nnz, rdat, rind, irow)

      TYPE(dbcsr_csr_type), INTENT(INOUT)                :: csr_mat
      INTEGER, INTENT(IN)                                :: nnz
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: rdat
      INTEGER, DIMENSION(:), INTENT(IN)                  :: rind
      INTEGER, INTENT(IN)                                :: irow

      INTEGER                                            :: k, nrow, nze, nze_new

      IF (irow /= 0) THEN
         nze = csr_mat%nze_local
         nze_new = nze + nnz
         ! values
         CALL reallocate(csr_mat%nzval_local%r_dp, 1, nze_new)
         csr_mat%nzval_local%r_dp(nze + 1:nze_new) = rdat(1:nnz)
         ! col indices
         CALL reallocate(csr_mat%colind_local, 1, nze_new)
         csr_mat%colind_local(nze + 1:nze_new) = rind(1:nnz)
         ! rows
         nrow = csr_mat%nrows_local
         CALL reallocate(csr_mat%rowptr_local, 1, irow + 1)
         csr_mat%rowptr_local(nrow + 1:irow) = nze + 1
         csr_mat%rowptr_local(irow + 1) = nze_new + 1
         ! nzerow
         CALL reallocate(csr_mat%nzerow_local, 1, irow)
         DO k = nrow + 1, irow
            csr_mat%nzerow_local(k) = csr_mat%rowptr_local(k + 1) - csr_mat%rowptr_local(k)
         END DO
         csr_mat%nrows_local = irow
         csr_mat%nze_local = csr_mat%nze_local + nnz
      END IF
      csr_mat%nze_total = csr_mat%nze_total + nnz
      csr_mat%has_indices = .TRUE.

   END SUBROUTINE update_csr_matrix

! **************************************************************************************************
!> \brief Computes and prints the active orbitals on Cube Files
!> \param input ...
!> \param qs_env the qs_env in which the qs_env lives
!> \param mos ...
! **************************************************************************************************
   SUBROUTINE print_orbital_cubes(input, qs_env, mos)
      TYPE(section_vals_type), POINTER                   :: input
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(mo_set_type), DIMENSION(:), INTENT(IN)        :: mos

      CHARACTER(LEN=default_path_length)                 :: filebody, filename, title
      INTEGER                                            :: i, imo, isp, nmo, str(3), unit_nr
      INTEGER, DIMENSION(:), POINTER                     :: alist, blist, istride
      LOGICAL                                            :: do_mo, explicit_a, explicit_b
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_fm_type), POINTER                          :: mo_coeff
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_list_type), POINTER                  :: particles
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(pw_c1d_gs_type)                               :: wf_g
      TYPE(pw_env_type), POINTER                         :: pw_env
      TYPE(pw_pool_type), POINTER                        :: auxbas_pw_pool
      TYPE(pw_r3d_rs_type)                               :: wf_r
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_subsys_type), POINTER                      :: subsys
      TYPE(section_vals_type), POINTER                   :: dft_section, scf_input

      CALL section_vals_val_get(input, "FILENAME", c_val=filebody)
      CALL section_vals_val_get(input, "STRIDE", i_vals=istride)
      IF (SIZE(istride) == 1) THEN
         str(1:3) = istride(1)
      ELSE IF (SIZE(istride) == 3) THEN
         str(1:3) = istride(1:3)
      ELSE
         CPABORT("STRIDE arguments inconsistent")
      END IF
      CALL section_vals_val_get(input, "ALIST", i_vals=alist, explicit=explicit_a)
      CALL section_vals_val_get(input, "BLIST", i_vals=blist, explicit=explicit_b)

      CALL get_qs_env(qs_env=qs_env, &
                      dft_control=dft_control, &
                      para_env=para_env, &
                      subsys=subsys, &
                      atomic_kind_set=atomic_kind_set, &
                      qs_kind_set=qs_kind_set, &
                      cell=cell, &
                      particle_set=particle_set, &
                      pw_env=pw_env, &
                      input=scf_input)

      CALL qs_subsys_get(subsys, particles=particles)
      !
      CALL pw_env_get(pw_env, auxbas_pw_pool=auxbas_pw_pool)
      CALL auxbas_pw_pool%create_pw(wf_r)
      CALL auxbas_pw_pool%create_pw(wf_g)
      !
      dft_section => section_vals_get_subs_vals(scf_input, "DFT")
      !
      DO isp = 1, SIZE(mos)
         CALL get_mo_set(mo_set=mos(isp), mo_coeff=mo_coeff, nmo=nmo)

         IF (SIZE(mos) > 1) THEN
            SELECT CASE (isp)
            CASE (1)
               CALL write_mo_set_to_output_unit(mos(isp), qs_kind_set, particle_set, &
                                                dft_section, 4, 0, final_mos=.TRUE., spin="ALPHA")
            CASE (2)
               CALL write_mo_set_to_output_unit(mos(isp), qs_kind_set, particle_set, &
                                                dft_section, 4, 0, final_mos=.TRUE., spin="BETA")
            CASE DEFAULT
               CPABORT("Invalid spin")
            END SELECT
         ELSE
            CALL write_mo_set_to_output_unit(mos(isp), qs_kind_set, particle_set, &
                                             dft_section, 4, 0, final_mos=.TRUE.)
         END IF

         DO imo = 1, nmo
            IF (isp == 1 .AND. explicit_a) THEN
               IF (alist(1) == -1) THEN
                  do_mo = .TRUE.
               ELSE
                  do_mo = .FALSE.
                  DO i = 1, SIZE(alist)
                     IF (imo == alist(i)) do_mo = .TRUE.
                  END DO
               END IF
            ELSE IF (isp == 2 .AND. explicit_b) THEN
               IF (blist(1) == -1) THEN
                  do_mo = .TRUE.
               ELSE
                  do_mo = .FALSE.
                  DO i = 1, SIZE(blist)
                     IF (imo == blist(i)) do_mo = .TRUE.
                  END DO
               END IF
            ELSE
               do_mo = .TRUE.
            END IF
            IF (.NOT. do_mo) CYCLE
            CALL calculate_wavefunction(mo_coeff, imo, wf_r, wf_g, atomic_kind_set, &
                                        qs_kind_set, cell, dft_control, particle_set, pw_env)
            IF (para_env%is_source()) THEN
               WRITE (filename, '(A,A1,I4.4,A1,I1.1,A)') TRIM(filebody), "_", imo, "_", isp, ".cube"
               CALL open_file(filename, unit_number=unit_nr, file_status="UNKNOWN", file_action="WRITE")
               WRITE (title, *) "Active Orbital ", imo, " spin ", isp
            ELSE
               unit_nr = -1
            END IF
            CALL cp_pw_to_cube(wf_r, unit_nr, title, particles=particles, stride=istride)
            IF (para_env%is_source()) THEN
               CALL close_file(unit_nr)
            END IF
         END DO
      END DO

      CALL auxbas_pw_pool%give_back_pw(wf_r)
      CALL auxbas_pw_pool%give_back_pw(wf_g)

   END SUBROUTINE print_orbital_cubes

! **************************************************************************************************
!> \brief Writes a FCIDUMP file
!> \param active_space_env ...
!> \param as_input ...
!> \param restricted ...
!> \param check_reference compare the canonical ROKS determinant with the reference energy
!> \par History
!>      04.2016 created [JGH]
! **************************************************************************************************
   SUBROUTINE fcidump(active_space_env, as_input, restricted, check_reference)

      TYPE(active_space_type), POINTER                   :: active_space_env
      TYPE(section_vals_type), POINTER                   :: as_input
      LOGICAL, INTENT(IN)                                :: restricted, check_reference

      CHARACTER(LEN=*), PARAMETER :: roks_warning = &
         "ROKS FCIDUMP spin blocks differ. Check the cell size and the consistency of "// &
         "the SCF exchange and active-space ERI operators."
      REAL(KIND=dp), PARAMETER                           :: roks_fock_tol = 1.0E-6_dp

      INTEGER                                            :: i, i1, i2, i3, i4, isym, iw, m1, m2, &
                                                            ms2, nmo, norb, nspins
      REAL(KIND=dp)                                      :: checksum, esub, spin_difference
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: fmat, fock_diff, pmat
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(eri_fcidump_checksum)                         :: eri_checksum
      TYPE(eri_fcidump_print)                            :: writer

      checksum = 0.0_dp
      spin_difference = 0.0_dp

      logger => cp_get_default_logger()
      iw = cp_print_key_unit_nr(logger, as_input, "FCIDUMP", &
                                extension=".fcidump", file_status="REPLACE", file_action="WRITE", file_form="FORMATTED")
      !
      nspins = active_space_env%nspins
      norb = SIZE(active_space_env%active_orbitals, 1)
      ms2 = active_space_env%multiplicity - 1
      IF (nspins == 1 .OR. restricted) THEN
         ! Closed shell or restricted open-shell
         ASSOCIATE (nelec => active_space_env%nelec_active)

            IF (iw > 0) THEN
               WRITE (iw, "(A,A,I4,A,I4,A,I2,A)") "&FCI", " NORB=", norb, ",NELEC=", nelec, ",MS2=", ms2, ","
               isym = 1
               WRITE (iw, "(A,1000(I1,','))") "  ORBSYM=", (isym, i=1, norb)
               isym = 0
               WRITE (iw, "(A,I1,A)") "  ISYM=", isym, ","
               IF (restricted) WRITE (iw, "(A,I1,A)") "  UHF=", 0, ","
               WRITE (iw, "(A)") " /"
            END IF
            !
            ! Print integrals: ERI
            writer = eri_fcidump_print(iw, 1, 1)
            IF (check_reference) THEN
               writer%nalpha = (nelec + ms2)/2
               writer%nbeta = (nelec - ms2)/2
            END IF
            CALL active_space_env%eri%eri_foreach(1, active_space_env%active_orbitals, &
                                                  writer, 1, 1)
            CALL eri_checksum%set(1, 1)
            CALL active_space_env%eri%eri_foreach(1, active_space_env%active_orbitals, eri_checksum, 1, 1)

            ! Print integrals: Fij
            ! replicate Fock matrix
            nmo = active_space_env%eri%norb
            ALLOCATE (fmat(nmo, nmo))
            CALL replicate_and_symmetrize_matrix(nmo, active_space_env%fock_sub(1), fmat)
            esub = active_space_env%energy_inactive
            IF (restricted) THEN
               ALLOCATE (fock_diff(nmo, nmo), pmat(nmo, nmo))
               CALL replicate_and_symmetrize_matrix(nmo, active_space_env%fock_sub(2), fock_diff)
               fock_diff(:, :) = fmat - fock_diff
               ASSOCIATE (active => active_space_env%active_orbitals(:, 1))
                  spin_difference = MAXVAL(ABS(fock_diff(active, active)))
               END ASSOCIATE
               ! Use one spin-independent operator and preserve the energy at the embedding density.
               fmat(:, :) = fmat - 0.5_dp*fock_diff
               CALL replicate_and_symmetrize_matrix(nmo, active_space_env%p_active(1), pmat)
               esub = esub + 0.5_dp*SUM(fock_diff*pmat)
               CALL replicate_and_symmetrize_matrix(nmo, active_space_env%p_active(2), pmat)
               esub = esub - 0.5_dp*SUM(fock_diff*pmat)
               DEALLOCATE (fock_diff, pmat)
            END IF
            IF (iw > 0) THEN
               i3 = 0; i4 = 0
               DO m1 = 1, SIZE(active_space_env%active_orbitals, 1)
                  i1 = active_space_env%active_orbitals(m1, 1)
                  IF (m1 <= writer%nalpha) writer%determinant_energy = writer%determinant_energy + fmat(i1, i1)
                  IF (m1 <= writer%nbeta) writer%determinant_energy = writer%determinant_energy + fmat(i1, i1)
                  DO m2 = m1, SIZE(active_space_env%active_orbitals, 1)
                     i2 = active_space_env%active_orbitals(m2, 1)
                     checksum = checksum + ABS(fmat(i1, i2))
                     WRITE (iw, "(ES23.16,4I4)") fmat(i1, i2), m1, m2, i3, i4
                  END DO
               END DO
            END IF
            DEALLOCATE (fmat)
            ! Print energy
            i1 = 0; i2 = 0; i3 = 0; i4 = 0
            checksum = checksum + ABS(esub)
            IF (iw > 0) WRITE (iw, "(ES23.16,4I4)") esub, i1, i2, i3, i4
         END ASSOCIATE

      ELSE
         ASSOCIATE (nelec => active_space_env%nelec_active)

            IF (iw > 0) THEN
               WRITE (iw, "(A,A,I4,A,I4,A,I2,A)") "&FCI", " NORB=", norb, ",NELEC=", nelec, ",MS2=", ms2, ","
               isym = 1
               WRITE (iw, "(A,1000(I1,','))") "  ORBSYM=", (isym, i=1, norb)
               isym = 0
               WRITE (iw, "(A,I1,A)") "  ISYM=", isym, ","
               WRITE (iw, "(A,I1,A)") "  UHF=", 1, ","
               WRITE (iw, "(A)") " /"
            END IF
            !
            ! Print integrals: ERI
            ! alpha-alpha
            CALL active_space_env%eri%eri_foreach(1, active_space_env%active_orbitals, &
                                                  eri_fcidump_print(iw, 1, 1), 1, 1)
            CALL eri_checksum%set(1, 1)
            CALL active_space_env%eri%eri_foreach(1, active_space_env%active_orbitals, eri_checksum, 1, 1)
            ! alpha-beta
            CALL active_space_env%eri%eri_foreach(2, active_space_env%active_orbitals, &
                                                  eri_fcidump_print(iw, 1, norb + 1), 1, 2)
            CALL eri_checksum%set(1, norb + 1)
            CALL active_space_env%eri%eri_foreach(2, active_space_env%active_orbitals, eri_checksum, 1, 2)
            ! beta-beta
            CALL active_space_env%eri%eri_foreach(3, active_space_env%active_orbitals, &
                                                  eri_fcidump_print(iw, norb + 1, norb + 1), 2, 2)
            CALL eri_checksum%set(norb + 1, norb + 1)
            CALL active_space_env%eri%eri_foreach(3, active_space_env%active_orbitals, eri_checksum, 2, 2)
            ! Print integrals: Fij
            ! alpha
            nmo = active_space_env%eri%norb
            ALLOCATE (fmat(nmo, nmo))
            CALL replicate_and_symmetrize_matrix(nmo, active_space_env%fock_sub(1), fmat)
            IF (iw > 0) THEN
               i3 = 0; i4 = 0
               DO m1 = 1, norb
                  i1 = active_space_env%active_orbitals(m1, 1)
                  DO m2 = m1, norb
                     i2 = active_space_env%active_orbitals(m2, 1)
                     checksum = checksum + ABS(fmat(i1, i2))
                     WRITE (iw, "(ES23.16,4I4)") fmat(i1, i2), m1, m2, i3, i4
                  END DO
               END DO
            END IF
            DEALLOCATE (fmat)
            ! beta
            ALLOCATE (fmat(nmo, nmo))
            CALL replicate_and_symmetrize_matrix(nmo, active_space_env%fock_sub(2), fmat)
            IF (iw > 0) THEN
               i3 = 0; i4 = 0
               DO m1 = 1, SIZE(active_space_env%active_orbitals, 1)
                  i1 = active_space_env%active_orbitals(m1, 2)
                  DO m2 = m1, SIZE(active_space_env%active_orbitals, 1)
                     i2 = active_space_env%active_orbitals(m2, 2)
                     checksum = checksum + ABS(fmat(i1, i2))
                     WRITE (iw, "(ES23.16,4I4)") fmat(i1, i2), m1 + norb, m2 + norb, i3, i4
                  END DO
               END DO
            END IF
            DEALLOCATE (fmat)
            ! Print energy
            esub = active_space_env%energy_inactive
            i1 = 0; i2 = 0; i3 = 0; i4 = 0
            checksum = checksum + ABS(esub)
            IF (iw > 0) WRITE (iw, "(ES23.16,4I4)") esub, i1, i2, i3, i4
         END ASSOCIATE
      END IF
      !
      CALL cp_print_key_finished_output(iw, logger, as_input, "FCIDUMP")

      !>>
      iw = cp_logger_get_default_io_unit(logger)
      IF (iw > 0) WRITE (iw, '(T4,A,T66,F12.8)') "FCIDUMP| Checksum:", eri_checksum%checksum + checksum
      IF (restricted) THEN
         IF (check_reference .AND. writer%unit_nr > 0 .AND. iw > 0) THEN
            WRITE (iw, '(T4,A,1X,ES23.16)') "FCIDUMP| Reference determinant energy offset [hartree]:", &
               writer%determinant_energy + esub - active_space_env%energy_ref
         END IF
         IF (iw > 0) WRITE (iw, '(T4,A,1X,ES12.5)') &
            "FCIDUMP| Max. ROKS spin-block difference [hartree]:", spin_difference
         IF (spin_difference > roks_fock_tol) THEN
            CPWARN(roks_warning)
         END IF
      END IF
      !<<

   END SUBROUTINE fcidump

! **************************************************************************************************
!> \brief replicate and symmetrize a matrix
!> \param norb the number of orbitals
!> \param distributed_matrix ...
!> \param replicated_matrix ...
! **************************************************************************************************
   SUBROUTINE replicate_and_symmetrize_matrix(norb, distributed_matrix, replicated_matrix)
      INTEGER, INTENT(IN)                                :: norb
      TYPE(cp_fm_type), INTENT(IN)                       :: distributed_matrix
      REAL(dp), DIMENSION(:, :), INTENT(INOUT)           :: replicated_matrix

      INTEGER                                            :: i1, i2
      REAL(dp)                                           :: mval

      replicated_matrix(:, :) = 0.0_dp
      DO i1 = 1, norb
         DO i2 = i1, norb
            CALL cp_fm_get_element(distributed_matrix, i1, i2, mval)
            replicated_matrix(i1, i2) = mval
            replicated_matrix(i2, i1) = mval
         END DO
      END DO
   END SUBROUTINE replicate_and_symmetrize_matrix

! **************************************************************************************************
!> \brief Calculates active space Fock matrix and inactive energy
!> \param active_space_env ...
!> \param restricted ...
!> \par History
!>      06.2016 created [JGH]
! **************************************************************************************************
   SUBROUTINE subspace_fock_matrix(active_space_env, restricted)

      TYPE(active_space_type), POINTER                   :: active_space_env
      LOGICAL, INTENT(IN)                                :: restricted

      INTEGER                                            :: i1, i2, is, norb, nspins
      REAL(KIND=dp)                                      :: eeri, eref, esub, mval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: ks_a_mat, ks_a_ref, ks_b_mat, ks_b_ref, &
                                                            ks_mat, ks_ref, p_a_mat, p_b_mat, p_mat
      TYPE(cp_fm_type), POINTER                          :: matrix, mo_coef
      TYPE(dbcsr_csr_type), POINTER                      :: eri, eri_aa, eri_ab, eri_bb

      eref = active_space_env%energy_ref
      nspins = active_space_env%nspins

      IF (nspins == 1) THEN
         CALL get_mo_set(active_space_env%mos_active(1), nmo=norb, mo_coeff=mo_coef)
         !
         ! Loop over ERI, calculate subspace HF energy and Fock matrix
         !
         ! replicate KS, Core, and P matrices
         ALLOCATE (ks_mat(norb, norb), ks_ref(norb, norb), p_mat(norb, norb))
         ks_ref = 0.0_dp

         ! ks_mat contains the KS/Fock matrix (of full density) projected onto the AS MO subspace (f_ref in eq. 19)
         CALL replicate_and_symmetrize_matrix(norb, active_space_env%ks_sub(1), ks_mat)
         CALL replicate_and_symmetrize_matrix(norb, active_space_env%p_active(1), p_mat)

         ! compute ks_ref = V_H[rho^A] + V_HFX[rho^A]
         eri => active_space_env%eri%eri(1)%csr_mat
         CALL build_subspace_fock_matrix(active_space_env%active_orbitals, eri, p_mat, ks_ref, &
                                         active_space_env%eri%comm_exchange)

         ! compute eeri = E_H[rho^A] + E_HFX[rho^A] as
         ! eeri = 1/2 * (SUM_pq (V_H[rho^A] + V_HFX[rho^A])_pq * D^A_pq)
         eeri = 0.5_dp*SUM(ks_ref*p_mat)

         ! now calculate the inactive energy acoording to eq. 19, that is
         ! esub = E^I = E_ref - f_ref .* D^A + E_H[rho^A] + E_HFX[rho^A]
         ! where f^ref = ks_mat, which is the KS/Fock matrix in MO basis, transformed previously
         ! and is equal to ks_mat = h^0 + V_core + V_H[rho] + V_HFX[rho]
         esub = eref - SUM(ks_mat(1:norb, 1:norb)*p_mat(1:norb, 1:norb)) + eeri

         ! reuse ks_mat to store f^I = f^ref - (V_H[rho^A] + V_HFX[rho^A]) according to eq. 20
         ks_mat(1:norb, 1:norb) = ks_mat(1:norb, 1:norb) - ks_ref(1:norb, 1:norb)
         ! this is now the embedding potential for the AS calculation!

         active_space_env%energy_inactive = esub

         CALL cp_fm_release(active_space_env%fock_sub)
         ALLOCATE (active_space_env%fock_sub(nspins))
         DO is = 1, nspins
            matrix => active_space_env%ks_sub(is)
            CALL cp_fm_create(active_space_env%fock_sub(is), matrix%matrix_struct, &
                              name="Active Fock operator")
         END DO
         matrix => active_space_env%fock_sub(1)
         DO i1 = 1, norb
            DO i2 = 1, norb
               mval = ks_mat(i1, i2)
               CALL cp_fm_set_element(matrix, i1, i2, mval)
            END DO
         END DO
      ELSE

         CALL get_mo_set(active_space_env%mos_active(1), nmo=norb)
         !
         ! Loop over ERI, calculate subspace HF energy and Fock matrix
         !
         ! replicate KS, Core, and P matrices
         ALLOCATE (ks_a_mat(norb, norb), ks_b_mat(norb, norb), &
              &    ks_a_ref(norb, norb), ks_b_ref(norb, norb), &
              &     p_a_mat(norb, norb), p_b_mat(norb, norb))
         ks_a_ref(:, :) = 0.0_dp; ks_b_ref(:, :) = 0.0_dp

         CALL replicate_and_symmetrize_matrix(norb, active_space_env%p_active(1), p_a_mat)
         CALL replicate_and_symmetrize_matrix(norb, active_space_env%p_active(2), p_b_mat)
         CALL replicate_and_symmetrize_matrix(norb, active_space_env%ks_sub(1), ks_a_mat)
         CALL replicate_and_symmetrize_matrix(norb, active_space_env%ks_sub(2), ks_b_mat)
         !
         !
         IF (restricted) THEN
            ! In the restricted case, we use the same ERIs for each spin channel
            eri_aa => active_space_env%eri%eri(1)%csr_mat
            CALL build_subspace_spin_fock_matrix(active_space_env%active_orbitals, eri_aa, eri_aa, p_a_mat, p_b_mat, ks_a_ref, &
                                                 tr_mixed_eri=.FALSE., comm_exchange=active_space_env%eri%comm_exchange, &
                                                 restricted=restricted)
            CALL build_subspace_spin_fock_matrix(active_space_env%active_orbitals, eri_aa, eri_aa, p_b_mat, p_a_mat, ks_b_ref, &
                                                 tr_mixed_eri=.TRUE., comm_exchange=active_space_env%eri%comm_exchange, &
                                                 restricted=restricted)
         ELSE
            eri_aa => active_space_env%eri%eri(1)%csr_mat
            eri_ab => active_space_env%eri%eri(2)%csr_mat
            eri_bb => active_space_env%eri%eri(3)%csr_mat
            CALL build_subspace_spin_fock_matrix(active_space_env%active_orbitals, eri_aa, eri_ab, p_a_mat, p_b_mat, ks_a_ref, &
                                                 tr_mixed_eri=.FALSE., comm_exchange=active_space_env%eri%comm_exchange, &
                                                 restricted=restricted)
            CALL build_subspace_spin_fock_matrix(active_space_env%active_orbitals, eri_bb, eri_ab, p_b_mat, p_a_mat, ks_b_ref, &
                                                 tr_mixed_eri=.TRUE., comm_exchange=active_space_env%eri%comm_exchange, &
                                                 restricted=restricted)
         END IF
         !
         ! calculate energy
         eeri = 0.0_dp
         eeri = 0.5_dp*(SUM(ks_a_ref*p_a_mat) + SUM(ks_b_ref*p_b_mat))
         esub = eref - SUM(ks_a_mat*p_a_mat) - SUM(ks_b_mat*p_b_mat) + eeri
         ks_a_mat(:, :) = ks_a_mat(:, :) - ks_a_ref(:, :)
         ks_b_mat(:, :) = ks_b_mat(:, :) - ks_b_ref(:, :)
         !
         active_space_env%energy_inactive = esub
         !
         CALL cp_fm_release(active_space_env%fock_sub)
         ALLOCATE (active_space_env%fock_sub(nspins))
         DO is = 1, nspins
            matrix => active_space_env%ks_sub(is)
            CALL cp_fm_create(active_space_env%fock_sub(is), matrix%matrix_struct, &
                              name="Active Fock operator")
         END DO

         matrix => active_space_env%fock_sub(1)
         DO i1 = 1, norb
            DO i2 = 1, norb
               mval = ks_a_mat(i1, i2)
               CALL cp_fm_set_element(matrix, i1, i2, mval)
            END DO
         END DO
         matrix => active_space_env%fock_sub(2)
         DO i1 = 1, norb
            DO i2 = 1, norb
               mval = ks_b_mat(i1, i2)
               CALL cp_fm_set_element(matrix, i1, i2, mval)
            END DO
         END DO

      END IF

   END SUBROUTINE subspace_fock_matrix

! **************************************************************************************************
!> \brief build subspace fockian
!> \param active_orbitals the active orbital indices
!> \param eri two electon integrals in MO
!> \param p_mat density matrix
!> \param ks_ref fockian matrix
!> \param comm_exchange ...
! **************************************************************************************************
   SUBROUTINE build_subspace_fock_matrix(active_orbitals, eri, p_mat, ks_ref, comm_exchange)
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: active_orbitals
      TYPE(dbcsr_csr_type), INTENT(IN)                   :: eri
      REAL(dp), DIMENSION(:, :), INTENT(IN)              :: p_mat
      REAL(dp), DIMENSION(:, :), INTENT(INOUT)           :: ks_ref
      TYPE(mp_comm_type), INTENT(IN)                     :: comm_exchange

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_subspace_fock_matrix'

      INTEGER                                            :: handle, i1, i12, i12l, i2, i3, i34, &
                                                            i34l, i4, irptr, m1, m2, nindex, &
                                                            nmo_total, norb
      REAL(dp)                                           :: erint
      TYPE(mp_comm_type)                                 :: mp_group

      CALL timeset(routineN, handle)

      ! Nothing to do
      norb = SIZE(active_orbitals, 1)
      nmo_total = SIZE(p_mat, 1)
      nindex = (nmo_total*(nmo_total + 1))/2
      CALL mp_group%set_handle(eri%mp_group%get_handle())
      DO m1 = 1, norb
         i1 = active_orbitals(m1, 1)
         DO m2 = m1, norb
            i2 = active_orbitals(m2, 1)
            i12 = csr_idx_to_combined(i1, i2, nmo_total)
            IF (MOD(i12 - 1, comm_exchange%num_pe) == comm_exchange%mepos) THEN
               i12l = (i12 - 1)/comm_exchange%num_pe + 1
               irptr = eri%rowptr_local(i12l) - 1
               DO i34l = 1, eri%nzerow_local(i12l)
                  i34 = eri%colind_local(irptr + i34l)
                  CALL csr_idx_from_combined(i34, nmo_total, i3, i4)
                  erint = eri%nzval_local%r_dp(irptr + i34l)
                  ! Coulomb
                  ks_ref(i1, i2) = ks_ref(i1, i2) + erint*p_mat(i3, i4)
                  IF (i3 /= i4) THEN
                     ks_ref(i1, i2) = ks_ref(i1, i2) + erint*p_mat(i3, i4)
                  END IF
                  IF (i12 /= i34) THEN
                     ks_ref(i3, i4) = ks_ref(i3, i4) + erint*p_mat(i1, i2)
                     IF (i1 /= i2) THEN
                        ks_ref(i3, i4) = ks_ref(i3, i4) + erint*p_mat(i1, i2)
                     END IF
                  END IF
                  ! Exchange
                  erint = -0.5_dp*erint
                  ks_ref(i1, i3) = ks_ref(i1, i3) + erint*p_mat(i2, i4)
                  IF (i1 /= i2) THEN
                     ks_ref(i2, i3) = ks_ref(i2, i3) + erint*p_mat(i1, i4)
                  END IF
                  IF (i3 /= i4) THEN
                     ks_ref(i1, i4) = ks_ref(i1, i4) + erint*p_mat(i2, i3)
                  END IF
                  IF (i1 /= i2 .AND. i3 /= i4) THEN
                     ks_ref(i2, i4) = ks_ref(i2, i4) + erint*p_mat(i1, i3)
                  END IF
                  ! The stored integral represents both orders of unequal orbital pairs.
                  IF (i12 /= i34) THEN
                     ks_ref(i3, i1) = ks_ref(i3, i1) + erint*p_mat(i4, i2)
                     IF (i1 /= i2) THEN
                        ks_ref(i3, i2) = ks_ref(i3, i2) + erint*p_mat(i4, i1)
                     END IF
                     IF (i3 /= i4) THEN
                        ks_ref(i4, i1) = ks_ref(i4, i1) + erint*p_mat(i3, i2)
                     END IF
                     IF (i1 /= i2 .AND. i3 /= i4) THEN
                        ks_ref(i4, i2) = ks_ref(i4, i2) + erint*p_mat(i3, i1)
                     END IF
                  END IF
               END DO
            END IF
         END DO
      END DO
      !
      DO m1 = 1, norb
         i1 = active_orbitals(m1, 1)
         DO m2 = m1, norb
            i2 = active_orbitals(m2, 1)
            ks_ref(i2, i1) = ks_ref(i1, i2)
         END DO
      END DO
      CALL mp_group%sum(ks_ref)

      CALL timestop(handle)

   END SUBROUTINE build_subspace_fock_matrix

! **************************************************************************************************
!> \brief build subspace fockian for unrestricted spins
!> \param active_orbitals the active orbital indices
!> \param eri_aa two electon integrals in MO with parallel spins
!> \param eri_ab two electon integrals in MO with anti-parallel spins
!> \param p_a_mat density matrix for up-spin
!> \param p_b_mat density matrix for down-spin
!> \param ks_a_ref fockian matrix for up-spin
!> \param tr_mixed_eri boolean to indicate Coulomb interaction alignment
!> \param comm_exchange ...
!> \param restricted use the common, eightfold-symmetric ERIs for both spin densities
! **************************************************************************************************
   SUBROUTINE build_subspace_spin_fock_matrix(active_orbitals, eri_aa, eri_ab, p_a_mat, p_b_mat, ks_a_ref, tr_mixed_eri, &
                                              comm_exchange, restricted)
      INTEGER, DIMENSION(:, :), INTENT(IN)               :: active_orbitals
      TYPE(dbcsr_csr_type), INTENT(IN)                   :: eri_aa, eri_ab
      REAL(dp), DIMENSION(:, :), INTENT(IN)              :: p_a_mat, p_b_mat
      REAL(dp), DIMENSION(:, :), INTENT(INOUT)           :: ks_a_ref
      LOGICAL, INTENT(IN)                                :: tr_mixed_eri
      TYPE(mp_comm_type), INTENT(IN)                     :: comm_exchange
      LOGICAL, INTENT(IN)                                :: restricted

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_subspace_spin_fock_matrix'

      INTEGER                                            :: handle, i1, i12, i12l, i2, i3, i34, &
                                                            i34l, i4, irptr, m1, m2, nindex, &
                                                            nmo_total, norb, spin1, spin2
      REAL(dp)                                           :: erint, p12, p34
      TYPE(mp_comm_type)                                 :: mp_group

      CALL timeset(routineN, handle)

      norb = SIZE(active_orbitals, 1)
      nmo_total = SIZE(p_a_mat, 1)
      nindex = (nmo_total*(nmo_total + 1))/2
      IF (tr_mixed_eri) THEN
         spin1 = 2
         spin2 = 1
      ELSE
         spin1 = 1
         spin2 = 2
      END IF
      DO m1 = 1, norb
         i1 = active_orbitals(m1, spin1)
         DO m2 = m1, norb
            i2 = active_orbitals(m2, spin1)
            i12 = csr_idx_to_combined(i1, i2, nmo_total)
            IF (MOD(i12 - 1, comm_exchange%num_pe) == comm_exchange%mepos) THEN
               i12l = (i12 - 1)/comm_exchange%num_pe + 1
               irptr = eri_aa%rowptr_local(i12l) - 1
               DO i34l = 1, eri_aa%nzerow_local(i12l)
                  i34 = eri_aa%colind_local(irptr + i34l)
                  CALL csr_idx_from_combined(i34, nmo_total, i3, i4)
                  erint = eri_aa%nzval_local%r_dp(irptr + i34l)
                  ! Coulomb
                  p12 = p_a_mat(i1, i2)
                  p34 = p_a_mat(i3, i4)
                  IF (restricted) THEN
                     p12 = p12 + p_b_mat(i1, i2)
                     p34 = p34 + p_b_mat(i3, i4)
                  END IF
                  IF (i1 /= i2) p12 = 2.0_dp*p12
                  IF (i3 /= i4) p34 = 2.0_dp*p34
                  !F_ij += (ij|kl)*d_kl
                  ks_a_ref(i1, i2) = ks_a_ref(i1, i2) + erint*p34
                  IF (i12 /= i34) THEN
                     !F_kl += (ij|kl)*d_ij
                     ks_a_ref(i3, i4) = ks_a_ref(i3, i4) + erint*p12
                  END IF
                  ! Exchange
                  erint = -1.0_dp*erint
                  !F_ik -= (ij|kl)*d_jl
                  ks_a_ref(i1, i3) = ks_a_ref(i1, i3) + erint*p_a_mat(i2, i4)
                  IF (i1 /= i2) THEN
                     !F_jk -= (ij|kl)*d_il
                     ks_a_ref(i2, i3) = ks_a_ref(i2, i3) + erint*p_a_mat(i1, i4)
                  END IF
                  IF (i3 /= i4) THEN
                     !F_il -= (ij|kl)*d_jk
                     ks_a_ref(i1, i4) = ks_a_ref(i1, i4) + erint*p_a_mat(i2, i3)
                  END IF
                  IF (i1 /= i2 .AND. i3 /= i4) THEN
                     !F_jl -= (ij|kl)*d_ik
                     ks_a_ref(i2, i4) = ks_a_ref(i2, i4) + erint*p_a_mat(i1, i3)
                  END IF
                  IF (i12 /= i34) THEN
                     ks_a_ref(i3, i1) = ks_a_ref(i3, i1) + erint*p_a_mat(i4, i2)
                     IF (i1 /= i2) THEN
                        ks_a_ref(i3, i2) = ks_a_ref(i3, i2) + erint*p_a_mat(i4, i1)
                     END IF
                     IF (i3 /= i4) THEN
                        ks_a_ref(i4, i1) = ks_a_ref(i4, i1) + erint*p_a_mat(i3, i2)
                     END IF
                     IF (i1 /= i2 .AND. i3 /= i4) THEN
                        ks_a_ref(i4, i2) = ks_a_ref(i4, i2) + erint*p_a_mat(i3, i1)
                     END IF
                  END IF
               END DO
            END IF
         END DO
      END DO
      !

      ! Shared-orbital Coulomb contributions from both spins were included above.
      IF (.NOT. restricted) THEN
         DO m1 = 1, norb
            i1 = active_orbitals(m1, 1)
            DO m2 = m1, norb
               i2 = active_orbitals(m2, 1)
               i12 = csr_idx_to_combined(i1, i2, nmo_total)
               IF (MOD(i12 - 1, comm_exchange%num_pe) == comm_exchange%mepos) THEN
                  i12l = (i12 - 1)/comm_exchange%num_pe + 1
                  irptr = eri_ab%rowptr_local(i12l) - 1
                  DO i34l = 1, eri_ab%nzerow_local(i12l)
                     i34 = eri_ab%colind_local(irptr + i34l)
                     CALL csr_idx_from_combined(i34, nmo_total, i3, i4)
                     erint = eri_ab%nzval_local%r_dp(irptr + i34l)
                     ! Coulomb
                     IF (tr_mixed_eri) THEN
                        !F_kl += (kl beta|ij alpha )*d_alpha_ij
                        ks_a_ref(i3, i4) = ks_a_ref(i3, i4) + erint*p_b_mat(i1, i2)
                        IF (i1 /= i2) ks_a_ref(i3, i4) = ks_a_ref(i3, i4) + erint*p_b_mat(i1, i2)
                     ELSE
                        !F_ij += (ij alpha|kl beta )*d_beta_kl
                        ks_a_ref(i1, i2) = ks_a_ref(i1, i2) + erint*p_b_mat(i3, i4)
                        IF (i3 /= i4) ks_a_ref(i1, i2) = ks_a_ref(i1, i2) + erint*p_b_mat(i3, i4)
                     END IF
                  END DO
               END IF
            END DO
         END DO
      END IF
      !
      DO m1 = 1, norb
         i1 = active_orbitals(m1, spin1)
         DO m2 = m1, norb
            i2 = active_orbitals(m2, spin1)
            ks_a_ref(i2, i1) = ks_a_ref(i1, i2)
         END DO
      END DO
      CALL mp_group%set_handle(eri_aa%mp_group%get_handle())
      CALL mp_group%sum(ks_a_ref)

      CALL timestop(handle)

   END SUBROUTINE build_subspace_spin_fock_matrix

! **************************************************************************************************
!> \brief Update the density matrix in AO basis with the active density contribution
!> \param active_space_env the active space environment
!> \param rho_ao the density matrix in AO basis
! **************************************************************************************************
   SUBROUTINE update_density_ao(active_space_env, rho_ao)
      TYPE(active_space_type), POINTER                   :: active_space_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: rho_ao

      INTEGER                                            :: ispin, nao, nmo, nspins
      TYPE(cp_fm_type)                                   :: R, U
      TYPE(cp_fm_type), POINTER                          :: C_active, p_active_mo
      TYPE(dbcsr_type), POINTER                          :: p_inactive_ao
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos_active

      ! Transform the AS density matrix P_MO to the atomic orbital basis,
      ! this is simply C * P_MO * C^T
      nspins = active_space_env%nspins
      mos_active => active_space_env%mos_active
      DO ispin = 1, nspins
         ! size of p_inactive_ao is (nao x nao)
         p_inactive_ao => active_space_env%pmat_inactive(ispin)%matrix

         ! copy p_inactive_ao to rho_ao
         CALL dbcsr_copy(rho_ao(ispin)%matrix, p_inactive_ao)

         ! size of p_active_mo is (nmo x nmo)
         p_active_mo => active_space_env%p_active(ispin)

         ! calculate R = p_mo
         CALL cp_fm_create(R, p_active_mo%matrix_struct)
         CALL cp_fm_to_fm(p_active_mo, R)

         ! calculate U = C * p_mo
         CALL get_mo_set(mos_active(ispin), mo_coeff=C_active, nao=nao, nmo=nmo)
         CALL cp_fm_create(U, C_active%matrix_struct)
         CALL parallel_gemm("N", "N", nao, nmo, nmo, 1.0_dp, C_active, R, 0.0_dp, U)

         CALL cp_dbcsr_plus_fm_fm_t(sparse_matrix=rho_ao(ispin)%matrix, &
                                    matrix_v=U, matrix_g=C_active, ncol=nmo, alpha=1.0_dp)

         CALL cp_fm_release(R)
         CALL cp_fm_release(U)
      END DO

   END SUBROUTINE update_density_ao

! **************************************************************************************************
!> \brief Print each value on the master node
!> \param this object reference
!> \param i i-index
!> \param j j-index
!> \param k k-index
!> \param l l-index
!> \param val value of the integral at (i,j,k.l)
!> \return always true to dump all integrals
! **************************************************************************************************
   LOGICAL FUNCTION eri_fcidump_print_func(this, i, j, k, l, val) RESULT(cont)
      CLASS(eri_fcidump_print), INTENT(INOUT)            :: this
      INTEGER, INTENT(IN)                                :: i, j, k, l
      REAL(KIND=dp), INTENT(IN)                          :: val

      ! write to the actual file only on the master
      IF (this%unit_nr > 0) THEN
         WRITE (this%unit_nr, "(ES23.16,4I4)") val, i + this%bra_start - 1, j + this%bra_start - 1, &
              &                                     k + this%ket_start - 1, l + this%ket_start - 1
         ! Each spatial integral is emitted once per permutation class.
         IF (MAX(i, j, k, l) <= this%nalpha) THEN
            IF (i == j .AND. k == l) THEN
               IF (i == k) THEN
                  IF (i <= this%nbeta) this%determinant_energy = this%determinant_energy + val
               ELSE
                  this%determinant_energy = this%determinant_energy + &
                                            MERGE(2, 1, i <= this%nbeta)*MERGE(2, 1, k <= this%nbeta)*val
               END IF
            ELSE IF (i == k .AND. j == l) THEN
               this%determinant_energy = this%determinant_energy - MERGE(2, 1, MAX(i, j) <= this%nbeta)*val
            END IF
         END IF
      END IF

      cont = .TRUE.
   END FUNCTION eri_fcidump_print_func

! **************************************************************************************************
!> \brief checksum each value on the master node
!> \param this object reference
!> \param i i-index
!> \param j j-index
!> \param k k-index
!> \param l l-index
!> \param val value of the integral at (i,j,k.l)
!> \return always true to dump all integrals
! **************************************************************************************************
   LOGICAL FUNCTION eri_fcidump_checksum_func(this, i, j, k, l, val) RESULT(cont)
      CLASS(eri_fcidump_checksum), INTENT(INOUT)         :: this
      INTEGER, INTENT(IN)                                :: i, j, k, l
      REAL(KIND=dp), INTENT(IN)                          :: val

      MARK_USED(i)
      MARK_USED(j)
      MARK_USED(k)
      MARK_USED(l)

      this%checksum = this%checksum + ABS(val)

      cont = .TRUE.
   END FUNCTION eri_fcidump_checksum_func

! **************************************************************************************************
!> \brief Compute and print the AS rdm and the natural orbitals occupation numbers
!> \param active_space_env active space environment
!> \param iw output unit
!> \param ensemble_density Verified alpha or spin-summed density in the final field
!> \param ensemble_beta Verified beta density in the final field
!> \author Stefano Battaglia
! **************************************************************************************************
   SUBROUTINE print_pmat_noon(active_space_env, iw, ensemble_density, ensemble_beta)
      TYPE(active_space_type), POINTER                   :: active_space_env
      INTEGER                                            :: iw
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: ensemble_density, ensemble_beta

      INTEGER                                            :: i1, i2, ii, ispin, jm, m1, m2, &
                                                            nmo_active, nspins
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: noon, pmat
      TYPE(cp_fm_type), POINTER                          :: p_active

      nspins = active_space_env%nspins
      nmo_active = active_space_env%nmo_active

      ALLOCATE (noon(nmo_active, nspins))
      ALLOCATE (pmat(nmo_active, nmo_active))

      DO ispin = 1, nspins
         p_active => active_space_env%p_active(ispin)
         noon(:, ispin) = 0.0_dp
         pmat = 0.0_dp

         IF (PRESENT(ensemble_density)) THEN
            IF (ispin == 1) THEN
               pmat(:, :) = RESHAPE(ensemble_density, SHAPE(pmat))
            ELSE
               CPASSERT(PRESENT(ensemble_beta))
               pmat(:, :) = RESHAPE(ensemble_beta, SHAPE(pmat))
            END IF
         ELSE
            DO i1 = 1, nmo_active
               m1 = active_space_env%active_orbitals(i1, ispin)
               DO i2 = 1, nmo_active
                  m2 = active_space_env%active_orbitals(i2, ispin)
                  CALL cp_fm_get_element(p_active, m1, m2, pmat(i1, i2))
               END DO
            END DO
         END IF

         IF (iw > 0) THEN
            WRITE (iw, '(/,T3,A,I2,A)') "Active space density matrix for spin ", ispin
            DO i1 = 1, nmo_active
               IF (PRESENT(ensemble_density)) THEN
                  WRITE (iw, '(T3,*(1X,ES20.12))') pmat(i1, :)
                  CYCLE
               END IF
               DO ii = 1, nmo_active, 8
                  jm = MIN(7, nmo_active - ii)
                  WRITE (iw, '(T3,6(F9.4))') (pmat(i1, ii + i2), i2=0, jm)
               END DO
            END DO
         END IF

         ! diagonalize the density matrix
         CALL diamat_all(pmat, noon(:, ispin))

         IF (iw > 0) THEN
            WRITE (iw, '(/,T3,A,I2,A)') "Natural orbitals occupation numbers for spin ", ispin
            DO i1 = 1, nmo_active, 8
               jm = MIN(7, nmo_active - i1)
               ! noons are stored in ascending order, so reverse-print them
               WRITE (iw, '(T3,6(F9.4))') (noon(nmo_active - i1 - i2 + 1, ispin), i2=0, jm)
            END DO
         END IF

      END DO

      DEALLOCATE (noon)
      DEALLOCATE (pmat)

   END SUBROUTINE print_pmat_noon

! **************************************************************************************************
!> \brief Run range-separated DFT embedding with the local FCI active-space solver.
!> \param qs_env Quickstep environment
!> \param active_space_env active-space environment
!> \param as_input ACTIVE_SPACE input section
! **************************************************************************************************
   SUBROUTINE local_fci_embedding(qs_env, active_space_env, as_input)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(active_space_type), POINTER                   :: active_space_env
      TYPE(section_vals_type), POINTER                   :: as_input

      CHARACTER(LEN=*), PARAMETER :: routineN = 'local_fci_embedding'

      CHARACTER(LEN=15)                                  :: update_label
      INTEGER                                            :: handle, iter, iw, max_iter
      LOGICAL                                            :: converged, do_scf_embedding, ensemble
      REAL(KIND=dp)                                      :: delta_E, energy_corr, energy_new, &
                                                            energy_old, energy_scf, eps_iter, &
                                                            eps_rdm, rdm_residual, t1, t2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: p_act_mo_a, p_act_mo_b
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: rho_ao
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(fci_ensemble_type)                            :: state
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos_active
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho

      CALL timeset(routineN, handle)

      t1 = m_walltime()
      logger => cp_get_default_logger()
      iw = cp_logger_get_default_io_unit(logger)

      CALL get_qs_env(qs_env, para_env=para_env, dft_control=dft_control)

      CALL section_vals_val_get(as_input, "SCF_EMBEDDING", l_val=do_scf_embedding)
      active_space_env%do_scf_embedding = do_scf_embedding
      CALL section_vals_val_get(as_input, "MAX_ITER", i_val=max_iter)
      IF (max_iter < 0) CPABORT("Specify a non-negative number of max iterations.")
      CALL section_vals_val_get(as_input, "EPS_ITER", r_val=eps_iter)
      IF (eps_iter < 0.0_dp) CPABORT("Specify a non-negative convergence threshold.")
      CALL section_vals_val_get(as_input, "EPS_RDM", r_val=eps_rdm)
      IF (.NOT. (eps_rdm >= 0.0_dp)) CPABORT("EPS_RDM must be non-negative.")

      CALL get_qs_env(qs_env, rho=rho, energy=energy, ks_env=ks_env)
      CALL qs_rho_get(rho, rho_ao=rho_ao)

      CALL section_vals_val_get(as_input, "FCI_ENSEMBLE", l_val=ensemble)
      IF (ensemble) THEN
         CALL section_vals_val_get(as_input, "EPS_FCI_GAP", r_val=state%gap)
         IF (.NOT. (state%gap > 0.0_dp .AND. eps_rdm > 0.0_dp) .OR. max_iter < 2) THEN
            CPABORT("FCI_ENSEMBLE requires positive EPS_FCI_GAP and EPS_RDM and MAX_ITER >= 2.")
         END IF
      END IF
      IF (iw > 0) THEN
         WRITE (UNIT=iw, FMT="(/,T2,A,/)") &
            "RANGE-SEPARATED DFT EMBEDDING WITH LIBFCI SOLVER"
         WRITE (iw, '(T3,A,T68,I12)') "Max. iterations", max_iter
         WRITE (iw, '(T3,A,T68,E12.4)') "Energy threshold", eps_iter
         WRITE (iw, '(T3,A,T68,E12.4)') "1-RDM threshold", eps_rdm
         IF (ensemble) THEN
            IF (active_space_env%nspins == 1) THEN
               WRITE (iw, '(T3,A,T68,E12.4)') "T=0 singlet ensemble (Davidson) gap threshold [Ha]", state%gap
            ELSE
               WRITE (iw, '(T3,A,T68,E12.4)') "T=0 ensemble (Davidson) gap threshold [Ha]", state%gap
            END IF
            WRITE (iw, '(T3,A)') "Trial rows show proposed steps. Only Verified reports the raw ensemble residual."
         ELSE
            WRITE (iw, '(T3,A,T68,A)') "Density mixer", TRIM(active_space_mixing_label(active_space_env))
            WRITE (iw, '(T3,A,T66,F14.2)') "Mixing alpha", active_space_env%alpha
         END IF
         WRITE (UNIT=iw, FMT="(/,T3,A,T11,A,T21,A,T34,A,T55,A,T75,A,T84,A,/,T3,A)") &
            "Iter", "Update", "Time", "Corr. energy", "Total energy", "Change", "Max |dP|", REPEAT("-", 90)
      END IF

      iter = 0
      converged = .FALSE.
      energy_scf = active_space_env%energy_ref
      energy_new = energy_scf
      mos_active => active_space_env%mos_active

      DO WHILE (iter < max_iter)
         iter = iter + 1

         IF (ensemble) THEN
            CALL solve_fci_ensemble(state, active_space_env, para_env, eps_iter, eps_rdm, p_act_mo_a, p_act_mo_b)
            update_label = MERGE("Verified", "Trial   ", state%verified)
         ELSE
            CALL solve_active_space_fci(active_space_env, para_env, p_act_mo_a, p_act_mo_b)
            update_label = active_space_mixing_label(active_space_env)
         END IF
         active_space_env%energy_total = active_space_env%energy_inactive + active_space_env%energy_active

         energy_old = energy_new
         energy_new = active_space_env%energy_total
         energy_corr = energy_new - energy_scf
         delta_E = energy_new - energy_old
         converged = do_scf_embedding .AND. ABS(delta_E) <= eps_iter
         IF (ensemble) converged = converged .AND. state%verified
         CALL update_active_density(p_act_mo_a, active_space_env, eps_rdm, rdm_residual, converged, p_act_mo_b)

         t2 = t1
         t1 = m_walltime()
         IF (iw > 0) THEN
            WRITE (UNIT=iw, &
                   FMT="(T3,I4,T11,A,T19,F6.1,T28,F18.10,T49,F18.10,T70,ES11.2,T82,ES11.2)") &
               iter, TRIM(update_label), &
               t1 - t2, energy_corr, energy_new, delta_E, rdm_residual
            IF (ensemble .AND. converged) THEN
               IF (active_space_env%nspins == 1) THEN
                  WRITE (iw, '(T3,A,I6)') "Ensemble singlets:", state%cluster_size
               ELSE
                  WRITE (iw, '(T3,A,I6)') "Ensemble states:", state%cluster_size
               END IF
               WRITE (iw, '(T3,A,ES18.10)') "Ensemble width [Ha]:", state%width
               WRITE (iw, '(T3,A,ES18.10)') "Ensemble residual:", state%residual
               WRITE (iw, '(T3,A,*(1X,F16.12))') "Ensemble weights:", state%weights
            END IF
            CALL m_flush(iw)
         END IF

         ! Keep the Hamiltonian whose energy and density passed both tests.
         IF (converged .AND. eps_rdm > 0.0_dp) EXIT

         CALL update_density_ao(active_space_env, rho_ao)
         CALL qs_rho_update_rho(rho, qs_env=qs_env)
         CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.)
         CALL evaluate_core_matrix_traces(qs_env)
         CALL qs_ks_build_kohn_sham_matrix(qs_env, calculate_forces=.FALSE., &
                                           just_energy=.FALSE., &
                                           ext_xc_section=active_space_env%xc_section)

         active_space_env%energy_ref = energy%total
         CALL calculate_operators(mos_active, qs_env, active_space_env)
         CALL subspace_fock_matrix(active_space_env, dft_control%roks)

         IF (.NOT. active_space_env%do_scf_embedding) THEN
            IF (iw > 0) THEN
               WRITE (UNIT=iw, FMT="(/,T3,A,I5,A)") &
                  "*** one-shot embedding correction finished ***"
            END IF
            converged = .TRUE.
            EXIT
         END IF
         IF (converged) EXIT
      END DO

      IF (ensemble) THEN
         CALL release_fci_ensemble(state)
         IF (.NOT. converged) CPABORT("FCI_ENSEMBLE failed to converge.")
      END IF
      IF (iw > 0 .AND. do_scf_embedding) THEN
         IF (converged) THEN
            WRITE (iw, "(/,T3,A,I5,A)") "*** rs-DFT embedding run converged in ", iter, " iteration(s) ***"
         ELSE
            WRITE (iw, "(/,T3,A,I5,A)") "*** rs-DFT embedding did not converge after ", iter, " iteration(s) ***"
         END IF
      END IF

      energy%total = active_space_env%energy_total

      IF (iw > 0) THEN
         WRITE (UNIT=iw, FMT="(/,T3,A)") &
            "Final energy contributions:"
         WRITE (UNIT=iw, FMT="(T6,A,T56,F20.10)") &
            "Inactive energy:", active_space_env%energy_inactive
         WRITE (UNIT=iw, FMT="(T6,A,T56,F20.10)") &
            "Active energy:", active_space_env%energy_active
         WRITE (UNIT=iw, FMT="(T6,A,T56,F20.10)") &
            "Correlation energy:", energy_corr
         WRITE (UNIT=iw, FMT="(T6,A,T56,F20.10)") &
            "Total rs-DFT energy:", active_space_env%energy_total
      END IF

      IF (ensemble) THEN
         CALL print_pmat_noon(active_space_env, iw, p_act_mo_a, p_act_mo_b)
      ELSE
         CALL print_pmat_noon(active_space_env, iw)
      END IF
      CALL para_env%sync()
      CALL timestop(handle)

   END SUBROUTINE local_fci_embedding

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param active_space_env ...
!> \param as_input ...
! **************************************************************************************************
   SUBROUTINE rsdft_embedding(qs_env, active_space_env, as_input)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(active_space_type), POINTER                   :: active_space_env
      TYPE(section_vals_type), POINTER                   :: as_input

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'rsdft_embedding'
      INTEGER                                            :: handle

#ifdef __NO_SOCKETS
      CALL timeset(routineN, handle)
      CPABORT("CP2K was compiled with the __NO_SOCKETS option!")
      MARK_USED(qs_env)
      MARK_USED(active_space_env)
      MARK_USED(as_input)
#else

      INTEGER                                            :: iw, client_fd, socket_fd, iter, max_iter
      LOGICAL                                            :: converged, do_scf_embedding, ionode
      REAL(KIND=dp)                                      :: delta_E, energy_corr, energy_new, &
                                                            energy_old, energy_scf, eps_iter, eps_rdm, &
                                                            rdm_residual, t1, t2
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: p_act_mo_a, p_act_mo_b
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: rho_ao
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos_active
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(qs_energy_type), POINTER                      :: energy
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(qs_rho_type), POINTER                         :: rho
      TYPE(dft_control_type), POINTER                    :: dft_control

      CALL timeset(routineN, handle)

      t1 = m_walltime()

      logger => cp_get_default_logger()
      iw = cp_logger_get_default_io_unit(logger)

      CALL get_qs_env(qs_env, para_env=para_env, dft_control=dft_control)
      ionode = para_env%is_source()

      ! get info from the input
      CALL section_vals_val_get(as_input, "SCF_EMBEDDING", l_val=do_scf_embedding)
      active_space_env%do_scf_embedding = do_scf_embedding
      CALL section_vals_val_get(as_input, "MAX_ITER", i_val=max_iter)
      IF (max_iter < 0) CPABORT("Specify a non-negative number of max iterations.")
      CALL section_vals_val_get(as_input, "EPS_ITER", r_val=eps_iter)
      IF (eps_iter < 0.0_dp) CPABORT("Specify a non-negative convergence threshold.")
      CALL section_vals_val_get(as_input, "EPS_RDM", r_val=eps_rdm)
      IF (.NOT. (eps_rdm >= 0.0_dp)) CPABORT("EPS_RDM must be non-negative.")

      ! create the socket and wait for the client to connect
      CALL initialize_socket(socket_fd, client_fd, as_input, ionode)
      CALL para_env%sync()

      ! send two-electron integrals to the client
      CALL send_eri_to_client(client_fd, active_space_env, para_env)

      ! get pointer to density in ao basis
      CALL get_qs_env(qs_env, rho=rho, energy=energy, ks_env=ks_env)
      CALL qs_rho_get(rho, rho_ao=rho_ao)

      IF (iw > 0) THEN
         WRITE (UNIT=iw, FMT="(/,T2,A,/)") &
            "RANGE-SEPARATED DFT EMBEDDING SELF-CONSISTENT OPTIMIZATION"

         WRITE (iw, '(T3,A,T68,I12)') "Max. iterations", max_iter
         WRITE (iw, '(T3,A,T68,E12.4)') "Energy threshold", eps_iter
         WRITE (iw, '(T3,A,T68,E12.4)') "1-RDM threshold", eps_rdm
         WRITE (iw, '(T3,A,T68,A)') "Density mixer", TRIM(active_space_mixing_label(active_space_env))
         WRITE (iw, '(T3,A,T66,F14.2)') "Mixing alpha", active_space_env%alpha

         WRITE (UNIT=iw, FMT="(/,T3,A,T11,A,T21,A,T34,A,T55,A,T75,A,T84,A,/,T3,A)") &
            "Iter", "Update", "Time", "Corr. energy", "Total energy", "Change", "Max |dP|", REPEAT("-", 90)
      END IF
      ! TODO: consider using an iteration level

      iter = 0
      converged = .FALSE.
      ! store the scf energy
      energy_scf = active_space_env%energy_ref
      energy_new = energy_scf
      mos_active => active_space_env%mos_active
      ! CALL set_qs_env(qs_env, active_space=active_space_env)

      ! start the self-consistent embedding loop
      DO WHILE (iter < max_iter)
         iter = iter + 1

         ! send V_emb and E_ina to the active space solver and update
         ! the active space environment with the new active energy and density
         CALL send_fock_to_client(client_fd, active_space_env, para_env, p_act_mo_a, p_act_mo_b)

         ! update energies
         energy_old = energy_new
         energy_new = active_space_env%energy_total
         energy_corr = energy_new - energy_scf
         delta_E = energy_new - energy_old
         converged = do_scf_embedding .AND. ABS(delta_E) <= eps_iter
         CALL update_active_density(p_act_mo_a, active_space_env, eps_rdm, rdm_residual, converged, p_act_mo_b)

         ! get timer
         t2 = t1
         t1 = m_walltime()
         ! print out progress
         IF ((iw > 0)) THEN
            WRITE (UNIT=iw, &
                   FMT="(T3,I4,T11,A,T19,F6.1,T28,F18.10,T49,F18.10,T70,ES11.2,T82,ES11.2)") &
               iter, TRIM(active_space_mixing_label(active_space_env)), &
               t1 - t2, energy_corr, energy_new, delta_E, rdm_residual
            CALL m_flush(iw)
         END IF

         ! Keep the Hamiltonian whose energy and density passed both tests.
         IF (converged .AND. eps_rdm > 0.0_dp) EXIT

         ! update total density in AO basis with the AS contribution
         CALL update_density_ao(active_space_env, rho_ao) ! rho_ao is updated

         ! calculate F_ks in AO basis (which contains Vxc) with the new density
         CALL qs_rho_update_rho(rho, qs_env=qs_env) ! updates rho_r and rho_g using rho_ao
         CALL qs_ks_did_change(qs_env%ks_env, rho_changed=.TRUE.) ! set flags about the change
         ! Re-evaluate the traces between the density matrix and the core Hamiltonians
         CALL evaluate_core_matrix_traces(qs_env)
         ! the ks matrix will be rebuilt so this is fine now
         ! CALL set_ks_env(qs_env%ks_env, potential_changed=.FALSE.)
         CALL qs_ks_build_kohn_sham_matrix(qs_env, calculate_forces=.FALSE., &
                                           just_energy=.FALSE., &
                                           ext_xc_section=active_space_env%xc_section)

         ! update the reference energy
         active_space_env%energy_ref = energy%total

         ! transform KS/Fock, Vxc and Hcore from AO to MO basis
         CALL calculate_operators(mos_active, qs_env, active_space_env)

         ! calculate the new inactive energy and embedding potential
         CALL subspace_fock_matrix(active_space_env, dft_control%roks)

         ! check if it is a one-shot correction
         IF (.NOT. active_space_env%do_scf_embedding) THEN
            IF (iw > 0) THEN
               WRITE (UNIT=iw, FMT="(/,T3,A,I5,A)") &
                  "*** one-shot embedding correction finished ***"
            END IF
            converged = .TRUE.
            EXIT
         END IF
         IF (converged) EXIT
      END DO

      IF (iw > 0 .AND. do_scf_embedding) THEN
         IF (converged) THEN
            WRITE (iw, "(/,T3,A,I5,A)") "*** rs-DFT embedding run converged in ", iter, " iteration(s) ***"
         ELSE
            WRITE (iw, "(/,T3,A,I5,A)") "*** rs-DFT embedding did not converge after ", iter, " iteration(s) ***"
         END IF
      END IF

      ! update qs total energy to the final rs-DFT energy
      energy%total = active_space_env%energy_total

      ! print final energy contributions
      IF (iw > 0) THEN
         WRITE (UNIT=iw, FMT="(/,T3,A)") &
            "Final energy contributions:"
         WRITE (UNIT=iw, FMT="(T6,A,T56,F20.10)") &
            "Inactive energy:", active_space_env%energy_inactive
         WRITE (UNIT=iw, FMT="(T6,A,T56,F20.10)") &
            "Active energy:", active_space_env%energy_active
         WRITE (UNIT=iw, FMT="(T6,A,T56,F20.10)") &
            "Correlation energy:", energy_corr
         WRITE (UNIT=iw, FMT="(T6,A,T56,F20.10)") &
            "Total rs-DFT energy:", active_space_env%energy_total
      END IF

      ! print the AS rdm and the natural orbital occupation numbers
      CALL print_pmat_noon(active_space_env, iw)

      CALL finalize_socket(socket_fd, client_fd, as_input, ionode)
      CALL para_env%sync()
#endif

      CALL timestop(handle)

   END SUBROUTINE rsdft_embedding

#ifndef __NO_SOCKETS
! **************************************************************************************************
!> \brief Creates the socket and waits for an external client to connect
!> \param socket_fd the socket file descriptor
!> \param client_fd the client file descriptor
!> \param as_input active space inpute section
!> \param ionode logical flag indicating if the process is the master
! **************************************************************************************************
   SUBROUTINE initialize_socket(socket_fd, client_fd, as_input, ionode)
      INTEGER, INTENT(OUT)                               :: socket_fd, client_fd
      TYPE(section_vals_type), INTENT(IN), POINTER       :: as_input
      LOGICAL, INTENT(IN)                                :: ionode

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'initialize_socket'
      INTEGER, PARAMETER                                 :: backlog = 10

      CHARACTER(LEN=default_path_length)                 :: hostname
      INTEGER                                            :: handle, iw, port, protocol
      LOGICAL                                            :: inet
      TYPE(cp_logger_type), POINTER                      :: logger

      CALL timeset(routineN, handle)

      logger => cp_get_default_logger()
      iw = cp_logger_get_default_io_unit(logger)

      ! protocol == 0 for UNIX, protocol > 0 for INET
      CALL section_vals_val_get(as_input, "SOCKET%INET", l_val=inet)
      IF (inet) THEN
         protocol = 1
      ELSE
         protocol = 0
      END IF
      CALL section_vals_val_get(as_input, "SOCKET%HOST", c_val=hostname)
      CALL section_vals_val_get(as_input, "SOCKET%PORT", i_val=port)

      IF (ionode) THEN
         CALL open_bind_socket(socket_fd, protocol, port, TRIM(hostname)//C_NULL_CHAR)
         WRITE (iw, '(/,T2,A,A)') "@SERVER: Created socket with address ", TRIM(hostname)
         CALL listen_socket(socket_fd, backlog)

         ! wait until a connetion request arrives
         WRITE (iw, '(T2,A)') "@SERVER: Waiting for requests..."
         CALL accept_socket(socket_fd, client_fd)
         WRITE (iw, '(T2,A,I2)') "@SERVER: Accepted socket with fd ", client_fd
      END IF

      CALL timestop(handle)

   END SUBROUTINE initialize_socket

! **************************************************************************************************
!> \brief Closes the connection to the socket and deletes the file
!> \param socket_fd the socket file descriptor
!> \param client_fd the client file descriptor
!> \param as_input active space inpute section
!> \param ionode logical flag indicating if the process is the master
! **************************************************************************************************
   SUBROUTINE finalize_socket(socket_fd, client_fd, as_input, ionode)
      INTEGER, INTENT(IN)                                :: socket_fd, client_fd
      TYPE(section_vals_type), INTENT(IN), POINTER       :: as_input
      LOGICAL, INTENT(IN)                                :: ionode

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'finalize_socket'
      INTEGER, PARAMETER                                 :: header_len = 12

      CHARACTER(LEN=default_path_length)                 :: hostname
      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      CALL section_vals_val_get(as_input, "SOCKET%HOST", c_val=hostname)

      IF (ionode) THEN
         ! signal the client to quit
         CALL writebuffer(client_fd, "QUIT        ", header_len)
         ! close the connection
         CALL close_socket(client_fd)
         CALL close_socket(socket_fd)

         ! delete the socket file
         IF (file_exists(TRIM(hostname))) THEN
            CALL remove_socket_file(TRIM(hostname)//C_NULL_CHAR)
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE finalize_socket

! **************************************************************************************************
!> \brief Sends the two-electron integrals to the client vie the socket
!> \param client_fd the client file descriptor
!> \param active_space_env active space environment
!> \param para_env parallel environment
! **************************************************************************************************
   SUBROUTINE send_eri_to_client(client_fd, active_space_env, para_env)
      INTEGER, INTENT(IN)                                :: client_fd
      TYPE(active_space_type), INTENT(IN), POINTER       :: active_space_env
      TYPE(mp_para_env_type), INTENT(IN), POINTER        :: para_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'send_eri_to_client'
      INTEGER, PARAMETER                                 :: header_len = 12

      CHARACTER(LEN=default_string_length)               :: header
      INTEGER                                            :: handle, iw
      LOGICAL                                            :: ionode, restricted_orbitals
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eri_aa, eri_ab, eri_bb, s_ab
      TYPE(cp_logger_type), POINTER                      :: logger

      CALL timeset(routineN, handle)

      logger => cp_get_default_logger()
      iw = cp_logger_get_default_io_unit(logger)
      ionode = para_env%is_source()
      restricted_orbitals = active_space_env%restricted_orbitals

      ALLOCATE (eri_aa(active_space_env%nmo_active**4))
      CALL eri_to_array(active_space_env%eri, eri_aa, active_space_env%active_orbitals, 1, 1)
      IF (active_space_env%nspins == 2) THEN
         ALLOCATE (eri_ab(active_space_env%nmo_active**4))
         ALLOCATE (eri_bb(active_space_env%nmo_active**4))
         IF (restricted_orbitals) THEN
            eri_ab(:) = eri_aa
            eri_bb(:) = eri_aa
         ELSE
            CALL eri_to_array(active_space_env%eri, eri_ab, active_space_env%active_orbitals, 1, 2)
            CALL eri_to_array(active_space_env%eri, eri_bb, active_space_env%active_orbitals, 2, 2)
         END IF
         ! get the overlap_ab matrix into Fortran array
         ALLOCATE (s_ab(active_space_env%nmo_active**2))
         ASSOCIATE (act_indices_a => active_space_env%active_orbitals(:, 1), &
                    act_indices_b => active_space_env%active_orbitals(:, 2))
            CALL subspace_matrix_to_array(active_space_env%sab_sub(1), s_ab, act_indices_a, act_indices_b)
         END ASSOCIATE
      END IF

      ! ask the status of the client
      IF (ionode) CALL writebuffer(client_fd, "STATUS      ", header_len)
      DO
         header = ""
         CALL para_env%sync()
         IF (ionode) THEN
            ! IF (iw > 0) WRITE(iw, *) "@SERVER: Waiting for messages..."
            CALL readbuffer(client_fd, header, header_len)
         END IF
         CALL para_env%bcast(header, para_env%source)

         ! IF (iw > 0) WRITE(iw, *) "@SERVER: Message from client: ", TRIM(header)

         IF (TRIM(header) == "READY") THEN
            ! if the client is ready, send the data
            CALL para_env%sync()
            IF (ionode) THEN
               CALL writebuffer(client_fd, "TWOBODY     ", header_len)
               CALL writebuffer(client_fd, active_space_env%nspins)
               CALL writebuffer(client_fd, active_space_env%nmo_active)
               CALL writebuffer(client_fd, active_space_env%nelec_active)
               CALL writebuffer(client_fd, active_space_env%multiplicity)
               ! send the alpha component
               CALL writebuffer(client_fd, eri_aa, SIZE(eri_aa))
               ! send the beta part for unrestricted calculations
               IF (active_space_env%nspins == 2) THEN
                  CALL writebuffer(client_fd, eri_ab, SIZE(eri_ab))
                  CALL writebuffer(client_fd, eri_bb, SIZE(eri_bb))
                  CALL writebuffer(client_fd, s_ab, SIZE(s_ab))
               END IF
            END IF
         ELSE IF (TRIM(header) == "RECEIVED") THEN
            EXIT
         END IF
      END DO

      DEALLOCATE (eri_aa)
      IF (active_space_env%nspins == 2) THEN
         DEALLOCATE (eri_ab)
         DEALLOCATE (eri_bb)
         DEALLOCATE (s_ab)
      END IF

      CALL para_env%sync()

      CALL timestop(handle)

   END SUBROUTINE send_eri_to_client

! **************************************************************************************************
!> \brief Sends the one-electron embedding potential and the inactive energy to the client
!> \param client_fd the client file descriptor
!> \param active_space_env active space environment
!> \param para_env parallel environment
!> \param p_act_mo_a alpha or spin-summed active-space 1-RDM
!> \param p_act_mo_b beta active-space 1-RDM for spin-resolved calculations
! **************************************************************************************************
   SUBROUTINE send_fock_to_client(client_fd, active_space_env, para_env, p_act_mo_a, p_act_mo_b)
      INTEGER, INTENT(IN)                                :: client_fd
      TYPE(active_space_type), INTENT(INOUT), POINTER    :: active_space_env
      TYPE(mp_para_env_type), INTENT(IN), POINTER        :: para_env
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: p_act_mo_a, p_act_mo_b

      CHARACTER(LEN=*), PARAMETER :: routineN = 'send_fock_to_client'
      INTEGER, PARAMETER                                 :: header_len = 12

      CHARACTER(LEN=default_string_length)               :: header
      INTEGER                                            :: handle, iw
      LOGICAL                                            :: debug, ionode
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: fock_a, fock_b
      TYPE(cp_logger_type), POINTER                      :: logger

      CALL timeset(routineN, handle)

      ! Set to .TRUE. to activate debug output
      debug = .FALSE.

      logger => cp_get_default_logger()
      iw = cp_logger_get_default_io_unit(logger)
      ionode = para_env%is_source()

      ALLOCATE (p_act_mo_a(active_space_env%nmo_active**2))
      ALLOCATE (fock_a(active_space_env%nmo_active**2))
      IF (active_space_env%nspins == 2) THEN
         ALLOCATE (p_act_mo_b(active_space_env%nmo_active**2))
         ALLOCATE (fock_b(active_space_env%nmo_active**2))
      END IF

      ! get the fock matrix into Fortran arrays
      ASSOCIATE (act_indices => active_space_env%active_orbitals(:, 1))
         CALL subspace_matrix_to_array(active_space_env%fock_sub(1), fock_a, act_indices, act_indices)
      END ASSOCIATE

      IF (active_space_env%nspins == 2) THEN
         ASSOCIATE (act_indices => active_space_env%active_orbitals(:, 2))
            CALL subspace_matrix_to_array(active_space_env%fock_sub(2), fock_b, act_indices, act_indices)
         END ASSOCIATE
      END IF

      ! ask the status of the client
      IF (ionode) CALL writebuffer(client_fd, "STATUS      ", header_len)
      DO
         header = ""

         CALL para_env%sync()
         IF (ionode) THEN
            IF (debug .AND. iw > 0) WRITE (iw, *) "@SERVER: Waiting for messages..."
            CALL readbuffer(client_fd, header, header_len)
         END IF
         CALL para_env%bcast(header, para_env%source)

         IF (debug .AND. iw > 0) WRITE (iw, *) "@SERVER: Message from client: ", TRIM(header)

         IF (TRIM(header) == "READY") THEN
            ! if the client is ready, send the data
            CALL para_env%sync()
            IF (ionode) THEN
               CALL writebuffer(client_fd, "ONEBODY     ", header_len)
               CALL writebuffer(client_fd, active_space_env%energy_inactive)
               ! send the alpha component
               CALL writebuffer(client_fd, fock_a, SIZE(fock_a))
               ! send the beta part for unrestricted calculations
               IF (active_space_env%nspins == 2) THEN
                  CALL writebuffer(client_fd, fock_b, SIZE(fock_b))
               END IF
            END IF

         ELSE IF (TRIM(header) == "HAVEDATA") THEN
            ! Request the available data from the client
            CALL para_env%sync()
            IF (ionode) THEN
               IF (debug .AND. iw > 0) WRITE (iw, *) "@SERVER: Client has data to transfer"
               CALL writebuffer(client_fd, "GETDENSITY  ", header_len)

               ! read the active energy and density
               CALL readbuffer(client_fd, active_space_env%energy_active)
               CALL readbuffer(client_fd, p_act_mo_a, SIZE(p_act_mo_a))
               IF (active_space_env%nspins == 2) THEN
                  CALL readbuffer(client_fd, p_act_mo_b, SIZE(p_act_mo_b))
               END IF
            END IF

            ! broadcast the data to all processors
            CALL para_env%bcast(active_space_env%energy_active, para_env%source)
            CALL para_env%bcast(p_act_mo_a, para_env%source)
            IF (active_space_env%nspins == 2) THEN
               CALL para_env%bcast(p_act_mo_b, para_env%source)
            END IF

            active_space_env%energy_total = active_space_env%energy_inactive + active_space_env%energy_active
            EXIT
         END IF

      END DO

      DEALLOCATE (fock_a)
      IF (ALLOCATED(fock_b)) DEALLOCATE (fock_b)

      CALL para_env%sync()

      CALL timestop(handle)

   END SUBROUTINE send_fock_to_client
#endif

END MODULE qs_active_space_methods
