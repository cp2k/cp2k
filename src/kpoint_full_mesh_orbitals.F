!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Orbitals on the full k-point mesh from an SCF calculation with a symmetry-reduced mesh, for
!>        the exports to Wannier90, TREXIO and CASINO. The SCF orbitals are rotated to the full mesh; if
!>        this fails, the calling routine diagonalizes on the full mesh.
! **************************************************************************************************
MODULE kpoint_full_mesh_orbitals
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_types,                    ONLY: cp_cfm_copy_general,&
                                              cp_cfm_create,&
                                              cp_cfm_get_info,&
                                              cp_cfm_get_submatrix,&
                                              cp_cfm_release,&
                                              cp_cfm_set_submatrix,&
                                              cp_cfm_to_cfm,&
                                              cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_create,&
                                              dbcsr_deallocate_matrix,&
                                              dbcsr_p_type,&
                                              dbcsr_set,&
                                              dbcsr_type,&
                                              dbcsr_type_antisymmetric,&
                                              dbcsr_type_symmetric
   USE cp_dbcsr_cp2k_link,              ONLY: cp_dbcsr_alloc_block_from_nbl
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_cfm
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE input_constants,                 ONLY: plus_u_lowdin,&
                                              plus_u_tensorial
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE kpoint_methods,                  ONLY: kpoint_env_initialize,&
                                              kpoint_init_cell_index,&
                                              kpoint_initialize,&
                                              kpoint_initialize_mo_set,&
                                              kpoint_initialize_mos,&
                                              kpoint_set_mo_occupation,&
                                              rskp_transform
   USE kpoint_mo_symmetry_methods,      ONLY: kpoint_same_periodic,&
                                              kpoint_transform_scf_mo
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_create,&
                                              kpoint_env_type,&
                                              kpoint_sym_type,&
                                              kpoint_type
   USE mathlib,                         ONLY: diag_complex
   USE message_passing,                 ONLY: mp_para_env_type
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kpoint_density_state,         ONLY: kpoint_density_state_active
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_scf_diagonalization,          ONLY: do_general_diag_kp
   USE qs_scf_types,                    ONLY: qs_scf_env_type
   USE scf_control_types,               ONLY: scf_control_type
#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'kpoint_full_mesh_orbitals'

   PUBLIC :: full_kpoint_mesh_with_orbitals, diagonalization_gives_scf_orbitals, &
             scf_has_all_kpoints, rotate_scf_orbitals_to_full_mesh, &
             map_full_mesh_to_scf_kpoints, multiply_kp_matrix_with_orbitals, &
             copy_cfm_from_kpoint_group

CONTAINS

! **************************************************************************************************
!> \brief Full k-point mesh with orbitals for programs that need more k-points than the SCF has. The
!>        SCF orbitals are rotated to the full mesh (keyword REUSE_SCF_MOS). If this is switched off or
!>        fails, the Kohn-Sham matrix is diagonalized on the full mesh. If a diagonalization does not
!>        give the SCF orbitals (diagonalization_gives_scf_orbitals), they are always rotated.
!> \param qs_env the QS environment
!> \param print_section print section of the program, CASINO or TREXIO
!> \param kpoints_scf the converged SCF k-point object; its orbitals are not changed
!> \param kpoints_out the k-point object to write, created here, the caller releases it
! **************************************************************************************************
   SUBROUTINE full_kpoint_mesh_with_orbitals(qs_env, print_section, kpoints_scf, kpoints_out)
      TYPE(qs_environment_type), INTENT(IN), POINTER     :: qs_env
      TYPE(section_vals_type), INTENT(IN), POINTER       :: print_section
      TYPE(kpoint_type), POINTER                         :: kpoints_scf, kpoints_out

      CHARACTER(LEN=*), PARAMETER :: routineN = 'full_kpoint_mesh_with_orbitals'

      CHARACTER(LEN=default_string_length)               :: program_name, reuse_reason
      INTEGER                                            :: aligned_blocks, aligned_max_size, &
                                                            handle, nimages, output_unit
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      LOGICAL                                            :: diis_step, reuse_scf_mos, &
                                                            reused_scf_mos, rotate_only
      REAL(KIND=dp)                                      :: aligned_min_svalue
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_ks, matrix_s
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(scf_control_type), POINTER                    :: scf_control

      CALL timeset(routineN, handle)

      NULLIFY (blacs_env, cell, cell_to_index, logger, matrix_ks, matrix_s, mos, &
               para_env, particle_set, sab_nl, scf_control, scf_env)

      ! name of the print section = name of the program
      program_name = print_section%section%name

      logger => cp_get_default_logger()
      output_unit = cp_logger_get_default_io_unit(logger)
      CALL section_vals_val_get(print_section, "REUSE_SCF_MOS", l_val=reuse_scf_mos)
      CALL get_qs_env(qs_env, para_env=para_env, blacs_env=blacs_env, cell=cell, &
                      particle_set=particle_set, mos=mos, sab_kp=sab_nl, &
                      matrix_ks_kp=matrix_ks, matrix_s_kp=matrix_s, scf_env=scf_env, scf_control=scf_control)

      CALL create_full_kpoint_mesh(kpoints_scf, particle_set, cell, para_env, program_name, kpoints_out)

      CALL kpoint_env_initialize(kpoints_out, para_env, blacs_env)
      CALL kpoint_initialize_mos(kpoints_out, mos)
      CALL kpoint_initialize_mo_set(kpoints_out)
      ! nimages of the SCF in dft_control stays unchanged, the forces need it
      CALL kpoint_init_cell_index(kpoints_out, sab_nl, para_env, nimages)

      reused_scf_mos = .FALSE.
      reuse_reason = ""
      aligned_blocks = 0
      aligned_max_size = 0
      aligned_min_svalue = 0.0_dp
      ! without a diagonalization that gives the SCF orbitals, REUSE_SCF_MOS F is not possible
      rotate_only = .NOT. diagonalization_gives_scf_orbitals(qs_env, with_occupations=program_name == "TREXIO")
      IF (rotate_only .OR. (reuse_scf_mos .AND. .NOT. scf_control%use_ot)) THEN
         CALL get_kpoint_info(kpoints_out, cell_to_index=cell_to_index)
         CALL rotate_scf_orbitals_to_full_mesh(kpoints_out, kpoints_scf, matrix_s, matrix_ks, &
                                               cell_to_index, sab_nl, para_env, reused_scf_mos, &
                                               reuse_reason, aligned_blocks, aligned_max_size, &
                                               aligned_min_svalue, check_eigenstates=.NOT. rotate_only)
      ELSE IF (reuse_scf_mos) THEN
         reuse_reason = "OT orbitals need not be eigenstates of the Kohn-Sham matrix"
      END IF
      IF (rotate_only .AND. .NOT. reused_scf_mos) THEN
         CALL cp_abort(__LOCATION__, &
                       "The SCF orbitals could not be rotated to the full k-point mesh ("// &
                       TRIM(reuse_reason)//"). Use KPOINTS%FULL_GRID T with SYMMETRY F.")
      END IF
      IF (reused_scf_mos) THEN
         IF (output_unit > 0) THEN
            WRITE (output_unit, '(T2,A)') &
               TRIM(program_name)//"| Reused SCF MO coefficients for the full k-point grid."
            IF (aligned_blocks > 0) THEN
               WRITE (output_unit, '(T2,A,I0,A,I0,A,ES10.3)') &
                  TRIM(program_name)//"| Ritz-stabilized ", aligned_blocks, &
                  " degenerate SCF MO subspace(s); largest block has ", aligned_max_size, &
                  " band(s), min metric eigenvalue ", aligned_min_svalue
            END IF
         END IF
      ELSE
         IF (output_unit > 0) THEN
            IF (reuse_scf_mos) THEN
               WRITE (output_unit, '(T2,A,A)') &
                  TRIM(program_name)//"| Could not reuse SCF MOs: ", TRIM(reuse_reason)
            END IF
            WRITE (output_unit, '(T2,A)') &
               TRIM(program_name)//"| Diagonalizing the full k-point grid for export."
         END IF
         diis_step = .FALSE.
         CALL do_general_diag_kp(matrix_ks, matrix_s, kpoints_out, scf_env, scf_control, .FALSE., &
                                 diis_step)
         ! do_general_diag_kp sets the occupation numbers only when it updates the density matrix;
         ! OT without smearing keeps the fixed occupation numbers from kpoint_initialize_mo_set
         IF (scf_control%smear%do_smear .OR. .NOT. scf_control%use_ot) THEN
            CALL kpoint_set_mo_occupation(kpoints_out, scf_control%smear)
         END IF
      END IF

      CALL timestop(handle)

   END SUBROUTINE full_kpoint_mesh_with_orbitals

! **************************************************************************************************
!> \brief Create the k-point object of the full mesh, without the k-point reduction of the SCF.
!> \param kpoints_scf the k-point object of the SCF
!> \param particle_set the atoms
!> \param cell the simulation cell
!> \param para_env all processes; they form one k-point group of the full mesh
!> \param program_name TREXIO or CASINO, for the error messages
!> \param kpoints_full the full k-point mesh
! **************************************************************************************************
   SUBROUTINE create_full_kpoint_mesh(kpoints_scf, particle_set, cell, para_env, program_name, kpoints_full)
      TYPE(kpoint_type), POINTER                         :: kpoints_scf
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(mp_para_env_type), POINTER                    :: para_env
      CHARACTER(LEN=*), INTENT(IN)                       :: program_name
      TYPE(kpoint_type), POINTER                         :: kpoints_full

      NULLIFY (kpoints_full)
      CALL kpoint_create(kpoints_full)
      kpoints_full%kp_scheme = kpoints_scf%kp_scheme
      kpoints_full%symmetry = .FALSE.
      kpoints_full%full_grid = .TRUE.
      kpoints_full%verbose = .FALSE.
      kpoints_full%use_real_wfn = .FALSE.
      kpoints_full%eps_geo = kpoints_scf%eps_geo
      kpoints_full%parallel_group_size = para_env%num_pe

      SELECT CASE (TRIM(kpoints_scf%kp_scheme))
      CASE ("MONKHORST-PACK", "MACDONALD")
         kpoints_full%nkp_grid(1:3) = kpoints_scf%nkp_grid(1:3)
         kpoints_full%kp_shift(1:3) = kpoints_scf%kp_shift(1:3)
         kpoints_full%gamma_centered = kpoints_scf%gamma_centered
         CALL kpoint_initialize(kpoints_full, particle_set, cell)
      CASE ("GENERAL")
         IF (.NOT. ASSOCIATED(kpoints_scf%xkp_input) .OR. &
             .NOT. ASSOCIATED(kpoints_scf%wkp_input)) THEN
            CALL cp_abort(__LOCATION__, TRIM(program_name)//"%FULL_KPOINT_GRID cannot recover "// &
                          "the unreduced GENERAL k-point set.")
         END IF
         IF (SUM(kpoints_scf%wkp_input) <= 0.0_dp) THEN
            CALL cp_abort(__LOCATION__, TRIM(program_name)//"%FULL_KPOINT_GRID found invalid "// &
                          "GENERAL k-point weights.")
         END IF
         kpoints_full%nkp = SIZE(kpoints_scf%wkp_input)
         ALLOCATE (kpoints_full%xkp(3, kpoints_full%nkp), kpoints_full%wkp(kpoints_full%nkp))
         kpoints_full%xkp(:, :) = kpoints_scf%xkp_input(:, :)
         kpoints_full%wkp(:) = kpoints_scf%wkp_input(:)/SUM(kpoints_scf%wkp_input)
      CASE DEFAULT
         CALL cp_abort(__LOCATION__, TRIM(program_name)//"%FULL_KPOINT_GRID supports only "// &
                       "MONKHORST-PACK, MACDONALD, and GENERAL k-points.")
      END SELECT

   END SUBROUTINE create_full_kpoint_mesh

! **************************************************************************************************
!> \brief Whether diagonalizing the Kohn-Sham matrix of each spin gives the orbitals and, if needed, the
!>        occupation numbers of the SCF. If not, only the SCF orbitals themselves can be used.
!> \param qs_env the QS environment
!> \param with_occupations whether the occupation numbers are needed: TREXIO yes, CASINO no
!> \return false for ROKS, DFT+U with LOWDIN or TENSORIAL, ultrasoft and PAW pseudopotentials, and
!>         with occupation numbers also for HAIRY_PROBES
! **************************************************************************************************
   FUNCTION diagonalization_gives_scf_orbitals(qs_env, with_occupations) RESULT(gives_scf_orbitals)
      TYPE(qs_environment_type), INTENT(IN), POINTER     :: qs_env
      LOGICAL, INTENT(IN)                                :: with_occupations
      LOGICAL                                            :: gives_scf_orbitals

      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints

      CALL get_qs_env(qs_env, dft_control=dft_control, kpoints=kpoints)
      ! ROKS has the same orbitals for both spins, but one Kohn-Sham matrix for each spin; HAIRY_PROBES has
      ! its own occupation numbers; for DFT+U with LOWDIN or TENSORIAL and for ultrasoft and PAW
      ! pseudopotentials, a part of the Hamiltonian is added at each k-point and is not in matrix_ks
      gives_scf_orbitals = .NOT. (dft_control%restricted .OR. &
                                  (with_occupations .AND. dft_control%hairy_probes) .OR. &
                                  kpoint_density_state_active(kpoints) .OR. &
                                  (dft_control%dft_plus_u .AND. &
                                   ANY(dft_control%plus_u_method_id == [plus_u_lowdin, plus_u_tensorial])))

   END FUNCTION diagonalization_gives_scf_orbitals

! **************************************************************************************************
!> \brief Whether the SCF calculated all k-points of the mesh, so that none was left out by symmetry.
!> \param kpoints_scf the k-point object of the SCF
!> \return true if the SCF has as many k-points as the full mesh or, for GENERAL, the list in the input
! **************************************************************************************************
   FUNCTION scf_has_all_kpoints(kpoints_scf) RESULT(has_all_kpoints)
      TYPE(kpoint_type), INTENT(IN), POINTER             :: kpoints_scf
      LOGICAL                                            :: has_all_kpoints

      has_all_kpoints = .FALSE.
      SELECT CASE (TRIM(kpoints_scf%kp_scheme))
      CASE ("MONKHORST-PACK", "MACDONALD")
         has_all_kpoints = kpoints_scf%nkp == PRODUCT(kpoints_scf%nkp_grid)
      CASE ("GENERAL")
         IF (ASSOCIATED(kpoints_scf%wkp_input)) has_all_kpoints = kpoints_scf%nkp == SIZE(kpoints_scf%wkp_input)
      END SELECT

   END FUNCTION scf_has_all_kpoints

! **************************************************************************************************
!> \brief Orbitals on the full k-point mesh, rotated from the SCF orbitals on the symmetry-reduced mesh.
!> \param kpoint k-point object with the full mesh
!> \param qs_kpoint SCF k-point object
!> \param matrix_s real-space overlap matrix
!> \param matrix_ks real-space Kohn-Sham matrix
!> \param cell_to_index real-space cell index table
!> \param sab_nl overlap neighbor list
!> \param para_env global parallel environment
!> \param success true if the orbitals of all k-points of the full mesh were obtained
!> \param reason diagnostic message when reconstruction is not possible
!> \param aligned_degenerate_blocks number of aligned degenerate MO blocks
!> \param aligned_degenerate_max_size largest aligned degenerate MO block
!> \param aligned_degenerate_min_svalue smallest S(k)-metric subspace singular value
!> \param spin_channel Optional single spin channel; otherwise reconstruct all channels.
!> \param check_eigenstates whether the rotated orbitals must be eigenstates of matrix_ks (default)
! **************************************************************************************************
   SUBROUTINE rotate_scf_orbitals_to_full_mesh(kpoint, qs_kpoint, matrix_s, matrix_ks, cell_to_index, &
                                               sab_nl, para_env, success, reason, aligned_degenerate_blocks, &
                                               aligned_degenerate_max_size, aligned_degenerate_min_svalue, spin_channel, &
                                               check_eigenstates)
      TYPE(kpoint_type), POINTER                         :: kpoint, qs_kpoint
      TYPE(dbcsr_p_type), POINTER                        :: matrix_s(:, :), matrix_ks(:, :)
      INTEGER, POINTER                                   :: cell_to_index(:, :, :)
      TYPE(neighbor_list_set_p_type), POINTER            :: sab_nl(:)
      TYPE(mp_para_env_type), POINTER                    :: para_env
      LOGICAL, INTENT(OUT)                               :: success
      CHARACTER(LEN=*), INTENT(OUT)                      :: reason
      INTEGER, INTENT(OUT)                               :: aligned_degenerate_blocks, &
                                                            aligned_degenerate_max_size
      REAL(KIND=dp), INTENT(OUT)                         :: aligned_degenerate_min_svalue
      INTEGER, INTENT(IN), OPTIONAL                      :: spin_channel
      LOGICAL, INTENT(IN), OPTIONAL                      :: check_eigenstates

      INTEGER                                            :: blocks, first_spin, ispin, last_spin, &
                                                            max_size
      LOGICAL                                            :: my_check_eigenstates
      REAL(KIND=dp)                                      :: min_svalue

      my_check_eigenstates = .TRUE.
      IF (PRESENT(check_eigenstates)) my_check_eigenstates = check_eigenstates
      success = .FALSE.
      reason = 'full-mesh k-point MOs are not initialized'
      aligned_degenerate_blocks = 0
      aligned_degenerate_max_size = 0
      aligned_degenerate_min_svalue = 0.0_dp
      IF (.NOT. ASSOCIATED(kpoint)) RETURN
      IF (.NOT. ASSOCIATED(kpoint%kp_env)) RETURN
      IF (SIZE(kpoint%kp_env) == 0) RETURN
      first_spin = 1
      last_spin = SIZE(kpoint%kp_env(1)%mos)
      IF (PRESENT(spin_channel)) THEN
         CPASSERT(spin_channel >= 1 .AND. spin_channel <= last_spin)
         first_spin = spin_channel
         last_spin = spin_channel
      END IF
      DO ispin = first_spin, last_spin
         CALL rotate_scf_orbitals_of_one_spin(kpoint, qs_kpoint, matrix_s, matrix_ks, cell_to_index, &
                                              sab_nl, para_env, ispin, my_check_eigenstates, success, reason, blocks, &
                                              max_size, min_svalue)
         IF (.NOT. success) RETURN
         IF (blocks > 0) THEN
            IF (aligned_degenerate_blocks == 0) aligned_degenerate_min_svalue = min_svalue
            aligned_degenerate_min_svalue = MIN(aligned_degenerate_min_svalue, min_svalue)
            aligned_degenerate_blocks = aligned_degenerate_blocks + blocks
            aligned_degenerate_max_size = MAX(aligned_degenerate_max_size, max_size)
         END IF
      END DO
   END SUBROUTINE rotate_scf_orbitals_to_full_mesh

! **************************************************************************************************
!> \brief Rotate the SCF orbitals of one spin channel, with its own number of MOs and Hamiltonian.
!> \param kpoint k-point object with the full mesh.
!> \param qs_kpoint Source SCF k-point object.
!> \param matrix_s Real-space overlap matrices.
!> \param matrix_ks Spin-dependent real-space Hamiltonians.
!> \param cell_to_index Real-space cell index table.
!> \param sab_nl Overlap neighbour list.
!> \param para_env Global parallel environment.
!> \param ispin Selected spin channel.
!> \param check_eigenstates Whether the rotated orbitals must be eigenstates of matrix_ks.
!> \param success Whether all MOs in this channel were reconstructed.
!> \param reason Explanation if reconstruction is unavailable.
!> \param aligned_degenerate_blocks Number of aligned blocks.
!> \param aligned_degenerate_max_size Largest aligned block.
!> \param aligned_degenerate_min_svalue Smallest metric singular value.
! **************************************************************************************************
   SUBROUTINE rotate_scf_orbitals_of_one_spin(kpoint, qs_kpoint, matrix_s, matrix_ks, cell_to_index, &
                                              sab_nl, para_env, ispin, check_eigenstates, success, reason, &
                                              aligned_degenerate_blocks, aligned_degenerate_max_size, &
                                              aligned_degenerate_min_svalue)
      TYPE(kpoint_type), POINTER                         :: kpoint, qs_kpoint
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s, matrix_ks
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: ispin
      LOGICAL, INTENT(IN)                                :: check_eigenstates
      LOGICAL, INTENT(OUT)                               :: success
      CHARACTER(LEN=*), INTENT(OUT)                      :: reason
      INTEGER, INTENT(OUT)                               :: aligned_degenerate_blocks, &
                                                            aligned_degenerate_max_size
      REAL(KIND=dp), INTENT(OUT)                         :: aligned_degenerate_min_svalue

      CHARACTER(LEN=default_string_length)               :: best_reason, candidate_reason
      INTEGER :: aligned_blocks, aligned_max_size, candidate_aligned_blocks, &
         candidate_aligned_max_size, ik, ikpgr, ikred, isym_try, min_gap_band, min_gap_kpoint, &
         min_gap_spin, nao, nao_src, nmo, nmo_src, nsymmetry, num_candidates
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: source_kpoint, sym_index
      INTEGER, DIMENSION(2)                              :: kp_range, source_kp_range
      LOGICAL                                            :: my_kpgrp, my_source_kpgrp, ok, &
                                                            source_window
      REAL(KIND=dp) :: aligned_min_svalue, band_gap, best_residual, candidate_residual, &
         degenerate_band_tol, local_min_band_gap, min_band_gap, source_owner_count, &
         source_window_min_svalue
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvalues_buffer, occupation_buffer, &
                                                            source_eigenvalues_buffer, &
                                                            source_occupation_buffer
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, occupation
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_cfm_type)                                  :: dst_cfm_full, src_cfm, src_cfm_full
      TYPE(cp_cfm_type), POINTER                         :: destination_cfm, source_cfm
      TYPE(cp_cfm_type), TARGET                          :: dst_cfm, empty_destination
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct_source, matrix_struct_work
      TYPE(kpoint_env_type), POINTER                     :: kp, kp_source
      TYPE(kpoint_sym_type), POINTER                     :: kpsym

      success = .FALSE.
      reason = ""
      aligned_degenerate_blocks = 0
      aligned_degenerate_max_size = 0
      aligned_degenerate_min_svalue = HUGE(1.0_dp)
      NULLIFY (matrix_struct_source, matrix_struct_work)

      IF (.NOT. ASSOCIATED(kpoint)) THEN
         reason = "full-mesh k-point object is not available"
         RETURN
      END IF
      IF (.NOT. ASSOCIATED(qs_kpoint)) THEN
         reason = "SCF k-point object is not available"
         RETURN
      END IF
      IF (.NOT. ASSOCIATED(kpoint%kp_env) .OR. .NOT. ASSOCIATED(qs_kpoint%kp_env)) THEN
         reason = "k-point MO environments are not initialized"
         RETURN
      END IF
      IF (.NOT. ASSOCIATED(kpoint%blacs_env)) THEN
         reason = "full-mesh BLACS environment is not initialized"
         RETURN
      END IF

      CALL map_full_mesh_to_scf_kpoints(kpoint, qs_kpoint, source_kpoint, sym_index, ok, reason)
      IF (.NOT. ok) RETURN
      nsymmetry = COUNT(sym_index > 0)

      kp => kpoint%kp_env(1)
      IF (.NOT. ASSOCIATED(kp%mos(ispin)%cmo_coeff)) THEN
         reason = "full-mesh k-point MOs are not complex-valued"
         DEALLOCATE (source_kpoint, sym_index)
         RETURN
      END IF
      CALL get_mo_set(kp%mos(ispin), nao=nao, nmo=nmo)

      kp_source => qs_kpoint%kp_env(1)
      IF (.NOT. ASSOCIATED(kp_source%mos(ispin)%cmo_coeff)) THEN
         reason = "SCF MOs are real-valued; complex symmetry phases cannot be reconstructed"
         DEALLOCATE (source_kpoint, sym_index)
         RETURN
      END IF
      CALL get_mo_set(kp_source%mos(ispin), nao=nao_src, nmo=nmo_src)
      CALL para_env%max(nao_src)
      CALL para_env%max(nmo_src)
      IF (nao_src /= nao) THEN
         reason = "SCF and full-mesh MOs have different AO dimensions"
         DEALLOCATE (source_kpoint, sym_index)
         RETURN
      END IF
      IF (nmo_src < nmo) THEN
         reason = "SCF MO set has fewer bands than the export"
         DEALLOCATE (source_kpoint, sym_index)
         RETURN
      END IF
      source_window = nmo_src > nmo
      degenerate_band_tol = 1.0e-8_dp
      CALL get_kpoint_info(qs_kpoint, kp_range=source_kp_range)
      ! the orbitals are compared with matrix_ks only if every process has all SCF k-points
      IF (check_eigenstates .AND. (source_kp_range(1) /= 1 .OR. source_kp_range(2) /= qs_kpoint%nkp)) THEN
         reason = "SCF k-point symmetry data are distributed over k-point parallel groups"
         DEALLOCATE (source_kpoint, sym_index)
         RETURN
      END IF
      ! Positive symmetry entries require atom/AO rotations and Bloch phases. Degenerate subspaces
      ! fully contained in the exported band window are aligned below; only guard when the exported
      ! window cuts through a degenerate SCF manifold at the upper band edge.
      IF (nsymmetry > 0 .AND. nmo_src > nmo) THEN
         local_min_band_gap = HUGE(1.0_dp)
         min_gap_band = nmo
         min_gap_kpoint = 0
         min_gap_spin = 0
         DO ikred = source_kp_range(1), source_kp_range(2)
            ikpgr = ikred - source_kp_range(1) + 1
            kp_source => qs_kpoint%kp_env(ikpgr)
            CALL get_mo_set(kp_source%mos(ispin), eigenvalues=eigenvalues)
            band_gap = ABS(eigenvalues(nmo + 1) - eigenvalues(nmo))
            IF (band_gap < local_min_band_gap) THEN
               local_min_band_gap = band_gap
               min_gap_band = nmo
               min_gap_kpoint = ikred
               min_gap_spin = ispin
            END IF
         END DO
         min_band_gap = local_min_band_gap
         CALL para_env%min(min_band_gap)
         IF (ABS(local_min_band_gap - min_band_gap) > degenerate_band_tol*EPSILON(1.0_dp)) THEN
            min_gap_kpoint = 0
            min_gap_spin = 0
         END IF
         CALL para_env%max(min_gap_kpoint)
         CALL para_env%max(min_gap_spin)
         CALL para_env%max(min_gap_band)
         IF (min_band_gap < degenerate_band_tol) THEN
            WRITE (reason, "(A,ES9.2,A,I0,A,I0,A,I0)") &
               "degenerate atom/AO reuse guarded: edge gap=", min_band_gap, ", k=", &
               min_gap_kpoint, ", s=", min_gap_spin, ", nband=", min_gap_band
            DEALLOCATE (source_kpoint, sym_index)
            RETURN
         END IF
      END IF
      blacs_env => kpoint%blacs_env
      CALL cp_fm_struct_create(matrix_struct_work, nrow_global=nao, ncol_global=nmo, &
                               para_env=para_env, context=blacs_env)
      CALL cp_cfm_create(src_cfm, matrix_struct_work)
      CALL cp_cfm_create(dst_cfm, matrix_struct_work)
      IF (source_window) THEN
         CALL cp_fm_struct_create(matrix_struct_source, nrow_global=nao, ncol_global=nmo_src, &
                                  para_env=para_env, context=blacs_env)
         CALL cp_cfm_create(src_cfm_full, matrix_struct_source)
         CALL cp_cfm_create(dst_cfm_full, matrix_struct_source)
      END IF
      ALLOCATE (eigenvalues_buffer(nmo), occupation_buffer(nmo), &
                source_eigenvalues_buffer(nmo_src), source_occupation_buffer(nmo_src))

      CALL get_kpoint_info(kpoint, kp_range=kp_range)
      CALL get_kpoint_info(qs_kpoint, kp_range=source_kp_range)

      DO ik = 1, kpoint%nkp
         ikred = source_kpoint(ik)
         my_kpgrp = (ik >= kp_range(1) .AND. ik <= kp_range(2))
         my_source_kpgrp = (ikred >= source_kp_range(1) .AND. ikred <= source_kp_range(2))
         source_eigenvalues_buffer(1:nmo_src) = 0.0_dp
         source_occupation_buffer(1:nmo_src) = 0.0_dp
         NULLIFY (source_cfm)
         IF (my_source_kpgrp) THEN
            ikpgr = ikred - source_kp_range(1) + 1
            kp_source => qs_kpoint%kp_env(ikpgr)
            source_cfm => kp_source%mos(ispin)%cmo_coeff
            CALL get_mo_set(kp_source%mos(ispin), eigenvalues=eigenvalues, &
                            occupation_numbers=occupation)
            source_eigenvalues_buffer(1:nmo_src) = eigenvalues(1:nmo_src)
            source_occupation_buffer(1:nmo_src) = occupation(1:nmo_src)
         END IF
         IF (source_window) THEN
            CALL copy_cfm_from_kpoint_group(source_cfm, src_cfm_full, para_env)
         ELSE
            CALL copy_cfm_from_kpoint_group(source_cfm, src_cfm, para_env)
         END IF
         IF (my_source_kpgrp) THEN
            source_owner_count = 1.0_dp
         ELSE
            source_owner_count = 0.0_dp
         END IF
         CALL para_env%sum(source_owner_count)
         CALL para_env%sum(source_eigenvalues_buffer)
         CALL para_env%sum(source_occupation_buffer)
         IF (source_owner_count > 0.0_dp) THEN
            source_eigenvalues_buffer(1:nmo_src) = &
               source_eigenvalues_buffer(1:nmo_src)/source_owner_count
            source_occupation_buffer(1:nmo_src) = &
               source_occupation_buffer(1:nmo_src)/source_owner_count
         END IF
         eigenvalues_buffer(1:nmo) = source_eigenvalues_buffer(1:nmo)
         occupation_buffer(1:nmo) = source_occupation_buffer(1:nmo)
         IF (source_window) THEN
            CALL cp_cfm_to_cfm(src_cfm_full, src_cfm, nmo)
         END IF

         ok = .FALSE.
         reason = ""
         aligned_blocks = 0
         aligned_max_size = 0
         aligned_min_svalue = 0.0_dp
         IF (sym_index(ik) > 0) THEN
            kpsym => qs_kpoint%kp_sym(ikred)%kpoint_sym
            IF (ASSOCIATED(kpsym)) THEN
               best_reason = ""
               best_residual = HUGE(1.0_dp)
               num_candidates = 0
               ! Little-group operations can reach the same target k-point; keep the first valid eigenspace.
               DO isym_try = 1, kpsym%nwred
                  IF (.NOT. kpoint_same_periodic(kpoint%xkp(1:3, ik), &
                                                 kpsym%xkp(1:3, isym_try))) CYCLE
                  num_candidates = num_candidates + 1
                  CALL kpoint_transform_scf_mo(src_cfm, dst_cfm, &
                                               qs_kpoint, ikred, isym_try, ok, &
                                               candidate_reason)
                  IF (.NOT. ok) THEN
                     reason = candidate_reason
                     CYCLE
                  END IF
                  IF (.NOT. check_eigenstates) THEN
                     sym_index(ik) = isym_try
                     EXIT
                  END IF
                  CALL ritz_stabilize_degenerate_orbitals(dst_cfm, matrix_s, matrix_ks, &
                                                          kpoint%xkp(1:3, ik), cell_to_index, &
                                                          sab_nl, ispin, eigenvalues_buffer, &
                                                          degenerate_band_tol, ok, candidate_reason, &
                                                          candidate_aligned_blocks, &
                                                          candidate_aligned_max_size, &
                                                          aligned_min_svalue, candidate_residual)
                  IF (candidate_residual < best_residual) THEN
                     best_residual = candidate_residual
                     best_reason = candidate_reason
                  END IF
                  IF (.NOT. ok) THEN
                     IF (source_window) THEN
                        CALL kpoint_transform_scf_mo(src_cfm_full, dst_cfm_full, qs_kpoint, &
                                                     ikred, isym_try, ok, candidate_reason)
                        IF (ok) THEN
                           CALL ritz_reconstruct_band_window(dst_cfm_full, dst_cfm, matrix_s, &
                                                             matrix_ks, kpoint%xkp(1:3, ik), &
                                                             cell_to_index, sab_nl, ispin, &
                                                             eigenvalues_buffer, nmo, ok, &
                                                             candidate_reason, source_window_min_svalue, &
                                                             candidate_residual)
                           IF (candidate_residual < best_residual) THEN
                              best_residual = candidate_residual
                              best_reason = candidate_reason
                           END IF
                        END IF
                     ELSE
                        CALL ritz_reconstruct_band_window(dst_cfm, dst_cfm, matrix_s, matrix_ks, &
                                                          kpoint%xkp(1:3, ik), cell_to_index, &
                                                          sab_nl, ispin, eigenvalues_buffer, nmo, &
                                                          ok, candidate_reason, source_window_min_svalue, &
                                                          candidate_residual)
                        IF (candidate_residual < best_residual) THEN
                           best_residual = candidate_residual
                           best_reason = candidate_reason
                        END IF
                     END IF
                  END IF
                  IF (ok) THEN
                     aligned_blocks = candidate_aligned_blocks
                     aligned_max_size = candidate_aligned_max_size
                     sym_index(ik) = isym_try
                     EXIT
                  END IF
                  reason = candidate_reason
               END DO
               IF (.NOT. ok .AND. num_candidates > 0 .AND. best_residual < HUGE(1.0_dp)) THEN
                  WRITE (reason, "(A,I0,A,ES9.2,A,I0,A,A32)") &
                     "atom/AO guarded: best/", num_candidates, "=", best_residual, &
                     " k=", ik, " ", TRIM(best_reason)
               ELSE IF (.NOT. ok .AND. num_candidates == 0) THEN
                  reason = "no matching SCF symmetry operation candidate"
               END IF
            ELSE
               reason = "SCF k-point symmetry operation is not available"
            END IF
         ELSE
            CALL kpoint_transform_scf_mo(src_cfm, dst_cfm, qs_kpoint, &
                                         ikred, sym_index(ik), ok, reason)
         END IF
         IF (ok .AND. check_eigenstates .AND. sym_index(ik) <= 0) THEN
            ! Even a direct k-point copy must be a closed H(k),S(k) subspace. This catches
            ! incomplete degenerate band windows before they can be exported.
            CALL ritz_stabilize_degenerate_orbitals(dst_cfm, matrix_s, matrix_ks, &
                                                    kpoint%xkp(1:3, ik), cell_to_index, sab_nl, &
                                                    ispin, eigenvalues_buffer, degenerate_band_tol, &
                                                    ok, reason, aligned_blocks, aligned_max_size, &
                                                    aligned_min_svalue, candidate_residual)
            IF (.NOT. ok .AND. source_window) THEN
               CALL kpoint_transform_scf_mo(src_cfm_full, dst_cfm_full, qs_kpoint, &
                                            ikred, sym_index(ik), ok, reason)
               IF (ok) THEN
                  CALL ritz_reconstruct_band_window(dst_cfm_full, dst_cfm, matrix_s, matrix_ks, &
                                                    kpoint%xkp(1:3, ik), cell_to_index, &
                                                    sab_nl, ispin, eigenvalues_buffer, nmo, ok, &
                                                    reason, source_window_min_svalue, &
                                                    candidate_residual)
               END IF
            ELSE IF (.NOT. ok) THEN
               CALL ritz_reconstruct_band_window(dst_cfm, dst_cfm, matrix_s, matrix_ks, &
                                                 kpoint%xkp(1:3, ik), &
                                                 cell_to_index, sab_nl, ispin, &
                                                 eigenvalues_buffer, nmo, ok, reason, &
                                                 source_window_min_svalue, candidate_residual)
            END IF
         END IF
         IF (.NOT. ok) THEN
            CALL cp_cfm_release(src_cfm)
            CALL cp_cfm_release(dst_cfm)
            CALL cp_fm_struct_release(matrix_struct_work)
            IF (source_window) THEN
               CALL cp_cfm_release(src_cfm_full)
               CALL cp_cfm_release(dst_cfm_full)
               CALL cp_fm_struct_release(matrix_struct_source)
            END IF
            DEALLOCATE (source_kpoint, sym_index, eigenvalues_buffer, occupation_buffer, &
                        source_eigenvalues_buffer, source_occupation_buffer)
            RETURN
         END IF
         IF (sym_index(ik) /= 0) THEN
            aligned_degenerate_blocks = aligned_degenerate_blocks + aligned_blocks
            aligned_degenerate_max_size = MAX(aligned_degenerate_max_size, aligned_max_size)
            IF (aligned_blocks > 0) THEN
               aligned_degenerate_min_svalue = MIN(aligned_degenerate_min_svalue, aligned_min_svalue)
            END IF
         END IF

         IF (my_kpgrp) THEN
            ikpgr = ik - kp_range(1) + 1
            kp => kpoint%kp_env(ikpgr)
            CALL get_mo_set(kp%mos(ispin), eigenvalues=eigenvalues, &
                            occupation_numbers=occupation)
            eigenvalues(1:nmo) = eigenvalues_buffer(1:nmo)
            occupation(1:nmo) = occupation_buffer(1:nmo)
            destination_cfm => kp%mos(ispin)%cmo_coeff
         ELSE
            destination_cfm => empty_destination
         END IF
         CALL cp_cfm_copy_general(dst_cfm, destination_cfm, para_env)
      END DO

      CALL cp_cfm_release(src_cfm)
      CALL cp_cfm_release(dst_cfm)
      CALL cp_fm_struct_release(matrix_struct_work)
      IF (source_window) THEN
         CALL cp_cfm_release(src_cfm_full)
         CALL cp_cfm_release(dst_cfm_full)
         CALL cp_fm_struct_release(matrix_struct_source)
      END IF
      DEALLOCATE (source_kpoint, sym_index, eigenvalues_buffer, occupation_buffer, &
                  source_eigenvalues_buffer, source_occupation_buffer)
      IF (aligned_degenerate_blocks == 0) aligned_degenerate_min_svalue = 0.0_dp
      success = .TRUE.

   END SUBROUTINE rotate_scf_orbitals_of_one_spin

! **************************************************************************************************
!> \brief Map the full mesh to SCF representative k-points and symmetry operations.
!> \param kpoint k-point object with the full mesh
!> \param qs_kpoint SCF k-point object
!> \param source_kpoint source representative index for each full k-point
!> \param sym_index symmetry entry in source kp_sym; 0 direct, -1 time reversal only
!> \param success true if every full k-point was mapped
!> \param reason diagnostic message
! **************************************************************************************************
   SUBROUTINE map_full_mesh_to_scf_kpoints(kpoint, qs_kpoint, source_kpoint, sym_index, success, &
                                           reason)
      TYPE(kpoint_type), POINTER                         :: kpoint, qs_kpoint
      INTEGER, ALLOCATABLE, DIMENSION(:), INTENT(OUT)    :: source_kpoint, sym_index
      LOGICAL, INTENT(OUT)                               :: success
      CHARACTER(LEN=*), INTENT(OUT)                      :: reason

      INTEGER                                            :: ik, ikred, imatch, isym, nfull
      TYPE(kpoint_sym_type), POINTER                     :: kpsym

      success = .FALSE.
      reason = ""
      nfull = kpoint%nkp
      ALLOCATE (source_kpoint(nfull), sym_index(nfull))
      source_kpoint(:) = 0
      sym_index(:) = 0

      DO ikred = 1, qs_kpoint%nkp
         imatch = find_matching_kpoint(kpoint%xkp, qs_kpoint%xkp(1:3, ikred))
         IF (imatch > 0) THEN
            IF (source_kpoint(imatch) == 0) THEN
               source_kpoint(imatch) = ikred
               sym_index(imatch) = 0
            END IF
         END IF
      END DO

      ! Prefer pure time-reversal partners before general atom/AO symmetry operations.
      DO ikred = 1, qs_kpoint%nkp
         imatch = find_matching_kpoint(kpoint%xkp, -qs_kpoint%xkp(1:3, ikred))
         IF (imatch > 0) THEN
            IF (source_kpoint(imatch) == 0) THEN
               source_kpoint(imatch) = ikred
               sym_index(imatch) = -1
            END IF
         END IF
      END DO

      IF (ASSOCIATED(qs_kpoint%kp_sym)) THEN
         DO ikred = 1, qs_kpoint%nkp
            kpsym => qs_kpoint%kp_sym(ikred)%kpoint_sym
            IF (.NOT. ASSOCIATED(kpsym)) CYCLE
            IF (.NOT. kpsym%apply_symmetry) CYCLE
            DO isym = 1, kpsym%nwred
               imatch = find_matching_kpoint(kpoint%xkp, kpsym%xkp(1:3, isym))
               IF (imatch > 0) THEN
                  IF (source_kpoint(imatch) == 0) THEN
                     source_kpoint(imatch) = ikred
                     sym_index(imatch) = isym
                  END IF
               END IF
            END DO
         END DO
      END IF

      DO ik = 1, nfull
         IF (source_kpoint(ik) == 0) THEN
            reason = "not all full-mesh k-points are represented by the SCF symmetry orbits"
            RETURN
         END IF
      END DO
      success = .TRUE.

   END SUBROUTINE map_full_mesh_to_scf_kpoints

! **************************************************************************************************
!> \brief Find a fractional k-point in a periodic mesh.
!> \param xkp_mesh mesh coordinates
!> \param xkp_search coordinate to find
!> \return matching index, or zero when no match is found
! **************************************************************************************************
   INTEGER FUNCTION find_matching_kpoint(xkp_mesh, xkp_search) RESULT(ik_match)
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: xkp_mesh
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xkp_search

      INTEGER                                            :: ik

      ik_match = 0
      DO ik = 1, SIZE(xkp_mesh, 2)
         IF (kpoint_same_periodic(xkp_mesh(1:3, ik), xkp_search)) THEN
            ik_match = ik
            RETURN
         END IF
      END DO

   END FUNCTION find_matching_kpoint

! **************************************************************************************************
!> \brief Rayleigh-Ritz stabilize the degenerate orbitals among the rotated SCF orbitals.
!> \param dst_cfm transformed MO coefficients
!> \param matrix_s real-space overlap matrix
!> \param matrix_ks real-space Kohn-Sham matrix
!> \param xkp target k-point coordinate
!> \param cell_to_index real-space cell index table
!> \param sab_nl overlap neighbor list
!> \param ispin spin index
!> \param eigenvalues SCF eigenvalues, used to find degenerate orbitals and to check the residual
!> \param degenerate_band_tol degeneracy threshold
!> \param success true if the subspace was stabilized
!> \param reason diagnostic message
!> \param aligned_blocks number of stabilized subspaces
!> \param aligned_max_size largest stabilized subspace
!> \param aligned_min_svalue smallest S(k)-metric eigenvalue
!> \param max_residual largest Ritz residual
! **************************************************************************************************
   SUBROUTINE ritz_stabilize_degenerate_orbitals(dst_cfm, matrix_s, matrix_ks, &
                                                 xkp, cell_to_index, sab_nl, ispin, eigenvalues, &
                                                 degenerate_band_tol, success, reason, aligned_blocks, &
                                                 aligned_max_size, aligned_min_svalue, max_residual)
      TYPE(cp_cfm_type), INTENT(IN)                      :: dst_cfm
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s, matrix_ks
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xkp
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: eigenvalues
      REAL(KIND=dp), INTENT(IN)                          :: degenerate_band_tol
      LOGICAL, INTENT(OUT)                               :: success
      CHARACTER(LEN=*), INTENT(OUT)                      :: reason
      INTEGER, INTENT(OUT)                               :: aligned_blocks, aligned_max_size
      REAL(KIND=dp), INTENT(OUT)                         :: aligned_min_svalue, max_residual

      REAL(KIND=dp), PARAMETER                           :: residual_tol = 1.0e-2_dp

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :) :: block_coeff, dst_coeff, h_block, h_coeff, &
         h_projected, h_projected_work, metric_vectors, residual_block, ritz_vectors, s_block, &
         s_coeff, s_projected, stabilized
      INTEGER                                            :: block_first, block_last, block_size, ib, &
                                                            nao, nmo
      REAL(KIND=dp)                                      :: metric_deviation, norm_value, &
                                                            residual_norm
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: metric_values, ritz_values
      TYPE(cp_cfm_type)                                  :: h_dst, s_dst
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct_metric

      success = .FALSE.
      reason = ""
      aligned_blocks = 0
      aligned_max_size = 0
      aligned_min_svalue = HUGE(1.0_dp)
      max_residual = 0.0_dp

      NULLIFY (matrix_struct_metric)
      CALL cp_cfm_get_info(dst_cfm, nrow_global=nao, ncol_global=nmo, &
                           matrix_struct=matrix_struct_metric)
      IF (SIZE(eigenvalues) < nmo) THEN
         reason = "not enough eigenvalues for Ritz subspace stabilization"
         RETURN
      END IF

      CALL cp_cfm_create(s_dst, matrix_struct_metric)
      CALL cp_cfm_create(h_dst, matrix_struct_metric)

      stabilize_subspace: BLOCK
         CALL multiply_kp_matrix_with_orbitals(matrix_s, 1, xkp, cell_to_index, sab_nl, &
                                               dst_cfm, s_dst)
         CALL multiply_kp_matrix_with_orbitals(matrix_ks, ispin, xkp, cell_to_index, sab_nl, &
                                               dst_cfm, h_dst)

         ALLOCATE (dst_coeff(nao, nmo), s_coeff(nao, nmo), h_coeff(nao, nmo))
         CALL cp_cfm_get_submatrix(dst_cfm, dst_coeff)
         CALL cp_cfm_get_submatrix(s_dst, s_coeff)
         CALL cp_cfm_get_submatrix(h_dst, h_coeff)

         block_first = 1
         DO WHILE (block_first <= nmo)
            block_last = block_first
            DO WHILE (block_last < nmo)
               IF (ABS(eigenvalues(block_last + 1) - eigenvalues(block_last)) >= degenerate_band_tol) EXIT
               block_last = block_last + 1
            END DO
            block_size = block_last - block_first + 1
            IF (block_size > 1) THEN
               ! The atom/AO operation fixes the subspace, while the little-group gauge inside an
               ! exactly degenerate manifold is arbitrary. Stabilize only that manifold and verify
               ! that it is an invariant H(k),S(k) subspace before exporting it.
               ALLOCATE (block_coeff(nao, block_size), h_block(nao, block_size), &
                         h_projected(block_size, block_size), h_projected_work(block_size, block_size), &
                         metric_vectors(block_size, block_size), residual_block(nao, block_size), &
                         ritz_vectors(block_size, block_size), s_block(nao, block_size), &
                         s_projected(block_size, block_size), stabilized(nao, block_size), &
                         metric_values(block_size), ritz_values(block_size))
               block_coeff(:, :) = dst_coeff(:, block_first:block_last)
               s_block(:, :) = s_coeff(:, block_first:block_last)
               h_block(:, :) = h_coeff(:, block_first:block_last)
               s_projected(:, :) = MATMUL(CONJG(TRANSPOSE(block_coeff)), s_block)
               h_projected(:, :) = MATMUL(CONJG(TRANSPOSE(block_coeff)), h_block)
               s_projected(:, :) = 0.5_dp*(s_projected + CONJG(TRANSPOSE(s_projected)))
               h_projected(:, :) = 0.5_dp*(h_projected + CONJG(TRANSPOSE(h_projected)))

               CALL diag_complex(s_projected, metric_vectors, metric_values)
               aligned_min_svalue = MIN(aligned_min_svalue, MINVAL(metric_values))
               metric_deviation = MAXVAL(ABS(metric_values - 1.0_dp))
               IF (MINVAL(metric_values) < 1.0e-10_dp) THEN
                  WRITE (reason, "(A,I0,A,ES9.2,A,ES9.2)") &
                     "singular metric blk=", block_first, " smin=", MINVAL(metric_values), &
                     " dS=", metric_deviation
                  max_residual = HUGE(1.0_dp)
                  EXIT stabilize_subspace
               END IF

               DO ib = 1, block_size
                  metric_vectors(:, ib) = metric_vectors(:, ib)/SQRT(metric_values(ib))
               END DO
               h_projected_work(:, :) = MATMUL(h_projected, metric_vectors)
               h_projected(:, :) = MATMUL(CONJG(TRANSPOSE(metric_vectors)), h_projected_work)
               h_projected(:, :) = 0.5_dp*(h_projected + CONJG(TRANSPOSE(h_projected)))
               CALL diag_complex(h_projected, ritz_vectors, ritz_values)
               h_projected_work(:, :) = MATMUL(metric_vectors, ritz_vectors)
               ritz_vectors(:, :) = h_projected_work
               stabilized(:, :) = MATMUL(block_coeff, ritz_vectors)
               residual_block(:, :) = MATMUL(h_block, ritz_vectors)
               h_block(:, :) = residual_block
               residual_block(:, :) = MATMUL(s_block, ritz_vectors)
               s_block(:, :) = residual_block
               DO ib = 1, block_size
                  norm_value = SQRT(ABS(REAL(DOT_PRODUCT(stabilized(:, ib), s_block(:, ib)), KIND=dp)))
                  IF (norm_value > EPSILON(1.0_dp)) THEN
                     stabilized(:, ib) = stabilized(:, ib)/norm_value
                     h_block(:, ib) = h_block(:, ib)/norm_value
                     s_block(:, ib) = s_block(:, ib)/norm_value
                  END IF
               END DO
               residual_block(:, :) = h_block
               DO ib = 1, block_size
                  residual_block(:, ib) = residual_block(:, ib) - &
                                          eigenvalues(block_first + ib - 1)*s_block(:, ib)
               END DO
               residual_norm = MAXVAL(ABS(residual_block))
               max_residual = MAX(max_residual, residual_norm)
               IF (residual_norm > residual_tol) THEN
                  WRITE (reason, "(A,I0,A,ES9.2)") &
                     "blk=", block_first, " dS=", metric_deviation
                  EXIT stabilize_subspace
               END IF

               dst_coeff(:, block_first:block_last) = stabilized
               h_coeff(:, block_first:block_last) = h_block
               s_coeff(:, block_first:block_last) = s_block
               aligned_blocks = aligned_blocks + 1
               aligned_max_size = MAX(aligned_max_size, block_size)
               DEALLOCATE (block_coeff, h_block, h_projected, h_projected_work, metric_vectors, &
                           residual_block, ritz_vectors, s_block, s_projected, stabilized, metric_values, &
                           ritz_values)
            END IF
            block_first = block_last + 1
         END DO

         DO ib = 1, nmo
            residual_norm = MAXVAL(ABS(h_coeff(:, ib) - eigenvalues(ib)*s_coeff(:, ib)))
            max_residual = MAX(max_residual, residual_norm)
         END DO
         IF (max_residual > residual_tol) THEN
            WRITE (reason, "(A,ES10.3)") &
               "atom/AO reuse guarded: Ritz residual=", max_residual
            EXIT stabilize_subspace
         END IF

         CALL cp_cfm_set_submatrix(dst_cfm, dst_coeff)

         IF (aligned_blocks == 0) aligned_min_svalue = 0.0_dp
         success = .TRUE.
      END BLOCK stabilize_subspace

      CALL cp_cfm_release(s_dst)
      CALL cp_cfm_release(h_dst)

   END SUBROUTINE ritz_stabilize_degenerate_orbitals

! **************************************************************************************************
!> \brief Reconstruct the exported bands by Rayleigh-Ritz diagonalization in the space of the rotated SCF
!>        orbitals, which can contain more bands than are exported.
!> \param src_cfm transformed source MO window
!> \param dst_cfm exported reconstructed MO coefficients
!> \param matrix_s real-space overlap matrix
!> \param matrix_ks real-space Kohn-Sham matrix
!> \param xkp target k-point coordinate
!> \param cell_to_index real-space cell index table
!> \param sab_nl overlap neighbor list
!> \param ispin spin index
!> \param eigenvalues SCF eigenvalues with which the Ritz values are compared
!> \param nmo_export number of MOs to export
!> \param success true if the reconstructed window is an invariant H(k),S(k) subspace
!> \param reason diagnostic message
!> \param min_svalue smallest S(k)-metric eigenvalue in the source window
!> \param max_residual largest target Ritz residual
! **************************************************************************************************
   SUBROUTINE ritz_reconstruct_band_window(src_cfm, dst_cfm, matrix_s, &
                                           matrix_ks, xkp, cell_to_index, sab_nl, ispin, &
                                           eigenvalues, nmo_export, success, reason, min_svalue, &
                                           max_residual)
      TYPE(cp_cfm_type), INTENT(IN)                      :: src_cfm, dst_cfm
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: matrix_s, matrix_ks
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xkp
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: eigenvalues
      INTEGER, INTENT(IN)                                :: nmo_export
      LOGICAL, INTENT(OUT)                               :: success
      CHARACTER(LEN=*), INTENT(OUT)                      :: reason
      REAL(KIND=dp), INTENT(OUT)                         :: min_svalue, max_residual

      REAL(KIND=dp), PARAMETER                           :: eigenvalue_tol = 1.0e-6_dp, &
                                                            residual_tol = 1.0e-7_dp

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :) :: coeff_work, h_coeff, h_projected, &
         h_projected_work, metric_vectors, residual_block, ritz_vectors, s_coeff, s_projected, &
         source_coeff, stabilized
      INTEGER                                            :: ib, nao, nmo_source
      REAL(KIND=dp)                                      :: max_eigenvalue_shift, metric_deviation, &
                                                            norm_value
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: metric_values, ritz_values, &
                                                            source_eigenvalues
      TYPE(cp_cfm_type)                                  :: h_src, s_src
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct_metric

      success = .FALSE.
      reason = ""
      min_svalue = HUGE(1.0_dp)
      max_residual = HUGE(1.0_dp)

      NULLIFY (matrix_struct_metric)
      CALL cp_cfm_get_info(src_cfm, nrow_global=nao, ncol_global=nmo_source, &
                           matrix_struct=matrix_struct_metric)
      IF (nmo_export > nmo_source) THEN
         reason = "export window is larger than the transformed SCF MO space"
         RETURN
      END IF
      IF (SIZE(eigenvalues) < nmo_export) THEN
         reason = "not enough eigenvalue storage for source-window reconstruction"
         RETURN
      END IF

      CALL cp_cfm_create(s_src, matrix_struct_metric)
      CALL cp_cfm_create(h_src, matrix_struct_metric)

      CALL multiply_kp_matrix_with_orbitals(matrix_s, 1, xkp, cell_to_index, sab_nl, &
                                            src_cfm, s_src)
      CALL multiply_kp_matrix_with_orbitals(matrix_ks, ispin, xkp, cell_to_index, sab_nl, &
                                            src_cfm, h_src)

      ALLOCATE (source_coeff(nao, nmo_source), s_coeff(nao, nmo_source), &
                h_coeff(nao, nmo_source), h_projected(nmo_source, nmo_source), &
                h_projected_work(nmo_source, nmo_source), metric_vectors(nmo_source, nmo_source), &
                residual_block(nao, nmo_export), ritz_vectors(nmo_source, nmo_source), &
                s_projected(nmo_source, nmo_source), stabilized(nao, nmo_export), &
                coeff_work(nao, nmo_source), metric_values(nmo_source), ritz_values(nmo_source), &
                source_eigenvalues(nmo_export))
      source_eigenvalues(1:nmo_export) = eigenvalues(1:nmo_export)
      CALL cp_cfm_get_submatrix(src_cfm, source_coeff)
      CALL cp_cfm_get_submatrix(s_src, s_coeff)
      CALL cp_cfm_get_submatrix(h_src, h_coeff)
      s_projected(:, :) = MATMUL(CONJG(TRANSPOSE(source_coeff)), s_coeff)
      h_projected(:, :) = MATMUL(CONJG(TRANSPOSE(source_coeff)), h_coeff)
      s_projected(:, :) = 0.5_dp*(s_projected + CONJG(TRANSPOSE(s_projected)))
      h_projected(:, :) = 0.5_dp*(h_projected + CONJG(TRANSPOSE(h_projected)))

      reconstruct_window: BLOCK
         CALL diag_complex(s_projected, metric_vectors, metric_values)
         min_svalue = MINVAL(metric_values)
         metric_deviation = MAXVAL(ABS(metric_values - 1.0_dp))
         IF (min_svalue < 1.0e-10_dp) THEN
            WRITE (reason, "(A,ES9.2,A,ES9.2)") &
               "singular expanded metric smin=", min_svalue, " dS=", metric_deviation
            EXIT reconstruct_window
         END IF

         DO ib = 1, nmo_source
            metric_vectors(:, ib) = metric_vectors(:, ib)/SQRT(metric_values(ib))
         END DO
         h_projected_work(:, :) = MATMUL(h_projected, metric_vectors)
         h_projected(:, :) = MATMUL(CONJG(TRANSPOSE(metric_vectors)), h_projected_work)
         h_projected(:, :) = 0.5_dp*(h_projected + CONJG(TRANSPOSE(h_projected)))
         CALL diag_complex(h_projected, ritz_vectors, ritz_values)
         h_projected_work(:, :) = MATMUL(metric_vectors, ritz_vectors)
         ritz_vectors(:, :) = h_projected_work
         stabilized(:, :) = MATMUL(source_coeff, ritz_vectors(:, 1:nmo_export))
         coeff_work(:, :) = MATMUL(h_coeff, ritz_vectors)
         h_coeff(:, :) = coeff_work
         coeff_work(:, :) = MATMUL(s_coeff, ritz_vectors)
         s_coeff(:, :) = coeff_work
         DO ib = 1, nmo_export
            norm_value = SQRT(ABS(REAL(DOT_PRODUCT(stabilized(:, ib), s_coeff(:, ib)), KIND=dp)))
            IF (norm_value > EPSILON(1.0_dp)) THEN
               stabilized(:, ib) = stabilized(:, ib)/norm_value
               h_coeff(:, ib) = h_coeff(:, ib)/norm_value
               s_coeff(:, ib) = s_coeff(:, ib)/norm_value
            END IF
         END DO
         residual_block(:, :) = h_coeff(:, 1:nmo_export)
         DO ib = 1, nmo_export
            residual_block(:, ib) = residual_block(:, ib) - ritz_values(ib)*s_coeff(:, ib)
         END DO
         max_residual = MAXVAL(ABS(residual_block))
         IF (max_residual > residual_tol) THEN
            WRITE (reason, "(A,ES9.2)") &
               "expanded dS=", metric_deviation
            EXIT reconstruct_window
         END IF
         max_eigenvalue_shift = MAXVAL(ABS(ritz_values(1:nmo_export) - source_eigenvalues(1:nmo_export)))
         IF (max_eigenvalue_shift > eigenvalue_tol) THEN
            WRITE (reason, "(A,ES9.2)") &
               "expanded dS=", metric_deviation
            EXIT reconstruct_window
         END IF

         CALL cp_cfm_set_submatrix(dst_cfm, stabilized)
         success = .TRUE.

      END BLOCK reconstruct_window

      DEALLOCATE (source_coeff, s_coeff, h_coeff, h_projected, h_projected_work, metric_vectors, &
                  residual_block, ritz_vectors, s_projected, stabilized, coeff_work, metric_values, &
                  ritz_values, source_eigenvalues)
      CALL cp_cfm_release(s_src)
      CALL cp_cfm_release(h_src)

   END SUBROUTINE ritz_reconstruct_band_window

! **************************************************************************************************
!> \brief Transform a real-space matrix (S or H) to one k-point and multiply it with the orbitals.
!> \param rsmat real-space matrix images
!> \param ispin spin index for rsmat
!> \param xkp target k-point coordinate
!> \param cell_to_index real-space cell index table
!> \param sab_nl overlap neighbor list
!> \param coeff input MO coefficients
!> \param RESULT output of applying the k-point matrix to the MO coefficients
! **************************************************************************************************
   SUBROUTINE multiply_kp_matrix_with_orbitals(rsmat, ispin, xkp, cell_to_index, sab_nl, &
                                               coeff, RESULT)
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: rsmat
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: xkp
      INTEGER, DIMENSION(:, :, :), POINTER               :: cell_to_index
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_nl
      TYPE(cp_cfm_type), INTENT(IN)                      :: coeff
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: result

      INTEGER                                            :: nao, ncol
      TYPE(cp_cfm_type)                                  :: kmat_cfm
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct_ao, matrix_struct_coeff
      TYPE(dbcsr_type), POINTER                          :: kmat_imag, kmat_real

      NULLIFY (matrix_struct_ao, matrix_struct_coeff)

      CALL cp_cfm_get_info(coeff, nrow_global=nao, ncol_global=ncol, &
                           matrix_struct=matrix_struct_coeff)

      ALLOCATE (kmat_real, kmat_imag)
      CALL dbcsr_create(kmat_real, template=rsmat(ispin, 1)%matrix, matrix_type=dbcsr_type_symmetric)
      CALL dbcsr_create(kmat_imag, template=rsmat(ispin, 1)%matrix, matrix_type=dbcsr_type_antisymmetric)
      CALL cp_dbcsr_alloc_block_from_nbl(kmat_real, sab_nl)
      CALL cp_dbcsr_alloc_block_from_nbl(kmat_imag, sab_nl)
      CALL dbcsr_set(kmat_real, 0.0_dp)
      CALL dbcsr_set(kmat_imag, 0.0_dp)
      CALL rskp_transform(kmat_real, kmat_imag, rsmat=rsmat, ispin=ispin, &
                          xkp=xkp, cell_to_index=cell_to_index, sab_nl=sab_nl)

      CALL cp_fm_struct_create(matrix_struct_ao, nrow_global=nao, ncol_global=nao, &
                               para_env=matrix_struct_coeff%para_env, &
                               context=matrix_struct_coeff%context)
      CALL cp_cfm_create(kmat_cfm, matrix_struct_ao)
      CALL copy_dbcsr_to_cfm(kmat_real, kmat_imag, kmat_cfm)
      CALL parallel_gemm("N", "N", nao, ncol, nao, CMPLX(1.0_dp, 0.0_dp, KIND=dp), kmat_cfm, &
                         coeff, CMPLX(0.0_dp, 0.0_dp, KIND=dp), RESULT)

      CALL cp_cfm_release(kmat_cfm)
      CALL cp_fm_struct_release(matrix_struct_ao)
      CALL dbcsr_deallocate_matrix(kmat_real)
      CALL dbcsr_deallocate_matrix(kmat_imag)

   END SUBROUTINE multiply_kp_matrix_with_orbitals

! **************************************************************************************************
!> \brief Copy a matrix from the MPI ranks of one k-point group to a matrix distributed over all ranks.
!> \param source source CFM; it may be unassociated on ranks outside its k-point group
!> \param destination destination CFM
!> \param para_env communicator spanning the source and destination distributions
! **************************************************************************************************
   SUBROUTINE copy_cfm_from_kpoint_group(source, destination, para_env)
      TYPE(cp_cfm_type), INTENT(IN), POINTER             :: source
      TYPE(cp_cfm_type), INTENT(IN)                      :: destination
      TYPE(mp_para_env_type), INTENT(IN), POINTER        :: para_env

      TYPE(cp_cfm_type)                                  :: empty_source

      IF (ASSOCIATED(source)) THEN
         CALL cp_cfm_copy_general(source, destination, para_env)
      ELSE
         CALL cp_cfm_copy_general(empty_source, destination, para_env)
      END IF

   END SUBROUTINE copy_cfm_from_kpoint_group

END MODULE kpoint_full_mesh_orbitals
