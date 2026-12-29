!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2027 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

MODULE qs_tddfpt2_methods
   USE admm_methods,                    ONLY: admm_fit_mo_coeffs
   USE admm_types,                      ONLY: admm_type,&
                                              get_admm_env
   USE atomic_kind_types,               ONLY: atomic_kind_type
   USE bibliography,                    ONLY: Grimme2013,&
                                              Grimme2016,&
                                              Hernandez2025,&
                                              Iannuzzi2005,&
                                              Stratmann1998,&
                                              cite_reference
   USE cell_types,                      ONLY: cell_type
   USE cp_blacs_env,                    ONLY: cp_blacs_env_type
   USE cp_cfm_types,                    ONLY: cp_cfm_copy_general,&
                                              cp_cfm_create,&
                                              cp_cfm_get_element,&
                                              cp_cfm_release,&
                                              cp_cfm_type
   USE cp_control_types,                ONLY: dft_control_type,&
                                              rixs_control_type,&
                                              tddfpt2_control_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_p_type
   USE cp_dbcsr_operations,             ONLY: dbcsr_deallocate_matrix_set
   USE cp_fm_pool_types,                ONLY: fm_pool_create_fm
   USE cp_fm_struct,                    ONLY: cp_fm_struct_create,&
                                              cp_fm_struct_release,&
                                              cp_fm_struct_type
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_to_fm,&
                                              cp_fm_to_fm_submat,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_get_default_io_unit,&
                                              cp_logger_type
   USE cp_output_handling,              ONLY: cp_add_iter_level,&
                                              cp_iterate,&
                                              cp_p_file,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_should_output,&
                                              cp_print_key_unit_nr,&
                                              cp_rm_iter_level
   USE exstates_types,                  ONLY: excited_energy_type
   USE header,                          ONLY: tddfpt_header,&
                                              tddfpt_soc_header
   USE hfx_admm_utils,                  ONLY: aux_admm_init
   USE hfx_types,                       ONLY: compare_hfx_sections,&
                                              hfx_create,&
                                              hfx_type
   USE input_constants,                 ONLY: &
        do_admm_aux_exch_func_none, do_admm_basis_projection, do_admm_exch_scaling_none, &
        do_admm_purify_none, do_potential_truncated, no_sf_tddfpt, oe_none, tddfpt_abba, &
        tddfpt_dipole_scf_moment, tddfpt_dipole_velocity, tddfpt_four_centre_exchange, &
        tddfpt_kernel_full, tddfpt_kernel_none, tddfpt_kernel_stda, tddfpt_no_exchange, &
        tddfpt_ri_rs_exchange, tddfpt_sf_col, tddfpt_sf_noncol, tddfpt_tamm_dancoff
   USE input_section_types,             ONLY: section_vals_get,&
                                              section_vals_get_subs_vals,&
                                              section_vals_type,&
                                              section_vals_val_get,&
                                              section_vals_val_set
   USE kinds,                           ONLY: dp
   USE kpoint_transform,                ONLY: rskp_prepared_transform_type,&
                                              rskp_transform_evaluate,&
                                              rskp_transform_prepare,&
                                              rskp_transform_release
   USE kpoint_types,                    ONLY: get_kpoint_info,&
                                              kpoint_env_type,&
                                              kpoint_type
   USE lri_environment_methods,         ONLY: lri_print_stat
   USE lri_environment_types,           ONLY: lri_density_release,&
                                              lri_env_release
   USE machine,                         ONLY: m_flush
   USE mathconstants,                   ONLY: z_one,&
                                              z_zero
   USE message_passing,                 ONLY: mp_para_env_type
   USE min_basis_set,                   ONLY: create_minbas_set
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE particle_types,                  ONLY: particle_type
   USE physcon,                         ONLY: evolt
   USE qs_environment_types,            ONLY: get_qs_env,&
                                              qs_environment_type
   USE qs_kernel_methods,               ONLY: create_fxc_kernel,&
                                              create_kernel_env
   USE qs_kernel_types,                 ONLY: full_kernel_env_type,&
                                              kernel_env_type,&
                                              release_kernel_env
   USE qs_kind_types,                   ONLY: qs_kind_type
   USE qs_ks_types,                     ONLY: qs_ks_env_type
   USE qs_mo_types,                     ONLY: get_mo_set,&
                                              mo_set_type
   USE qs_moments,                      ONLY: qs_moment_kpoints_scf_mos
   USE qs_neighbor_list_types,          ONLY: neighbor_list_set_p_type
   USE qs_overlap,                      ONLY: build_overlap_matrix
   USE qs_rho_types,                    ONLY: qs_rho_type
   USE qs_scf_methods,                  ONLY: eigensolver
   USE qs_scf_types,                    ONLY: qs_scf_env_type
   USE qs_tddfpt2_assign,               ONLY: assign_state
   USE qs_tddfpt2_atda,                 ONLY: tddfpt_atda
   USE qs_tddfpt2_densities,            ONLY: tddfpt_construct_aux_fit_density,&
                                              tddfpt_construct_ground_state_orb_density
   USE qs_tddfpt2_eigensolver,          ONLY: tddfpt_davidson_solver,&
                                              tddfpt_orthogonalize_psi1_psi0,&
                                              tddfpt_orthonormalize_psi1_psi1
   USE qs_tddfpt2_forces,               ONLY: tddfpt_forces_main
   USE qs_tddfpt2_fprint,               ONLY: tddfpt_print_forces
   USE qs_tddfpt2_full_ABBA_response,   ONLY: ABBA_davidson_solver,&
                                              copy_Y_of_ABBA,&
                                              create_ABBA_env,&
                                              release_ABBA_env,&
                                              transition_vectors_of_ABBA
   USE qs_tddfpt2_lri_utils,            ONLY: tddfpt2_lri_init
   USE qs_tddfpt2_properties,           ONLY: tddfpt_dipole_operator,&
                                              tddfpt_print_excitation_analysis,&
                                              tddfpt_print_exciton_descriptors,&
                                              tddfpt_print_nto_analysis,&
                                              tddfpt_print_summary
   USE qs_tddfpt2_restart,              ONLY: tddfpt_read_restart,&
                                              tddfpt_write_newtonx_output,&
                                              tddfpt_write_restart
   USE qs_tddfpt2_ri_rs_exchange,       ONLY: create_ri_rs_exchange
   USE qs_tddfpt2_smearing_methods,     ONLY: tddfpt_smeared_occupation
   USE qs_tddfpt2_soc,                  ONLY: tddfpt_soc
   USE qs_tddfpt2_stda_types,           ONLY: allocate_stda_env,&
                                              deallocate_stda_env,&
                                              stda_env_type,&
                                              stda_init_param
   USE qs_tddfpt2_stda_utils,           ONLY: get_lowdin_mo_coefficients,&
                                              stda_init_matrices
   USE qs_tddfpt2_subgroups,            ONLY: tddfpt_sub_env_init,&
                                              tddfpt_sub_env_release,&
                                              tddfpt_subgroup_env_type
   USE qs_tddfpt2_types,                ONLY: hfxsr_create_work_matrices,&
                                              stda_create_work_matrices,&
                                              tddfpt_ABBA_env_type,&
                                              tddfpt_create_work_matrices,&
                                              tddfpt_ground_state_mos,&
                                              tddfpt_release_work_matrices,&
                                              tddfpt_work_matrices
   USE qs_tddfpt2_utils,                ONLY: tddfpt_guess_vectors,&
                                              tddfpt_init_mos,&
                                              tddfpt_oecorr,&
                                              tddfpt_release_ground_state_mos
   USE rixs_types,                      ONLY: rixs_env_type,&
                                              tddfpt2_valence_type
   USE string_utilities,                ONLY: integer_to_string
   USE util,                            ONLY: sort
   USE xc_write_output,                 ONLY: xc_write
#include "./base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'qs_tddfpt2_methods'

   LOGICAL, PARAMETER, PRIVATE          :: debug_this_module = .FALSE.
   ! number of first derivative components (3: d/dx, d/dy, d/dz)
   INTEGER, PARAMETER, PRIVATE          :: nderivs = 3
   INTEGER, PARAMETER, PRIVATE          :: maxspins = 2

   PUBLIC :: tddfpt, tddfpt_energies, tddfpt_input

! **************************************************************************************************

CONTAINS

! **************************************************************************************************
!> \brief Perform TDDFPT calculation. If calc_forces then it also builds the response vector for the
!>        Z-vector method and calculates some contributions to the force
!> \param qs_env  Quickstep environment
!> \param calc_forces ...
!> \param rixs_env ...
!> \par History
!>    * 05.2016 created [Sergey Chulkov]
!>    * 06.2016 refactored to be used with Davidson eigensolver [Sergey Chulkov]
!>    * 03.2017 cleaned and refactored [Sergey Chulkov]
!> \note Based on the subroutines tddfpt_env_init(), and tddfpt_env_deallocate().
! **************************************************************************************************
   SUBROUTINE tddfpt(qs_env, calc_forces, rixs_env)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      LOGICAL, INTENT(IN)                                :: calc_forces
      TYPE(rixs_env_type), OPTIONAL, POINTER             :: rixs_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'tddfpt'

      INTEGER                                            :: handle, ispin, istate, log_unit, mult, &
                                                            my_state, nao, nocc, nspins, &
                                                            nstate_max, nstates, nvirt, old_state
      INTEGER, DIMENSION(maxspins)                       :: nactive
      LOGICAL                                            :: do_admm, do_exck, do_hfx, do_hfxlr, &
                                                            do_hfxsr, do_kpoints, do_rixs, do_sf, &
                                                            do_soc, lmult_tmp, state_change
      REAL(KIND=dp)                                      :: gsmin, gsval, xsval
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: evals, ostrength
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: matrix_struct
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:)        :: my_active, my_mos
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: dipole_op_mos_occ, evects, S_evects
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks, matrix_ks_oep, matrix_s, &
                                                            matrix_s_aux_fit, &
                                                            matrix_s_aux_fit_vs_orb
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(excited_energy_type), POINTER                 :: ex_env
      TYPE(full_kernel_env_type), TARGET                 :: full_kernel_env, kernel_env_admm_aux
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data
      TYPE(kernel_env_type)                              :: kernel_env
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos, mos_aux_fit
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(qs_scf_env_type), POINTER                     :: scf_env
      TYPE(rixs_control_type), POINTER                   :: rixs_control
      TYPE(section_vals_type), POINTER                   :: hfxsr_section, kernel_section, &
                                                            lri_section, soc_section, &
                                                            tddfpt_print_section, tddfpt_section, &
                                                            xc_section
      TYPE(stda_env_type), TARGET                        :: stda_kernel
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control
      TYPE(tddfpt2_valence_type), POINTER                :: valence_state
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      TYPE(tddfpt_subgroup_env_type)                     :: sub_env
      TYPE(tddfpt_work_matrices)                         :: work_matrices

      CALL timeset(routineN, handle)

      NULLIFY (logger)
      logger => cp_get_default_logger()

      NULLIFY (tddfpt_section, tddfpt_control)

      CALL get_qs_env(qs_env, &
                      dft_control=dft_control, &
                      do_rixs=do_rixs)
      do_kpoints = dft_control%nimages > 1

      IF (do_rixs) THEN
         tddfpt_section => section_vals_get_subs_vals(qs_env%input, "PROPERTIES%RIXS%TDDFPT")
         NULLIFY (rixs_control, valence_state)
         rixs_control => dft_control%rixs_control
         tddfpt_control => rixs_control%tddfpt2_control
         valence_state => rixs_env%valence_state
      ELSE
         tddfpt_section => section_vals_get_subs_vals(qs_env%input, "PROPERTIES%TDDFPT")
         tddfpt_control => dft_control%tddfpt2_control
      END IF

      ! input section print/xc
      CALL tddfpt_input(qs_env, tddfpt_section, tddfpt_control, do_hfx, do_admm, do_exck, &
                        do_hfxsr, do_hfxlr, xc_section, tddfpt_print_section, &
                        lri_section, hfxsr_section)

      log_unit = cp_print_key_unit_nr(logger, tddfpt_print_section, "PROGRAM_BANNER", &
                                      extension=".tddfptLog")

      tddfpt_control%do_hfx = do_hfx
      tddfpt_control%do_admm = do_admm
      tddfpt_control%exact_exchange = tddfpt_no_exchange
      IF (do_hfx) THEN
         CALL get_qs_env(qs_env, x_data=x_data)
         IF (ANY(x_data(:, 1)%do_hfx_ri_rs_gamma)) THEN
            tddfpt_control%exact_exchange = tddfpt_ri_rs_exchange
         ELSE
            tddfpt_control%exact_exchange = tddfpt_four_centre_exchange
         END IF
      END IF
      tddfpt_control%do_hfxsr = do_hfxsr
      tddfpt_control%hfxsr_primbas = 0
      tddfpt_control%hfxsr_re_int = .TRUE.
      tddfpt_control%do_hfxlr = do_hfxlr
      tddfpt_control%do_exck = do_exck
      do_sf = tddfpt_control%spinflip /= no_sf_tddfpt
      IF (do_sf) CALL cite_reference(Hernandez2025)
      IF (tddfpt_control%do_hfxlr) THEN
         kernel_section => section_vals_get_subs_vals(tddfpt_section, "XC%HFX_KERNEL%HFXLR")
         CALL section_vals_val_get(kernel_section, "RCUT", r_val=tddfpt_control%hfxlr_rcut)
         CALL section_vals_val_get(kernel_section, "SCALE", r_val=tddfpt_control%hfxlr_scale)
      END IF

      soc_section => section_vals_get_subs_vals(tddfpt_section, "SOC")
      CALL section_vals_get(soc_section, explicit=do_soc)

      IF (do_soc) THEN
         ! start with multiplicity that is not specified in input
         ! so that excited-state gradient is for multiplicity given in input
         lmult_tmp = tddfpt_control%rks_triplets
         tddfpt_control%rks_triplets = .NOT. (tddfpt_control%rks_triplets)
      END IF

      CALL check_tddfpt_input(qs_env, tddfpt_control, tddfpt_section, do_soc, calc_forces)

      CALL cite_reference(Iannuzzi2005)
      CALL cite_reference(Stratmann1998)
      IF (tddfpt_control%kernel == tddfpt_kernel_stda) THEN
         CALL cite_reference(Grimme2013)
         CALL cite_reference(Grimme2016)
      END IF

      CALL tddfpt_header(log_unit)
      CALL kernel_info(log_unit, dft_control, tddfpt_control, xc_section)

      IF (do_kpoints) THEN
         IF (calc_forces) THEN
            CPABORT("TDDFPT forces are not implemented for k-points")
         END IF
         IF (do_rixs) THEN
            CPABORT("RIXS/TDDFPT is not implemented for k-points")
         END IF
         IF (do_soc) THEN
            CPABORT("TDDFPT-SOC is not implemented for k-points")
         END IF
         CALL tddfpt_kpoint_independent_particle(qs_env, logger, tddfpt_control)
         CALL cp_print_key_finished_output(log_unit, &
                                           logger, &
                                           tddfpt_print_section, &
                                           "PROGRAM_BANNER")
         CALL timestop(handle)
         RETURN
      END IF

      CALL get_qs_env(qs_env, &
                      blacs_env=blacs_env, &
                      cell=cell, &
                      matrix_ks=matrix_ks, &
                      matrix_s=matrix_s, &
                      mos=mos, &
                      scf_env=scf_env)

      ! obtain occupied and virtual (unoccupied) ground-state Kohn-Sham orbitals
      NULLIFY (gs_mos)
      CALL tddfpt_init_mos(qs_env, gs_mos, log_unit)

      ! obtain smeared occupation numbers
      IF (tddfpt_control%do_smearing) THEN
         CALL tddfpt_smeared_occupation(qs_env, gs_mos, log_unit)
      END IF

      ! obtain corrected KS-matrix
      CALL tddfpt_oecorr(qs_env, gs_mos, matrix_ks_oep)

      IF ((tddfpt_control%do_lrigpw) .AND. &
          (tddfpt_control%kernel /= tddfpt_kernel_full)) THEN
         CALL cp_abort(__LOCATION__, "LRI only implemented for full kernel")
      END IF

      IF (ASSOCIATED(matrix_ks_oep)) matrix_ks => matrix_ks_oep

      ! determine active orbitals
      ! default is all occupied MOs
      CALL init_res_method(qs_env, gs_mos, tddfpt_control, tddfpt_section, log_unit)

      ! components of the dipole operator
      CALL tddfpt_dipole_operator(dipole_op_mos_occ, &
                                  tddfpt_control, &
                                  gs_mos, &
                                  qs_env)

      nspins = SIZE(gs_mos)
      ! multiplicity of molecular system
      IF (nspins > 1) THEN
         mult = ABS(SIZE(gs_mos(1)%evals_occ) - SIZE(gs_mos(2)%evals_occ)) + 1
         IF (mult > 2) THEN
            CALL cp_warn(__LOCATION__, "There is a convergence issue for multiplicity >= 3")
         END IF
      ELSE
         IF (tddfpt_control%rks_triplets) THEN
            mult = 3
         ELSE
            mult = 1
         END IF
      END IF

      ! split mpi communicator
      ALLOCATE (my_mos(nspins), my_active(nspins))
      DO ispin = 1, nspins
         my_mos(ispin) = gs_mos(ispin)%mos_occ
         my_active(ispin) = gs_mos(ispin)%mos_active
      END DO
      CALL tddfpt_sub_env_init(sub_env, qs_env, &
                               mos_occ=my_mos(:), mos_active=my_active(:), &
                               kernel=tddfpt_control%kernel)
      DEALLOCATE (my_mos, my_active)

      IF (tddfpt_control%kernel == tddfpt_kernel_full) THEN
         ! create environment for Full Kernel
         IF (dft_control%qs_control%xtb) THEN
            CPABORT("TDDFPT: xTB only works with sTDA Kernel")
         END IF

         IF (tddfpt_control%do_hfxsr) THEN
            kernel_section => section_vals_get_subs_vals(tddfpt_section, "XC%HFX_KERNEL")
            CALL section_vals_val_get(kernel_section, "HFXSR_PRIMBAS", &
                                      i_val=tddfpt_control%hfxsr_primbas)
            ! basis set
            CALL create_minbas_set(qs_env, log_unit, basis_type="TDA_HFX", &
                                   primitive=tddfpt_control%hfxsr_primbas)
            ! admm control
            ALLOCATE (full_kernel_env%admm_control)
            full_kernel_env%admm_control%purification_method = do_admm_purify_none
            full_kernel_env%admm_control%method = do_admm_basis_projection
            full_kernel_env%admm_control%scaling_model = do_admm_exch_scaling_none
            full_kernel_env%admm_control%aux_exch_func = do_admm_aux_exch_func_none
            ! hfx section
            full_kernel_env%hfxsr_section => hfxsr_section
            !
            CALL aux_admm_init(qs_env, mos, full_kernel_env%admm_env, &
                               full_kernel_env%admm_control, "TDA_HFX")
            CALL get_admm_env(full_kernel_env%admm_env, mos_aux_fit=mos_aux_fit, &
                              matrix_s_aux_fit=matrix_s_aux_fit, &
                              matrix_s_aux_fit_vs_orb=matrix_s_aux_fit_vs_orb)
            CALL admm_fit_mo_coeffs(full_kernel_env%admm_env, matrix_s_aux_fit, &
                                    matrix_s_aux_fit_vs_orb, mos, mos_aux_fit, .TRUE.)
            ! x_data
            CALL get_qs_env(qs_env, cell=cell, atomic_kind_set=atomic_kind_set, &
                            qs_kind_set=qs_kind_set, particle_set=particle_set, &
                            para_env=para_env)
            CALL hfx_create(full_kernel_env%x_data, para_env, hfxsr_section, atomic_kind_set, &
                            qs_kind_set, particle_set, dft_control, cell, orb_basis="TDA_HFX")
         END IF

         ! allocate pools and work matrices
         nstates = tddfpt_control%nstates
         !! Too many states can lead to Problems
         !! You should be warned if there are more states
         !! than occ-virt Combinations!!
         CALL cp_fm_get_info(gs_mos(1)%mos_occ, ncol_global=nocc)
         IF (tddfpt_control%spinflip == no_sf_tddfpt) THEN
            CALL cp_fm_get_info(gs_mos(1)%mos_virt, ncol_global=nvirt)
         ELSE
            CALL cp_fm_get_info(gs_mos(2)%mos_virt, ncol_global=nvirt)
         END IF
         nstate_max = nocc*nvirt
         IF (nstates > nstate_max) THEN
            CPWARN("NUMBER OF EXCITED STATES COULD LEAD TO PROBLEMS!")
            CPWARN("Experimental: CHANGED NSTATES TO ITS MAXIMUM VALUE!")
            nstates = nstate_max
            tddfpt_control%nstates = nstate_max
         END IF
         CALL tddfpt_create_work_matrices(work_matrices, gs_mos, nstates, &
                                          do_hfx, do_admm, do_hfxlr, do_exck, do_sf, qs_env, sub_env)
         CALL create_ri_rs_exchange(work_matrices%ri_rs_exchange, gs_mos, tddfpt_control, qs_env)

         ! create full_kernel and admm_kernel within tddfpt_energies
         kernel_env%full_kernel => full_kernel_env
         kernel_env%admm_kernel => kernel_env_admm_aux
         NULLIFY (kernel_env%stda_kernel)
         IF (do_hfxsr) THEN
            ! work matrices for SR HFX
            CALL hfxsr_create_work_matrices(work_matrices, qs_env, full_kernel_env%admm_env)
         END IF
         IF (do_hfxlr) THEN
            ! calculate S_half and Lowdin MO coefficients
            CALL get_lowdin_mo_coefficients(qs_env, sub_env, work_matrices)
         END IF
      ELSE IF (tddfpt_control%kernel == tddfpt_kernel_stda) THEN
         ! setup for kernel_stda outside tddfpt_energies
         CALL cp_fm_get_info(gs_mos(1)%mos_occ, nrow_global=nao)
         nactive = tddfpt_control%nactive
         CALL allocate_stda_env(qs_env, stda_kernel, nao, nactive)
         ! sTDA parameters
         CALL stda_init_param(qs_env, stda_kernel, tddfpt_control%stda_control)
         ! allocate pools and work matrices
         nstates = tddfpt_control%nstates
         CALL stda_create_work_matrices(work_matrices, gs_mos, nstates, qs_env, sub_env)
         !
         CALL stda_init_matrices(qs_env, stda_kernel, sub_env, &
                                 work_matrices, tddfpt_control)
         !
         kernel_env%stda_kernel => stda_kernel
         NULLIFY (kernel_env%full_kernel)
         NULLIFY (kernel_env%admm_kernel)
      ELSE IF (tddfpt_control%kernel == tddfpt_kernel_none) THEN
         ! allocate pools and work matrices
         nstates = tddfpt_control%nstates
         CALL stda_create_work_matrices(work_matrices, gs_mos, nstates, qs_env, sub_env)
         NULLIFY (kernel_env%full_kernel)
         NULLIFY (kernel_env%admm_kernel)
         NULLIFY (kernel_env%stda_kernel)
      END IF

      IF (do_sf) THEN
         ! only alpha -> beta excitations are considered in spin-flip TDDFT
         ALLOCATE (evects(1, nstates))
      ELSE
         ALLOCATE (evects(nspins, nstates))
      END IF
      ALLOCATE (evals(nstates))
      ALLOCATE (S_evects(SIZE(evects, 1), nstates))

      DO istate = 1, nstates
         DO ispin = 1, SIZE(evects, 1)
            CALL fm_pool_create_fm( &
               work_matrices%fm_pool_ao_mo_active(ispin)%pool, &
               S_evects(ispin, istate))
         END DO
      END DO

      IF (.NOT. do_soc) THEN
         ! compute tddfpt excitation energies of multiplicity mult
         CALL tddfpt_energies(qs_env, nstates, nspins, work_matrices, &
                              tddfpt_control, logger, tddfpt_print_section, evects, evals, &
                              gs_mos, tddfpt_section, S_evects, matrix_s, kernel_env, matrix_ks, &
                              sub_env, ostrength, dipole_op_mos_occ, mult, xc_section, full_kernel_env, &
                              kernel_env_admm_aux)
      ELSE
         CALL tddfpt_soc_energies(qs_env, nstates, work_matrices, &
                                  tddfpt_control, logger, tddfpt_print_section, &
                                  evects, evals, ostrength, &
                                  gs_mos, tddfpt_section, S_evects, matrix_s, kernel_env, matrix_ks, &
                                  sub_env, dipole_op_mos_occ, lmult_tmp, xc_section, full_kernel_env, &
                                  kernel_env_admm_aux)
      END IF

      !print forces for selected states
      IF (calc_forces) THEN
         CALL tddfpt_print_forces(qs_env, evects, evals, ostrength, &
                                  tddfpt_print_section, gs_mos, &
                                  kernel_env, sub_env, work_matrices)
      END IF

      ! excited state potential energy surface
      IF (qs_env%excited_state) THEN
         IF (sub_env%is_split) THEN
            CALL cp_abort(__LOCATION__, &
                          "Excited state forces not possible when states"// &
                          " are distributed to different CPU pools.")
         END IF
         ! for gradients unshifted KS matrix
         IF (ASSOCIATED(matrix_ks_oep)) CALL get_qs_env(qs_env, matrix_ks=matrix_ks)
         CALL get_qs_env(qs_env, exstate_env=ex_env)
         state_change = .FALSE.
         IF (ex_env%state > 0) THEN
            my_state = ex_env%state
         ELSE IF (ex_env%state < 0) THEN
            ! state following
            ALLOCATE (my_mos(nspins))
            DO ispin = 1, nspins
               my_mos(ispin) = gs_mos(ispin)%mos_occ
            END DO
            my_state = ABS(ex_env%state)
            CALL assign_state(qs_env, matrix_s, evects, my_mos, ex_env%wfn_history, my_state)
            DEALLOCATE (my_mos)
            IF (my_state /= ABS(ex_env%state)) THEN
               state_change = .TRUE.
               old_state = ABS(ex_env%state)
            END IF
            ex_env%state = -my_state
         ELSE
            CALL cp_warn(__LOCATION__, &
                         "Active excited state not assigned. Use the first state.")
            my_state = 1
         END IF
         CPASSERT(my_state > 0)
         IF (my_state > nstates) THEN
            CALL cp_warn(__LOCATION__, &
                         "There were not enough excited states calculated.")
            CPABORT("excited state potential energy surface")
         END IF
         !
         ! energy
         ex_env%evalue = evals(my_state)
         ! excitation vector
         CALL cp_fm_release(ex_env%evect)
         ALLOCATE (ex_env%evect(SIZE(evects, 1)))
         DO ispin = 1, SIZE(evects, 1)
            CALL cp_fm_get_info(matrix=evects(ispin, 1), &
                                matrix_struct=matrix_struct)
            CALL cp_fm_create(ex_env%evect(ispin), matrix_struct)
            CALL cp_fm_to_fm(evects(ispin, my_state), ex_env%evect(ispin))
         END DO

         IF (log_unit > 0) THEN
            gsval = ex_env%wfn_history%gsval
            gsmin = ex_env%wfn_history%gsmin
            xsval = ex_env%wfn_history%xsval
            WRITE (log_unit, "(1X,A,T40,F10.6,A,T62,F10.6,A)") "Ground state orbital alignment:", &
               gsmin, "[MinVal]", gsval, "[Average]"
            WRITE (log_unit, "(1X,A,T71,F10.6)") "Excitation vector alignment:", xsval
            IF (state_change) THEN
               WRITE (log_unit, "(1X,A,I5,T60,A14,T76,I5)") &
                  "Target state has been changed from state ", &
                  old_state, " to new state ", my_state
            END IF
            WRITE (log_unit, "(1X,A,I4,A,F12.5,A)") "Calculate properties for state:", &
               my_state, "      with excitation energy ", ex_env%evalue*evolt, " eV"
         END IF

         ! Calculate response vector
         IF (calc_forces) THEN
            CALL tddfpt_forces_main(qs_env, gs_mos, ex_env, kernel_env, &
                                    sub_env, work_matrices)
         END IF
      END IF

      ! share evals, evects and mo_coefs with rixs
      IF (do_rixs) THEN
         ! copy evals
         valence_state%nstates = nstates
         ALLOCATE (valence_state%evals(SIZE(evals)))
         valence_state%evals(:) = evals(:)

         ALLOCATE (valence_state%evects(nspins, nstates))
         ALLOCATE (valence_state%mos_active(nspins))
         DO ispin = 1, nspins
            ! copy evects
            DO istate = 1, nstates
               CALL cp_fm_get_info(matrix=evects(ispin, istate), &
                                   matrix_struct=matrix_struct)
               CALL cp_fm_create(valence_state%evects(ispin, istate), matrix_struct)
               CALL cp_fm_to_fm(evects(ispin, istate), valence_state%evects(ispin, istate))
            END DO
            ! copy mos_occ
            CALL cp_fm_get_info(matrix=gs_mos(ispin)%mos_active, &
                                matrix_struct=matrix_struct)
            CALL cp_fm_create(valence_state%mos_active(ispin), matrix_struct)
            CALL cp_fm_to_fm(gs_mos(ispin)%mos_active, valence_state%mos_active(ispin))
         END DO
      END IF

      ! clean up
      CALL cp_fm_release(evects)
      CALL cp_fm_release(S_evects)

      CALL cp_print_key_finished_output(log_unit, &
                                        logger, &
                                        tddfpt_print_section, &
                                        "PROGRAM_BANNER")

      DEALLOCATE (evals, ostrength)

      IF (tddfpt_control%kernel == tddfpt_kernel_full) THEN
         IF (do_admm) CALL release_kernel_env(kernel_env%admm_kernel)
         IF (tddfpt_control%do_lrigpw) THEN
            CALL lri_env_release(kernel_env%full_kernel%lri_env)
            DEALLOCATE (kernel_env%full_kernel%lri_env)
            CALL lri_density_release(kernel_env%full_kernel%lri_density)
            DEALLOCATE (kernel_env%full_kernel%lri_density)
         END IF
         CALL release_kernel_env(kernel_env%full_kernel)
      ELSE IF (tddfpt_control%kernel == tddfpt_kernel_stda) THEN
         CALL deallocate_stda_env(stda_kernel)
      ELSE IF (tddfpt_control%kernel == tddfpt_kernel_none) THEN
         !
      ELSE
         CPABORT('Unknown kernel type')
      END IF
      CALL tddfpt_release_work_matrices(work_matrices, sub_env)
      CALL tddfpt_sub_env_release(sub_env)

      CALL cp_fm_release(dipole_op_mos_occ)

      DO ispin = nspins, 1, -1
         CALL tddfpt_release_ground_state_mos(gs_mos(ispin))
      END DO
      DEALLOCATE (gs_mos)

      IF (ASSOCIATED(matrix_ks_oep)) THEN
         CALL dbcsr_deallocate_matrix_set(matrix_ks_oep)
      END IF

      CALL timestop(handle)

   END SUBROUTINE tddfpt

! **************************************************************************************************
!> \brief Stops the calculation for combinations of input options that are not implemented.
!> \param qs_env Quickstep environment
!> \param tddfpt_control TDDFPT control parameters
!> \param tddfpt_section input section TDDFPT
!> \param do_soc spin-orbit coupling
!> \param calc_forces the forces of the calculation are needed
! **************************************************************************************************
   SUBROUTINE check_tddfpt_input(qs_env, tddfpt_control, tddfpt_section, do_soc, calc_forces)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control
      TYPE(section_vals_type), POINTER                   :: tddfpt_section
      LOGICAL, INTENT(IN)                                :: do_soc, calc_forces

      LOGICAL                                            :: do_namd_print, do_rixs, do_state_forces
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(hfx_type), DIMENSION(:, :), POINTER           :: x_data
      TYPE(section_vals_type), POINTER                   :: namd_print_section

      CALL get_qs_env(qs_env, dft_control=dft_control, do_rixs=do_rixs, x_data=x_data)
      logger => cp_get_default_logger()
      do_state_forces = qs_env%excited_state .OR. &
                        (calc_forces .AND. BTEST(cp_print_key_should_output( &
                                                 logger%iter_info, tddfpt_section, "PRINT%FORCES"), cp_p_file))

      SELECT CASE (tddfpt_control%exact_exchange)
      CASE (tddfpt_ri_rs_exchange)
         IF (do_state_forces) THEN
            CPABORT("TDDFPT with RI_RS: PRINT%FORCES and EXCITED_STATES are not implemented")
         END IF
         IF (.NOT. ALL(x_data(:, 1)%do_hfx_ri_rs_gamma)) THEN
            CPABORT("TDDFPT needs RI_RS in all HF sections or in none of them")
         END IF
      END SELECT

      IF (tddfpt_control%do_atda) THEN
         IF (tddfpt_control%spinflip /= no_sf_tddfpt) CPABORT("ATDA is not implemented with SPINFLIP")
         IF (tddfpt_control%do_smearing) CPABORT("ATDA is not implemented with DO_SMEARING")
         IF (dft_control%nimages > 1) CPABORT("ATDA is not implemented with k-points")
      END IF

      SELECT CASE (tddfpt_control%tamm_dancoff_or_abba)
      CASE (tddfpt_abba)
         namd_print_section => section_vals_get_subs_vals(tddfpt_section, "PRINT%NAMD_PRINT")
         CALL section_vals_get(namd_print_section, explicit=do_namd_print)
         CALL abort_if_used_with_ABBA(tddfpt_control%kernel /= tddfpt_kernel_full, "a KERNEL other than FULL")
         CALL abort_if_used_with_ABBA(tddfpt_control%niters < 1, "MAX_ITER 0")
         CALL abort_if_used_with_ABBA(dft_control%nimages > 1, "k-points")
         CALL abort_if_used_with_ABBA(do_state_forces, "PRINT%FORCES and EXCITED_STATES")
         CALL abort_if_used_with_ABBA(tddfpt_control%spinflip /= no_sf_tddfpt, "SPINFLIP")
         CALL abort_if_used_with_ABBA(do_soc, "SOC")
         CALL abort_if_used_with_ABBA(do_rixs, "RIXS")
         CALL abort_if_used_with_ABBA(do_namd_print, "NAMD_PRINT")
         CALL abort_if_used_with_ABBA(tddfpt_control%do_hfxsr .OR. tddfpt_control%do_hfxlr, "HFX_KERNEL")
         CALL abort_if_used_with_ABBA(tddfpt_control%do_exciton_descriptors, "EXCITON_DESCRIPTORS")
         CALL abort_if_used_with_ABBA(tddfpt_control%do_smearing, "DO_SMEARING")
         CALL abort_if_used_with_ABBA(tddfpt_control%do_lrigpw, "DO_LRIGPW")
         CALL abort_if_used_with_ABBA(tddfpt_control%do_bse .OR. tddfpt_control%do_bse_w_only .OR. &
                                      tddfpt_control%do_bse_gw_only, "DO_BSE")
         IF (tddfpt_control%do_admm .AND. .NOT. tddfpt_control%admm_symm) THEN
            CALL cp_abort(__LOCATION__, &
                          "TAMM_DANCOFF_OR_ABBA ABBA needs symmetric matrices A and B: "// &
                          "ADMM_KERNEL_CORRECTION_SYMMETRIC .TRUE.")
         END IF
      END SELECT

   END SUBROUTINE check_tddfpt_input

! **************************************************************************************************
!> \brief Stops the calculation if an option is used that is not implemented for full TDDFT.
!> \param option_is_used the option is used
!> \param option name of the option for the error message
! **************************************************************************************************
   SUBROUTINE abort_if_used_with_ABBA(option_is_used, option)
      LOGICAL, INTENT(IN)                                :: option_is_used
      CHARACTER(LEN=*), INTENT(IN)                       :: option

      IF (option_is_used) THEN
         CALL cp_abort(__LOCATION__, "TAMM_DANCOFF_OR_ABBA ABBA is not implemented with "//option)
      END IF

   END SUBROUTINE abort_if_used_with_ABBA

! **************************************************************************************************
!> \brief TDDFPT input
!> \param qs_env  Quickstep environment
!> \param tddfpt_section ...
!> \param tddfpt_control ...
!> \param do_hfx ...
!> \param do_admm ...
!> \param do_exck ...
!> \param do_hfxsr ...
!> \param do_hfxlr ...
!> \param xc_section ...
!> \param tddfpt_print_section ...
!> \param lri_section ...
!> \param hfxsr_section ...
! **************************************************************************************************
   SUBROUTINE tddfpt_input(qs_env, tddfpt_section, tddfpt_control, do_hfx, do_admm, do_exck, &
                           do_hfxsr, do_hfxlr, xc_section, tddfpt_print_section, lri_section, &
                           hfxsr_section)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(section_vals_type), POINTER                   :: tddfpt_section
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control
      LOGICAL, INTENT(INOUT)                             :: do_hfx, do_admm, do_exck, do_hfxsr, &
                                                            do_hfxlr
      TYPE(section_vals_type), POINTER                   :: xc_section, tddfpt_print_section, &
                                                            lri_section, hfxsr_section

      CHARACTER(LEN=20)                                  :: nstates_str
      LOGICAL                                            :: exar, exf, exgcp, exhf, exhfxk, exk, &
                                                            explicit, explicit_root, expot, exvdw, &
                                                            exwfn, found, same_hfx, use_real_wfn
      REAL(KIND=dp)                                      :: C_hf
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(section_vals_type), POINTER                   :: hfx_section, hfx_section_gs, input, &
                                                            print_sub, xc_root, xc_sub

      NULLIFY (dft_control, input, kpoints)
      CALL get_qs_env(qs_env, dft_control=dft_control, input=input, kpoints=kpoints)

      IF (dft_control%nimages > 1) THEN
         IF (tddfpt_control%kernel /= tddfpt_kernel_none) THEN
            CPABORT("TDDFPT with k-points currently supports only KERNEL NONE")
         END IF
         CALL get_kpoint_info(kpoints, use_real_wfn=use_real_wfn)
         IF (use_real_wfn) THEN
            CPABORT("K-point TDDFPT requires complex wavefunctions")
         END IF
         IF (tddfpt_control%spinflip /= no_sf_tddfpt) THEN
            CPABORT("Spin-flip TDDFPT is not implemented for k-points")
         END IF
         IF (tddfpt_control%do_smearing) THEN
            CPABORT("Smeared-occupation TDDFPT is not implemented for k-points")
         END IF
         IF (tddfpt_control%oe_corr /= oe_none) THEN
            CPABORT("Orbital-energy-corrected TDDFPT is not implemented for k-points")
         END IF
         IF (tddfpt_control%dipole_form /= 0 .AND. &
             tddfpt_control%dipole_form /= tddfpt_dipole_velocity .AND. &
             tddfpt_control%dipole_form /= tddfpt_dipole_scf_moment) THEN
            CPABORT("K-point TDDFPT supports only velocity-form or SCF_MOMENT transition dipoles")
         END IF
      END IF

      IF (tddfpt_control%nstates <= 0) THEN
         CALL integer_to_string(tddfpt_control%nstates, nstates_str)
         CALL cp_warn(__LOCATION__, "TDDFPT calculation was requested for "// &
                      TRIM(nstates_str)//" excited states: nothing to do.")
         RETURN
      END IF

      NULLIFY (tddfpt_print_section)
      tddfpt_print_section => section_vals_get_subs_vals(tddfpt_section, "PRINT")

      IF (dft_control%nimages > 1) THEN
         IF (tddfpt_control%do_exciton_descriptors .OR. &
             tddfpt_control%do_directional_exciton_descriptors) THEN
            CPABORT("Exciton descriptors are not implemented for k-point TDDFPT")
         END IF
         print_sub => section_vals_get_subs_vals(tddfpt_print_section, "NTO_ANALYSIS")
         CALL section_vals_get(print_sub, explicit=explicit)
         IF (explicit) CPABORT("NTO analysis is not implemented for k-point TDDFPT")
         print_sub => section_vals_get_subs_vals(tddfpt_print_section, "NAMD_PRINT")
         CALL section_vals_get(print_sub, explicit=explicit)
         IF (explicit) CPABORT("NAMD_PRINT is not implemented for k-point TDDFPT")
      END IF

      IF (tddfpt_control%kernel == tddfpt_kernel_full) THEN
         NULLIFY (xc_root)
         xc_root => section_vals_get_subs_vals(tddfpt_section, "XC")
         CALL section_vals_get(xc_root, explicit=explicit_root)
         NULLIFY (xc_section)
         IF (explicit_root) THEN
            ! No ADIABATIC_RESCALING option possible
            NULLIFY (xc_sub)
            xc_sub => section_vals_get_subs_vals(xc_root, "ADIABATIC_RESCALING")
            CALL section_vals_get(xc_sub, explicit=exar)
            IF (exar) THEN
               CALL cp_warn(__LOCATION__, "TDDFPT Kernel with ADIABATIC_RESCALING not possible.")
               CPABORT("TDDFPT Input")
            END IF
            ! No GCP_POTENTIAL option possible
            NULLIFY (xc_sub)
            xc_sub => section_vals_get_subs_vals(xc_root, "GCP_POTENTIAL")
            CALL section_vals_get(xc_sub, explicit=exgcp)
            IF (exgcp) THEN
               CALL cp_warn(__LOCATION__, "TDDFPT Kernel with GCP_POTENTIAL not possible.")
               CPABORT("TDDFPT Input")
            END IF
            ! No VDW_POTENTIAL option possible
            NULLIFY (xc_sub)
            xc_sub => section_vals_get_subs_vals(xc_root, "VDW_POTENTIAL")
            CALL section_vals_get(xc_sub, explicit=exvdw)
            IF (exvdw) THEN
               CALL cp_warn(__LOCATION__, "TDDFPT Kernel with VDW_POTENTIAL not possible.")
               CPABORT("TDDFPT Input")
            END IF
            ! No WF_CORRELATION option possible
            NULLIFY (xc_sub)
            xc_sub => section_vals_get_subs_vals(xc_root, "WF_CORRELATION")
            CALL section_vals_get(xc_sub, explicit=exwfn)
            IF (exwfn) THEN
               CALL cp_warn(__LOCATION__, "TDDFPT Kernel with WF_CORRELATION not possible.")
               CPABORT("TDDFPT Input")
            END IF
            ! No XC_POTENTIAL option possible
            NULLIFY (xc_sub)
            xc_sub => section_vals_get_subs_vals(xc_root, "XC_POTENTIAL")
            CALL section_vals_get(xc_sub, explicit=expot)
            IF (expot) THEN
               CALL cp_warn(__LOCATION__, "TDDFPT Kernel with XC_POTENTIAL not possible.")
               CPABORT("TDDFPT Input")
            END IF
            !
            NULLIFY (xc_sub)
            xc_sub => section_vals_get_subs_vals(xc_root, "XC_FUNCTIONAL")
            CALL section_vals_get(xc_sub, explicit=exf)
            NULLIFY (xc_sub)
            xc_sub => section_vals_get_subs_vals(xc_root, "XC_KERNEL")
            CALL section_vals_get(xc_sub, explicit=exk)
            IF ((exf .AND. exk) .OR. .NOT. (exf .OR. exk)) THEN
               CALL cp_warn(__LOCATION__, "TDDFPT Kernel needs XC_FUNCTIONAL or XC_KERNEL section.")
               CPABORT("TDDFPT Input")
            END IF
            NULLIFY (xc_sub)
            xc_sub => section_vals_get_subs_vals(xc_root, "HF")
            CALL section_vals_get(xc_sub, explicit=exhf)
            NULLIFY (xc_sub)
            xc_sub => section_vals_get_subs_vals(xc_root, "HFX_KERNEL")
            CALL section_vals_get(xc_sub, explicit=exhfxk)
            !
            xc_section => xc_root
            hfx_section => section_vals_get_subs_vals(xc_section, "HF")
            CALL section_vals_get(hfx_section, explicit=do_hfx)
            IF (do_hfx) THEN
               CALL section_vals_val_get(hfx_section, "FRACTION", r_val=C_hf)
               do_hfx = (C_hf /= 0.0_dp)
            END IF
            !TDDFPT only works if the kernel has the same HF section as the DFT%XC one
            IF (do_hfx) THEN
               hfx_section_gs => section_vals_get_subs_vals(input, "DFT%XC%HF")
               CALL compare_hfx_sections(hfx_section, hfx_section_gs, same_hfx)
               IF (.NOT. same_hfx) THEN
                  CPABORT("TDDFPT Kernel must use the same HF section as DFT%XC or no HF at all.")
               END IF
            END IF

            do_admm = do_hfx .AND. dft_control%do_admm
            IF (do_admm) THEN
               ! 'admm_env%xc_section_primary' and 'admm_env%xc_section_aux' need to be redefined
               CALL cp_abort(__LOCATION__, &
                             "ADMM is not implemented for a TDDFT kernel XC-functional which is different from "// &
                             "the one used for the ground-state calculation. A ground-state 'admm_env' cannot be reused.")
            END IF
            ! SET HFX_KERNEL and/or XC_KERNEL
            IF (exk) THEN
               do_exck = .TRUE.
            ELSE
               do_exck = .FALSE.
            END IF
            IF (exhfxk) THEN
               xc_sub => section_vals_get_subs_vals(xc_root, "HFX_KERNEL")
               CALL section_vals_val_get(xc_sub, "DO_HFXSR", l_val=do_hfxsr)
               xc_sub => section_vals_get_subs_vals(xc_root, "HFX_KERNEL%HFXLR")
               CALL section_vals_get(xc_sub, explicit=do_hfxlr)
            ELSE
               do_hfxsr = .FALSE.
               do_hfxlr = .FALSE.
            END IF
         ELSE
            xc_section => section_vals_get_subs_vals(input, "DFT%XC")
            hfx_section => section_vals_get_subs_vals(xc_section, "HF")
            CALL section_vals_get(hfx_section, explicit=do_hfx)
            IF (do_hfx) THEN
               CALL section_vals_val_get(hfx_section, "FRACTION", r_val=C_hf)
               do_hfx = (C_hf /= 0.0_dp)
            END IF
            do_admm = do_hfx .AND. dft_control%do_admm
            do_exck = .FALSE.
            do_hfxsr = .FALSE.
            do_hfxlr = .FALSE.
         END IF
      ELSE
         do_hfx = .FALSE.
         do_admm = .FALSE.
         do_exck = .FALSE.
         do_hfxsr = .FALSE.
         do_hfxlr = .FALSE.
      END IF

      ! reset rks_triplets if UKS is in use
      IF (tddfpt_control%rks_triplets .AND. dft_control%nspins > 1) THEN
         tddfpt_control%rks_triplets = .FALSE.
         CALL cp_warn(__LOCATION__, "Keyword RKS_TRIPLETS has been ignored for spin-polarised calculations")
      END IF

      ! lri input
      IF (tddfpt_control%do_lrigpw) THEN
         lri_section => section_vals_get_subs_vals(tddfpt_section, "LRIGPW")
      END IF

      ! set defaults for short range HFX
      NULLIFY (hfxsr_section)
      IF (do_hfxsr) THEN
         hfxsr_section => section_vals_get_subs_vals(tddfpt_section, "XC%HFX_KERNEL%HF")
         CALL section_vals_get(hfxsr_section, explicit=found)
         IF (.NOT. found) THEN
            CPABORT("HFXSR option needs &HF section defined")
         END IF
         CALL section_vals_val_get(hfxsr_section, "INTERACTION_POTENTIAL%POTENTIAL_TYPE", explicit=found)
         IF (.NOT. found) THEN
            CALL section_vals_val_set(hfxsr_section, "INTERACTION_POTENTIAL%POTENTIAL_TYPE", &
                                      i_val=do_potential_truncated)
         END IF
         CALL section_vals_val_get(hfxsr_section, "INTERACTION_POTENTIAL%CUTOFF_RADIUS", explicit=found)
         IF (.NOT. found) THEN
            CALL section_vals_val_set(hfxsr_section, "INTERACTION_POTENTIAL%CUTOFF_RADIUS", r_val=7.5589_dp)
         END IF
         CALL section_vals_val_get(hfxsr_section, "RI%_SECTION_PARAMETERS_", l_val=found)
         IF (found) THEN
            CALL cp_abort(__LOCATION__, "Short range TDA kernel with RI not possible")
         END IF
      END IF

   END SUBROUTINE tddfpt_input

! **************************************************************************************************
!> \brief ...
!> \param log_unit ...
!> \param dft_control ...
!> \param tddfpt_control ...
!> \param xc_section ...
! **************************************************************************************************
   SUBROUTINE kernel_info(log_unit, dft_control, tddfpt_control, xc_section)
      INTEGER, INTENT(IN)                                :: log_unit
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control
      TYPE(section_vals_type), POINTER                   :: xc_section

      CHARACTER(LEN=4)                                   :: ktype
      LOGICAL                                            :: lsd

      lsd = (dft_control%nspins > 1)
      IF (tddfpt_control%kernel == tddfpt_kernel_full) THEN
         ktype = "FULL"
         IF (log_unit > 0) THEN
            WRITE (log_unit, "(T2,A,T77,A4)") "KERNEL|", TRIM(ktype)
            CALL xc_write(log_unit, xc_section, lsd)
            IF (tddfpt_control%do_hfx) THEN
               IF (tddfpt_control%do_admm) THEN
                  WRITE (log_unit, "(T2,A,T62,A19)") "KERNEL|", "ADMM Exact Exchange"
                  IF (tddfpt_control%admm_xc_correction) THEN
                     WRITE (log_unit, "(T2,A,T60,A21)") "KERNEL|", "Apply ADMM Kernel XC Correction"
                  END IF
                  IF (tddfpt_control%admm_symm) THEN
                     WRITE (log_unit, "(T2,A,T60,A21)") "KERNEL|", "Symmetric ADMM Kernel"
                  END IF
               ELSE
                  WRITE (log_unit, "(T2,A,T67,A14)") "KERNEL|", "Exact Exchange"
               END IF
            END IF
            IF (tddfpt_control%do_hfxsr) THEN
               WRITE (log_unit, "(T2,A,T43,A38)") "KERNEL|", "Short range HFX approximation"
            END IF
            IF (tddfpt_control%do_hfxlr) THEN
               WRITE (log_unit, "(T2,A,T43,A38)") "KERNEL|", "Long range HFX approximation"
            END IF
            IF (tddfpt_control%do_lrigpw) THEN
               WRITE (log_unit, "(T2,A,T42,A39)") "KERNEL|", "LRI approximation of transition density"
            END IF
         END IF
      ELSE IF (tddfpt_control%kernel == tddfpt_kernel_stda) THEN
         ktype = "sTDA"
         IF (log_unit > 0) THEN
            WRITE (log_unit, "(T2,A,T77,A4)") "KERNEL|", TRIM(ktype)
            IF (tddfpt_control%stda_control%do_ewald) THEN
               WRITE (log_unit, "(T2,A,T78,A3)") "KERNEL| Coulomb term uses Ewald summation"
            ELSE
               WRITE (log_unit, "(T2,A,T78,A3)") "KERNEL| Coulomb term uses direct summation (MIC)"
            END IF
            IF (tddfpt_control%stda_control%do_exchange) THEN
               WRITE (log_unit, "(T2,A,T78,A3)") "KERNEL| Exact exchange term", "YES"
               WRITE (log_unit, "(T2,A,T71,F10.3)") "KERNEL| Short range HFX fraction:", &
                  tddfpt_control%stda_control%hfx_fraction
            ELSE
               WRITE (log_unit, "(T2,A,T79,A2)") "KERNEL| Exact exchange term", "NO"
            END IF
            WRITE (log_unit, "(T2,A,T66,E15.3)") "KERNEL| Transition density filter", &
               tddfpt_control%stda_control%eps_td_filter
         END IF
      ELSE IF (tddfpt_control%kernel == tddfpt_kernel_none) THEN
         ktype = "NONE"
         IF (log_unit > 0) THEN
            WRITE (log_unit, "(T2,A,T77,A4)") "KERNEL|", TRIM(ktype)
         END IF
      ELSE
         !CPABORT("Unknown kernel")
      END IF
      !
      IF (log_unit > 0) THEN
         IF (tddfpt_control%rks_triplets) THEN
            WRITE (log_unit, "(T2,A,T74,A7)") "KERNEL| Spin symmetry of excitations", "Triplet"
         ELSE IF (lsd) THEN
            ! Spin-conserving excitations where requested
            IF (tddfpt_control%spinflip == no_sf_tddfpt) THEN
               WRITE (log_unit, "(T2,A,T69,A12)") "KERNEL| Spin symmetry of excitations", "Unrestricted"
               ! Spin-flip excitations with collinear exchange-correlation kernel requested
            ELSE IF (tddfpt_control%spinflip == tddfpt_sf_col) THEN
               WRITE (log_unit, "(T2,A,T72,A9)") "KERNEL| Spin flip", "Collinear"
               ! Spin-flip excitations with noncollinear exchange-correlation kernel requested
            ELSE IF (tddfpt_control%spinflip == tddfpt_sf_noncol) THEN
               WRITE (log_unit, "(T2,A,T69,A12)") "KERNEL| Spin flip", "Noncollinear"
            END IF
         ELSE
            WRITE (log_unit, "(T2,A,T74,A7)") "KERNEL| Spin symmetry of excitations", "Singlet"
         END IF
         SELECT CASE (tddfpt_control%tamm_dancoff_or_abba)
         CASE (tddfpt_tamm_dancoff)
            WRITE (log_unit, "(T2,A,T69,A12)") "TDDFPT| Equation", "Tamm-Dancoff"
         CASE (tddfpt_abba)
            WRITE (log_unit, "(T2,A,T77,A4)") "TDDFPT| Equation", "ABBA"
         END SELECT
         WRITE (log_unit, "(T2,A,T73,I8)") "TDDFPT| Number of states calculated", tddfpt_control%nstates
         WRITE (log_unit, "(T2,A,T73,I8)") "TDDFPT| Number of Davidson iterations", tddfpt_control%niters
         WRITE (log_unit, "(T2,A,T66,E15.3)") "TDDFPT| Davidson iteration convergence", tddfpt_control%conv
         WRITE (log_unit, "(T2,A,T73,I8)") "TDDFPT| Max. number of Krylov space vectors", tddfpt_control%nkvs
      END IF

   END SUBROUTINE kernel_info

! **************************************************************************************************
!> \brief Print independent-particle vertical transitions for k-point calculations.
!> \param qs_env ...
!> \param logger ...
!> \param tddfpt_control ...
! **************************************************************************************************
   SUBROUTINE tddfpt_kpoint_independent_particle(qs_env, logger, tddfpt_control)
      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tddfpt_kpoint_independent_particle'

      COMPLEX(KIND=dp)                                   :: moment_element
      COMPLEX(KIND=dp), ALLOCATABLE, &
         DIMENSION(:, :, :, :, :)                        :: kpoint_dipole
      INTEGER :: handle, ideriv, ikp, ikp_local, iocc, ispin, istate, itrans, ivirt, log_unit, &
         nao, nkp, nkp_local, nspins, nstates, ntrans_kpoint, ntrans_spin, ntrans_total, &
         spin_offset, trans_index
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: inds
      INTEGER, DIMENSION(2)                              :: kp_range
      INTEGER, DIMENSION(maxspins)                       :: homo_spin, nao_spin, nmo_spin, nvirt_spin
      LOGICAL                                            :: my_kpgrp, use_real_wfn, &
                                                            use_scf_moment_dipoles
      REAL(KIND=dp)                                      :: checksum, dipole_im, dipole_re, fsum, &
                                                            gap, oscillator_factor, spin_factor
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: eigenvalues_kp, evals, &
                                                            oscillator_strength, transition_energy
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: transition_dipole_im, &
                                                            transition_dipole_re
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eigenvalues, wkp
      REAL(KIND=dp), DIMENSION(nderivs)                  :: transition_dipole_abs
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env, blacs_env_all
      TYPE(cp_cfm_type)                                  :: cfm_empty, cfm_mo_coeff_global, &
                                                            cfm_moment, cfm_operator, cfm_work
      TYPE(cp_cfm_type), POINTER                         :: cmo_coeff_source
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(dbcsr_p_type), DIMENSION(:, :), POINTER       :: overlap_deriv
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(kpoint_env_type), DIMENSION(:), POINTER       :: kp_env
      TYPE(kpoint_env_type), POINTER                     :: kp
      TYPE(kpoint_type), POINTER                         :: kpoints
      TYPE(mo_set_type), DIMENSION(:), POINTER           :: mos_kp
      TYPE(mp_para_env_type), POINTER                    :: para_env, para_env_inter_kp, para_env_kp
      TYPE(neighbor_list_set_p_type), DIMENSION(:), &
         POINTER                                         :: sab_kp, sab_orb
      TYPE(qs_ks_env_type), POINTER                      :: ks_env
      TYPE(rskp_prepared_transform_type)                 :: transform

      CALL timeset(routineN, handle)

      NULLIFY (blacs_env, blacs_env_all, cmo_coeff_source, dft_control, &
               eigenvalues, fm_struct, kp, kp_env, kpoints, ks_env, &
               mos_kp, overlap_deriv, para_env, para_env_inter_kp, para_env_kp, &
               sab_kp, sab_orb, wkp)
      CALL get_qs_env(qs_env, dft_control=dft_control, kpoints=kpoints, ks_env=ks_env, &
                      sab_orb=sab_orb)
      CPASSERT(ASSOCIATED(kpoints))

      CALL get_kpoint_info(kpoints, nkp=nkp, kp_range=kp_range, kp_env=kp_env, &
                           para_env=para_env, blacs_env_all=blacs_env_all, &
                           para_env_inter_kp=para_env_inter_kp, para_env_kp=para_env_kp, &
                           blacs_env=blacs_env, wkp=wkp, sab_nl=sab_kp, use_real_wfn=use_real_wfn)
      IF (use_real_wfn) CPABORT("K-point TDDFPT requires complex wavefunctions")
      CPASSERT(ASSOCIATED(para_env))
      CPASSERT(ASSOCIATED(para_env_inter_kp))
      CPASSERT(ASSOCIATED(para_env_kp))
      CPASSERT(ASSOCIATED(blacs_env_all))
      CPASSERT(ASSOCIATED(blacs_env))
      CPASSERT(ASSOCIATED(kp_env))
      CPASSERT(ASSOCIATED(ks_env))
      CPASSERT(ASSOCIATED(sab_orb))
      CPASSERT(ASSOCIATED(sab_kp))

      nspins = dft_control%nspins
      nmo_spin = 0
      homo_spin = 0
      nao_spin = 0
      nkp_local = MAX(0, kp_range(2) - kp_range(1) + 1)
      IF (nkp_local > 0) THEN
         kp => kp_env(1)
         mos_kp => kp%mos
         CPASSERT(ASSOCIATED(mos_kp))
         CPASSERT(SIZE(mos_kp) == nspins)
         DO ispin = 1, nspins
            CALL get_mo_set(mos_kp(ispin), nmo=nmo_spin(ispin), homo=homo_spin(ispin), &
                            nao=nao_spin(ispin))
         END DO
      END IF
      CALL para_env%max(nmo_spin)
      CALL para_env%max(homo_spin)
      CALL para_env%max(nao_spin)

      ntrans_kpoint = 0
      DO ispin = 1, nspins
         nvirt_spin(ispin) = nmo_spin(ispin) - homo_spin(ispin)
         IF (homo_spin(ispin) <= 0 .OR. nvirt_spin(ispin) <= 0) THEN
            CPABORT("At least one occupied and one unoccupied MO are required for k-point TDDFPT")
         END IF
         ntrans_kpoint = ntrans_kpoint + homo_spin(ispin)*nvirt_spin(ispin)
      END DO
      ntrans_total = nkp*ntrans_kpoint
      IF (ntrans_total <= 0) THEN
         CPABORT("No independent-particle k-point transitions available")
      END IF

      ALLOCATE (transition_energy(ntrans_total), transition_dipole_re(ntrans_total, nderivs), &
                transition_dipole_im(ntrans_total, nderivs), oscillator_strength(ntrans_total), &
                inds(ntrans_total))
      transition_energy = 0.0_dp
      transition_dipole_re = 0.0_dp
      transition_dipole_im = 0.0_dp
      oscillator_strength = 0.0_dp
      use_scf_moment_dipoles = (tddfpt_control%dipole_form == tddfpt_dipole_scf_moment)
      IF (use_scf_moment_dipoles) THEN
         CALL cp_warn(__LOCATION__, "SCF_MOMENT k-point dipoles use direct SCF MO matrix "// &
                      "elements; compare folded energy blocks, not individual degenerate states.")
         CALL qs_moment_kpoints_scf_mos(qs_env, kpoint_dipole)
      END IF

      IF (.NOT. use_scf_moment_dipoles) THEN
         CALL build_overlap_matrix(ks_env, matrixkp_s=overlap_deriv, nderivative=1, &
                                   basis_type_a="ORB", basis_type_b="ORB", sab_nl=sab_orb, &
                                   ext_kpoints=kpoints)
         CALL cp_fm_struct_create(fm_struct, nrow_global=MAXVAL(nao_spin), &
                                  ncol_global=MAXVAL(nao_spin), para_env=para_env, context=blacs_env_all)
         CALL rskp_transform_prepare(transform, overlap_deriv, [2, 3, 4], sab_kp, kpoints%cell_to_index, &
                                     fm_struct, para_env, para_env_kp, para_env_inter_kp, &
                                     kpoints%rskp_transform, kpoints%xkp, kpoints%nkp_grid, kpoints%kp_dist)
         CALL cp_fm_struct_release(fm_struct)
      END IF

      DO ikp = 1, nkp
         my_kpgrp = (ikp >= kp_range(1) .AND. ikp <= kp_range(2))
         IF (my_kpgrp) THEN
            ikp_local = ikp - kp_range(1) + 1
            kp => kp_env(ikp_local)
            mos_kp => kp%mos
         ELSE
            NULLIFY (kp, mos_kp)
         END IF
         spin_offset = 0
         DO ispin = 1, nspins
            nao = nao_spin(ispin)
            ALLOCATE (eigenvalues_kp(nmo_spin(ispin)))
            eigenvalues_kp = 0.0_dp

            IF (.NOT. use_scf_moment_dipoles) THEN
               CALL cp_fm_struct_create(fm_struct, nrow_global=nao, ncol_global=nmo_spin(ispin), &
                                        para_env=para_env, context=blacs_env_all)
               CALL cp_cfm_create(cfm_mo_coeff_global, fm_struct)
               CALL cp_cfm_create(cfm_work, fm_struct)
               CALL cp_fm_struct_release(fm_struct)
               CALL cp_fm_struct_create(fm_struct, nrow_global=nmo_spin(ispin), &
                                        ncol_global=nmo_spin(ispin), para_env=para_env, &
                                        context=blacs_env_all)
               CALL cp_cfm_create(cfm_moment, fm_struct)
               CALL cp_fm_struct_release(fm_struct)
               CALL cp_fm_struct_create(fm_struct, nrow_global=nao, ncol_global=nao, &
                                        para_env=para_env, context=blacs_env_all)
               CALL cp_cfm_create(cfm_operator, fm_struct)
               CALL cp_fm_struct_release(fm_struct)
            END IF

            IF (my_kpgrp) THEN
               CALL get_mo_set(mos_kp(ispin), eigenvalues=eigenvalues)
               CPASSERT(ASSOCIATED(eigenvalues))
               IF (para_env_kp%is_source()) THEN
                  eigenvalues_kp(1:nmo_spin(ispin)) = eigenvalues(1:nmo_spin(ispin))
               END IF
               IF (.NOT. use_scf_moment_dipoles) THEN
                  cmo_coeff_source => mos_kp(ispin)%cmo_coeff
               END IF
            ELSE IF (.NOT. use_scf_moment_dipoles) THEN
               NULLIFY (cmo_coeff_source)
            END IF
            IF (.NOT. use_scf_moment_dipoles) THEN
               IF (ASSOCIATED(cmo_coeff_source)) THEN
                  CALL cp_cfm_copy_general(cmo_coeff_source, cfm_mo_coeff_global, para_env)
               ELSE
                  CALL cp_cfm_copy_general(cfm_empty, cfm_mo_coeff_global, para_env)
               END IF
            END IF
            CALL para_env%sum(eigenvalues_kp)

            spin_factor = 1.0_dp
            IF (nspins == 1) THEN
               IF (tddfpt_control%rks_triplets) THEN
                  spin_factor = 0.0_dp
               ELSE
                  spin_factor = 2.0_dp
               END IF
            END IF

            DO ideriv = 1, nderivs
               IF (.NOT. use_scf_moment_dipoles) THEN
                  ! Keep the existing transpose convention: these terms form C^T A C.
                  CALL rskp_transform_evaluate(transform, ideriv, ikp, kpoints%xkp, cfm=cfm_operator)
                  CALL parallel_gemm("N", "N", nao, nmo_spin(ispin), nao, z_one, cfm_operator, &
                                     cfm_mo_coeff_global, z_zero, cfm_work)
                  CALL parallel_gemm("T", "N", nmo_spin(ispin), nmo_spin(ispin), nao, z_one, &
                                     cfm_mo_coeff_global, cfm_work, z_zero, cfm_moment)
               END IF

               DO iocc = 1, homo_spin(ispin)
                  DO ivirt = homo_spin(ispin) + 1, nmo_spin(ispin)
                     trans_index = (ikp - 1)*ntrans_kpoint + spin_offset + &
                                   (iocc - 1)*nvirt_spin(ispin) + ivirt - homo_spin(ispin)
                     gap = eigenvalues_kp(ivirt) - eigenvalues_kp(iocc)
                     IF (gap <= 0.0_dp) THEN
                        CPABORT("K-point TDDFPT requires positive occupied-virtual energy gaps")
                     END IF
                     IF (use_scf_moment_dipoles) THEN
                        oscillator_factor = SQRT(spin_factor*wkp(ikp))
                        dipole_re = REAL(kpoint_dipole(ispin, ikp, ideriv, iocc, ivirt), KIND=dp)
                        dipole_im = AIMAG(kpoint_dipole(ispin, ikp, ideriv, iocc, ivirt))
                     ELSE
                        oscillator_factor = SQRT(spin_factor*wkp(ikp))/gap
                        CALL cp_cfm_get_element(cfm_moment, ivirt, iocc, moment_element)
                        dipole_re = REAL(moment_element, KIND=dp)
                        dipole_im = AIMAG(moment_element)
                     END IF
                     transition_dipole_re(trans_index, ideriv) = oscillator_factor*dipole_re
                     transition_dipole_im(trans_index, ideriv) = oscillator_factor*dipole_im
                  END DO
               END DO
            END DO

            DO iocc = 1, homo_spin(ispin)
               DO ivirt = homo_spin(ispin) + 1, nmo_spin(ispin)
                  trans_index = (ikp - 1)*ntrans_kpoint + spin_offset + &
                                (iocc - 1)*nvirt_spin(ispin) + ivirt - homo_spin(ispin)
                  transition_energy(trans_index) = eigenvalues_kp(ivirt) - eigenvalues_kp(iocc)
                  oscillator_strength(trans_index) = 2.0_dp/3.0_dp*transition_energy(trans_index)* &
                                                     SUM(transition_dipole_re(trans_index, :)**2 + &
                                                         transition_dipole_im(trans_index, :)**2)
               END DO
            END DO
            IF (.NOT. use_scf_moment_dipoles) THEN
               CALL cp_cfm_release(cfm_moment)
               CALL cp_cfm_release(cfm_operator)
               CALL cp_cfm_release(cfm_work)
               CALL cp_cfm_release(cfm_mo_coeff_global)
            END IF
            DEALLOCATE (eigenvalues_kp)
            spin_offset = spin_offset + homo_spin(ispin)*nvirt_spin(ispin)
         END DO
      END DO

      IF (ANY(transition_energy <= 0.0_dp)) THEN
         CPABORT("K-point TDDFPT KERNEL NONE requires positive occupied-virtual energy gaps")
      END IF

      CALL sort(transition_energy, ntrans_total, inds)
      nstates = MIN(tddfpt_control%nstates, ntrans_total)
      IF (tddfpt_control%nstates > ntrans_total) THEN
         CPWARN("Requested more TDDFPT states than independent-particle k-point transitions")
      END IF

      ALLOCATE (evals(nstates))
      evals(1:nstates) = transition_energy(1:nstates)
      checksum = SQRT(SUM(evals**2))

      log_unit = cp_logger_get_default_io_unit(logger)
      IF (log_unit > 0) THEN
         WRITE (log_unit, "(1X,A)") "", &
            "-------------------------------------------------------------------------------", &
            "-             TDDFPT K-point Independent-particle Transitions                 -", &
            "-------------------------------------------------------------------------------"
         WRITE (log_unit, "(1X,A)") &
            "Only KERNEL NONE is active for k-point TDDFPT; transition dipole magnitudes are shown."
         WRITE (log_unit, '(/,T10,A,T19,A,T37,A,T69,A)') "State", "Excitation", &
            "Transition dipole (a.u.)", "Oscillator"
         WRITE (log_unit, '(T10,A,T19,A,T37,A,T49,A,T61,A,T67,A)') "number", "energy (eV)", &
            "x", "y", "z", "strength (a.u.)"
         WRITE (log_unit, '(T10,72("-"))')
      END IF

      fsum = 0.0_dp
      DO istate = 1, nstates
         itrans = inds(istate) - 1
         ikp = itrans/ntrans_kpoint + 1
         itrans = MOD(itrans, ntrans_kpoint)
         spin_offset = 0
         DO ispin = 1, nspins
            ntrans_spin = homo_spin(ispin)*nvirt_spin(ispin)
            IF (itrans < spin_offset + ntrans_spin) THEN
               itrans = itrans - spin_offset
               iocc = itrans/nvirt_spin(ispin) + 1
               ivirt = MOD(itrans, nvirt_spin(ispin)) + homo_spin(ispin) + 1
               EXIT
            END IF
            spin_offset = spin_offset + ntrans_spin
         END DO

         IF (log_unit > 0) THEN
            transition_dipole_abs(1:nderivs) = &
               SQRT(transition_dipole_re(inds(istate), 1:nderivs)**2 + &
                    transition_dipole_im(inds(istate), 1:nderivs)**2)
            WRITE (log_unit, '(1X,A,T9,I7,T19,F11.5,T31,3(1X,ES11.4E2),T69,ES12.5E2)') &
               "TDDFPT|", istate, evals(istate)*evolt, transition_dipole_abs, &
               oscillator_strength(inds(istate))
            fsum = fsum + oscillator_strength(inds(istate))**2
            WRITE (log_unit, '(1X,A,T18,I7,T28,I7,T38,I7,T50,I7,T62,I7,T74,F10.5)') &
               "TDDFPT_KPOINT|", istate, ikp, ispin, iocc, ivirt, wkp(ikp)
         END IF
      END DO

      IF (log_unit > 0) THEN
         WRITE (log_unit, '(/,T2,A,E16.8)') 'TDDFPT : CheckSum E = ', checksum
         WRITE (log_unit, '(T2,A,E16.8)') 'TDDFPT : CheckSum F = ', SQRT(fsum)
         WRITE (log_unit, "(1X,A)") &
            "-------------------------------------------------------------------------------"
      END IF

      IF (use_scf_moment_dipoles) THEN
         DEALLOCATE (kpoint_dipole)
      ELSE
         CALL rskp_transform_release(transform)
         CALL dbcsr_deallocate_matrix_set(overlap_deriv)
      END IF

      DEALLOCATE (evals, inds, oscillator_strength, transition_dipole_im, transition_dipole_re, &
                  transition_energy)

      CALL timestop(handle)

   END SUBROUTINE tddfpt_kpoint_independent_particle

! **************************************************************************************************
!> \brief The energy calculation has been moved to its own subroutine
!> \param qs_env ...
!> \param nstates ...
!> \param nspins ...
!> \param work_matrices ...
!> \param tddfpt_control ...
!> \param logger ...
!> \param tddfpt_print_section ...
!> \param evects ...
!> \param evals ...
!> \param gs_mos ...
!> \param tddfpt_section ...
!> \param S_evects ...
!> \param matrix_s ...
!> \param kernel_env ...
!> \param matrix_ks ...
!> \param sub_env ...
!> \param ostrength ...
!> \param dipole_op_mos_occ ...
!> \param mult ...
!> \param xc_section ...
!> \param full_kernel_env ...
!> \param kernel_env_admm_aux ...
! **************************************************************************************************
   SUBROUTINE tddfpt_energies(qs_env, nstates, nspins, work_matrices, &
                              tddfpt_control, logger, tddfpt_print_section, evects, evals, &
                              gs_mos, tddfpt_section, S_evects, matrix_s, kernel_env, matrix_ks, &
                              sub_env, ostrength, dipole_op_mos_occ, mult, xc_section, full_kernel_env, &
                              kernel_env_admm_aux)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      INTEGER                                            :: nstates, nspins
      TYPE(tddfpt_work_matrices), TARGET                 :: work_matrices
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: tddfpt_print_section
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         TARGET                                          :: evects
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), TARGET   :: evals
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      TYPE(section_vals_type), POINTER                   :: tddfpt_section
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: S_evects
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(kernel_env_type), TARGET                      :: kernel_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks
      TYPE(tddfpt_subgroup_env_type), TARGET             :: sub_env
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: ostrength
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: dipole_op_mos_occ
      INTEGER                                            :: mult
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(full_kernel_env_type), TARGET                 :: full_kernel_env, kernel_env_admm_aux

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'tddfpt_energies'

      CHARACTER(LEN=20)                                  :: nstates_str
      INTEGER                                            :: energy_unit, handle, iter, log_unit, &
                                                            niters, nocc, nstate_max, &
                                                            nstates_read, nvirt
      LOGICAL                                            :: do_admm, do_exck, do_soc, explicit
      REAL(KIND=dp)                                      :: conv
      TYPE(admm_type), POINTER                           :: admm_env
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: Y_amplitudes
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :), &
         TARGET                                          :: X_plus_or_minus_Y
      TYPE(cp_fm_type), DIMENSION(:, :), POINTER         :: transition_vectors
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks_oep
      TYPE(dft_control_type), POINTER                    :: dft_control
      TYPE(qs_rho_type), POINTER                         :: rho0_struct
      TYPE(section_vals_type), POINTER                   :: lri_section, namd_print_section, &
                                                            soc_section
      TYPE(tddfpt_ABBA_env_type)                         :: abba_env

      CALL timeset(routineN, handle)

      CALL get_qs_env(qs_env, dft_control=dft_control)

      NULLIFY (admm_env, matrix_ks_oep)
      ! vectors that give the transition dipoles
      transition_vectors => evects
      do_admm = tddfpt_control%do_admm
      IF (do_admm) CALL get_qs_env(qs_env, admm_env=admm_env)

      ! setup for full_kernel and admm_kernel within tddfpt_energies due to dependence on multiplicity
      IF (tddfpt_control%kernel == tddfpt_kernel_full) THEN

         CALL tddfpt_construct_ground_state_orb_density( &
            rho_orb_struct=work_matrices%rho_orb_struct_sub, &
            rho_xc_struct=work_matrices%rho_xc_struct_sub, &
            is_rks_triplets=tddfpt_control%rks_triplets, &
            qs_env=qs_env, sub_env=sub_env, &
            wfm_rho_orb=work_matrices%rho_ao_orb_fm_sub)
         IF (dft_control%qs_control%gapw_xc) THEN
            rho0_struct => work_matrices%rho_xc_struct_sub
         ELSE
            rho0_struct => work_matrices%rho_orb_struct_sub
         END IF

         IF (do_admm) THEN
            ! Full kernel with ADMM
            IF (tddfpt_control%admm_xc_correction) THEN
               CALL create_kernel_env(kernel_env=full_kernel_env, &
                                      rho_struct_sub=rho0_struct, &
                                      xc_section=admm_env%xc_section_primary, &
                                      is_rks_triplets=tddfpt_control%rks_triplets, &
                                      sub_env=sub_env, qs_env=qs_env)
            ELSE
               CALL create_kernel_env(kernel_env=full_kernel_env, &
                                      rho_struct_sub=rho0_struct, &
                                      xc_section=xc_section, &
                                      is_rks_triplets=tddfpt_control%rks_triplets, &
                                      sub_env=sub_env, qs_env=qs_env)
            END IF

            CALL tddfpt_construct_aux_fit_density( &
               rho_orb_struct=work_matrices%rho_orb_struct_sub, &
               rho_aux_fit_struct=work_matrices%rho_aux_fit_struct_sub, &
               local_rho_set=sub_env%local_rho_set_admm, &
               qs_env=qs_env, sub_env=sub_env, &
               wfm_rho_orb=work_matrices%rho_ao_orb_fm_sub, &
               wfm_rho_aux_fit=work_matrices%rho_ao_aux_fit_fm_sub, &
               wfm_aux_orb=work_matrices%wfm_aux_orb_sub)

            CALL create_kernel_env(kernel_env=kernel_env_admm_aux, &
                                   rho_struct_sub=work_matrices%rho_aux_fit_struct_sub, &
                                   xc_section=admm_env%xc_section_aux, &
                                   is_rks_triplets=tddfpt_control%rks_triplets, &
                                   sub_env=sub_env, qs_env=qs_env)
            kernel_env%full_kernel => full_kernel_env
            kernel_env%admm_kernel => kernel_env_admm_aux
         ELSE
            ! Full kernel
            CALL create_kernel_env(kernel_env=full_kernel_env, &
                                   rho_struct_sub=rho0_struct, &
                                   xc_section=xc_section, &
                                   is_rks_triplets=tddfpt_control%rks_triplets, &
                                   sub_env=sub_env, qs_env=qs_env)
            kernel_env%full_kernel => full_kernel_env
            NULLIFY (kernel_env%admm_kernel)
         END IF
         ! Fxc from kernel definition
         do_exck = tddfpt_control%do_exck
         kernel_env%full_kernel%do_exck = do_exck
         ! initialize xc kernel
         IF (do_exck) THEN
            CALL create_fxc_kernel(work_matrices%rho_orb_struct_sub, work_matrices%fxc_rspace_sub, &
                                   xc_section, tddfpt_control%rks_triplets, sub_env, qs_env)
         END IF
      END IF

      ! lri input
      IF (tddfpt_control%do_lrigpw) THEN
         lri_section => section_vals_get_subs_vals(tddfpt_section, "LRIGPW")
         CALL tddfpt2_lri_init(qs_env, kernel_env, lri_section, &
                               tddfpt_print_section)
      END IF

      !! Too many states can lead to Problems
      !! You should be warned if there are more states
      !! than occ-virt Combinations!!
      CALL cp_fm_get_info(gs_mos(1)%mos_occ, ncol_global=nocc)
      IF (tddfpt_control%spinflip == no_sf_tddfpt) THEN
         CALL cp_fm_get_info(gs_mos(1)%mos_virt, ncol_global=nvirt)
      ELSE
         CALL cp_fm_get_info(gs_mos(2)%mos_virt, ncol_global=nvirt)
      END IF
      nstate_max = nocc*nvirt
      IF ((SIZE(gs_mos, 1) == 2) .AND. (tddfpt_control%spinflip == no_sf_tddfpt)) THEN
         CALL cp_fm_get_info(gs_mos(2)%mos_occ, ncol_global=nocc)
         CALL cp_fm_get_info(gs_mos(2)%mos_virt, ncol_global=nvirt)
         nstate_max = nocc*nvirt + nstate_max
      END IF
      IF (nstates > nstate_max) THEN
         CPWARN("NUMBER OF EXCITED STATES COULD LEAD TO PROBLEMS!")
         CPWARN("Experimental: CHANGED NSTATES TO ITS MAXIMUM VALUE!")
         nstates = nstate_max
      END IF

      soc_section => section_vals_get_subs_vals(tddfpt_section, "SOC")
      CALL section_vals_get(soc_section, explicit=do_soc)

      ! reuse Ritz vectors from the previous calculation if available
      IF (tddfpt_control%is_restart .AND. .NOT. do_soc) THEN
         CALL get_qs_env(qs_env, blacs_env=blacs_env)

         nstates_read = tddfpt_read_restart( &
                        evects=evects, &
                        evals=evals, &
                        gs_mos=gs_mos, &
                        logger=logger, &
                        tddfpt_section=tddfpt_section, &
                        tddfpt_print_section=tddfpt_print_section, &
                        fm_pool_ao_mo_active=work_matrices%fm_pool_ao_mo_active, &
                        blacs_env_global=blacs_env)
      ELSE
         nstates_read = 0
      END IF

      ! build the list of missed singly excited states and sort them in ascending order
      ! according to their excitation energies
      log_unit = cp_print_key_unit_nr(logger, tddfpt_print_section, &
                                      "GUESS_VECTORS", extension=".tddfptLog")
      CALL tddfpt_guess_vectors(evects=evects, evals=evals, &
                                gs_mos=gs_mos, log_unit=log_unit, tddfpt_control=tddfpt_control, &
                                fm_pool_ao_mo_active=work_matrices%fm_pool_ao_mo_active, &
                                qs_env=qs_env, nspins=nspins)
      CALL cp_print_key_finished_output(log_unit, logger, &
                                        tddfpt_print_section, "GUESS_VECTORS")

      CALL tddfpt_orthogonalize_psi1_psi0(evects, work_matrices%S_C0_C0T, qs_env, &
                                          gs_mos, evals, tddfpt_control, work_matrices%S_C0)
      CALL tddfpt_orthonormalize_psi1_psi1(evects, nstates, S_evects, matrix_s(1)%matrix)

      niters = tddfpt_control%niters
      IF (niters > 0) THEN
         log_unit = cp_print_key_unit_nr(logger, tddfpt_print_section, &
                                         "ITERATION_INFO", extension=".tddfptLog")
         energy_unit = cp_print_key_unit_nr(logger, &
                                            tddfpt_print_section, &
                                            "DETAILED_ENERGY", &
                                            extension=".tddfptLog")

         IF (log_unit > 0) THEN
            WRITE (log_unit, "(1X,A)") "", &
               "-------------------------------------------------------------------------------", &
               "-                      TDDFPT WAVEFUNCTION OPTIMIZATION                       -", &
               "-------------------------------------------------------------------------------"

            WRITE (log_unit, '(/,T11,A,T27,A,T40,A,T62,A)') "Step", "Time", "Convergence", "Conv. states"
            WRITE (log_unit, '(1X,79("-"))')
         END IF

         CALL cp_add_iter_level(logger, "TDDFT_SCF")

         SELECT CASE (tddfpt_control%tamm_dancoff_or_abba)
         CASE (tddfpt_tamm_dancoff)
            DO
               ! *** perform Davidson iterations ***
               conv = tddfpt_davidson_solver( &
                      evects=evects, &
                      evals=evals, &
                      S_evects=S_evects, &
                      gs_mos=gs_mos, &
                      tddfpt_control=tddfpt_control, &
                      matrix_ks=matrix_ks, &
                      qs_env=qs_env, &
                      kernel_env=kernel_env, &
                      sub_env=sub_env, &
                      logger=logger, &
                      iter_unit=log_unit, &
                      energy_unit=energy_unit, &
                      tddfpt_print_section=tddfpt_print_section, &
                      work_matrices=work_matrices)

               ! at this point at least one of the following conditions are met:
               ! a) convergence criteria has been achieved;
               ! b) maximum number of iterations has been reached;
               ! c) Davidson iterations must be restarted due to lack of Krylov vectors

               CALL cp_iterate(logger%iter_info, increment=0, iter_nr_out=iter)
               ! terminate the loop if either (a) or (b) is true ...
               IF ((conv <= tddfpt_control%conv) .OR. iter >= niters) EXIT

               ! ... otherwise restart Davidson iterations
               evals = 0.0_dp
               IF (log_unit > 0) THEN
                  WRITE (log_unit, '(1X,25("-"),1X,A,1X,25("-"))') "Restart Davidson iterations"
                  CALL m_flush(log_unit)
               END IF
            END DO
         CASE (tddfpt_abba)
            CALL create_ABBA_env(abba_env, evects, evals, gs_mos, tddfpt_control, matrix_ks, &
                                 matrix_s(1)%matrix, qs_env, kernel_env, sub_env, work_matrices, &
                                 logger, tddfpt_print_section, log_unit, energy_unit)
            CALL ABBA_davidson_solver(abba_env)
            conv = abba_env%largest_change_of_omega
            CALL cp_iterate(logger%iter_info, increment=0, iter_nr_out=iter)
            CALL transition_vectors_of_ABBA(abba_env, X_plus_or_minus_Y)
            transition_vectors => X_plus_or_minus_Y
            IF (tddfpt_control%do_atda) CALL copy_Y_of_ABBA(abba_env, Y_amplitudes)
            CALL release_ABBA_env(abba_env)
         END SELECT

         ! write TDDFPT restart file at the last iteration if requested to do so
         CALL cp_iterate(logger%iter_info, increment=0, last=.TRUE.)
         CALL tddfpt_write_restart(evects=evects, &
                                   evals=evals, &
                                   gs_mos=gs_mos, &
                                   logger=logger, &
                                   tddfpt_print_section=tddfpt_print_section)

         CALL cp_rm_iter_level(logger, "TDDFT_SCF")

         ! print convergence summary
         IF (log_unit > 0) THEN
            CALL integer_to_string(iter, nstates_str)
            IF (conv <= tddfpt_control%conv) THEN
               WRITE (log_unit, "(1X,A)") "", &
                  "-------------------------------------------------------------------------------", &
                  "-  TDDFPT run converged in "//TRIM(nstates_str)//" iteration(s) ", &
                  "-------------------------------------------------------------------------------"
            ELSE
               WRITE (log_unit, "(1X,A)") "", &
                  "-------------------------------------------------------------------------------", &
                  "-  TDDFPT run did NOT converge after "//TRIM(nstates_str)//" iteration(s) ", &
                  "-------------------------------------------------------------------------------"
            END IF
         END IF

         CALL cp_print_key_finished_output(energy_unit, logger, &
                                           tddfpt_print_section, "DETAILED_ENERGY")
         CALL cp_print_key_finished_output(log_unit, logger, &
                                           tddfpt_print_section, "ITERATION_INFO")
      ELSE
         CALL cp_warn(__LOCATION__, &
                      "Skipping TDDFPT wavefunction optimization")
      END IF

      IF (ASSOCIATED(matrix_ks_oep)) THEN
         IF (tddfpt_control%dipole_form == tddfpt_dipole_velocity) THEN
            CALL cp_warn(__LOCATION__, &
                         "Transition dipole moments and oscillator strengths are likely to be incorrect "// &
                         "when computed using an orbital energy correction XC-potential together with "// &
                         "the velocity form of dipole transition integrals")
         END IF
      END IF

      ! *** print summary information ***
      log_unit = cp_logger_get_default_io_unit(logger)

      namd_print_section => section_vals_get_subs_vals( &
                            tddfpt_print_section, &
                            "NAMD_PRINT")
      CALL section_vals_get(namd_print_section, explicit=explicit)
      IF (explicit) THEN
         CALL tddfpt_write_newtonx_output(evects, &
                                          evals, &
                                          gs_mos, &
                                          logger, &
                                          tddfpt_print_section, &
                                          matrix_s(1)%matrix, &
                                          S_evects, &
                                          sub_env)
      END IF
      ALLOCATE (ostrength(nstates))
      ostrength = 0.0_dp
      CALL tddfpt_print_summary(log_unit, &
                                transition_vectors, &
                                evals, &
                                gs_mos, &
                                ostrength, &
                                mult, &
                                dipole_op_mos_occ, &
                                tddfpt_control%dipole_form)
      CALL cp_fm_release(X_plus_or_minus_Y)
      IF (tddfpt_control%do_atda) THEN
         CALL tddfpt_atda(log_unit, evects, Y_amplitudes, evals, gs_mos, mult, tddfpt_control, qs_env)
         CALL cp_fm_release(Y_amplitudes)
      END IF
      CALL tddfpt_print_excitation_analysis( &
         log_unit, &
         evects, &
         evals, &
         gs_mos, &
         matrix_s(1)%matrix, &
         tddfpt_control%spinflip, &
         min_amplitude=tddfpt_control%min_excitation_amplitude)
      CALL tddfpt_print_nto_analysis(qs_env, &
                                     evects, evals, &
                                     ostrength, &
                                     gs_mos, &
                                     matrix_s(1)%matrix, &
                                     tddfpt_print_section)
      IF (tddfpt_control%do_exciton_descriptors) THEN
         CALL tddfpt_print_exciton_descriptors( &
            log_unit, &
            evects, &
            gs_mos, &
            matrix_s(1)%matrix, &
            tddfpt_control%do_directional_exciton_descriptors, &
            tddfpt_control%do_directional_exciton_crosscorrelation, &
            qs_env)
      END IF

      IF (tddfpt_control%do_lrigpw) THEN
         CALL lri_print_stat(qs_env, &
                             ltddfpt=.TRUE., &
                             tddfpt_lri_env=kernel_env%full_kernel%lri_env)
      END IF

      CALL timestop(handle)
   END SUBROUTINE tddfpt_energies

! **************************************************************************************************
!> \brief Perform singlet and triplet computations for subsequent TDDFPT-SOC calculation.
!> \param qs_env  Quickstep environment
!> \param nstates number of requested  exited states
!> \param work_matrices ...
!> \param tddfpt_control ...
!> \param logger ...
!> \param tddfpt_print_section ...
!> \param evects Eigenvector of the requested multiplicity
!> \param evals Eigenvalue of the requested multiplicity
!> \param ostrength Oscillatorstrength
!> \param gs_mos ...
!> \param tddfpt_section ...
!> \param S_evects ...
!> \param matrix_s ...
!> \param kernel_env ...
!> \param matrix_ks ...
!> \param sub_env ...
!> \param dipole_op_mos_occ ...
!> \param lmult_tmp ...
!> \param xc_section ...
!> \param full_kernel_env ...
!> \param kernel_env_admm_aux ...
!> \par History
!>    * 02.2023 created [Jan-Robert Vogt]
!> \note Based on tddfpt2_methods and xas_tdp_utils.
!> \note only the values of one multiplicity will be passed back for force calculations!
! **************************************************************************************************

   SUBROUTINE tddfpt_soc_energies(qs_env, nstates, work_matrices, &
                                  tddfpt_control, logger, tddfpt_print_section, &
                                  evects, evals, ostrength, &
                                  gs_mos, tddfpt_section, S_evects, matrix_s, kernel_env, matrix_ks, &
                                  sub_env, dipole_op_mos_occ, lmult_tmp, xc_section, full_kernel_env, &
                                  kernel_env_admm_aux)

      TYPE(qs_environment_type), INTENT(IN), POINTER     :: qs_env
      INTEGER, INTENT(IN)                                :: nstates
      TYPE(tddfpt_work_matrices)                         :: work_matrices
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(section_vals_type), POINTER                   :: tddfpt_print_section
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: evects
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: evals, ostrength
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      TYPE(section_vals_type), POINTER                   :: tddfpt_section
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: S_evects
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(kernel_env_type)                              :: kernel_env
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_ks
      TYPE(tddfpt_subgroup_env_type)                     :: sub_env
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: dipole_op_mos_occ
      LOGICAL, INTENT(IN)                                :: lmult_tmp
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(full_kernel_env_type), TARGET                 :: full_kernel_env, kernel_env_admm_aux

      CHARACTER(LEN=*), PARAMETER :: routineN = 'tddfpt_soc_energies'

      INTEGER                                            :: handle, ispin, istate, log_unit, mult, &
                                                            nspins
      LOGICAL                                            :: do_sf
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: evals_mult, ostrength_mult
      TYPE(cp_fm_type), ALLOCATABLE, DIMENSION(:, :)     :: evects_mult

      CALL timeset(routineN, handle)

      log_unit = cp_print_key_unit_nr(logger, tddfpt_print_section, &
                                      "PROGRAM_BANNER", &
                                      extension=".tddfptLog")
      CALL tddfpt_soc_header(log_unit)

      nspins = SIZE(gs_mos)
      ALLOCATE (evects_mult(nspins, nstates))
      ALLOCATE (evals_mult(nstates))
      do_sf = tddfpt_control%spinflip /= no_sf_tddfpt

      ! First multiplicity
      IF (lmult_tmp) THEN
         IF (log_unit > 0) THEN
            WRITE (log_unit, "(1X,A)") "", &
               "-------------------------------------------------------------------------------", &
               "-                      TDDFPT SINGLET ENERGIES                                 -", &
               "-------------------------------------------------------------------------------"
         END IF
         mult = 1
      ELSE
         IF (log_unit > 0) THEN
            WRITE (log_unit, "(1X,A)") "", &
               "-------------------------------------------------------------------------------", &
               "-                      TDDFPT TRIPLET ENERGIES                                 -", &
               "-------------------------------------------------------------------------------"
         END IF
         mult = 3
      END IF

      CALL tddfpt_energies(qs_env, nstates, nspins, work_matrices, tddfpt_control, logger, &
                           tddfpt_print_section, evects_mult, evals_mult, &
                           gs_mos, tddfpt_section, S_evects, matrix_s, &
                           kernel_env, matrix_ks, sub_env, ostrength_mult, &
                           dipole_op_mos_occ, mult, xc_section, full_kernel_env, &
                           kernel_env_admm_aux)

      ! Clean up in between for full kernel
      IF (tddfpt_control%kernel == tddfpt_kernel_full) THEN
         IF (tddfpt_control%do_admm) CALL release_kernel_env(kernel_env%admm_kernel)
         CALL release_kernel_env(kernel_env%full_kernel)
         CALL tddfpt_release_work_matrices(work_matrices, sub_env)
         CALL tddfpt_create_work_matrices(work_matrices, gs_mos, nstates, &
                                          tddfpt_control%do_hfx, &
                                          tddfpt_control%do_admm, tddfpt_control%do_hfxlr, &
                                          tddfpt_control%do_exck, do_sf, qs_env, sub_env)
         ! the matrices of RI-RS were released with the work matrices
         CALL create_ri_rs_exchange(work_matrices%ri_rs_exchange, gs_mos, tddfpt_control, qs_env)
      END IF

      DO istate = 1, nstates
         DO ispin = 1, nspins
            CALL cp_fm_release(S_evects(ispin, istate))
         END DO
      END DO

      DO istate = 1, nstates
         DO ispin = 1, nspins
            CALL fm_pool_create_fm( &
               work_matrices%fm_pool_ao_mo_active(ispin)%pool, &
               S_evects(ispin, istate))
         END DO
      END DO

      tddfpt_control%rks_triplets = lmult_tmp

      ! Second multiplicity
      IF (lmult_tmp) THEN
         IF (log_unit > 0) THEN
            WRITE (log_unit, "(1X,A)") "", &
               "                      singlet excitations finished                             ", &
               "                                                                               ", &
               "-------------------------------------------------------------------------------", &
               "-                      TDDFPT TRIPLET ENERGIES                                -", &
               "-------------------------------------------------------------------------------"
         END IF !log_unit
         mult = 3
      ELSE
         IF (log_unit > 0) THEN
            WRITE (log_unit, "(1X,A)") "", &
               "                      triplet excitations finished                             ", &
               "                                                                               ", &
               "-------------------------------------------------------------------------------", &
               "-                      TDDFPT SINGLET ENERGIES                                -", &
               "-------------------------------------------------------------------------------"
         END IF !log_unit
         mult = 1
      END IF

      CALL tddfpt_energies(qs_env, nstates, nspins, work_matrices, tddfpt_control, logger, &
                           tddfpt_print_section, evects, evals, &
                           gs_mos, tddfpt_section, S_evects, matrix_s, &
                           kernel_env, matrix_ks, sub_env, ostrength, &
                           dipole_op_mos_occ, mult, xc_section, full_kernel_env, &
                           kernel_env_admm_aux)

      ! Compute perturbative SOC correction
      ! Order should always be singlet triplet in tddfpt_soc
      IF (lmult_tmp) THEN
         CALL tddfpt_soc(qs_env, evals_mult, evals, evects_mult, evects, gs_mos) !mult=singlet
      ELSE
         CALL tddfpt_soc(qs_env, evals, evals_mult, evects, evects_mult, gs_mos) !mult=triplet
      END IF

      ! deallocate the additional multiplicity
      DO ispin = 1, SIZE(evects_mult, 1)
         DO istate = 1, SIZE(evects_mult, 2)
            CALL cp_fm_release(evects_mult(ispin, istate))
         END DO
      END DO
      DEALLOCATE (evects_mult, evals_mult, ostrength_mult)

      CALL timestop(handle)

   END SUBROUTINE tddfpt_soc_energies

! **************************************************************************************************
!> \brief ...
!> \param qs_env ...
!> \param gs_mos ...
!> \param tddfpt_control ...
!> \param tddfpt_section ...
!> \param iounit ...
! **************************************************************************************************
   SUBROUTINE init_res_method(qs_env, gs_mos, tddfpt_control, tddfpt_section, iounit)

      TYPE(qs_environment_type), POINTER                 :: qs_env
      TYPE(tddfpt_ground_state_mos), DIMENSION(:), &
         POINTER                                         :: gs_mos
      TYPE(tddfpt2_control_type), POINTER                :: tddfpt_control
      TYPE(section_vals_type), POINTER                   :: tddfpt_section
      INTEGER, INTENT(IN)                                :: iounit

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'init_res_method'

      INTEGER                                            :: handle, i, io, ispin, nao, nmo, nmol, &
                                                            nspins
      INTEGER, ALLOCATABLE, DIMENSION(:, :)              :: orblist
      INTEGER, DIMENSION(:), POINTER                     :: mollist
      LOGICAL                                            :: do_res, do_sf, ew1, ew2, ew3, ewcut, lms
      REAL(KIND=dp)                                      :: eclow, ecup, eint, emo
      REAL(KIND=dp), DIMENSION(:), POINTER               :: rvint
      TYPE(cp_blacs_env_type), POINTER                   :: blacs_env
      TYPE(cp_fm_struct_type), POINTER                   :: fm_struct
      TYPE(section_vals_type), POINTER                   :: res_section

      CALL timeset(routineN, handle)

      res_section => section_vals_get_subs_vals(tddfpt_section, "REDUCED_EXCITATION_SPACE")
      CALL section_vals_val_get(res_section, "_SECTION_PARAMETERS_", l_val=do_res)

      ! spin flip TDA
      IF (tddfpt_control%spinflip == no_sf_tddfpt) THEN
         do_sf = .FALSE.
      ELSE
         do_sf = .TRUE.
      END IF

      nspins = SIZE(gs_mos)
      IF (.NOT. do_res) THEN
         DO ispin = 1, nspins
            nmo = gs_mos(ispin)%nmo_occ
            tddfpt_control%nactive(ispin) = nmo
            gs_mos(ispin)%nmo_active = nmo
            ALLOCATE (gs_mos(ispin)%index_active(nmo))
            DO i = 1, nmo
               gs_mos(ispin)%index_active(i) = i
            END DO
         END DO
      ELSE
         IF (iounit > 0) THEN
            WRITE (iounit, "(/,1X,27('='),A,26('='))") ' REDUCED EXCITATION SPACE '
         END IF
         CALL section_vals_val_get(res_section, "ENERGY_WINDOW", explicit=ew1)
         CALL section_vals_val_get(res_section, "UPPER_ENERGY_CUTOFF", explicit=ew2)
         CALL section_vals_val_get(res_section, "LOWER_ENERGY_CUTOFF", explicit=ew3)
         ewcut = (ew1 .OR. ew2 .OR. ew3)
         CALL section_vals_val_get(res_section, "MOLECULE_LIST", explicit=lms)

         CALL section_vals_val_get(res_section, "ENERGY_WINDOW", r_vals=rvint)
         CPASSERT(SIZE(rvint) == 2)
         eclow = rvint(1)
         ecup = rvint(2)
         CALL section_vals_val_get(res_section, "UPPER_ENERGY_CUTOFF", r_val=eint)
         ecup = MIN(ecup, eint)
         CALL section_vals_val_get(res_section, "LOWER_ENERGY_CUTOFF", r_val=eint)
         eclow = MAX(eclow, eint)
         IF (ewcut .AND. (iounit > 0)) THEN
            IF (eclow < -1.E8_dp .AND. ecup > 1.E8_dp) THEN
               WRITE (iounit, "(1X,A,T51,A10,T71,A10)") &
                  'Orbital Energy Window [eV]', "      -Inf", "       Inf"
            ELSE IF (eclow < -1.E8_dp) THEN
               WRITE (iounit, "(1X,A,T51,A10,T71,F10.4)") &
                  'Orbital Energy Window [eV]', "      -Inf", evolt*ecup
            ELSE IF (ecup > 1.E8_dp) THEN
               WRITE (iounit, "(1X,A,T51,F10.4,T71,A10)") &
                  'Orbital Energy Window [eV]', evolt*eclow, "       Inf"
            ELSE
               WRITE (iounit, "(1X,A,T51,F10.4,T71,F10.4)") &
                  'Orbital Energy Window [eV]', evolt*eclow, evolt*ecup
            END IF
         END IF

         nmol = 0
         IF (lms) THEN
            CALL section_vals_val_get(res_section, "MOLECULE_LIST", i_vals=mollist)
            nmol = SIZE(mollist)
            WRITE (iounit, "(1X,A)") 'List of Selected Molecules'
            WRITE (iounit, "(1X,15(I5))") mollist(1:nmol)
         END IF

         DO ispin = 1, nspins
            tddfpt_control%nactive(ispin) = gs_mos(ispin)%nmo_occ
         END DO
         nmo = MAXVAL(tddfpt_control%nactive)
         ALLOCATE (orblist(nmo, nspins))
         orblist = 0

         IF (lms) THEN
            ! ignore for now
            orblist = 1
            DO ispin = 1, nspins
               CPASSERT(.NOT. ASSOCIATED(gs_mos(ispin)%evals_occ_matrix))
            END DO
         ELSE IF (ewcut) THEN
            ! Filter orbitals wrt energy window
            DO ispin = 1, nspins
               DO i = 1, gs_mos(ispin)%nmo_occ
                  emo = gs_mos(ispin)%evals_occ(i)
                  IF (emo > eclow .AND. emo < ecup) orblist(i, ispin) = 1
               END DO
            END DO
         ELSE
            orblist = 1
         END IF

         ! count active orbitals
         nmo = SUM(orblist)
         IF (nmo == 0) THEN
            CPABORT("RSE TDA: no active orbitals selected.")
         END IF
         DO ispin = 1, nspins
            nmo = SUM(orblist(:, ispin))
            tddfpt_control%nactive(ispin) = nmo
            gs_mos(ispin)%nmo_active = nmo
            ALLOCATE (gs_mos(ispin)%index_active(nmo))
            io = 0
            DO i = 1, SIZE(ORBLIST, 1)
               IF (orblist(i, ispin) == 1) THEN
                  io = io + 1
                  gs_mos(ispin)%index_active(io) = i
               END IF
            END DO
         END DO
         DEALLOCATE (orblist)

         IF (lms) THEN
            ! output information
         ELSE
            IF (iounit > 0) THEN
               WRITE (iounit, "(1X,A)") 'List of Selected States'
               IF (nspins == 1) THEN
                  WRITE (iounit, "(A,T67,A)") ' Active State      Orbital', 'Orbital Energy'
                  DO i = 1, gs_mos(1)%nmo_active
                     io = gs_mos(1)%index_active(i)
                     WRITE (iounit, "(T8,I6,T21,I6,T61,F20.4)") i, io, gs_mos(1)%evals_occ(io)*evolt
                  END DO
               ELSE
                  DO ispin = 1, nspins
                     WRITE (iounit, "(1X,A,I2)") 'Spin ', ispin
                     WRITE (iounit, "(A,T67,A)") ' Active State      Orbital', 'Orbital Energy'
                     DO i = 1, gs_mos(ispin)%nmo_active
                        io = gs_mos(ispin)%index_active(i)
                        WRITE (iounit, "(T8,I6,T21,I6,T61,F20.4)") i, io, gs_mos(ispin)%evals_occ(io)*evolt
                     END DO
                  END DO
               END IF
            END IF
         END IF

         IF (do_sf) THEN
            CPABORT("Restricted Active Space with spin flip TDA NYA")
         END IF

         IF (iounit > 0) THEN
            WRITE (iounit, "(1X,79('='))")
         END IF
      END IF

      ! Allocate mos_active
      DO ispin = 1, nspins
         CALL get_qs_env(qs_env, blacs_env=blacs_env)
         CALL cp_fm_get_info(gs_mos(ispin)%mos_occ, nrow_global=nao)
         nmo = gs_mos(ispin)%nmo_active
         CALL cp_fm_struct_create(fm_struct, template_fmstruct=gs_mos(ispin)%mos_occ%matrix_struct, &
                                  ncol_global=nmo, context=blacs_env)
         NULLIFY (gs_mos(ispin)%mos_active)
         ALLOCATE (gs_mos(ispin)%mos_active)
         CALL cp_fm_create(gs_mos(ispin)%mos_active, fm_struct)
         CALL cp_fm_struct_release(fm_struct)
         ! copy the active orbitals
         IF (gs_mos(ispin)%nmo_active == gs_mos(ispin)%nmo_occ) THEN
            DO i = 1, gs_mos(ispin)%nmo_active
               CPASSERT(i == gs_mos(ispin)%index_active(i))
            END DO
            CALL cp_fm_to_fm_submat(gs_mos(ispin)%mos_occ, gs_mos(ispin)%mos_active, &
                                    nao, nmo, 1, 1, 1, 1)
         ELSE
            DO i = 1, gs_mos(ispin)%nmo_active
               io = gs_mos(ispin)%index_active(i)
               CALL cp_fm_to_fm_submat(gs_mos(ispin)%mos_occ, gs_mos(ispin)%mos_active, &
                                       nao, 1, 1, io, 1, i)
            END DO
         END IF
      END DO

      CALL timestop(handle)

   END SUBROUTINE init_res_method

END MODULE qs_tddfpt2_methods
