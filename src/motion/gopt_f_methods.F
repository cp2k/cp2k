!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief contains a functional that calculates the energy and its derivatives
!>      for the geometry optimizer
!> \par History
!>      none
! **************************************************************************************************
MODULE gopt_f_methods

   USE atomic_kind_list_types,          ONLY: atomic_kind_list_type
   USE atomic_kind_types,               ONLY: atomic_kind_type,&
                                              get_atomic_kind_set
   USE bibliography,                    ONLY: Henkelman1999,&
                                              cite_reference
   USE cell_manifold_utils,             ONLY: &
        cell_manifold_chart_eval, cell_manifold_chart_inv, cell_manifold_chart_pullback_grad, &
        cell_manifold_pack_hmat, cell_manifold_proj_pressure, cell_manifold_status_label, &
        cell_manifold_unpack_hmat, info_ok, n_slot
   USE cell_methods,                    ONLY: canonicalize_cell_matrix,&
                                              cell_create,&
                                              init_cell,&
                                              write_cell
   USE cell_opt_types,                  ONLY: cell_opt_fold_symmetry_rows,&
                                              cell_opt_setup_manifold
   USE cell_opt_utils,                  ONLY: cell_opt_constraint_label,&
                                              get_dg_dh,&
                                              spgr_point_group_symmetry_id
   USE cell_types,                      ONLY: cell_copy,&
                                              cell_release,&
                                              cell_type,&
                                              real_to_scaled,&
                                              scaled_to_real
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type,&
                                              cp_to_string
   USE cp_output_handling,              ONLY: cp_print_key_finished_output,&
                                              cp_print_key_unit_nr
   USE cp_subsys_types,                 ONLY: cp_subsys_get,&
                                              cp_subsys_set,&
                                              cp_subsys_type,&
                                              pack_subsys_particles,&
                                              unpack_subsys_particles
   USE cp_units,                        ONLY: cp_unit_from_cp2k
   USE dimer_methods,                   ONLY: cp_eval_at_ts,&
                                              dimer_apply_solid_state_geometry
   USE dimer_types,                     ONLY: dimer_env_type
   USE dimer_utils,                     ONLY: update_dimer_vec
   USE distribution_1d_types,           ONLY: distribution_1d_type
   USE force_env_methods,               ONLY: force_env_calc_energy_force
   USE force_env_types,                 ONLY: force_env_get,&
                                              force_env_get_natom,&
                                              force_env_get_nparticle,&
                                              force_env_type,&
                                              use_qmmm,&
                                              use_qmmmx
   USE gopt_f_types,                    ONLY: gopt_f_type
   USE gopt_param_types,                ONLY: gopt_param_type
   USE input_constants,                 ONLY: default_cell_method_id,&
                                              default_minimization_method_id,&
                                              default_shellcore_method_id,&
                                              default_ts_method_id
   USE input_cp2k_restarts,             ONLY: write_restart
   USE input_section_types,             ONLY: section_vals_type,&
                                              section_vals_val_get
   USE kinds,                           ONLY: default_string_length,&
                                              dp,&
                                              int_8
   USE machine,                         ONLY: m_flush
   USE md_energies,                     ONLY: sample_memory
   USE message_passing,                 ONLY: mp_para_env_type
   USE motion_utils,                    ONLY: write_simulation_cell,&
                                              write_stress_tensor_to_file,&
                                              write_trajectory
   USE particle_list_types,             ONLY: particle_list_type
   USE particle_methods,                ONLY: write_final_structure,&
                                              write_structure_data
   USE particle_types,                  ONLY: particle_type
   USE qmmm_util,                       ONLY: apply_qmmm_translate
   USE qmmmx_util,                      ONLY: apply_qmmmx_translate
   USE solid_state_coordinates,         ONLY: solid_state_pack,&
                                              ss_cell_dof
   USE space_groups,                    ONLY: identify_space_group,&
                                              print_spgr,&
                                              spgr_apply_rotations_coord,&
                                              spgr_apply_rotations_force,&
                                              spgr_apply_rotations_stress,&
                                              spgr_project_cell_metric,&
                                              spgr_write_stress_tensor
   USE space_groups_types,              ONLY: spgr_type
   USE virial_methods,                  ONLY: virial_evaluate,&
                                              virial_update
   USE virial_types,                    ONLY: virial_type
#include "../base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'gopt_f_methods'
   INTEGER(KIND=int_8), PARAMETER, PRIVATE :: bytes_per_mib = 1024*1024
   REAL(KIND=dp), PARAMETER, PRIVATE :: restart_manifold_rel_tol = 1.0E-6_dp
   REAL(KIND=dp), PARAMETER, PRIVATE :: spgr_project_warn_tol = 1.0E-6_dp
   REAL(KIND=dp), PARAMETER, PRIVATE :: symmetric_manifold_rel_tol = 1.0E-8_dp

   PUBLIC :: cp_eval_at, &
             gopt_f_create_x0, &
             gopt_f_project_coord, gopt_f_project_vector, &
             gopt_f_restore_cell_manifold, gopt_f_set_h_ref, gopt_f_space_group_show, &
             print_geo_opt_header, print_geo_opt_nc, &
             gopt_f_io_init, gopt_f_io, gopt_f_io_finalize, gopt_f_ii, &
             apply_cell_change

CONTAINS

! **************************************************************************************************
!> \brief returns the value of the parameters for the actual configuration
!> \param gopt_env the geometry optimization environment you want the info about
!>      x0: the parameter vector (is allocated by this routine)
!> \param x0 ...
!> \par History
!>      - Cell optimization revised (06.11.2012,MK)
! **************************************************************************************************
   SUBROUTINE gopt_f_create_x0(gopt_env, x0)

      TYPE(gopt_f_type), POINTER                         :: gopt_env
      REAL(KIND=dp), DIMENSION(:), POINTER               :: x0

      INTEGER                                            :: ndof_cell, nparticle, output_unit
      REAL(KIND=dp), ALLOCATABLE                         :: cartesian(:)
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(cp_subsys_type), POINTER                      :: subsys

      NULLIFY (cell)
      NULLIFY (logger)
      NULLIFY (subsys)

      SELECT CASE (gopt_env%type_id)
      CASE (default_minimization_method_id, default_ts_method_id)
         CALL force_env_get(gopt_env%force_env, subsys=subsys)
         ! before starting we handle the case of translating coordinates (QM/MM)
         CALL apply_qmmm_translation(gopt_env)
         nparticle = force_env_get_nparticle(gopt_env%force_env)
         IF (gopt_env%solid_state_dimer) THEN
            CALL force_env_get(gopt_env%force_env, cell=cell)
            ALLOCATE (x0(3*nparticle + ss_cell_dof), cartesian(3*nparticle))
            CALL pack_subsys_particles(subsys=subsys, r=cartesian)
            CALL solid_state_pack(gopt_env%dimer_env%frame, cell%hmat, cartesian, x0)
         ELSE
            ALLOCATE (x0(3*nparticle))
            CALL pack_subsys_particles(subsys=subsys, r=x0)
         END IF
         IF (gopt_env%spgr%keep_space_group) THEN
            logger => cp_get_default_logger()
            output_unit = cp_print_key_unit_nr(logger, gopt_env%geo_section, &
                                               "PRINT%PROGRAM_RUN_INFO", extension=".geoLog")
            CALL identify_space_group(subsys, gopt_env%geo_section, gopt_env, output_unit)
            CALL spgr_apply_rotations_coord(gopt_env%spgr, x0)
            CALL print_spgr(gopt_env%spgr)
            CALL cp_print_key_finished_output(output_unit, logger, gopt_env%geo_section, &
                                              "PRINT%PROGRAM_RUN_INFO")
         END IF
      CASE (default_cell_method_id)
         CALL force_env_get(gopt_env%force_env, subsys=subsys, cell=cell)
         ! identify_space_group builds spgr%cell_ref from gopt_env%h_ref.
         gopt_env%h_ref = cell%hmat
         ! before starting we handle the case of translating coordinates (QM/MM)
         CALL apply_qmmm_translation(gopt_env)
         nparticle = force_env_get_nparticle(gopt_env%force_env)

         IF (gopt_env%spgr%keep_space_group) THEN
            logger => cp_get_default_logger()
            output_unit = cp_print_key_unit_nr(logger, gopt_env%geo_section, &
                                               "PRINT%PROGRAM_RUN_INFO", extension=".geoLog")
            CALL identify_space_group(subsys, gopt_env%geo_section, gopt_env, output_unit)
            CALL print_spgr(gopt_env%spgr)
            CALL cp_print_key_finished_output(output_unit, logger, gopt_env%geo_section, &
                                              "PRINT%PROGRAM_RUN_INFO")
         END IF
         CALL build_cell_opt_manifold(gopt_env, emit_warnings=.TRUE.)

         ndof_cell = gopt_env%cell_env%manifold%ndof
         IF (ndof_cell == 0) THEN
            CALL cp_warn(__LOCATION__, &
                         "CELL_OPT: Constraints fix all 6 cell degrees of freedom. "// &
                         "The cell remains fixed during optimization.")
         END IF
         ALLOCATE (x0(3*nparticle + ndof_cell))
         CALL pack_subsys_particles(subsys=subsys, r=x0)
         CALL cell_manifold_chart_inv(gopt_env%cell_env%manifold, &
                                      gopt_env%cell_env%manifold%q0, &
                                      x0(3*nparticle + 1:3*nparticle + ndof_cell))
         IF (gopt_env%spgr%keep_space_group) CALL spgr_apply_rotations_coord(gopt_env%spgr, x0)
      CASE DEFAULT
         CPABORT("Invalid or not yet implemented type of optimization")
      END SELECT

   END SUBROUTINE gopt_f_create_x0

! **************************************************************************************************
!> \brief Apply the QM/MM and QM/MM/X coordinate translations before packing x0
!> \param gopt_env ...
! **************************************************************************************************
   SUBROUTINE apply_qmmm_translation(gopt_env)
      TYPE(gopt_f_type), POINTER                         :: gopt_env

      IF (gopt_env%force_env%in_use == use_qmmm) THEN
         CALL apply_qmmm_translate(gopt_env%force_env%qmmm_env)
      END IF
      IF (gopt_env%force_env%in_use == use_qmmmx) THEN
         CALL apply_qmmmx_translate(gopt_env%force_env%qmmmx_env)
      END IF
   END SUBROUTINE apply_qmmm_translation

! **************************************************************************************************
!> \brief evaluete the potential energy and its gradients using an array
!>      with same dimension as the particle_set
!> \param gopt_env the geometry optimization environment
!> \param x the position where the function should be evaluated
!> \param f the function value
!> \param gradient the value of its gradient
!> \param master ...
!> \param para_env ...
!> \par History
!>       CELL OPTIMIZATION:  Teodoro Laino [tlaino] - University of Zurich - 03.2008
!>       07.2020 Pierre Cazade [pcazade] Space Group Symmetry
!> \author Teodoro Laino [tlaino] - University of Zurich - 01.2008
! **************************************************************************************************
   SUBROUTINE cp_eval_at(gopt_env, x, f, gradient, master, &
                         para_env)

      TYPE(gopt_f_type), POINTER                         :: gopt_env
      REAL(KIND=dp), DIMENSION(:), POINTER               :: x
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: f
      REAL(KIND=dp), DIMENSION(:), OPTIONAL, POINTER     :: gradient
      INTEGER, INTENT(IN)                                :: master
      TYPE(mp_para_env_type), POINTER                    :: para_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'cp_eval_at'

      INTEGER                                            :: handle, idg, idir, info, ip, ndof_cell, &
                                                            nparticle, nsize, shell_index
      LOGICAL                                            :: pressure_projected, unit_is_open
      REAL(KIND=dp)                                      :: f_ts, pdiff
      REAL(KIND=dp), DIMENSION(3, 3)                     :: av_ptens, av_ptens_opt
      REAL(KIND=dp), DIMENSION(:), POINTER               :: gradient_ts
      REAL(KIND=dp), DIMENSION(n_slot)                   :: q_now, raw_cell_grad
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(cp_subsys_type), POINTER                      :: subsys
      TYPE(particle_list_type), POINTER                  :: core_particles, particles, &
                                                            shell_particles
      TYPE(spgr_type), POINTER                           :: spgr
      TYPE(virial_type), POINTER                         :: virial

      NULLIFY (cell)
      NULLIFY (core_particles)
      NULLIFY (gradient_ts)
      NULLIFY (logger)
      NULLIFY (particles)
      NULLIFY (shell_particles)
      NULLIFY (subsys)
      NULLIFY (virial)
      NULLIFY (spgr)

      CALL timeset(routineN, handle)

      CALL force_env_get(gopt_env%force_env, subsys=subsys, cell=cell)
      CALL cp_subsys_get(subsys, &
                         core_particles=core_particles, &
                         particles=particles, &
                         shell_particles=shell_particles, &
                         virial=virial)

      spgr => gopt_env%spgr

      SELECT CASE (gopt_env%type_id)
      CASE (default_minimization_method_id, default_ts_method_id)
         IF (gopt_env%solid_state_dimer) THEN
            CALL dimer_apply_solid_state_geometry(gopt_env, x)
         ELSE
            CALL unpack_subsys_particles(subsys=subsys, r=x)
         END IF
         CALL write_structure_data(particles%els, cell, gopt_env%motion_section)
         SELECT CASE (gopt_env%type_id)
         CASE (default_minimization_method_id)
            ! Geometry Minimization
            CALL force_env_calc_energy_force(gopt_env%force_env, &
                                             calc_force=PRESENT(gradient), &
                                             require_consistent_energy_force=gopt_env%require_consistent_energy_force)
            ! Possibly take the potential energy
            IF (PRESENT(f)) THEN
               CALL force_env_get(gopt_env%force_env, potential_energy=f)
            END IF
            ! Possibly take the gradients
            IF (PRESENT(gradient)) THEN
               IF (master == para_env%mepos) THEN ! we are on the master
                  CALL pack_subsys_particles(subsys=subsys, f=gradient, fscale=-1.0_dp)
                  IF (spgr%keep_space_group) THEN
                     CALL spgr_apply_rotations_force(spgr, gradient)
                     CALL unpack_subsys_particles(subsys=subsys, f=gradient, fscale=-1.0_dp)
                  END IF
               END IF
            END IF
         CASE (default_ts_method_id)
            ! Transition State Optimization
            IF (gopt_env%solid_state_dimer) THEN
               ALLOCATE (gradient_ts(SIZE(x)))
            ELSE
               ALLOCATE (gradient_ts(3*particles%n_els))
            END IF
            ! Real calculation of energy and forces for transition state optimization:
            ! When doing dimer methods forces have to be always computed since the function
            ! to minimize is not the energy but the effective force
            CALL cp_eval_at_ts(gopt_env, x, f_ts, gradient_ts, calc_force=.TRUE.)
            CALL cite_reference(Henkelman1999)
            ! Possibly take the potential energy
            IF (PRESENT(f)) f = f_ts
            ! Possibly take the gradients
            IF (PRESENT(gradient)) THEN
               IF (master == para_env%mepos) THEN ! we are on the master
                  CPASSERT(ASSOCIATED(gradient))
                  gradient = gradient_ts
               END IF
            END IF
            DEALLOCATE (gradient_ts)
         END SELECT
         ! This call is necessary for QM/MM if a Translation is applied
         ! this makes the geometry optimizer consistent
         IF (gopt_env%solid_state_dimer) THEN
            CALL dimer_apply_solid_state_geometry(gopt_env, x)
            IF (.NOT. gopt_env%dimer_rotation) THEN
               CALL unpack_subsys_particles(subsys, f=gopt_env%dimer_env%centre_force)
               virial = gopt_env%dimer_env%centre_virial
            END IF
         ELSE
            CALL unpack_subsys_particles(subsys=subsys, r=x)
         END IF
      CASE (default_cell_method_id)
         ! Check for VIRIAL
         IF (.NOT. virial%pv_availability) THEN
            CALL cp_abort(__LOCATION__, &
                          "For the CELL_OPT task, the FORCE_EVAL/STRESS_TENSOR "// &
                          "keyword MUST be defined in the input file for the "// &
                          "evaluation of the stress tensor, but none is found!")
         END IF

         CALL apply_cell_change(gopt_env, cell, x, update_forces=.FALSE.)
         ! Possibly output the new cell used for the next calculation
         CALL write_cell(cell, gopt_env%geo_section)
         ! Compute the pressure tensor
         BLOCK
            TYPE(virial_type) :: virial_avg
            CALL force_env_calc_energy_force(gopt_env%force_env, &
                                             calc_force=PRESENT(gradient), &
                                             require_consistent_energy_force=gopt_env%require_consistent_energy_force)
            ! Possibly take the potential energy
            virial_avg = virial
            CALL virial_update(virial_avg, subsys, para_env)
            IF (PRESENT(f)) THEN
               CALL force_env_get(gopt_env%force_env, potential_energy=f)
            END IF
            ! Possibly take the gradients
            IF (PRESENT(gradient)) THEN
               CPASSERT(ANY(virial_avg%pv_total /= 0))
               ! Convert the average ptens
               av_ptens(:, :) = virial_avg%pv_total(:, :)/cell%deth
               IF (master == para_env%mepos) THEN ! we are on the master
                  CPASSERT(ASSOCIATED(gradient))
                  nparticle = force_env_get_nparticle(gopt_env%force_env)
                  nsize = 3*nparticle
                  ndof_cell = gopt_env%cell_env%manifold%ndof
                  CPASSERT((SIZE(gradient) == nsize + ndof_cell))
                  CALL pack_subsys_particles(subsys=subsys, f=gradient(1:nsize), fscale=-1.0_dp)
                  CALL apply_cell_change(gopt_env, cell, gradient, update_forces=.TRUE.)
                  IF (spgr%keep_space_group) THEN
                     CALL spgr_apply_rotations_force(spgr, gradient)
                     CALL spgr_apply_rotations_stress(spgr, cell, av_ptens)
                     ! Non-IO ranks have iunit <= 0. On IO ranks, CP2K closes file print-key
                     ! units between steps, so check OPENED first.
                     IF (spgr%iunit > 0) THEN
                        INQUIRE (UNIT=spgr%iunit, OPENED=unit_is_open)
                        IF (unit_is_open) THEN
                           CALL spgr_write_stress_tensor(av_ptens, spgr)
                        ELSE
                           logger => cp_get_default_logger()
                           spgr%iunit = cp_print_key_unit_nr(logger, gopt_env%geo_section, &
                                                             "PRINT%PROGRAM_RUN_INFO", &
                                                             extension=".geoLog")
                           CALL spgr_write_stress_tensor(av_ptens, spgr)
                           CALL cp_print_key_finished_output(spgr%iunit, logger, &
                                                             gopt_env%geo_section, &
                                                             "PRINT%PROGRAM_RUN_INFO")
                        END IF
                     END IF
                  END IF
                  av_ptens_opt = MATMUL(gopt_env%cell_env%input_to_opt, &
                                        MATMUL(av_ptens, gopt_env%cell_env%opt_to_input))
                  CALL get_dg_dh(raw_cell_grad, av_ptens_opt, gopt_env%cell_env%pres_ext, &
                                 gopt_env%cell_env%opt_cell, gopt_env%cell_env%mtrx, &
                                 gopt_env%cell_env%pres_int)
                  ! Evaluate projected pressure and reduced gradient at current cell q_now.
                  q_now = cell_manifold_pack_hmat(gopt_env%cell_env%opt_cell%hmat)
                  CALL cell_manifold_proj_pressure(gopt_env%cell_env%manifold, q_now, &
                                                   raw_cell_grad, pdiff, pressure_projected, info)
                  IF (info /= info_ok) THEN
                     CALL cp_abort(__LOCATION__, &
                                   "CELL_OPT: cannot compute projected pressure ("// &
                                   TRIM(cell_manifold_status_label(info))//").")
                  END IF
                  IF (pressure_projected) THEN
                     gopt_env%cell_env%pres_constr = gopt_env%cell_env%pres_ext + pdiff
                  ELSE
                     gopt_env%cell_env%pres_constr = gopt_env%cell_env%pres_ext
                  END IF
                  CALL cell_manifold_chart_pullback_grad(gopt_env%cell_env%manifold, q_now, &
                                                         raw_cell_grad, &
                                                         gradient(nsize + 1:nsize + ndof_cell), &
                                                         info)
                  IF (info /= info_ok) THEN
                     CALL cp_abort(__LOCATION__, &
                                   "CELL_OPT: cannot compute constrained cell gradient ("// &
                                   TRIM(cell_manifold_status_label(info))//").")
                  END IF
               END IF
               ! some callers expect pres_int to be available on all ranks. Also, here master is not necessarily a single rank.
               ! Assume at least master==0
               CALL para_env%bcast(gopt_env%cell_env%pres_int, 0)
               IF (gopt_env%cell_env%manifold%k > 0) THEN
                  CALL para_env%bcast(gopt_env%cell_env%pres_constr, 0)
               END IF
            END IF
         END BLOCK
      CASE (default_shellcore_method_id)
         idg = 0
         DO ip = 1, particles%n_els
            shell_index = particles%els(ip)%shell_index
            IF (shell_index /= 0) THEN
               DO idir = 1, 3
                  idg = 3*(shell_index - 1) + idir
                  shell_particles%els(shell_index)%r(idir) = core_particles%els(ip)%r(idir) - x(idg)
               END DO
            END IF
         END DO
         CALL write_structure_data(particles%els, cell, gopt_env%motion_section)

         ! Shell-core optimization
         CALL force_env_calc_energy_force(gopt_env%force_env, &
                                          calc_force=PRESENT(gradient), &
                                          require_consistent_energy_force=gopt_env%require_consistent_energy_force)

         ! Possibly take the potential energy
         IF (PRESENT(f)) THEN
            CALL force_env_get(gopt_env%force_env, potential_energy=f)
         END IF

         ! Possibly take the gradients
         IF (PRESENT(gradient)) THEN
            IF (master == para_env%mepos) THEN ! we are on the master
               CPASSERT(ASSOCIATED(gradient))
               idg = 0
               DO ip = 1, shell_particles%n_els
                  DO idir = 1, 3
                     idg = idg + 1
                     gradient(idg) = -(core_particles%els(ip)%f(idir) - shell_particles%els(ip)%f(idir))
                  END DO
               END DO
            END IF
         END IF
      CASE DEFAULT
         CPABORT("Invalid or not yet implemented type of optimization")
      END SELECT

      CALL timestop(handle)

   END SUBROUTINE cp_eval_at

! **************************************************************************************************
!> \brief Prints iteration step of the optimization procedure on screen
!> \param its ...
!> \param output_unit ...
!> \author Teodoro Laino [tlaino] - University of Zurich - 03.2008
! **************************************************************************************************
   SUBROUTINE gopt_f_ii(its, output_unit)

      INTEGER, INTENT(IN)                                :: its, output_unit

      IF (output_unit > 0) THEN
         WRITE (UNIT=output_unit, FMT="(/,T2,26('-'))")
         WRITE (UNIT=output_unit, FMT="(T2,A,I6)") "OPTIMIZATION STEP: ", its
         WRITE (UNIT=output_unit, FMT="(T2,26('-'))")
         CALL m_flush(output_unit)
      END IF

   END SUBROUTINE gopt_f_ii

! **************************************************************************************************
!> \brief Retrieves the reporting metadata used during an optimization step.
!> \param gopt_env Optimization environment supplying print configuration and units
!> \param force_env Force environment used for memory sampling
!> \param max_memory Sampled memory, or zero if memory reporting is disabled
!> \param energy_unit Energy reporting unit
!> \param stress_unit Stress reporting unit
! **************************************************************************************************
   SUBROUTINE get_reporting_metadata(gopt_env, force_env, max_memory, energy_unit, stress_unit)

      TYPE(gopt_f_type), POINTER                         :: gopt_env
      TYPE(force_env_type), POINTER                      :: force_env
      INTEGER(KIND=int_8), INTENT(OUT)                   :: max_memory
      CHARACTER(LEN=default_string_length), INTENT(OUT)  :: energy_unit, stress_unit

      LOGICAL                                            :: print_memory
      TYPE(mp_para_env_type), POINTER                    :: para_env

      NULLIFY (para_env)
      CALL section_vals_val_get(gopt_env%motion_section, "PRINT%MEMORY_INFO", l_val=print_memory)
      max_memory = 0
      IF (print_memory) THEN
         CALL force_env_get(force_env, para_env=para_env)
         max_memory = sample_memory(para_env)
      END IF

      CALL section_vals_val_get(gopt_env%force_env%force_env_section, &
                                "PRINT%PROGRAM_RUN_INFO%ENERGY_UNIT", &
                                c_val=energy_unit)
      CALL section_vals_val_get(gopt_env%force_env%force_env_section, &
                                "PRINT%STRESS_TENSOR%STRESS_UNIT", &
                                c_val=stress_unit)

   END SUBROUTINE get_reporting_metadata

! **************************************************************************************************
!> \brief Handles the Output during an optimization run
!> \param gopt_env ...
!> \param output_unit ...
!> \param opt_energy ...
!> \param wildcard ...
!> \param its ...
!> \param used_time ...
!> \author Teodoro Laino [tlaino] - University of Zurich - 03.2008
! **************************************************************************************************
   SUBROUTINE gopt_f_io_init(gopt_env, output_unit, opt_energy, wildcard, its, used_time)

      TYPE(gopt_f_type), POINTER                         :: gopt_env
      INTEGER, INTENT(IN)                                :: output_unit
      REAL(KIND=dp)                                      :: opt_energy
      CHARACTER(LEN=5)                                   :: wildcard
      INTEGER, INTENT(IN)                                :: its
      REAL(KIND=dp)                                      :: used_time

      CHARACTER(LEN=default_string_length)               :: energy_unit, stress_unit
      INTEGER(KIND=int_8)                                :: max_memory
      REAL(KIND=dp)                                      :: pres_int

      CALL get_reporting_metadata(gopt_env, gopt_env%force_env, max_memory, energy_unit, stress_unit)

      SELECT CASE (gopt_env%type_id)
      CASE (default_ts_method_id, default_minimization_method_id)
         ! Geometry Optimization (Minimization and Transition State Search)
         IF (.NOT. gopt_env%dimer_rotation) THEN
            CALL write_cycle_infos(output_unit, &
                                   it=its, &
                                   etot=opt_energy, &
                                   wildcard=wildcard, &
                                   used_time=used_time, &
                                   max_memory=max_memory, &
                                   energy_unit=energy_unit, &
                                   stress_unit=stress_unit)
         ELSE
            CALL write_rot_cycle_infos(output_unit, &
                                       it=its, &
                                       etot=opt_energy, &
                                       dimer_env=gopt_env%dimer_env, &
                                       wildcard=wildcard, &
                                       used_time=used_time, &
                                       max_memory=max_memory)
         END IF
      CASE (default_cell_method_id)
         ! Cell Optimization
         pres_int = gopt_env%cell_env%pres_int
         CALL write_cycle_infos(output_unit, &
                                it=its, &
                                etot=opt_energy, &
                                pres_int=pres_int, &
                                wildcard=wildcard, &
                                used_time=used_time, &
                                max_memory=max_memory, &
                                energy_unit=energy_unit, &
                                stress_unit=stress_unit)
      CASE (default_shellcore_method_id)
         CALL write_cycle_infos(output_unit, &
                                it=its, &
                                etot=opt_energy, &
                                wildcard=wildcard, &
                                used_time=used_time, &
                                max_memory=max_memory, &
                                energy_unit=energy_unit, &
                                stress_unit=stress_unit)
      END SELECT

   END SUBROUTINE gopt_f_io_init

! **************************************************************************************************
!> \brief Handles the Output during an optimization run
!> \param gopt_env ...
!> \param force_env ...
!> \param root_section ...
!> \param its ...
!> \param opt_energy ...
!> \param output_unit ...
!> \param eold ...
!> \param emin ...
!> \param wildcard ...
!> \param gopt_param ...
!> \param ndf ...
!> \param dx ...
!> \param xi ...
!> \param conv ...
!> \param pred ...
!> \param rat ...
!> \param step ...
!> \param rad ...
!> \param used_time ...
!> \author Teodoro Laino [tlaino] - University of Zurich - 03.2008
! **************************************************************************************************
   SUBROUTINE gopt_f_io(gopt_env, force_env, root_section, its, opt_energy, &
                        output_unit, eold, emin, wildcard, gopt_param, ndf, dx, xi, conv, pred, rat, &
                        step, rad, used_time)

      TYPE(gopt_f_type), POINTER                         :: gopt_env
      TYPE(force_env_type), POINTER                      :: force_env
      TYPE(section_vals_type), POINTER                   :: root_section
      INTEGER, INTENT(IN)                                :: its
      REAL(KIND=dp), INTENT(IN)                          :: opt_energy
      INTEGER, INTENT(IN)                                :: output_unit
      REAL(KIND=dp)                                      :: eold, emin
      CHARACTER(LEN=5)                                   :: wildcard
      TYPE(gopt_param_type), POINTER                     :: gopt_param
      INTEGER, INTENT(IN), OPTIONAL                      :: ndf
      REAL(KIND=dp), DIMENSION(:), INTENT(IN), OPTIONAL  :: dx
      REAL(KIND=dp), DIMENSION(:), OPTIONAL, POINTER     :: xi
      LOGICAL, OPTIONAL                                  :: conv
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: pred, rat, step, rad
      REAL(KIND=dp)                                      :: used_time

      CHARACTER(LEN=default_string_length)               :: energy_unit, stress_unit
      INTEGER(KIND=int_8)                                :: max_memory
      REAL(KIND=dp)                                      :: pres_diff, pres_diff_constr, pres_int, &
                                                            pres_tol

      CALL get_reporting_metadata(gopt_env, force_env, max_memory, energy_unit, stress_unit)

      SELECT CASE (gopt_env%type_id)
      CASE (default_ts_method_id, default_minimization_method_id)
         ! Geometry Optimization (Minimization and Transition State Search)
         IF (.NOT. gopt_env%dimer_rotation) THEN
            IF (gopt_env%solid_state_dimer) THEN
               CALL geo_opt_io(force_env=force_env, root_section=root_section, motion_section=gopt_env%motion_section, &
                               its=its, opt_energy=gopt_env%dimer_env%enthalpy)
            ELSE
               CALL geo_opt_io(force_env=force_env, root_section=root_section, &
                               motion_section=gopt_env%motion_section, its=its, opt_energy=opt_energy)
            END IF
            CALL write_cycle_infos(output_unit, &
                                   it=its, &
                                   etot=opt_energy, &
                                   ediff=(opt_energy - eold), &
                                   pred=pred, &
                                   rat=rat, &
                                   step=step, &
                                   rad=rad, &
                                   emin=emin, &
                                   wildcard=wildcard, &
                                   used_time=used_time, &
                                   max_memory=max_memory, &
                                   energy_unit=energy_unit, &
                                   stress_unit=stress_unit)
            ! Possibly check convergence
            IF (PRESENT(conv)) THEN
               CPASSERT(PRESENT(ndf))
               CPASSERT(PRESENT(dx))
               CPASSERT(PRESENT(xi))
               IF (gopt_env%solid_state_dimer) THEN
                  CALL check_and_report_convergence(output_unit, gopt_param, ndf, dx, xi, conv, &
                                                    max_memory, stress_unit, curvature=gopt_env%dimer_env%rot%curvature)
               ELSE
                  CALL check_and_report_convergence(output_unit, gopt_param, ndf, dx, xi, conv, &
                                                    max_memory, stress_unit)
               END IF
            END IF
         ELSE
            CALL update_dimer_vec(gopt_env%dimer_env, gopt_env%motion_section)
            CALL write_restart(force_env=force_env, root_section=root_section)
            CALL write_rot_cycle_infos(output_unit, its, opt_energy, opt_energy - eold, emin, gopt_env%dimer_env, &
                                       wildcard=wildcard, used_time=used_time, max_memory=max_memory)
            ! Possibly check convergence
            IF (PRESENT(conv)) THEN
               CPASSERT(ASSOCIATED(gopt_env%dimer_env))
               CALL check_rot_conv(gopt_env%dimer_env, output_unit, conv)
            END IF
         END IF
      CASE (default_cell_method_id)
         ! Cell Optimization
         pres_diff = gopt_env%cell_env%pres_int - gopt_env%cell_env%pres_ext
         pres_int = gopt_env%cell_env%pres_int
         pres_tol = gopt_env%cell_env%pres_tol
         CALL geo_opt_io(force_env=force_env, root_section=root_section, &
                         motion_section=gopt_env%motion_section, its=its, opt_energy=opt_energy)
         CALL write_cycle_infos(output_unit, &
                                it=its, &
                                etot=opt_energy, &
                                ediff=(opt_energy - eold), &
                                pred=pred, &
                                rat=rat, &
                                step=step, &
                                rad=rad, &
                                emin=emin, &
                                pres_int=pres_int, &
                                wildcard=wildcard, &
                                used_time=used_time, &
                                max_memory=max_memory, &
                                energy_unit=energy_unit, &
                                stress_unit=stress_unit)
         ! Possibly check convergence
         IF (PRESENT(conv)) THEN
            CPASSERT(PRESENT(ndf))
            CPASSERT(PRESENT(dx))
            CPASSERT(PRESENT(xi))
            IF (gopt_env%cell_env%manifold%k == 0) THEN
               CALL check_and_report_convergence(output_unit, gopt_param, ndf, dx, xi, conv, &
                                                 max_memory, stress_unit, pres_diff, pres_tol)
            ELSE
               pres_diff_constr = gopt_env%cell_env%pres_constr - gopt_env%cell_env%pres_ext
               CALL check_and_report_convergence(output_unit, gopt_param, ndf, dx, xi, conv, &
                                                 max_memory, stress_unit, pres_diff, pres_tol, &
                                                 pres_diff_constr)
            END IF
         END IF
      CASE (default_shellcore_method_id)
         CALL write_cycle_infos(output_unit, &
                                it=its, &
                                etot=opt_energy, &
                                ediff=(opt_energy - eold), &
                                pred=pred, &
                                rat=rat, &
                                step=step, &
                                rad=rad, &
                                emin=emin, &
                                wildcard=wildcard, &
                                used_time=used_time, &
                                max_memory=max_memory, &
                                energy_unit=energy_unit, &
                                stress_unit=stress_unit)
         ! Possibly check convergence
         IF (PRESENT(conv)) THEN
            CPASSERT(PRESENT(ndf))
            CPASSERT(PRESENT(dx))
            CPASSERT(PRESENT(xi))
            CALL check_and_report_convergence(output_unit, gopt_param, ndf, dx, xi, conv, &
                                              max_memory, stress_unit)
         END IF
      END SELECT

   END SUBROUTINE gopt_f_io

! **************************************************************************************************
!> \brief Handles the Output at the end of an optimization run
!> \param gopt_env ...
!> \param force_env ...
!> \param x0 ...
!> \param conv ...
!> \param its ...
!> \param root_section ...
!> \param para_env ...
!> \param master ...
!> \param output_unit ...
!> \author Teodoro Laino [tlaino] - University of Zurich - 03.2008
! **************************************************************************************************
   RECURSIVE SUBROUTINE gopt_f_io_finalize(gopt_env, force_env, x0, conv, its, root_section, &
                                           para_env, master, output_unit)
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      TYPE(force_env_type), POINTER                      :: force_env
      REAL(KIND=dp), DIMENSION(:), POINTER               :: x0
      LOGICAL                                            :: conv
      INTEGER                                            :: its
      TYPE(section_vals_type), POINTER                   :: root_section
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: master, output_unit

      IF (gopt_env%eval_opt_geo) THEN
         IF (.NOT. gopt_env%dimer_rotation) THEN
            CALL write_final_info(output_unit, conv, its, gopt_env, x0, master, &
                                  para_env, force_env, gopt_env%motion_section, root_section)
         ELSE
            CALL update_dimer_vec(gopt_env%dimer_env, gopt_env%motion_section)
            CALL write_restart(force_env=force_env, root_section=root_section)
         END IF
      END IF

   END SUBROUTINE gopt_f_io_finalize

! **************************************************************************************************
!> \brief ...
!> \param output_unit ...
!> \param it ...
!> \param etot ...
!> \param ediff ...
!> \param pred ...
!> \param rat ...
!> \param step ...
!> \param rad ...
!> \param emin ...
!> \param pres_int ...
!> \param wildcard ...
!> \param used_time ...
!> \param max_memory ...
!> \param energy_unit ...
!> \param stress_unit ...
! **************************************************************************************************
   SUBROUTINE write_cycle_infos(output_unit, it, etot, ediff, pred, rat, step, rad, emin, &
                                pres_int, wildcard, used_time, max_memory, energy_unit, stress_unit)

      INTEGER, INTENT(IN)                                :: output_unit, it
      REAL(KIND=dp), INTENT(IN)                          :: etot
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: ediff, pred, rat, step, rad, emin, &
                                                            pres_int
      CHARACTER(LEN=5), INTENT(IN)                       :: wildcard
      REAL(KIND=dp), INTENT(IN)                          :: used_time
      INTEGER(KIND=int_8), INTENT(IN)                    :: max_memory
      CHARACTER(LEN=default_string_length), INTENT(IN)   :: energy_unit, stress_unit

      CHARACTER(LEN=5)                                   :: tag

      IF (output_unit > 0) THEN
         tag = "OPT| "
         WRITE (UNIT=output_unit, FMT="(/,T2,A)") tag//REPEAT("*", 74)
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,I25)") &
            tag//"Step number", it
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,A25)") &
            tag//"Optimization method", wildcard
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
            tag//"Total energy ["//TRIM(ADJUSTL(energy_unit))//"]", &
            cp_unit_from_cp2k(etot, TRIM(energy_unit))
         IF (PRESENT(pres_int)) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
               tag//"Internal pressure ["//TRIM(ADJUSTL(stress_unit))//"]", &
               cp_unit_from_cp2k(pres_int, TRIM(stress_unit))
         END IF
         IF (PRESENT(ediff)) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
               tag//"Effective energy change ["//TRIM(ADJUSTL(energy_unit))//"]", &
               cp_unit_from_cp2k(ediff, TRIM(energy_unit))
         END IF
         IF (PRESENT(pred)) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
               tag//"Predicted energy change ["//TRIM(ADJUSTL(energy_unit))//"]", &
               cp_unit_from_cp2k(pred, TRIM(energy_unit))
         END IF
         IF (PRESENT(rat)) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
               tag//"Scaling factor", rat
         END IF
         IF (PRESENT(step)) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
               tag//"Step size", step
         END IF
         IF (PRESENT(rad)) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
               tag//"Trust radius", rad
         END IF
         IF (PRESENT(emin)) THEN
            IF (etot < emin) THEN
               WRITE (UNIT=output_unit, FMT="(T2,A,T77,A4)") &
                  tag//"Decrease in energy", " YES"
            ELSE
               WRITE (UNIT=output_unit, FMT="(T2,A,T77,A4)") &
                  tag//"Decrease in energy", "  NO"
            END IF
         END IF
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.3)") &
            tag//"Used time [s]", used_time
         IF (it == 0) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A)") tag//REPEAT("*", 74)
            IF (max_memory /= 0) THEN
               WRITE (UNIT=output_unit, FMT="(T2,A,T60,1X,I20)") &
                  tag//"Estimated peak process memory [MiB]", &
                  (max_memory + bytes_per_mib - 1)/bytes_per_mib
            END IF
         END IF
      END IF

   END SUBROUTINE write_cycle_infos

! **************************************************************************************************
!> \brief ...
!> \param output_unit ...
!> \param it ...
!> \param etot ...
!> \param ediff ...
!> \param emin ...
!> \param dimer_env ...
!> \param used_time ...
!> \param wildcard ...
!> \param max_memory ...
!> \date  01.2008
!> \author Luca Bellucci and Teodoro Laino - created [tlaino]
! **************************************************************************************************
   SUBROUTINE write_rot_cycle_infos(output_unit, it, etot, ediff, emin, dimer_env, used_time, &
                                    wildcard, max_memory)

      INTEGER, INTENT(IN)                                :: output_unit, it
      REAL(KIND=dp), INTENT(IN)                          :: etot
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: ediff, emin
      TYPE(dimer_env_type), POINTER                      :: dimer_env
      REAL(KIND=dp), INTENT(IN)                          :: used_time
      CHARACTER(LEN=5), INTENT(IN)                       :: wildcard
      INTEGER(KIND=int_8), INTENT(IN)                    :: max_memory

      CHARACTER(LEN=5)                                   :: tag

      IF (output_unit > 0) THEN
         tag = "OPT| "
         WRITE (UNIT=output_unit, FMT="(/,T2,A)") tag//REPEAT("*", 74)
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,I25)") &
            tag//"Rotational step number", it
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,A25)") &
            tag//"Optimization method", wildcard
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
            tag//"Local curvature", dimer_env%rot%curvature, &
            tag//"Total rotational force", etot
         IF (PRESENT(ediff)) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
               tag//"Rotational force change", ediff
         END IF
         IF (PRESENT(emin)) THEN
            IF (etot < emin) THEN
               WRITE (UNIT=output_unit, FMT="(T2,A,T77,A4)") &
                  tag//"Decrease in rotational force", " YES"
            ELSE
               WRITE (UNIT=output_unit, FMT="(T2,A,T77,A4)") &
                  tag//"Decrease in rotational force", "  NO"
            END IF
         END IF
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.3)") &
            tag//"Used time [s]", used_time
         IF (it == 0) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A)") tag//REPEAT("*", 74)
            IF (max_memory /= 0) THEN
               WRITE (UNIT=output_unit, FMT="(T2,A,T60,1X,I20)") &
                  tag//"Estimated peak process memory [MiB]", &
                  (max_memory + bytes_per_mib - 1)/bytes_per_mib
            END IF
         END IF
      END IF

   END SUBROUTINE write_rot_cycle_infos

! **************************************************************************************************
!> \brief Evaluate the geometry/cell optimization convergence criteria (pure decision, no I/O)
!> \param ndf ...
!> \param dr ...
!> \param g ...
!> \param gopt_param ...
!> \param conv ...
!> \param conv_dx ...
!> \param conv_rdx ...
!> \param conv_g ...
!> \param conv_rg ...
!> \param conv_p ...
!> \param max_dr ...
!> \param rms_dr ...
!> \param max_grad ...
!> \param rms_grad ...
!> \param pres_diff ...
!> \param pres_tol ...
!> \param pres_diff_constr ...
! **************************************************************************************************
   SUBROUTINE check_converg(ndf, dr, g, gopt_param, conv, conv_dx, conv_rdx, conv_g, conv_rg, conv_p, &
                            max_dr, rms_dr, max_grad, rms_grad, pres_diff, pres_tol, pres_diff_constr)

      INTEGER, INTENT(IN)                                :: ndf
      REAL(KIND=dp), INTENT(IN)                          :: dr(ndf), g(ndf)
      TYPE(gopt_param_type), POINTER                     :: gopt_param
      LOGICAL, INTENT(OUT)                               :: conv, conv_dx, conv_rdx, conv_g, &
                                                            conv_rg, conv_p
      REAL(KIND=dp), INTENT(OUT)                         :: max_dr, rms_dr, max_grad, rms_grad
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: pres_diff, pres_tol, pres_diff_constr

      INTEGER                                            :: indf
      REAL(KIND=dp)                                      :: dumm, dxcon, gcon, rmsgcon, rmsxcon

      dxcon = gopt_param%max_dr
      gcon = gopt_param%max_force
      rmsgcon = gopt_param%rms_force
      rmsxcon = gopt_param%rms_dr

      conv = .FALSE.
      conv_dx = .TRUE.
      conv_rdx = .TRUE.
      conv_g = .TRUE.
      conv_rg = .TRUE.
      conv_p = .TRUE.

      dumm = 0.0_dp
      DO indf = 1, ndf
         IF (indf == 1) max_dr = ABS(dr(indf))
         dumm = dumm + dr(indf)**2
         IF (ABS(dr(indf)) > dxcon) conv_dx = .FALSE.
         IF (ABS(dr(indf)) > max_dr) max_dr = ABS(dr(indf))
      END DO
      ! SQRT(dumm/ndf) > rmsxcon
      IF (dumm > (rmsxcon*rmsxcon*ndf)) conv_rdx = .FALSE.
      rms_dr = SQRT(dumm/ndf)

      dumm = 0.0_dp
      DO indf = 1, ndf
         IF (indf == 1) max_grad = ABS(g(indf))
         dumm = dumm + g(indf)**2
         IF (ABS(g(indf)) > gcon) conv_g = .FALSE.
         IF (ABS(g(indf)) > max_grad) max_grad = ABS(g(indf))
      END DO
      ! SQRT(dumm/ndf) > rmsgcon
      IF (dumm > (rmsgcon*rmsgcon*ndf)) conv_rg = .FALSE.
      rms_grad = SQRT(dumm/ndf)

      IF (PRESENT(pres_diff_constr) .AND. PRESENT(pres_tol)) THEN
         conv_p = ABS(pres_diff_constr) < ABS(pres_tol)
      ELSE IF (PRESENT(pres_diff) .AND. PRESENT(pres_tol)) THEN
         conv_p = ABS(pres_diff) < ABS(pres_tol)
      END IF

      IF (conv_dx .AND. conv_rdx .AND. conv_g .AND. conv_rg .AND. conv_p) conv = .TRUE.

   END SUBROUTINE check_converg

! **************************************************************************************************
!> \brief Print one YES/NO convergence flag line
!> \param output_unit ...
!> \param tag ...
!> \param label ...
!> \param flag ...
! **************************************************************************************************
   SUBROUTINE write_conv_flag(output_unit, tag, label, flag)
      INTEGER, INTENT(IN)                                :: output_unit
      CHARACTER(LEN=*), INTENT(IN)                       :: tag, label
      LOGICAL, INTENT(IN)                                :: flag

      IF (flag) THEN
         WRITE (UNIT=output_unit, FMT="(T2,A,T77,A4)") tag//label, " YES"
      ELSE
         WRITE (UNIT=output_unit, FMT="(T2,A,T77,A4)") tag//label, "  NO"
      END IF
   END SUBROUTINE write_conv_flag

! **************************************************************************************************
!> \brief Print the per-cycle convergence report (body moved verbatim from check_converg)
!> \param output_unit ...
!> \param gopt_param ...
!> \param conv ...
!> \param conv_dx ...
!> \param conv_rdx ...
!> \param conv_g ...
!> \param conv_rg ...
!> \param conv_p ...
!> \param max_dr ...
!> \param rms_dr ...
!> \param max_grad ...
!> \param rms_grad ...
!> \param max_memory ...
!> \param stress_unit ...
!> \param pres_diff ...
!> \param pres_tol ...
!> \param pres_diff_constr ...
! **************************************************************************************************
   SUBROUTINE write_convergence_infos(output_unit, gopt_param, conv, conv_dx, conv_rdx, conv_g, &
                                      conv_rg, conv_p, max_dr, rms_dr, max_grad, rms_grad, &
                                      max_memory, stress_unit, pres_diff, pres_tol, pres_diff_constr)

      INTEGER, INTENT(IN)                                :: output_unit
      TYPE(gopt_param_type), POINTER                     :: gopt_param
      LOGICAL, INTENT(IN)                                :: conv, conv_dx, conv_rdx, conv_g, &
                                                            conv_rg, conv_p
      REAL(KIND=dp), INTENT(IN)                          :: max_dr, rms_dr, max_grad, rms_grad
      INTEGER(KIND=int_8), INTENT(IN)                    :: max_memory
      CHARACTER(LEN=default_string_length), INTENT(IN)   :: stress_unit
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: pres_diff, pres_tol, pres_diff_constr

      CHARACTER(LEN=5)                                   :: tag
      REAL(KIND=dp)                                      :: dxcon, gcon, rmsgcon, rmsxcon

      dxcon = gopt_param%max_dr
      gcon = gopt_param%max_force
      rmsgcon = gopt_param%rms_force
      rmsxcon = gopt_param%rms_dr

      IF (output_unit > 0) THEN

         tag = "OPT| "

         WRITE (UNIT=output_unit, FMT="(T2,A)") TRIM(tag)
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
            tag//"Maximum step size", max_dr, &
            tag//"Convergence limit for maximum step size", dxcon
         CALL write_conv_flag(output_unit, tag, "Maximum step size is converged", &
                              conv_dx)

         WRITE (UNIT=output_unit, FMT="(T2,A)") TRIM(tag)
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
            tag//"RMS step size", rms_dr, &
            tag//"Convergence limit for RMS step size", rmsxcon
         CALL write_conv_flag(output_unit, tag, "RMS step size is converged", &
                              conv_rdx)

         WRITE (UNIT=output_unit, FMT="(T2,A)") TRIM(tag)
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
            tag//"Maximum gradient", max_grad, &
            tag//"Convergence limit for maximum gradient", gcon
         CALL write_conv_flag(output_unit, tag, "Maximum gradient is converged", &
                              conv_g)

         WRITE (UNIT=output_unit, FMT="(T2,A)") TRIM(tag)
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
            tag//"RMS gradient", rms_grad, &
            tag//"Convergence limit for RMS gradient", rmsgcon
         CALL write_conv_flag(output_unit, tag, "RMS gradient is converged", &
                              conv_rg)

         IF (PRESENT(pres_diff) .AND. PRESENT(pres_tol)) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A)") TRIM(tag)
            IF (PRESENT(pres_diff_constr)) THEN
               WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
                  tag//"Pressure deviation without constraint ["// &
                  TRIM(ADJUSTL(stress_unit))//"]", &
                  cp_unit_from_cp2k(pres_diff, TRIM(stress_unit))
               WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
                  tag//"Pressure deviation with constraint ["// &
                  TRIM(ADJUSTL(stress_unit))//"]", &
                  cp_unit_from_cp2k(pres_diff_constr, TRIM(stress_unit))
            ELSE
               WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
                  tag//"Pressure deviation ["//TRIM(ADJUSTL(stress_unit))//"]", &
                  cp_unit_from_cp2k(pres_diff, TRIM(stress_unit))
            END IF
            WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
               tag//"Pressure tolerance ["//TRIM(ADJUSTL(stress_unit))//"]", &
               cp_unit_from_cp2k(pres_tol, TRIM(stress_unit))
            CALL write_conv_flag(output_unit, tag, "Pressure is converged", conv_p)
         END IF

         WRITE (UNIT=output_unit, FMT="(T2,A)") tag//REPEAT("*", 74)

         IF (max_memory /= 0) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A,T60,1X,I20)") &
               tag//"Estimated peak process memory after this step [MiB]", &
               (max_memory + bytes_per_mib - 1)/bytes_per_mib
         END IF

      END IF

      IF ((conv) .AND. (output_unit > 0)) THEN
         WRITE (UNIT=output_unit, FMT="(/,T2,A)") REPEAT("*", 79)
         WRITE (UNIT=output_unit, FMT="(T2,A,T25,A,T78,A)") &
            "***", "GEOMETRY OPTIMIZATION COMPLETED", "***"
         WRITE (UNIT=output_unit, FMT="(T2,A)") REPEAT("*", 79)
      END IF

   END SUBROUTINE write_convergence_infos

! **************************************************************************************************
!> \brief Check convergence and print the per-cycle report (gopt_f_io call sites)
!> \param output_unit ...
!> \param gopt_param ...
!> \param ndf ...
!> \param dr ...
!> \param g ...
!> \param conv ...
!> \param max_memory ...
!> \param stress_unit ...
!> \param pres_diff ...
!> \param pres_tol ...
!> \param pres_diff_constr ...
!> \param curvature if present, require a negative dimer curvature
! **************************************************************************************************
   SUBROUTINE check_and_report_convergence(output_unit, gopt_param, ndf, dr, g, conv, &
                                           max_memory, stress_unit, pres_diff, pres_tol, pres_diff_constr, curvature)

      INTEGER, INTENT(IN)                                :: output_unit
      TYPE(gopt_param_type), POINTER                     :: gopt_param
      INTEGER, INTENT(IN)                                :: ndf
      REAL(KIND=dp), INTENT(IN)                          :: dr(ndf), g(ndf)
      LOGICAL, INTENT(INOUT)                             :: conv
      INTEGER(KIND=int_8), INTENT(IN)                    :: max_memory
      CHARACTER(LEN=default_string_length), INTENT(IN)   :: stress_unit
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: pres_diff, pres_tol, pres_diff_constr, &
                                                            curvature

      LOGICAL                                            :: conv_dx, conv_g, conv_p, conv_rdx, &
                                                            conv_rg
      REAL(KIND=dp)                                      :: max_dr, max_grad, rms_dr, rms_grad

      CALL check_converg(ndf, dr, g, gopt_param, conv, conv_dx, conv_rdx, conv_g, conv_rg, &
                         conv_p, max_dr, rms_dr, max_grad, rms_grad, pres_diff, pres_tol, &
                         pres_diff_constr)
      IF (PRESENT(curvature)) THEN
         conv = conv .AND. curvature < 0.0_dp
         IF (output_unit > 0) WRITE (output_unit, '(T2,A,1X,L1)') "SS-DIMER| Negative curvature:", curvature < 0.0_dp
      END IF
      CALL write_convergence_infos(output_unit, gopt_param, conv, conv_dx, conv_rdx, conv_g, &
                                   conv_rg, conv_p, max_dr, rms_dr, max_grad, rms_grad, &
                                   max_memory, stress_unit, pres_diff, pres_tol, pres_diff_constr)
   END SUBROUTINE check_and_report_convergence

! **************************************************************************************************
!> \brief ...
!> \param dimer_env ...
!> \param output_unit ...
!> \param conv ...
!> \date  01.2008
!> \author Luca Bellucci and Teodoro Laino - created [tlaino]
! **************************************************************************************************
   SUBROUTINE check_rot_conv(dimer_env, output_unit, conv)

      TYPE(dimer_env_type), POINTER                      :: dimer_env
      INTEGER, INTENT(IN)                                :: output_unit
      LOGICAL, INTENT(OUT)                               :: conv

      CHARACTER(LEN=5)                                   :: tag

      conv = (ABS(dimer_env%rot%angle2) < dimer_env%rot%angle_tol)

      IF (output_unit > 0) THEN
         tag = "OPT| "
         WRITE (UNIT=output_unit, FMT="(T2,A)") TRIM(tag)
         WRITE (UNIT=output_unit, FMT="(T2,A,T55,1X,F25.10)") &
            tag//"Predicted angle step size", dimer_env%rot%angle1, &
            tag//"Effective angle step size", dimer_env%rot%angle2, &
            tag//"Convergence limit for angle step size", dimer_env%rot%angle_tol
         CALL write_conv_flag(output_unit, tag, "Angle step size is converged", conv)
         WRITE (UNIT=output_unit, FMT="(T2,A)") tag//REPEAT("*", 74)
      END IF

      IF ((conv) .AND. (output_unit > 0)) THEN
         WRITE (UNIT=output_unit, FMT="(/,T2,A)") REPEAT("*", 79)
         WRITE (UNIT=output_unit, FMT="(T2,A,T25,A,T78,A)") &
            "***", "ROTATION OPTIMIZATION COMPLETED", "***"
         WRITE (UNIT=output_unit, FMT="(T2,A)") REPEAT("*", 79)
      END IF

   END SUBROUTINE check_rot_conv

! **************************************************************************************************
!> \brief ...
!> \param output_unit ...
!> \param conv ...
!> \param it ...
!> \param gopt_env ...
!> \param x0 ...
!> \param master ...
!> \param para_env ...
!> \param force_env ...
!> \param motion_section ...
!> \param root_section ...
!> \date  11.2007
!> \author Teodoro Laino [tlaino] - University of Zurich
! **************************************************************************************************
   RECURSIVE SUBROUTINE write_final_info(output_unit, conv, it, gopt_env, x0, master, para_env, force_env, &
                                         motion_section, root_section)
      INTEGER, INTENT(IN)                                :: output_unit
      LOGICAL, INTENT(IN)                                :: conv
      INTEGER, INTENT(INOUT)                             :: it
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      REAL(KIND=dp), DIMENSION(:), POINTER               :: x0
      INTEGER, INTENT(IN)                                :: master
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(force_env_type), POINTER                      :: force_env
      TYPE(section_vals_type), POINTER                   :: motion_section, root_section

      CHARACTER(LEN=default_string_length)               :: constraint_label
      LOGICAL                                            :: keep_angles, keep_symmetry, keep_volume
      REAL(KIND=dp)                                      :: etot
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_subsys_type), POINTER                      :: subsys
      TYPE(particle_list_type), POINTER                  :: particles
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set

      CALL force_env_get(force_env, cell=cell, subsys=subsys)
      CALL cp_subsys_get(subsys=subsys, particles=particles)
      particle_set => particles%els

      ! Passing gopt_f_type pointer gopt_env to particle_methods where
      ! write_final_structure is defined causes a circular dependency, so it
      ! is necessary to get some flags by preprocessing...
      keep_angles = .TRUE.
      keep_symmetry = .TRUE.
      keep_volume = .TRUE.
      constraint_label = "NONE"
      IF (gopt_env%type_id == default_cell_method_id) THEN
         keep_angles = gopt_env%cell_env%keep_angles
         keep_symmetry = gopt_env%cell_env%keep_symmetry
         keep_volume = gopt_env%cell_env%keep_volume
         constraint_label = cell_opt_constraint_label(gopt_env%cell_env%constraint_id)
      END IF
      CALL write_final_structure(particle_set, cell, motion_section, conv, &
                                 keep_angles, keep_symmetry, keep_volume, &
                                 gopt_env%label, constraint_label)

      IF (conv) THEN
         it = it + 1
         CALL write_structure_data(particle_set, cell, motion_section)
         CALL write_restart(force_env=force_env, root_section=root_section)

         IF (output_unit > 0) THEN
            WRITE (UNIT=output_unit, FMT="(/,T20,' Reevaluating energy at the minimum')")
         END IF

         CALL cp_eval_at(gopt_env, x0, f=etot, master=master, &
                         para_env=para_env)
         IF (gopt_env%solid_state_dimer) etot = gopt_env%dimer_env%enthalpy
         CALL write_geo_traj(force_env, root_section, it, etot)
         CALL write_simulation_cell(cell, motion_section, it, 0.0_dp)
      END IF

   END SUBROUTINE write_final_info

! **************************************************************************************************
!> \brief  Specific driver for dumping trajectory during a GEO_OPT
!> \param force_env ...
!> \param root_section ...
!> \param it ...
!> \param etot ...
!> \date   11.2007
!> \par    History
!>         09.2010: Output of core and shell positions and forces (MK)
!> \author Teodoro Laino [tlaino] - University of Zurich
! **************************************************************************************************
   SUBROUTINE write_geo_traj(force_env, root_section, it, etot)

      TYPE(force_env_type), POINTER                      :: force_env
      TYPE(section_vals_type), POINTER                   :: root_section
      INTEGER, INTENT(IN)                                :: it
      REAL(KIND=dp), INTENT(IN)                          :: etot

      LOGICAL                                            :: shell_adiabatic, shell_present
      TYPE(atomic_kind_list_type), POINTER               :: atomic_kinds
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cp_subsys_type), POINTER                      :: subsys
      TYPE(particle_list_type), POINTER                  :: core_particles, shell_particles

      NULLIFY (atomic_kinds)
      NULLIFY (atomic_kind_set)
      NULLIFY (core_particles)
      NULLIFY (shell_particles)
      NULLIFY (subsys)

      CALL write_trajectory(force_env, root_section, it, 0.0_dp, 0.0_dp, etot)
      ! Print Force
      CALL write_trajectory(force_env, root_section, it, 0.0_dp, 0.0_dp, etot, "FORCES", middle_name="frc")
      CALL force_env_get(force_env, subsys=subsys)
      CALL cp_subsys_get(subsys, atomic_kinds=atomic_kinds)
      atomic_kind_set => atomic_kinds%els
      CALL get_atomic_kind_set(atomic_kind_set, &
                               shell_present=shell_present, &
                               shell_adiabatic=shell_adiabatic)
      IF (shell_present) THEN
         CALL cp_subsys_get(subsys, &
                            core_particles=core_particles, &
                            shell_particles=shell_particles)
         CALL write_trajectory(force_env, root_section, it=it, time=0.0_dp, dtime=0.0_dp, &
                               etot=etot, pk_name="SHELL_TRAJECTORY", middle_name="shpos", &
                               particles=shell_particles)
         IF (shell_adiabatic) THEN
            CALL write_trajectory(force_env, root_section, it=it, time=0.0_dp, dtime=0.0_dp, &
                                  etot=etot, pk_name="SHELL_FORCES", middle_name="shfrc", &
                                  particles=shell_particles)
            CALL write_trajectory(force_env, root_section, it=it, time=0.0_dp, dtime=0.0_dp, &
                                  etot=etot, pk_name="CORE_TRAJECTORY", middle_name="copos", &
                                  particles=core_particles)
            CALL write_trajectory(force_env, root_section, it=it, time=0.0_dp, dtime=0.0_dp, &
                                  etot=etot, pk_name="CORE_FORCES", middle_name="cofrc", &
                                  particles=core_particles)
         END IF
      END IF

   END SUBROUTINE write_geo_traj

! **************************************************************************************************
!> \brief ...
!> \param gopt_env ...
!> \param output_unit ...
!> \param label ...
!> \date  01.2008
!> \author Teodoro Laino [tlaino] - University of Zurich
! **************************************************************************************************
   SUBROUTINE print_geo_opt_header(gopt_env, output_unit, label)

      TYPE(gopt_f_type), POINTER                         :: gopt_env
      INTEGER, INTENT(IN)                                :: output_unit
      CHARACTER(LEN=*), INTENT(IN)                       :: label

      CHARACTER(LEN=default_string_length)               :: my_format, my_label
      INTEGER                                            :: ix

      IF (output_unit > 0) THEN
         WRITE (UNIT=output_unit, FMT="(/,T2,A)") REPEAT("*", 79)
         IF (gopt_env%dimer_rotation) THEN
            my_label = "OPTIMIZING DIMER ROTATION"
         ELSE
            my_label = "STARTING "//gopt_env%tag(1:8)//" OPTIMIZATION"
         END IF

         ix = (80 - 7 - LEN_TRIM(my_label))/2
         ix = ix + 5
         my_format = "(T2,A,T"//cp_to_string(ix)//",A,T78,A)"
         WRITE (UNIT=output_unit, FMT=TRIM(my_format)) "***", TRIM(my_label), "***"

         ix = (80 - 7 - LEN_TRIM(label))/2
         ix = ix + 5
         my_format = "(T2,A,T"//cp_to_string(ix)//",A,T78,A)"
         WRITE (UNIT=output_unit, FMT=TRIM(my_format)) "***", TRIM(label), "***"

         WRITE (UNIT=output_unit, FMT="(T2,A)") REPEAT("*", 79)
         CALL m_flush(output_unit)
      END IF
   END SUBROUTINE print_geo_opt_header

! **************************************************************************************************
!> \brief ...
!> \param gopt_env ...
!> \param output_unit ...
!> \date  01.2008
!> \author Teodoro Laino [tlaino] - University of Zurich
! **************************************************************************************************
   SUBROUTINE print_geo_opt_nc(gopt_env, output_unit)

      TYPE(gopt_f_type), POINTER                         :: gopt_env
      INTEGER, INTENT(IN)                                :: output_unit

      IF (output_unit > 0) THEN
         WRITE (UNIT=output_unit, FMT="(/,T2,A)") &
            "*** MAXIMUM NUMBER OF OPTIMIZATION STEPS REACHED ***"
         IF (.NOT. gopt_env%dimer_rotation) THEN
            WRITE (UNIT=output_unit, FMT="(T2,A)") &
               "***        EXITING GEOMETRY OPTIMIZATION         ***"
         ELSE
            WRITE (UNIT=output_unit, FMT="(T2,A)") &
               "***        EXITING ROTATION OPTIMIZATION         ***"
         END IF
         CALL m_flush(output_unit)
      END IF

   END SUBROUTINE print_geo_opt_nc

! **************************************************************************************************
!> \brief   Prints information during GEO_OPT common to all optimizers
!> \param force_env ...
!> \param root_section ...
!> \param motion_section ...
!> \param its ...
!> \param opt_energy ...
!> \date    02.2008
!> \author  Teodoro Laino [tlaino] - University of Zurich
!> \version 1.0
! **************************************************************************************************
   SUBROUTINE geo_opt_io(force_env, root_section, motion_section, its, opt_energy)

      TYPE(force_env_type), POINTER                      :: force_env
      TYPE(section_vals_type), POINTER                   :: root_section, motion_section
      INTEGER, INTENT(IN)                                :: its
      REAL(KIND=dp), INTENT(IN)                          :: opt_energy

      TYPE(atomic_kind_list_type), POINTER               :: atomic_kinds
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(cell_type), POINTER                           :: cell
      TYPE(cp_subsys_type), POINTER                      :: subsys
      TYPE(distribution_1d_type), POINTER                :: local_particles
      TYPE(mp_para_env_type), POINTER                    :: para_env
      TYPE(particle_list_type), POINTER                  :: particles
      TYPE(particle_type), DIMENSION(:), POINTER         :: particle_set
      TYPE(virial_type), POINTER                         :: virial

      NULLIFY (para_env, atomic_kind_set, subsys, particle_set, &
               local_particles, atomic_kinds, particles)

      ! Write Restart File
      CALL write_restart(force_env=force_env, root_section=root_section)

      ! Write Trajectory
      CALL write_geo_traj(force_env, root_section, its, opt_energy)

      ! Write the stress Tensor
      CALL force_env_get(force_env, cell=cell, para_env=para_env, &
                         subsys=subsys)
      CALL cp_subsys_get(subsys=subsys, atomic_kinds=atomic_kinds, local_particles=local_particles, &
                         particles=particles, virial=virial)
      atomic_kind_set => atomic_kinds%els
      particle_set => particles%els
      CALL virial_evaluate(atomic_kind_set, particle_set, local_particles, &
                           virial, para_env)
      CALL write_stress_tensor_to_file(virial, cell, motion_section, its, 0.0_dp)

      ! Write the cell
      CALL write_simulation_cell(cell, motion_section, its, 0.0_dp)

   END SUBROUTINE geo_opt_io

! **************************************************************************************************
!> \brief   Apply coordinate transformations after cell (shape) change
!> \param gopt_env ...
!> \param cell ...
!> \param x ...
!> \param update_forces ...
!> \date    05.11.2012 (revised version of unbiase_coordinates moved here, MK)
!> \author  Matthias Krack
!> \version 1.0
! **************************************************************************************************
   SUBROUTINE apply_cell_change(gopt_env, cell, x, update_forces)

      TYPE(gopt_f_type), POINTER                         :: gopt_env
      TYPE(cell_type), POINTER                           :: cell
      REAL(KIND=dp), DIMENSION(:), POINTER               :: x
      LOGICAL, INTENT(IN)                                :: update_forces

      INTEGER                                            :: i, iatom, idg, info, natom, ndof_cell, &
                                                            nparticle, shell_index
      REAL(KIND=dp)                                      :: fc, fs, mass
      REAL(KIND=dp), DIMENSION(3)                        :: s
      REAL(KIND=dp), DIMENSION(n_slot)                   :: q_man, q_sym
      TYPE(cell_type), POINTER                           :: cell_ref
      TYPE(cp_subsys_type), POINTER                      :: subsys
      TYPE(particle_list_type), POINTER                  :: core_particles, particles, &
                                                            shell_particles

      NULLIFY (cell_ref)
      NULLIFY (core_particles)
      NULLIFY (particles)
      NULLIFY (shell_particles)
      NULLIFY (subsys)

      natom = force_env_get_natom(gopt_env%force_env)
      nparticle = force_env_get_nparticle(gopt_env%force_env)
      CALL force_env_get(gopt_env%force_env, &
                         subsys=subsys)
      CALL cp_subsys_get(subsys=subsys, &
                         core_particles=core_particles, &
                         particles=particles, &
                         shell_particles=shell_particles)

      ! Retrieve the reference cell
      CALL cell_create(cell_ref)
      CALL cell_copy(cell, cell_ref, tag="CELL_OPT_REF")

      ! Load the updated cell information
      idg = 3*nparticle
      ndof_cell = gopt_env%cell_env%manifold%ndof
      CALL init_cell(cell_ref, hmat=gopt_env%h_ref)
      CPASSERT((SIZE(x) == idg + ndof_cell))

      IF (update_forces) THEN

         ! Transform particle forces back to reference cell
         ! r = h * h_ref^{-1} * x: gradients transform with the transpose Jacobian (also for shells).
         idg = 1
         DO iatom = 1, nparticle
            s = MATMUL(TRANSPOSE(cell%hmat), x(idg:idg + 2))
            x(idg:idg + 2) = MATMUL(TRANSPOSE(cell_ref%h_inv), s)
            idg = idg + 3
         END DO

      ELSE

         CALL cell_manifold_chart_eval(gopt_env%cell_env%manifold, &
                                       x(idg + 1:idg + ndof_cell), q_man, info)
         IF (info /= info_ok) THEN
            CALL cp_abort(__LOCATION__, &
                          "CELL_OPT: trial step violates cell constraints ("// &
                          TRIM(cell_manifold_status_label(info))//").")
         END IF
         CALL cell_manifold_unpack_hmat(q_man, gopt_env%cell_env%opt_cell%hmat)
         CALL init_cell(gopt_env%cell_env%opt_cell)
         IF (gopt_env%spgr%keep_space_group) THEN
            CALL spgr_project_cell_metric(gopt_env%spgr, gopt_env%cell_env%opt_cell)
            ! Sync reduced cell coordinates x with the symmetrized cell. The crystal-system rows
            ! need not carry all symmetry relations (e.g. centred lattices in the primitive cell),
            ! so the symmetrized cell must still satisfy the other cell constraints.
            q_sym = cell_manifold_pack_hmat(gopt_env%cell_env%opt_cell%hmat)
            CALL cell_manifold_chart_inv(gopt_env%cell_env%manifold, q_sym, &
                                         x(idg + 1:idg + ndof_cell))
            CALL cell_manifold_chart_eval(gopt_env%cell_env%manifold, &
                                          x(idg + 1:idg + ndof_cell), q_man, info)
            IF (info /= info_ok .OR. MAXVAL(ABS(q_man - q_sym)) > &
                symmetric_manifold_rel_tol*MAX(1.0_dp, MAXVAL(ABS(q_sym)))) THEN
               CALL cp_abort(__LOCATION__, &
                             "CELL_OPT: KEEP_SPACE_GROUP contradicts KEEP_ANGLES, CONSTRAINT or "// &
                             "KEEP_SYMMETRY in this cell setting. Use the conventional cell or "// &
                             "remove the cell constraint.")
            END IF
         END IF

         ! Reconstruct the physical cell in the fixed orientation of the input cell.
         cell%hmat = MATMUL(gopt_env%cell_env%opt_to_input, &
                            gopt_env%cell_env%opt_cell%hmat)
         CALL init_cell(cell)
         CALL cp_subsys_set(subsys, cell=cell)

         ! Retrieve particle coordinates for the current cell
         idg = 1
         DO iatom = 1, natom
            CALL real_to_scaled(s, x(idg:idg + 2), cell_ref)
            shell_index = particles%els(iatom)%shell_index
            IF (shell_index == 0) THEN
               CALL scaled_to_real(particles%els(iatom)%r, s, cell)
            ELSE
               CALL scaled_to_real(core_particles%els(shell_index)%r, s, cell)
               i = 3*(natom + shell_index - 1) + 1
               CALL real_to_scaled(s, x(i:i + 2), cell_ref)
               CALL scaled_to_real(shell_particles%els(shell_index)%r, s, cell)
               ! Update atomic position due to core and shell motion
               mass = particles%els(iatom)%atomic_kind%mass
               fc = core_particles%els(shell_index)%atomic_kind%shell%mass_core/mass
               fs = shell_particles%els(shell_index)%atomic_kind%shell%mass_shell/mass
               particles%els(iatom)%r(1:3) = fc*core_particles%els(shell_index)%r(1:3) + &
                                             fs*shell_particles%els(shell_index)%r(1:3)
            END IF
            idg = idg + 3
         END DO
      END IF

      CALL cell_release(cell_ref)

   END SUBROUTINE apply_cell_change

! **************************************************************************************************
!> \brief Identify and print the space group of the current structure (SHOW_SPACE_GROUP).
!> \param gopt_env geometry optimization environment
!> \param geo_section GEO_OPT or CELL_OPT input section
!> \param output_unit print-key output unit
! **************************************************************************************************
   SUBROUTINE gopt_f_space_group_show(gopt_env, geo_section, output_unit)
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      TYPE(section_vals_type), POINTER                   :: geo_section
      INTEGER, INTENT(IN)                                :: output_unit

      TYPE(cp_subsys_type), POINTER                      :: subsys

      NULLIFY (subsys)

      IF (.NOT. gopt_env%spgr%show_space_group) RETURN
      CALL force_env_get(gopt_env%force_env, subsys=subsys)
      CALL identify_space_group(subsys, geo_section, gopt_env, output_unit)
      CALL print_spgr(gopt_env%spgr)
   END SUBROUTINE gopt_f_space_group_show

! **************************************************************************************************
!> \brief Update the reference cell in gopt_env and spgr%cell_ref.
!> \param gopt_env geometry optimization environment
!> \param h_ref new 3x3 reference cell matrix
! **************************************************************************************************
   SUBROUTINE gopt_f_set_h_ref(gopt_env, h_ref)
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: h_ref

      gopt_env%h_ref = h_ref
      ! space_groups maps coordinates and forces through spgr%cell_ref,
      ! so BFGS restarts must update spgr%cell_ref alongside h_ref.
      IF (ASSOCIATED(gopt_env%spgr%cell_ref)) THEN
         CALL init_cell(gopt_env%spgr%cell_ref, hmat=h_ref)
      END IF
   END SUBROUTINE gopt_f_set_h_ref

! **************************************************************************************************
!> \brief Re-anchor the cell constraint manifold at reference_cell and remap x0.
!> \param gopt_env geometry optimization environment
!> \param reference_cell initial cell matrix from the BFGS restart header
!> \param x0 optimization coordinate vector. This routine updates the cell block of x0 in place.
! **************************************************************************************************
   SUBROUTINE gopt_f_restore_cell_manifold(gopt_env, reference_cell, x0)
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      REAL(KIND=dp), DIMENSION(3, 3), INTENT(IN)         :: reference_cell
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: x0

      INTEGER                                            :: info, n_coord, ndof_cur
      REAL(KIND=dp), DIMENSION(3, 3)                     :: hmat_cur
      REAL(KIND=dp), DIMENSION(n_slot)                   :: q_check, q_cur

      ndof_cur = gopt_env%cell_env%manifold%ndof
      n_coord = 3*force_env_get_nparticle(gopt_env%force_env)
      CPASSERT(SIZE(x0) == n_coord + ndof_cur)

      hmat_cur = gopt_env%cell_env%opt_cell%hmat
      q_cur = cell_manifold_pack_hmat(hmat_cur)

      gopt_env%cell_env%opt_cell%hmat = reference_cell
      CALL canonicalize_cell_matrix(gopt_env%cell_env%opt_cell)
      CALL build_cell_opt_manifold(gopt_env, emit_warnings=.FALSE.)
      CALL init_cell(gopt_env%cell_env%opt_cell, hmat=hmat_cur)

      IF (gopt_env%cell_env%manifold%ndof /= ndof_cur) THEN
         CALL cp_abort(__LOCATION__, &
                       "CELL_OPT: The cell degrees of freedom on BFGS restart differ "// &
                       "from the reference cell. Set RESTART_HESSIAN F.")
      END IF

      CALL cell_manifold_chart_inv(gopt_env%cell_env%manifold, q_cur, &
                                   x0(n_coord + 1:n_coord + ndof_cur))
      CALL cell_manifold_chart_eval(gopt_env%cell_env%manifold, &
                                    x0(n_coord + 1:n_coord + ndof_cur), q_check, info)
      IF (info /= info_ok .OR. &
          MAXVAL(ABS(q_check - q_cur)) > &
          restart_manifold_rel_tol*MAX(1.0_dp, MAXVAL(ABS(q_cur)))) THEN
         CALL cp_abort(__LOCATION__, &
                       "CELL_OPT: The restarted cell does not lie on the reference "// &
                       "constraint manifold. Set RESTART_HESSIAN F.")
      END IF
   END SUBROUTINE gopt_f_restore_cell_manifold

! **************************************************************************************************
!> \brief Build cell_env%manifold from the current canonical opt_cell.
!> \param gopt_env geometry optimization environment
!> \param emit_warnings .TRUE. to emit setup and symmetry warnings
! **************************************************************************************************
   SUBROUTINE build_cell_opt_manifold(gopt_env, emit_warnings)
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      LOGICAL, INTENT(IN)                                :: emit_warnings

      REAL(KIND=dp), DIMENSION(3, 3)                     :: hmat_before

      IF (gopt_env%spgr%keep_space_group) THEN
         hmat_before = gopt_env%cell_env%opt_cell%hmat
         ! Symmetrize opt_cell before cell_opt_setup_manifold records q0 and s0.
         CALL spgr_project_cell_metric(gopt_env%spgr, gopt_env%cell_env%opt_cell)
         IF (emit_warnings .AND. &
             MAXVAL(ABS(hmat_before - gopt_env%cell_env%opt_cell%hmat)) > &
             spgr_project_warn_tol*MAX(1.0_dp, MAXVAL(ABS(hmat_before)))) THEN
            CALL cp_warn(__LOCATION__, &
                         "CELL_OPT: KEEP_SPACE_GROUP modified the initial cell matrix "// &
                         "to match the detected point group.")
         END IF
      END IF
      CALL cell_opt_setup_manifold(gopt_env%cell_env, emit_warnings=emit_warnings)
      IF (gopt_env%spgr%keep_space_group) THEN
         CALL cell_opt_fold_symmetry_rows( &
            gopt_env%cell_env, &
            spgr_point_group_symmetry_id(gopt_env%spgr), &
            emit_warnings=emit_warnings)
      END IF
   END SUBROUTINE build_cell_opt_manifold

! **************************************************************************************************
!> \brief Project optimizer coordinates onto the space-group-invariant subspace.
!> \param gopt_env geometry optimization environment
!> \param x coordinate vector to symmetrize in place
! **************************************************************************************************
   SUBROUTINE gopt_f_project_coord(gopt_env, x)
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: x

      IF (gopt_env%spgr%keep_space_group) CALL spgr_apply_rotations_coord(gopt_env%spgr, x)
   END SUBROUTINE gopt_f_project_coord

! **************************************************************************************************
!> \brief Project a gradient, step, or search direction onto the space-group subspace.
!> \param gopt_env geometry optimization environment
!> \param v vector to symmetrize in place (rotations only, no translations)
! **************************************************************************************************
   SUBROUTINE gopt_f_project_vector(gopt_env, v)
      TYPE(gopt_f_type), POINTER                         :: gopt_env
      REAL(KIND=dp), DIMENSION(:), INTENT(INOUT)         :: v

      IF (gopt_env%spgr%keep_space_group) CALL spgr_apply_rotations_force(gopt_env%spgr, v)
   END SUBROUTINE gopt_f_project_vector

END MODULE gopt_f_methods
