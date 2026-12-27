!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Interface to Prokyon, a library for on-the-fly machine learning of interatomic potentials
!>        <https://prokyon-lib.org>
!> \author Hossam Elgabarty, Omid Shayestehpour
! **************************************************************************************************
MODULE prokyon_control_methods
   USE prokyon_interface_types, ONLY: prokyon_env_type!, prokyon_kernel_status_type
   USE atomic_kind_types, ONLY: atomic_kind_type, get_atomic_kind
   USE ISO_C_BINDING, ONLY: C_CHAR, C_DOUBLE, &
                            C_INT, C_NULL_CHAR, &
                            C_PTR, C_LOC, C_BOOL
   USE cp_units, ONLY: cp_unit_from_cp2k
   USE cp_log_handling, ONLY: cp_get_default_logger, &
                              cp_logger_get_default_io_unit, &
                              cp_logger_type
   USE cp_output_handling, ONLY: cp_get_iter_level_by_name, &
                                 cp_get_iter_nr, &
                                 high_print_level
   USE string_utilities, ONLY: strlcpy_c2f

   USE kinds, ONLY: dp, int_4, default_path_length, default_string_length
   USE input_constants, ONLY: cell_opt_run, debug_run, default_fire2_method_id, &
                              default_fire_method_id, do_band, do_potential_gaussian, &
                              do_potential_id, do_potential_mix_lg, ehrenfest, geo_opt_run, &
                              mon_car_run, mtlr_run, pint_run, real_time_propagation, rel_x2c, &
                              vib_anal, xc_vdw_fun_nonloc
   USE input_section_types, ONLY: section_vals_type, &
                                  section_vals_get, &
                                  section_vals_val_get, &
                                  section_vals_get_subs_vals, &
                                  !section_vals_val_set
                                  section_vals_duplicate, &
                                  section_vals_release, &
                                  section_vals_remove_values

   USE qs_environment_types, ONLY: get_qs_env, &
                                   qs_environment_type
   USE qs_subsys_types, ONLY: qs_subsys_get, &
                              qs_subsys_type
   USE cp_units, ONLY: cp_unit_from_cp2k
   USE particle_types, ONLY: particle_type
   USE particle_list_types, ONLY: particle_list_type
   USE qs_force_types, ONLY: qs_force_type
   USE cp_subsys_types, ONLY: cp_subsys_get, cp_subsys_type, &
                              pack_subsys_particles, unpack_subsys_particles
   USE cell_types, ONLY: cell_type, use_perd_none, use_perd_xyz, get_cell
   USE virial_types, ONLY: virial_type
   USE qs_kind_types, ONLY: get_qs_kind, &
                            get_qs_kind_set, &
                            qs_kind_type
   USE cp_subsys_types, ONLY: cp_subsys_get, &
                              cp_subsys_type
   USE message_passing, ONLY: mp_para_env_type, mp_para_env_release
   USE molecule_kind_types, ONLY: fixd_constraint_type, &
                                  get_molecule_kind, &
                                  molecule_kind_type
   USE rel_control_types, ONLY: rel_control_type
   USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: ieee_is_finite
#if defined(__HAS_IEEE_EXCEPTIONS)
   USE ieee_exceptions, ONLY: ieee_all, &
                              ieee_get_halting_mode, &
                              ieee_set_halting_mode
#endif

#include "./base/base_uses.f90"

   IMPLICIT NONE
   PRIVATE
   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'prokyon_control_methods'

   ! Prokyon's message buffers and the maximum length of a line, including the terminating null character
   INTEGER, PARAMETER, PRIVATE :: msg_error = 1, msg_warning = 2, msg_info = 3, msg_line_length = 1024

   PUBLIC :: prokyon_calc_energy, prokyon_calc_energy_force, prokyon_add_structure, prokyon_env_init, &
             prokyon_env_release, prokyon_send_structure, prokyon_reset_ml_steps

! --------------------------------------------------------------------------------------------------

   TYPE, BIND(C) :: prokyon_kernel_status_type
      REAL(C_DOUBLE)                                      :: maxloc = 0.0_dp
      REAL(C_DOUBLE)                                      :: mae = 0.0_dp
      REAL(C_DOUBLE)                                      :: rmse = 0.0_dp
      REAL(C_DOUBLE)                                      :: maxe = 0.0_dp
      REAL(C_DOUBLE)                                      :: rmse_s = -1.0_dp
      REAL(C_DOUBLE)                                      :: delta_p = 0.0_dp
      REAL(C_DOUBLE)                                      :: t_train = 0.0_dp
      REAL(C_DOUBLE)                                      :: t_predict = 0.0_dp
      REAL(C_DOUBLE)                                      :: t_load = 0.0_dp
      REAL(C_DOUBLE)                                      :: memory = 0.0_dp
   END TYPE prokyon_kernel_status_type

   INTERFACE

      !=============================================================
      ! Library and instance lifecycle
      !=============================================================

      FUNCTION prokyon_initialize() &
         RESULT(rc) BIND(C, NAME="prokyon_initialize")
         IMPORT :: C_INT
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_initialize

      FUNCTION prokyon_finalize() &
         RESULT(rc) BIND(C, NAME="prokyon_finalize")
         IMPORT :: C_INT
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_finalize

      FUNCTION prokyon_create_instance(pinstance) &
         RESULT(rc) BIND(C, NAME="prokyon_create_instance")
         IMPORT :: C_INT
         INTEGER(C_INT), INTENT(OUT) :: pinstance
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_create_instance

      FUNCTION prokyon_initialize_instance(instance) &
         RESULT(rc) BIND(C, NAME="prokyon_initialize_instance")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_initialize_instance

      FUNCTION prokyon_destroy_instance(instance) &
         RESULT(rc) BIND(C, NAME="prokyon_destroy_instance")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_destroy_instance

      !=============================================================
      ! General configuration
      !=============================================================

      FUNCTION prokyon_set_max_threads(instance, i) &
         RESULT(rc) BIND(C, NAME="prokyon_set_max_threads")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance, i
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_max_threads

      FUNCTION prokyon_set_max_memory(instance, gib) &
         RESULT(rc) BIND(C, NAME="prokyon_set_max_memory")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance
         REAL(C_DOUBLE), VALUE :: gib
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_max_memory

      FUNCTION prokyon_set_printlevel(instance, i) &
         RESULT(rc) BIND(C, NAME="prokyon_set_printlevel")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance, i
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_printlevel

      FUNCTION prokyon_set_console_color(instance, i) &
         RESULT(rc) BIND(C, NAME="prokyon_set_console_color")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance, i
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_console_color

      FUNCTION prokyon_set_basename(instance, s) &
         RESULT(rc) BIND(C, NAME="prokyon_set_basename")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: s(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_basename

      FUNCTION prokyon_set_logfile_name(instance, s) &
         RESULT(rc) BIND(C, NAME="prokyon_set_logfile_name")
         IMPORT :: C_INT, C_CHAR, C_PTR
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: s(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_logfile_name

      FUNCTION prokyon_set_input_file_name(instance, s) &
         RESULT(rc) BIND(C, NAME="prokyon_set_input_file_name")
         IMPORT :: C_INT, C_CHAR, C_PTR
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: s(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_input_file_name

      FUNCTION prokyon_set_restart_file_name(instance, s) &
         RESULT(rc) BIND(C, NAME="prokyon_set_restart_file_name")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: s(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_restart_file_name

      FUNCTION prokyon_set_restart(instance, do_restart) &
         RESULT(rc) BIND(C, NAME="prokyon_set_restart")
         IMPORT :: C_INT, C_BOOL
         !LOGICAL(C_BOOL), INTENT(IN)     :: do_restart
         INTEGER(C_INT), VALUE :: instance, do_restart
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_restart

      FUNCTION prokyon_set_host_is_cp2k(instance) &
         RESULT(rc) BIND(C, NAME="prokyon_set_host_is_cp2k")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_host_is_cp2k

      FUNCTION prokyon_set_predict_energy(instance, i) &
         RESULT(rc) BIND(C, NAME="prokyon_set_predict_energy")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance, i
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_predict_energy

      FUNCTION prokyon_set_predict_stress_tensor(instance, i) &
         RESULT(rc) BIND(C, NAME="prokyon_set_predict_stress_tensor")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance, i
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_predict_stress_tensor

      FUNCTION prokyon_set_energy_offset(instance, eo) &
         RESULT(rc) BIND(C, NAME="prokyon_set_energy_offset")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance
         REAL(C_DOUBLE), VALUE :: eo
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_energy_offset

      !=============================================================
      ! Atoms, periodicity, and simulation cell
      !=============================================================

      FUNCTION prokyon_set_atom_count(instance, count) &
         RESULT(rc) BIND(C, NAME="prokyon_set_atom_count")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance, count
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_atom_count

      FUNCTION prokyon_set_atom_labels(instance, nlabels, pplabels) &
         RESULT(rc) BIND(C, NAME="prokyon_set_atom_labels")
         IMPORT :: C_INT, C_PTR
         INTEGER(C_INT), VALUE :: instance, nlabels
         TYPE(C_PTR), INTENT(IN) :: pplabels(*)
         !TYPE(C_PTR), DIMENSION(*)    :: pplabels
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_atom_labels

      FUNCTION prokyon_set_periodicity(instance, px, py, pz) &
         RESULT(rc) BIND(C, NAME="prokyon_set_periodicity")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance, px, py, pz
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_periodicity

      FUNCTION prokyon_set_frozen_atoms(instance, nidx, pidx) &
         RESULT(rc) BIND(C, NAME="prokyon_set_frozen_atoms")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance, nidx
         INTEGER(C_INT), INTENT(IN) :: pidx(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_frozen_atoms

      FUNCTION prokyon_set_isolated_atom_energies(instance, nval, pval) &
         RESULT(rc) BIND(C, NAME="prokyon_set_isolated_atom_energies")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance, nval
         REAL(C_DOUBLE), INTENT(IN) :: pval(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_isolated_atom_energies

      FUNCTION prokyon_next_snapshot(instance) &
         RESULT(rc) BIND(C, NAME="prokyon_next_snapshot")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_next_snapshot

      FUNCTION prokyon_preview_snapshot(instance) &
         RESULT(rc) BIND(C, NAME="prokyon_preview_snapshot")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_preview_snapshot

      FUNCTION prokyon_load_snapshot(instance) &
         RESULT(rc) BIND(C, NAME="prokyon_load_snapshot")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_load_snapshot

      FUNCTION prokyon_set_cell_vectors(instance, nval, pval) &
         RESULT(rc) BIND(C, NAME="prokyon_set_cell_vectors")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance, nval
         REAL(C_DOUBLE), INTENT(IN) :: pval(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_cell_vectors

      FUNCTION prokyon_set_cell_ortho(instance, px, py, pz) &
         RESULT(rc) BIND(C, NAME="prokyon_set_cell_ortho")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance
         REAL(C_DOUBLE), VALUE :: px, py, pz
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_cell_ortho

      !=============================================================
      ! Positions, reference data, and predictions
      !=============================================================
      FUNCTION prokyon_set_step_number(instance, step) &
         RESULT(rc) BIND(C, NAME="prokyon_set_step_number")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance, step
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_set_step_number

      FUNCTION prokyon_send_positions(instance, npos, ppos) &
         RESULT(rc) BIND(C, NAME="prokyon_send_positions")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance, npos
         REAL(C_DOUBLE), INTENT(IN) :: ppos(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_send_positions

      FUNCTION prokyon_send_ref_energy(instance, ener) &
         RESULT(rc) BIND(C, NAME="prokyon_send_ref_energy")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance
         REAL(C_DOUBLE), VALUE :: ener
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_send_ref_energy

      FUNCTION prokyon_send_ref_forces(instance, nfrc, pfrc) &
         RESULT(rc) BIND(C, NAME="prokyon_send_ref_forces")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance, nfrc
         REAL(C_DOUBLE), INTENT(IN) :: pfrc(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_send_ref_forces

      FUNCTION prokyon_send_ref_stress_tensor(instance, nstress, pstress) &
         RESULT(rc) BIND(C, NAME="prokyon_send_ref_stress_tensor")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance, nstress
         REAL(C_DOUBLE), INTENT(IN) :: pstress(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_send_ref_stress_tensor

      FUNCTION prokyon_train_on_snapshot(instance) &
         RESULT(rc) BIND(C, NAME="prokyon_train_on_snapshot")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_train_on_snapshot

      FUNCTION prokyon_receive_can_predict(instance, nres) &
         RESULT(rc) BIND(C, NAME="prokyon_receive_can_predict")
         IMPORT :: C_INT, C_BOOL
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT), INTENT(OUT) :: nres
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_receive_can_predict

      FUNCTION prokyon_predict(instance) &
         RESULT(rc) BIND(C, NAME="prokyon_predict")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_predict

      FUNCTION prokyon_receive_predicted_forces(instance, nfrc, pfrc) &
         RESULT(rc) BIND(C, NAME="prokyon_receive_predicted_forces")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance, nfrc
         REAL(C_DOUBLE), INTENT(OUT) :: pfrc(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_receive_predicted_forces

      FUNCTION prokyon_receive_predicted_energy(instance, penergy) &
         RESULT(rc) BIND(C, NAME="prokyon_receive_predicted_energy")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance
         REAL(C_DOUBLE), INTENT(OUT) :: penergy
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_receive_predicted_energy

      FUNCTION prokyon_receive_predicted_stress_tensor(instance, nstrs, pstrs) &
         RESULT(rc) BIND(C, NAME="prokyon_receive_predicted_stress_tensor")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance, nstrs
         REAL(C_DOUBLE), INTENT(OUT) :: pstrs(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_receive_predicted_stress_tensor

      !=============================================================
      ! Model selection and parameters
      !=============================================================

      FUNCTION prokyon_model_select(instance, model) &
         RESULT(rc) BIND(C, NAME="prokyon_model_select")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: model(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_select

      FUNCTION prokyon_model_setparameter_inline(instance, str) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_inline")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: str(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_inline

      FUNCTION prokyon_model_setparameter(instance, parmname) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter

      FUNCTION prokyon_model_setparameter_int(instance, parmname, parmval) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_int")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance, parmval
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_int

      FUNCTION prokyon_model_setparameter_real(instance, parmname, parmval) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_real")
         IMPORT :: C_INT, C_CHAR, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*)
         REAL(C_DOUBLE), VALUE :: parmval
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_real

      FUNCTION prokyon_model_setparameter_string(instance, parmname, parmval) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_string")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*), parmval(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_string

      FUNCTION prokyon_model_setparameter_flag(instance, parmname, parmval) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_flag")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*), parmval(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_flag

      FUNCTION prokyon_model_setparameter_bool(instance, parmname, parmval) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_bool")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance, parmval
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_bool

      FUNCTION prokyon_model_setparameter_intarray( &
         instance, parmname, nentries, parray) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_intarray")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance, nentries
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*)
         INTEGER(C_INT), INTENT(IN) :: parray(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_intarray

      FUNCTION prokyon_model_setparameter_realarray( &
         instance, parmname, nentries, parray) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_realarray")
         IMPORT :: C_INT, C_CHAR, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance, nentries
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*)
         REAL(C_DOUBLE), INTENT(IN) :: parray(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_realarray

      FUNCTION prokyon_model_querystatus_int( &
         instance, parmname, idx, parmval) &
         RESULT(rc) BIND(C, NAME="prokyon_model_querystatus_int")

         IMPORT :: C_INT, C_CHAR

         INTEGER(C_INT), VALUE :: instance, idx
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*)
         INTEGER(C_INT) :: parmval
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_querystatus_int

      FUNCTION prokyon_model_querystatus_real( &
         instance, parmname, idx, parmval) &
         RESULT(rc) BIND(C, NAME="prokyon_model_querystatus_real")

         IMPORT :: C_INT, C_CHAR, C_DOUBLE

         INTEGER(C_INT), VALUE :: instance, idx
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*)
         REAL(C_DOUBLE) :: parmval
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_querystatus_real

      FUNCTION prokyon_model_querystatus_string( &
         instance, parmname, idx, pnbuflen, pbuf) &
         RESULT(rc) BIND(C, NAME="prokyon_model_querystatus_string")

         IMPORT :: C_INT, C_CHAR

         INTEGER(C_INT), VALUE :: instance, idx
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*)
         INTEGER(C_INT) :: pnbuflen
         CHARACTER(KIND=C_CHAR) :: pbuf(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_querystatus_string

      FUNCTION prokyon_model_querystatus_intarray( &
         instance, parmname, idx, pnentries, pdata) &
         RESULT(rc) BIND(C, NAME="prokyon_model_querystatus_intarray")

         IMPORT :: C_INT, C_CHAR

         INTEGER(C_INT), VALUE :: instance, idx
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*)
         INTEGER(C_INT) :: pnentries
         INTEGER(C_INT) :: pdata(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_querystatus_intarray

      FUNCTION prokyon_model_querystatus_stringarray( &
         instance, parmname, idx, pnentries, pnbuflen, pbuf) &
         RESULT(rc) BIND(C, NAME="prokyon_model_querystatus_stringarray")

         IMPORT :: C_INT, C_CHAR, C_PTR

         INTEGER(C_INT), VALUE :: instance, idx
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*)
         INTEGER(C_INT), INTENT(INOUT) :: pnentries
         INTEGER(C_INT), INTENT(IN) :: pnbuflen(*)
         TYPE(C_PTR), INTENT(IN) :: pbuf(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_querystatus_stringarray

      !=============================================================
      ! Block-style model parameters
      !=============================================================

      FUNCTION prokyon_model_setparameter_block_begin(instance, parmname) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_block_begin")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: parmname(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_block_begin

      FUNCTION prokyon_model_setparameter_block_int(instance, val) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_block_int")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance, val
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_block_int

      FUNCTION prokyon_model_setparameter_block_real(instance, val) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_block_real")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance
         REAL(C_DOUBLE), VALUE :: val
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_block_real

      FUNCTION prokyon_model_setparameter_block_string(instance, pVALUE) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_block_string")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: pVALUE(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_block_string

      FUNCTION prokyon_model_setparameter_block_flag(instance, pVALUE) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_block_flag")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         CHARACTER(KIND=C_CHAR), INTENT(IN) :: pVALUE(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_block_flag

      FUNCTION prokyon_model_setparameter_block_bool(instance, val) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_block_bool")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance, val
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_block_bool

      FUNCTION prokyon_model_setparameter_block_intarray( &
         instance, nentries, parray) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_block_intarray")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance, nentries
         INTEGER(C_INT), INTENT(IN) :: parray(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_block_intarray

      FUNCTION prokyon_model_setparameter_block_realarray( &
         instance, nentries, parray) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_block_realarray")
         IMPORT :: C_INT, C_DOUBLE
         INTEGER(C_INT), VALUE :: instance, nentries
         REAL(C_DOUBLE), INTENT(IN) :: parray(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_block_realarray

      FUNCTION prokyon_model_setparameter_block_end(instance) &
         RESULT(rc) BIND(C, NAME="prokyon_model_setparameter_block_end")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_setparameter_block_end

      !=============================================================
      ! Model initialization and status queries
      !=============================================================

      FUNCTION prokyon_model_initialize(instance) &
         RESULT(rc) BIND(C, NAME="prokyon_model_initialize")
         IMPORT :: C_INT
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_model_initialize

      !=============================================================
      ! Banner and buffered messages
      ! pnbuflen: size of pbuf in, length of the line out
      !=============================================================

      FUNCTION prokyon_get_banner_linecount() &
         RESULT(nlines) BIND(C, NAME="prokyon_get_banner_linecount")
         IMPORT :: C_INT
         INTEGER(C_INT) :: nlines
      END FUNCTION prokyon_get_banner_linecount

      FUNCTION prokyon_get_banner_line(idx, pnbuflen, pbuf) &
         RESULT(rc) BIND(C, NAME="prokyon_get_banner_line")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: idx
         INTEGER(C_INT), INTENT(INOUT) :: pnbuflen
         CHARACTER(KIND=C_CHAR), INTENT(OUT) :: pbuf(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_get_banner_line

      FUNCTION prokyon_get_next_output_line_info(instance, pnbuflen, pbuf) &
         RESULT(rc) BIND(C, NAME="prokyon_get_next_output_line_info")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT), INTENT(INOUT) :: pnbuflen
         CHARACTER(KIND=C_CHAR), INTENT(OUT) :: pbuf(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_get_next_output_line_info

      FUNCTION prokyon_get_next_output_line_warning(instance, pnbuflen, pbuf) &
         RESULT(rc) BIND(C, NAME="prokyon_get_next_output_line_warning")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT), INTENT(INOUT) :: pnbuflen
         CHARACTER(KIND=C_CHAR), INTENT(OUT) :: pbuf(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_get_next_output_line_warning

      FUNCTION prokyon_get_next_output_line_error(instance, pnbuflen, pbuf) &
         RESULT(rc) BIND(C, NAME="prokyon_get_next_output_line_error")
         IMPORT :: C_INT, C_CHAR
         INTEGER(C_INT), VALUE :: instance
         INTEGER(C_INT), INTENT(INOUT) :: pnbuflen
         CHARACTER(KIND=C_CHAR), INTENT(OUT) :: pbuf(*)
         INTEGER(C_INT) :: rc
      END FUNCTION prokyon_get_next_output_line_error

   END INTERFACE

! --------------------------------------------------------------------------------------------------

CONTAINS

! **************************************************************************************************
!> \brief Set up Prokyon from the input section OTF_MLFF: start an instance, pass the system and the
!>        model parameters, and initialize the model
!> \param prokyon_env the Prokyon environment, allocated here
!> \param qs_env the Quickstep environment
!> \param mlff_section the input section OTF_MLFF
!> \param para_env the parallel environment, only its source rank calls Prokyon
!> \param run_type_id the run type, some are not supported
!> \param root_section the whole input
!> \author Hossam Elgabarty
! **************************************************************************************************
   SUBROUTINE prokyon_env_init(prokyon_env, qs_env, mlff_section, para_env, run_type_id, root_section)
      TYPE(prokyon_env_type), POINTER                    :: prokyon_env
      TYPE(qs_environment_type), INTENT(IN), POINTER     :: qs_env
      TYPE(section_vals_type), INTENT(IN), POINTER       :: mlff_section
      TYPE(mp_para_env_type), POINTER                    :: para_env
      INTEGER, INTENT(IN)                                :: run_type_id
      TYPE(section_vals_type), INTENT(IN), POINTER       :: root_section

#if defined(__PROKYON)
      INTEGER                                                :: natoms, iatom, i, output_unit, &
                                                                ikind, optimizer_id, pk_instance, pk_success
      CHARACTER(LEN=6, KIND=C_CHAR), ALLOCATABLE, TARGET :: names(:)
      TYPE(C_PTR), DIMENSION(:), ALLOCATABLE             :: c_names
      TYPE(qs_subsys_type), POINTER                      :: subsys
      TYPE(cp_subsys_type), POINTER                      :: cp_subsys
      TYPE(cell_type), POINTER                           :: cell
      REAL(dp)                                           :: e_offset, max_memory
      CHARACTER(LEN=2)                                   :: element_symbol
      TYPE(particle_list_type), POINTER                  :: particles
      TYPE(virial_type), POINTER                         :: virial
      LOGICAL                                                :: atomic_e_converged, send_energy_offset, &
                                                                keyword_explicit, ghost, floating, file_found
      INTEGER(C_INT)                                     :: do_restart_c = 0_C_INT
      INTEGER(C_INT)                                     :: n_frames
      INTEGER, DIMENSION(3)                              :: periodic
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: e_atom_ref
      TYPE(cp_logger_type), POINTER                      :: logger
      CHARACTER(LEN=default_path_length)                     :: pk_log_file, &
                                                                pk_input_file, &
                                                                pk_restart_file, &
                                                                cp_project_name
      CHARACTER(KIND=C_CHAR), ALLOCATABLE, TARGET        :: c_str(:)
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
#if defined(__HAS_IEEE_EXCEPTIONS)
      LOGICAL, DIMENSION(5)                              :: halt
#endif

!   ------------------------------------------------------------------------

      NULLIFY (prokyon_env, particles, subsys, cp_subsys, cell)

      logger => cp_get_default_logger()
      output_unit = cp_logger_get_default_io_unit(logger)

      SELECT CASE (run_type_id)
      CASE (do_band, pint_run, vib_anal)
         ! These run types create a second force environment, but Prokyon can only be initialized once.
         ! Stop here, because later the message would only be in the output file of the replica.
         CALL cp_abort(__LOCATION__, "OTF_MLFF does not support RUN_TYPE BAND, PINT and"// &
                       " VIBRATIONAL_ANALYSIS, because they need more than one force environment.")
      CASE (ehrenfest, real_time_propagation, mtlr_run)
         CALL cp_abort(__LOCATION__, "OTF_MLFF does not support RUN_TYPE EHRENFEST_DYN,"// &
                       " RT_PROPAGATION and MTLR, because they need the wavefunctions, which Prokyon"// &
                       " does not predict.")
      END SELECT

      CALL prokyon_print_banner()

      IF (output_unit > 0) THEN
         WRITE (output_unit, '(T2,A)') &
            'PROKYON| Setting up on-the-fly machine learning with Prokyon'
      END IF

      ALLOCATE (prokyon_env)

      !-----------------------------------------------------------------------
      ! Get sybsys-related data
      !-----------------------------------------------------------------------

      CALL get_qs_env(qs_env=qs_env, subsys=subsys, cp_subsys=cp_subsys, cell=cell, natom=natoms, &
                      atomic_kind_set=atomic_kind_set, qs_kind_set=qs_kind_set)
      CALL qs_subsys_get(subsys, particles=particles, virial=virial)
      CALL get_cell(cell=cell, periodic=periodic)

      ! Prokyon would treat them as real atoms
      DO ikind = 1, SIZE(qs_kind_set)
         CALL get_qs_kind(qs_kind_set(ikind), ghost=ghost, floating=floating)
         IF (ghost .OR. floating) THEN
            CALL cp_abort(__LOCATION__, "OTF_MLFF does not support ghost or floating atoms (kind "// &
                          TRIM(qs_kind_set(ikind)%name)//").")
         END IF
      END DO

      prokyon_env%para_env => para_env
      CALL prokyon_env%para_env%retain()
      prokyon_env%pk_instance = -1

      prokyon_env%particles => particles
      prokyon_env%n_atoms = natoms

      prokyon_env%rscale = cp_unit_from_cp2k(1.0_dp, "angstrom")

      ALLOCATE (prokyon_env%coords(3*natoms))
      ALLOCATE (prokyon_env%forces(3*natoms))
      ALLOCATE (prokyon_env%uncertainty(3*natoms))

      prokyon_env%stress_tensor(:, :) = 0.0_dp

      prokyon_env%rscale = cp_unit_from_cp2k(1.0_dp, "angstrom")
      prokyon_env%fscale = cp_unit_from_cp2k(1.0_dp, "kjmol*angstrom^-1")
      prokyon_env%sscale = cp_unit_from_cp2k(1.0_dp, "kjmol*angstrom^-3")

      prokyon_env%n_species = 0

      !TODO: for QMMM use the particle list from qmmm_env%qs_env
      ALLOCATE (names(natoms))
      ALLOCATE (c_names(natoms))

      DO iatom = 1, natoms
         CALL get_atomic_kind(atomic_kind=prokyon_env%particles%els(iatom)%atomic_kind, &
                              element_symbol=element_symbol)
         names(iatom) = TRIM(element_symbol)//C_NULL_CHAR
         c_names(iatom) = C_LOC(names(iatom))
      END DO

      !-----------------------------------------------------------------------
      ! Parse input: CP2K internal parameters
      !-----------------------------------------------------------------------

      CALL section_vals_val_get(mlff_section, "PURGE_WFN_HISTORY", i_val=prokyon_env%wf_memory)

      !CALL section_vals_val_get(mlff_section, "USE_QS_KIND", l_val=prokyon_env%use_qs_kind)

      !-----------------------------------------------------------------------
      ! Parse input: Parameters to be (shared with / passed to) Prokyon
      !              before model initialization
      !-----------------------------------------------------------------------

      CALL section_vals_val_get(mlff_section, "TRAIN", l_val=prokyon_env%do_training)

      CALL section_vals_val_get(mlff_section, "PREDICT_STRESS", &
                                l_val=prokyon_env%do_stress)

      IF (prokyon_env%do_stress) THEN
         IF (virial%pv_numer .OR. .NOT. virial%pv_availability) THEN
            CALL cp_abort(__LOCATION__, "To predict the stress tensor with Prokyon, "// &
                          "STRESS_TENSOR ANALYTICAL is required.")
         END IF
      ELSE IF (virial%pv_availability .AND. .NOT. virial%pv_numer) THEN
         ! ML steps would leave the virial at zero. The numerical stress is calculated from energies.
         CALL cp_abort(__LOCATION__, "STRESS_TENSOR ANALYTICAL with OTF_MLFF requires "// &
                       "PREDICT_STRESS, otherwise the stress tensor is zero in all ML steps.")
      END IF

      !-----------------------------------------------------------------------
      ! Calculate the energies of the isolated atoms and their sum
      !-----------------------------------------------------------------------

      CALL section_vals_val_get(mlff_section, "PREDICT_ENERGY", &
                                l_val=prokyon_env%do_energy)

      IF (.NOT. prokyon_env%do_energy) THEN
         IF (virial%pv_numer) THEN
            CALL cp_abort(__LOCATION__, "STRESS_TENSOR NUMERICAL with OTF_MLFF requires PREDICT_ENERGY.")
         END IF
         ! Only the first two run types have an optimizer
         optimizer_id = default_fire_method_id
         SELECT CASE (run_type_id)
         CASE (geo_opt_run)
            CALL section_vals_val_get(root_section, "MOTION%GEO_OPT%OPTIMIZER", i_val=optimizer_id)
         CASE (cell_opt_run)
            CALL section_vals_val_get(root_section, "MOTION%CELL_OPT%OPTIMIZER", i_val=optimizer_id)
         CASE (debug_run, mon_car_run)
            CALL cp_abort(__LOCATION__, "RUN_TYPE DEBUG and MC with OTF_MLFF require PREDICT_ENERGY.")
         END SELECT
         IF (optimizer_id /= default_fire_method_id .AND. optimizer_id /= default_fire2_method_id) THEN
            CALL cp_abort(__LOCATION__, "PREDICT_ENERGY F is only possible with the optimizers"// &
                          " FIRE and FIRE2, because the others need the energy.")
         END IF
      END IF

      CALL section_vals_val_get(mlff_section, "ENERGY_OFFSET", l_val=send_energy_offset)

      e_offset = 0.0_dp

      IF (prokyon_env%do_energy) THEN

         CALL compute_element_atomic_energies( &
            qs_env=qs_env, &
            atomic_energies=e_atom_ref, &
            e_offset=e_offset, &
            iunit=output_unit, &
            converged=atomic_e_converged)

         IF (atomic_e_converged) THEN
            e_offset = e_offset*cp_unit_from_cp2k(1.0_dp, "kjmol")
         ELSE IF (send_energy_offset) THEN
            CALL cp_warn(__LOCATION__, "ENERGY_OFFSET is ignored, because the energies of the"// &
                         " isolated atoms are not available.")
         END IF

      END IF

      !-----------------------------------------------------------------------
      ! Initialize a Prokyon instance
      !-----------------------------------------------------------------------

      !WARNING: PK_SUCCESS is a defined parameter in Prokyon
      !here we are assuming it is defined as zero.

      IF (para_env%is_source()) THEN

         ! Prokyon's messages can only be fetched after prokyon_initialize_instance
         pk_success = prokyon_initialize()
         CALL prokyon_check(pk_success, __LOCATION__, "Failed to initialize Prokyon.")

         pk_success = prokyon_create_instance(pk_instance)
         CALL prokyon_check(pk_success, __LOCATION__, "Failed to create a new Prokyon instance.")
         prokyon_env%pk_instance = pk_instance

         pk_success = prokyon_set_host_is_cp2k(pk_instance)
         CALL prokyon_check(pk_success, __LOCATION__, "Failed to set CP2K as Prokyon host.")

         ! The user has to choose the number of threads, because the cores available to Prokyon
         ! cannot be derived from the number of MPI ranks (several nodes, core binding)
         CALL section_vals_val_get(mlff_section, "MAX_THREADS", i_val=prokyon_env%max_threads, &
                                   explicit=keyword_explicit)
         IF (.NOT. keyword_explicit) THEN
            CALL cp_warn(__LOCATION__, "MAX_THREADS is not set: Prokyon uses only 1 thread, which"// &
                         " can be slow. max_threads in the Prokyon input file is ignored.")
         END IF
         pk_success = prokyon_set_max_threads(pk_instance, prokyon_env%max_threads)
         CALL prokyon_check(pk_success, __LOCATION__, 'Failed to set "max_threads" in Prokyon.')

         CALL section_vals_val_get(mlff_section, "MAX_MEMORY", explicit=keyword_explicit)
         IF (keyword_explicit) THEN
            CALL section_vals_val_get(mlff_section, "MAX_MEMORY", r_val=max_memory)
            IF (max_memory < 0.0_dp) CALL cp_abort(__LOCATION__, "MAX_MEMORY must not be negative.")
            pk_success = prokyon_set_max_memory(pk_instance, REAL(max_memory, C_DOUBLE))
            CALL prokyon_check(pk_success, __LOCATION__, 'Failed to set "max_memory" in Prokyon.')
         END IF

         pk_success = prokyon_set_printlevel(pk_instance, logger%iter_info%print_level)
         CALL prokyon_check(pk_success, __LOCATION__, "Failed to set print level in Prokyon.")

         cp_project_name = TRIM(logger%iter_info%project_name)//C_NULL_CHAR
         ALLOCATE (c_str(LEN(cp_project_name)))
         DO i = 1, LEN(cp_project_name)
            c_str(i) = cp_project_name(i:i)
         END DO
         pk_success = prokyon_set_basename(pk_instance, c_str)
         DEALLOCATE (c_str)
         CALL prokyon_check(pk_success, __LOCATION__, "Failed to set file basename in Prokyon.")

         CALL section_vals_val_get(mlff_section, "OUTPUT_FILE", c_val=pk_log_file)
         IF (pk_log_file == "") THEN
            pk_log_file = TRIM(logger%iter_info%project_name)//"-prokyon.log"//C_NULL_CHAR
         ELSE
            pk_log_file = TRIM(pk_log_file)//C_NULL_CHAR
         END IF
         ALLOCATE (c_str(LEN(pk_log_file)))
         DO i = 1, LEN(pk_log_file)
            c_str(i) = pk_log_file(i:i)
         END DO
         pk_success = prokyon_set_logfile_name(pk_instance, c_str)
         DEALLOCATE (c_str)
         CALL prokyon_check(pk_success, __LOCATION__, "Failed to set logfile name in Prokyon.")

         CALL section_vals_val_get(mlff_section, "INPUT_FILE", c_val=pk_input_file)
         IF (pk_input_file /= "") THEN
            ! Prokyon would only print a warning and use its default model
            INQUIRE (FILE=TRIM(pk_input_file), EXIST=file_found)
            IF (.NOT. file_found) CALL cp_abort(__LOCATION__, "The Prokyon input file """// &
                                                TRIM(pk_input_file)//""" does not exist.")
            pk_input_file = TRIM(pk_input_file)//C_NULL_CHAR
            ALLOCATE (c_str(LEN(pk_input_file)))
            DO i = 1, LEN(pk_input_file)
               c_str(i) = pk_input_file(i:i)
            END DO
            pk_success = prokyon_set_input_file_name(pk_instance, c_str)
            DEALLOCATE (c_str)
            CALL prokyon_check(pk_success, __LOCATION__, "Failed to set input file name in Prokyon.")
         END IF

         CALL section_vals_val_get(mlff_section, "RESTART", l_val=prokyon_env%restart, &
                                   explicit=keyword_explicit)
         CALL section_vals_val_get(mlff_section, "RESTART_FILE", c_val=pk_restart_file)
         ! Without training, the model can only come from a restart file
         IF (.NOT. prokyon_env%do_training) prokyon_env%restart = .TRUE.

         do_restart_c = 0_C_INT
         IF (prokyon_env%restart) do_restart_c = 1_C_INT

         ! If RESTART is not set, the Prokyon input file decides
         IF (prokyon_env%restart .OR. keyword_explicit) THEN
            pk_success = prokyon_set_restart(pk_instance, do_restart_c)
            CALL prokyon_check(pk_success, __LOCATION__, "Failed to set restart in Prokyon.")
         END IF

         IF (pk_restart_file /= "") THEN
            pk_restart_file = TRIM(pk_restart_file)//C_NULL_CHAR
            ALLOCATE (c_str(LEN(pk_restart_file)))
            DO i = 1, LEN(pk_restart_file)
               c_str(i) = pk_restart_file(i:i)
            END DO
            pk_success = prokyon_set_restart_file_name(pk_instance, c_str)
            DEALLOCATE (c_str)
            CALL prokyon_check(pk_success, __LOCATION__, "Failed to set restart file name in Prokyon.")
         END IF

         ! Prokyon tests here whether log(-1) and 1/0 are detected as not finite.
         ! Therefore, we disable the floating point traps of debug builds temporarily.
#if defined(__HAS_IEEE_EXCEPTIONS)
         CALL ieee_get_halting_mode(IEEE_ALL, halt)
         CALL ieee_set_halting_mode(IEEE_ALL, .FALSE.)
#endif
         pk_success = prokyon_initialize_instance(pk_instance)
#if defined(__HAS_IEEE_EXCEPTIONS)
         CALL ieee_set_halting_mode(IEEE_ALL, halt)
#endif
         CALL prokyon_check(pk_success, __LOCATION__, "Failed to initialize the Prokyon instance.")
         CALL prokyon_fetch_messages(pk_instance)

         !-----------------------------------------------------------------------
         ! Create model
         !-----------------------------------------------------------------------

         IF (output_unit > 0) THEN
            WRITE (output_unit, '(/,T2,A)') &
               'PROKYON| Initializing the model in Prokyon...'
         END IF

         pk_success = prokyon_set_atom_count(pk_instance, prokyon_env%n_atoms)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to set the atom count in Prokyon.", pk_instance)

         pk_success = prokyon_set_atom_labels(pk_instance, &
                                              prokyon_env%n_atoms, c_names)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to send atom labels to Prokyon.", pk_instance)

         pk_success = prokyon_set_periodicity(pk_instance, periodic(1), &
                                              periodic(2), periodic(3))
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to set Prokyon periodic boundary conditions.", pk_instance)

         CALL prokyon_send_frozen_atoms(pk_instance, subsys, natoms)

         IF (prokyon_env%do_energy .AND. atomic_e_converged) THEN
            CALL prokyon_send_isolated_atom_energies(pk_instance, particles, e_atom_ref)
         END IF

         pk_success = prokyon_model_select(pk_instance, C_CHAR_"xflare"//C_NULL_CHAR)
         CALL prokyon_check(pk_success, __LOCATION__, "Failed to set Prokyon model type.", pk_instance)

         ! Always sent, because energy prediction is switched on by default in Prokyon
         IF (prokyon_env%do_energy) THEN
            pk_success = prokyon_set_predict_energy(pk_instance, 1_C_INT)
         ELSE
            pk_success = prokyon_set_predict_energy(pk_instance, 0_C_INT)
            CALL cp_warn(__LOCATION__, "PREDICT_ENERGY is off: The energy is set to zero in"// &
                         " steps predicted by Prokyon.")
         END IF
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to set predict_energy in Prokyon.", pk_instance)

         IF (prokyon_env%do_energy .AND. atomic_e_converged .AND. send_energy_offset) THEN
            pk_success = prokyon_set_energy_offset( &
                         pk_instance, REAL(e_offset, C_DOUBLE))
            CALL prokyon_check(pk_success, __LOCATION__, &
                               "Failed to set Prokyon atomic energy offset.", pk_instance)
         END IF

         IF (prokyon_env%do_stress) THEN
            pk_success = prokyon_set_predict_stress_tensor(pk_instance, 1_C_INT)
            CALL prokyon_check(pk_success, __LOCATION__, &
                               "Failed to switch on the stress prediction in Prokyon.", pk_instance)
         END IF

         !-----------------------------------------------------------------------
         ! Parse input: Parameters to be (shared with / passed to) Prokyon
         !              after instance initialization
         !-----------------------------------------------------------------------

         ! If TRAIN is not set, the Prokyon input file decides
         CALL section_vals_val_get(mlff_section, "TRAIN", explicit=keyword_explicit)
         IF (keyword_explicit) THEN
            pk_success = prokyon_model_setparameter_bool(pk_instance, &
                                                         C_CHAR_"train"//C_NULL_CHAR, &
                                                         MERGE(1_C_INT, 0_C_INT, prokyon_env%do_training))
            CALL prokyon_check(pk_success, __LOCATION__, &
                               "Failed to switch the training on or off in Prokyon.", pk_instance)
         END IF

         CALL prokyon_set_param_int(pk_instance, mlff_section, "REF_INITIAL")

         CALL prokyon_set_param_intarray(pk_instance, mlff_section, "OPTIMIZE_HYPS")

         CALL prokyon_set_param_bool(pk_instance, mlff_section, "ZBL_REPULSION")

         CALL prokyon_set_param_real(pk_instance, mlff_section, "NOISE_E", &
                                     cp_unit_from_cp2k(1.0_dp, "kjmol"))

         CALL prokyon_set_param_real(pk_instance, mlff_section, "NOISE_F", &
                                     cp_unit_from_cp2k(1.0_dp, "kjmol*angstrom^-1"))

         CALL prokyon_set_param_real(pk_instance, mlff_section, "NOISE_S", &
                                     cp_unit_from_cp2k(1.0_dp, "kjmol*angstrom^-3"))

         CALL prokyon_set_param_int(pk_instance, mlff_section, "FRAME_CAP")

         CALL prokyon_set_param_int(pk_instance, mlff_section, "FRAME_BUFFER")

         CALL prokyon_set_param_real(pk_instance, mlff_section, "REF_THRESH", &
                                     cp_unit_from_cp2k(1.0_dp, "kjmol*angstrom^-1"))

         CALL prokyon_set_param_int(pk_instance, mlff_section, "HIGH_ERR_NENVS")

         CALL prokyon_set_param_real(pk_instance, mlff_section, "HIGH_ERR_THRESH", &
                                     cp_unit_from_cp2k(1.0_dp, "kjmol*angstrom^-1"))

         CALL prokyon_set_param_int(pk_instance, mlff_section, "REF_INTERVAL")

         CALL prokyon_set_param_real(pk_instance, mlff_section, "REF_EXPONENT")

         CALL prokyon_set_param_int(pk_instance, mlff_section, "REF_HISTORY")

         !-----------------------------------------------------------------------
         ! Kernel Setup
         !-----------------------------------------------------------------------

         CALL prokyon_send_kernels(pk_instance, mlff_section)

         ! Prokyon shortens the tabulated bond lengths of the ZBL repulsion if bonds in the first structure are shorter
         pk_success = prokyon_preview_snapshot(pk_instance)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to start the preview snapshot in Prokyon.", pk_instance)
         CALL prokyon_send_geometry(prokyon_env, cp_subsys)

         pk_success = prokyon_model_initialize(pk_instance)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to initialize the Prokyon model.", pk_instance)

         pk_success = prokyon_model_querystatus_int(pk_instance, &
                                                    C_CHAR_"Kernel_Count"//C_NULL_CHAR, 1_C_INT, prokyon_env%n_kernels)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to query the kernel count from Prokyon.", pk_instance)

         CALL prokyon_query_species(prokyon_env)

         ! A restarted model already has training data. The Prokyon input file can also request the restart.
         pk_success = prokyon_model_querystatus_int(pk_instance, &
                                                    C_CHAR_"Frame_Count"//C_NULL_CHAR, 1_C_INT, n_frames)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to query the number of training structures from Prokyon.", pk_instance)
         prokyon_env%is_trained = (n_frames > 0_C_INT)

         CALL prokyon_fetch_messages(pk_instance)

         IF (output_unit > 0) THEN
            WRITE (output_unit, '(T2,A/)') &
               'PROKYON| Successfully initialized and waiting for trajectory data...'
         END IF

      END IF

      !-----------------------------------------------------------------------
      ! Clean up
      !-----------------------------------------------------------------------
      IF (ALLOCATED(c_names)) DEALLOCATE (c_names)
      IF (ALLOCATED(names)) DEALLOCATE (names)
#else
      CPABORT("CP2K was compiled without the Prokyon library.")
      MARK_USED(prokyon_env)
      MARK_USED(qs_env)
      MARK_USED(mlff_section)
      MARK_USED(para_env)
      MARK_USED(run_type_id)
      MARK_USED(root_section)
#endif

   END SUBROUTINE prokyon_env_init

! **************************************************************************************************
!> \brief Send the current cell, positions and step number to Prokyon and load them into the model
!> \param prokyon_env the Prokyon environment
!> \param subsys the current structure
!> \author Hossam Elgabarty
! **************************************************************************************************
   SUBROUTINE prokyon_send_structure(prokyon_env, subsys)
      TYPE(prokyon_env_type), POINTER                    :: prokyon_env
      TYPE(cp_subsys_type), POINTER                      :: subsys

#if defined(__PROKYON)
      INTEGER                                            :: md_level, pk_success
      TYPE(cp_logger_type), POINTER                      :: logger

!   ------------------------------------------------------------------------

      IF (.NOT. prokyon_env%para_env%is_source()) RETURN

      logger => cp_get_default_logger()

      pk_success = prokyon_next_snapshot(prokyon_env%pk_instance)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to send next_snapshot to Prokyon.", prokyon_env%pk_instance)

      CALL prokyon_send_geometry(prokyon_env, subsys)

      ! The step number is only known in MD, otherwise Prokyon counts the steps itself. qs_env%sim_step is
      ! not used, because it is still 0 for the first structure of a continued run and with METHOD MIXED.
      md_level = cp_get_iter_level_by_name(logger%iter_info, "MD")
      IF (md_level > 0) THEN
         CALL cp_get_iter_nr(logger%iter_info, rlevel=md_level, iter_nr=prokyon_env%md_step)
         pk_success = prokyon_set_step_number(prokyon_env%pk_instance, prokyon_env%md_step)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to send step number to Prokyon.", prokyon_env%pk_instance)
      END IF

      pk_success = prokyon_load_snapshot(prokyon_env%pk_instance)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to load snapshot in Prokyon.", prokyon_env%pk_instance)
#else
      CPABORT("CP2K was compiled without the Prokyon library.")
      MARK_USED(prokyon_env)
      MARK_USED(subsys)
#endif

   END SUBROUTINE prokyon_send_structure

! **************************************************************************************************
!> \brief Ask Prokyon to predict the forces and (optionally) the energy and the stress tensor of the
!>        loaded structure. Prokyon can always refuse, for example if the uncertainty is too high.
!> \param prokyon_env the Prokyon environment
!> \param subsys receives the predicted forces and virial
!> \param mlff_energy the predicted energy [Ha], 0 without a prediction
!> \param use_prokyon_forces whether Prokyon predicted the structure
!> \author Hossam Elgabarty
! **************************************************************************************************
   SUBROUTINE prokyon_calc_energy_force(prokyon_env, subsys, mlff_energy, use_prokyon_forces)
      TYPE(prokyon_env_type), POINTER                    :: prokyon_env
      TYPE(cp_subsys_type), POINTER                      :: subsys
      REAL(C_DOUBLE), INTENT(INOUT)                      :: mlff_energy
      LOGICAL, INTENT(OUT)                               :: use_prokyon_forces

#if defined(__PROKYON)
      TYPE(particle_list_type), POINTER                  :: particles
      INTEGER(C_INT)                                     :: pk_can_predict
      INTEGER                                            :: output_unit, pk_success
      TYPE(cell_type), POINTER                           :: cell
      TYPE(virial_type), POINTER                         :: virial
      TYPE(cp_logger_type), POINTER                      :: logger
      REAL(C_DOUBLE), DIMENSION(:), POINTER              :: pk_stress

!   ------------------------------------------------------------------------

      NULLIFY (particles, virial, cell, pk_stress)

      logger => cp_get_default_logger()
      output_unit = cp_logger_get_default_io_unit(logger)

      use_prokyon_forces = .FALSE.
      pk_can_predict = 0_C_INT
      mlff_energy = 0.0_dp

      IF (prokyon_env%para_env%is_source()) THEN

         pk_success = prokyon_receive_can_predict(prokyon_env%pk_instance, pk_can_predict)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            'Failed to receive "can_predict" signal from Prokyon.', prokyon_env%pk_instance)

         IF (pk_can_predict == 1_C_INT) THEN

            use_prokyon_forces = .TRUE.

            pk_success = prokyon_predict(prokyon_env%pk_instance)
            CALL prokyon_check(pk_success, __LOCATION__, &
                               "Failed to send predict command to Prokyon.", prokyon_env%pk_instance)

            pk_success = prokyon_receive_predicted_forces(prokyon_env%pk_instance, &
                                                          prokyon_env%particles%n_els*3, &
                                                          prokyon_env%forces)
            CALL prokyon_check(pk_success, __LOCATION__, &
                               "Failed to receive predicted forces from Prokyon.", prokyon_env%pk_instance)

            IF (prokyon_env%do_energy) THEN
               pk_success = prokyon_receive_predicted_energy(prokyon_env%pk_instance, mlff_energy)
               CALL prokyon_check(pk_success, __LOCATION__, &
                                  "Failed to receive predicted energy from Prokyon.", prokyon_env%pk_instance)
               mlff_energy = mlff_energy/cp_unit_from_cp2k(1.0_dp, "kjmol")
            END IF

            IF (prokyon_env%do_stress) THEN
               ALLOCATE (pk_stress(9))
               pk_stress(:) = 0.0_C_DOUBLE

               pk_success = prokyon_receive_predicted_stress_tensor(prokyon_env%pk_instance, &
                                                                    9_C_INT, pk_stress)
               CALL prokyon_check(pk_success, __LOCATION__, &
                                  "Failed to receive predicted stress tensor from Prokyon.", &
                                  prokyon_env%pk_instance)

               pk_stress(:) = pk_stress(:)/prokyon_env%sscale

               prokyon_env%stress_tensor = TRANSPOSE(RESHAPE(pk_stress, [3, 3]))

               IF (ASSOCIATED(pk_stress)) DEALLOCATE (pk_stress)
            END IF

         END IF

         CALL prokyon_fetch_messages(prokyon_env%pk_instance)

         ! A model without training data cannot predict and has nothing to report
         IF (use_prokyon_forces .OR. prokyon_env%is_trained) THEN
            CALL prokyon_print_status(prokyon_env, train=.FALSE., can_predict=use_prokyon_forces)
         END IF

      END IF

      CALL prokyon_env%para_env%bcast(use_prokyon_forces)
      IF (use_prokyon_forces) THEN
         CALL prokyon_env%para_env%bcast(prokyon_env%forces)
         CALL prokyon_env%para_env%bcast(mlff_energy)
         IF (prokyon_env%do_stress) THEN
            CALL prokyon_env%para_env%bcast(prokyon_env%stress_tensor)
            CALL cp_subsys_get(subsys, virial=virial)
            IF (virial%pv_availability) THEN
               !zero_virial(virial, reset=.TRUE.)
               cell => subsys%cell
               virial%pv_virial(:, :) = prokyon_env%stress_tensor(:, :)*cell%deth
            END IF
         END IF
         CALL unpack_subsys_particles(subsys=subsys, f=prokyon_env%forces, &
                                      fscale=1.0_dp/prokyon_env%fscale)
         prokyon_env%n_ml_steps = prokyon_env%n_ml_steps + 1
      END IF

      prokyon_env%use_prokyon_forces = use_prokyon_forces
#else
      CPABORT("CP2K was compiled without the Prokyon library.")
      use_prokyon_forces = .FALSE.
      MARK_USED(prokyon_env)
      MARK_USED(subsys)
      MARK_USED(mlff_energy)
#endif

   END SUBROUTINE prokyon_calc_energy_force

! **************************************************************************************************
!> \brief Predict only the energy, for example in a line search or for the numerical stress tensor. The
!>        energy has to belong to the same potential as the last forces. Therefore Prokyon is not asked
!>        for a decision, which would also change the state of the training.
!> \param prokyon_env the Prokyon environment
!> \param subsys the current structure
!> \param mlff_energy the predicted energy [Ha], 0 without a prediction
!> \param use_prokyon whether to use this energy, otherwise it has to be calculated with QS
! **************************************************************************************************
   SUBROUTINE prokyon_calc_energy(prokyon_env, subsys, mlff_energy, use_prokyon)
      TYPE(prokyon_env_type), POINTER                    :: prokyon_env
      TYPE(cp_subsys_type), POINTER                      :: subsys
      REAL(C_DOUBLE), INTENT(OUT)                        :: mlff_energy
      LOGICAL, INTENT(OUT)                               :: use_prokyon

#if defined(__PROKYON)
      INTEGER                                            :: pk_success

      mlff_energy = 0.0_dp
      ! QS is never used without training. The energy is then 0 if the model does not predict it.
      use_prokyon = .NOT. prokyon_env%do_training .OR. &
                    (prokyon_env%do_energy .AND. prokyon_env%use_prokyon_forces)
      IF (.NOT. (use_prokyon .AND. prokyon_env%do_energy)) RETURN

      CALL prokyon_send_structure(prokyon_env, subsys)

      IF (prokyon_env%para_env%is_source()) THEN
         pk_success = prokyon_predict(prokyon_env%pk_instance)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to send predict command to Prokyon.", prokyon_env%pk_instance)
         pk_success = prokyon_receive_predicted_energy(prokyon_env%pk_instance, mlff_energy)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to receive predicted energy from Prokyon.", prokyon_env%pk_instance)
         mlff_energy = mlff_energy/cp_unit_from_cp2k(1.0_dp, "kjmol")
         CALL prokyon_fetch_messages(prokyon_env%pk_instance)
      END IF

      CALL prokyon_env%para_env%bcast(mlff_energy)
#else
      CPABORT("CP2K was compiled without the Prokyon library.")
      mlff_energy = 0.0_dp
      use_prokyon = .FALSE.
      MARK_USED(prokyon_env)
      MARK_USED(subsys)
#endif

   END SUBROUTINE prokyon_calc_energy

! **************************************************************************************************
!> \brief Start counting the ML steps again, to be called before every QS calculation
!> \param prokyon_env the Prokyon environment, not associated without Prokyon
!> \param purge_history whether the wavefunction history is outdated, because PURGE_WFN_HISTORY or more
!>        steps were predicted by Prokyon since the last QS calculation
! **************************************************************************************************
   SUBROUTINE prokyon_reset_ml_steps(prokyon_env, purge_history)
      TYPE(prokyon_env_type), POINTER                    :: prokyon_env
      LOGICAL, INTENT(OUT)                               :: purge_history

      purge_history = .FALSE.
      IF (.NOT. ASSOCIATED(prokyon_env)) RETURN

      purge_history = prokyon_env%n_ml_steps > 0 .AND. &
                      prokyon_env%n_ml_steps >= prokyon_env%wf_memory
      prokyon_env%n_ml_steps = 0

   END SUBROUTINE prokyon_reset_ml_steps

! **************************************************************************************************
!> \brief Send the reference forces, energy and stress tensor of the loaded structure to Prokyon and
!>        train the model on them
!> \param prokyon_env the Prokyon environment
!> \param subsys contains the reference forces and virial
!> \param cp_energy the reference energy [Ha]
!> \author Hossam Elgabarty
! **************************************************************************************************
   SUBROUTINE prokyon_add_structure(prokyon_env, subsys, cp_energy)
      TYPE(prokyon_env_type), POINTER                    :: prokyon_env
      TYPE(cp_subsys_type), POINTER                      :: subsys
      REAL(KIND=dp), OPTIONAL, INTENT(IN)                :: cp_energy

#if defined(__PROKYON)
      INTEGER                                            :: pk_success
      TYPE(particle_list_type), POINTER                  :: particles
      TYPE(virial_type), POINTER                         :: virial
      TYPE(cell_type), POINTER                           :: cell
      !TYPE(prokyon_kernel_status_type), TARGET            :: kernel_status
      TYPE(cp_logger_type), POINTER                      :: logger

!   ------------------------------------------------------------------------

      IF (.NOT. prokyon_env%para_env%is_source()) RETURN

      NULLIFY (virial, particles, logger)

      particles => prokyon_env%particles

      CALL pack_subsys_particles(subsys=subsys, f=prokyon_env%forces)
      prokyon_env%forces(:) = prokyon_env%fscale*prokyon_env%forces(:)

      pk_success = prokyon_send_ref_forces(prokyon_env%pk_instance, &
                                           particles%n_els*3, prokyon_env%forces)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to send reference forces to Prokyon.", prokyon_env%pk_instance)

      IF (PRESENT(cp_energy)) THEN
         pk_success = prokyon_send_ref_energy(prokyon_env%pk_instance, &
                                              cp_unit_from_cp2k(cp_energy, "kjmol"))
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to send reference energy to Prokyon.", prokyon_env%pk_instance)
      END IF

      ! The stress tensor is symmetric, the order of its components does not matter
      IF (prokyon_env%do_stress) THEN
         CALL cp_subsys_get(subsys, virial=virial)
         IF (virial%pv_availability) THEN
            cell => subsys%cell
            prokyon_env%stress_tensor(:, :) = virial%pv_virial(:, :)/cell%deth*prokyon_env%sscale
            pk_success = prokyon_send_ref_stress_tensor(prokyon_env%pk_instance, &
                                                        9_C_INT, prokyon_env%stress_tensor)
            CALL prokyon_check(pk_success, __LOCATION__, &
                               "Failed to send reference stress tensor to Prokyon.", prokyon_env%pk_instance)
         END IF
      END IF

      pk_success = prokyon_train_on_snapshot(prokyon_env%pk_instance)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Prokyon failed to train on snapshot.", prokyon_env%pk_instance)
      prokyon_env%is_trained = .TRUE.

      CALL prokyon_fetch_messages(prokyon_env%pk_instance)
      CALL prokyon_print_status(prokyon_env, train=.TRUE., ref_energy=cp_energy)
#else
      CPABORT("CP2K was compiled without the Prokyon library.")
      MARK_USED(prokyon_env)
      MARK_USED(subsys)
      MARK_USED(cp_energy)
#endif

   END SUBROUTINE prokyon_add_structure

#if defined(__PROKYON)
! **************************************************************************************************
!> \brief Send the cell and the positions for the current snapshot to Prokyon. Only called on the
!>        source rank.
!> \param prokyon_env the Prokyon environment
!> \param subsys the current structure
! **************************************************************************************************
   SUBROUTINE prokyon_send_geometry(prokyon_env, subsys)
      TYPE(prokyon_env_type), POINTER                    :: prokyon_env
      TYPE(cp_subsys_type), POINTER                      :: subsys

      INTEGER(C_INT)                                     :: pk_success

      prokyon_env%cell(:, :) = subsys%cell%hmat(:, :)*prokyon_env%rscale
      pk_success = prokyon_set_cell_vectors(prokyon_env%pk_instance, 9_C_INT, prokyon_env%cell)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to set cell vectors in Prokyon.", prokyon_env%pk_instance)

      CALL pack_subsys_particles(subsys=subsys, r=prokyon_env%coords)
      prokyon_env%coords(:) = prokyon_env%coords(:)*prokyon_env%rscale
      pk_success = prokyon_send_positions(prokyon_env%pk_instance, 3*prokyon_env%n_atoms, prokyon_env%coords)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to send atom positions to Prokyon.", prokyon_env%pk_instance)

   END SUBROUTINE prokyon_send_geometry

! **************************************************************************************************
!> \brief Stop if a call to Prokyon failed, and print the reason given by Prokyon
!> \param pk_success the return code of the call
!> \param location where the call was made
!> \param message what failed
!> \param instance the Prokyon instance. Without it, the message refers to the log, because the
!>        messages can only be fetched after prokyon_initialize_instance.
! **************************************************************************************************
   SUBROUTINE prokyon_check(pk_success, location, message, instance)
      INTEGER, INTENT(IN)                                :: pk_success
      CHARACTER(LEN=*), INTENT(IN)                       :: location, message
      INTEGER, INTENT(IN), OPTIONAL                      :: instance

      CHARACTER(LEN=:), ALLOCATABLE                      :: follow_up, reason
      LOGICAL                                            :: found, found_reason

      IF (pk_success == 0) RETURN

      found_reason = .FALSE.
      IF (PRESENT(instance)) THEN
         ! The first error is the reason, the others only pass it on
         CALL prokyon_next_message(instance, msg_error, reason, found_reason)
         found = found_reason
         DO WHILE (found)
            CALL prokyon_next_message(instance, msg_error, follow_up, found)
         END DO
         CALL prokyon_fetch_messages(instance)
      END IF

      IF (found_reason) THEN
         CALL cp_abort(location, message//" Prokyon: "//reason)
      ELSE
         CALL cp_abort(location, message//" Check the Prokyon log for more details.")
      END IF

   END SUBROUTINE prokyon_check

! **************************************************************************************************
!> \brief Print the messages that Prokyon has collected since the last call and empty its buffers.
!>        Warnings are always printed, the information only at high print levels.
!> \param instance the Prokyon instance
! **************************************************************************************************
   SUBROUTINE prokyon_fetch_messages(instance)
      INTEGER, INTENT(IN)                                :: instance

      CHARACTER(LEN=:), ALLOCATABLE                      :: message
      CHARACTER(LEN=msg_line_length)                     :: line
      INTEGER                                            :: output_unit
      LOGICAL                                            :: blank_line, found, print_info
      TYPE(cp_logger_type), POINTER                      :: logger

      logger => cp_get_default_logger()
      output_unit = cp_logger_get_default_io_unit(logger)
      print_info = (output_unit > 0 .AND. logger%iter_info%print_level >= high_print_level)

      ! Several blank lines are printed as one, those at the end not at all
      blank_line = .FALSE.
      DO
         CALL prokyon_next_line(instance, msg_info, line, found)
         IF (.NOT. found) EXIT
         IF (line == "") THEN
            blank_line = .TRUE.
         ELSE IF (print_info) THEN
            IF (blank_line) WRITE (output_unit, '(A)') ""
            WRITE (output_unit, '(T2,A)') "PROKYON| "//TRIM(line)
            blank_line = .FALSE.
         END IF
      END DO

      DO
         CALL prokyon_next_message(instance, msg_warning, message, found)
         IF (.NOT. found) EXIT
         CALL cp_warn(__LOCATION__, "Prokyon: "//message)
      END DO

      ! Errors of calls that did not fail
      DO
         CALL prokyon_next_message(instance, msg_error, message, found)
         IF (.NOT. found) EXIT
         CALL cp_warn(__LOCATION__, "Prokyon: "//message)
      END DO

   END SUBROUTINE prokyon_fetch_messages

! **************************************************************************************************
!> \brief Get the next error or warning from Prokyon. Its lines are joined, a blank line ends it.
!> \param instance the Prokyon instance
!> \param kind msg_error or msg_warning
!> \param message the message without the name of the function that raised it
!> \param found whether there was a message
! **************************************************************************************************
   SUBROUTINE prokyon_next_message(instance, kind, message, found)
      INTEGER, INTENT(IN)                                :: instance, kind
      CHARACTER(LEN=:), ALLOCATABLE, INTENT(OUT)         :: message
      LOGICAL, INTENT(OUT)                               :: found

      CHARACTER(LEN=:), ALLOCATABLE                      :: label
      CHARACTER(LEN=msg_line_length)                     :: line
      INTEGER                                            :: i

      message = ""
      DO
         CALL prokyon_next_line(instance, kind, line, found)
         IF (.NOT. found) EXIT
         IF (line /= "") THEN
            message = message//" "//TRIM(ADJUSTL(line))
         ELSE IF (message /= "") THEN
            EXIT
         END IF
      END DO
      message = TRIM(ADJUSTL(message))
      found = (message /= "")

      ! Remove for example "CPKInstance::SetPeriodicity(): Error: "
      IF (kind == msg_error) THEN
         label = "Error: "
      ELSE
         label = "Warning: "
      END IF
      i = INDEX(message, label)
      IF (i > 0) THEN
         IF (INDEX(TRIM(message(1:i - 1)), " ") == 0) message = message(i + LEN(label):)
      END IF

   END SUBROUTINE prokyon_next_message

! **************************************************************************************************
!> \brief Get the next line from one of Prokyon's message buffers. Only possible on the source rank
!>        and after prokyon_initialize_instance.
!> \param instance the Prokyon instance
!> \param kind the buffer: msg_error, msg_warning or msg_info
!> \param line the line, blank if the buffer is empty
!> \param found whether there was a line
! **************************************************************************************************
   SUBROUTINE prokyon_next_line(instance, kind, line, found)
      INTEGER, INTENT(IN)                                :: instance, kind
      CHARACTER(LEN=msg_line_length), INTENT(OUT)        :: line
      LOGICAL, INTENT(OUT)                               :: found

      INTEGER                                            :: nchars
      INTEGER(C_INT)                                     :: length, pk_success
      CHARACTER(KIND=C_CHAR), DIMENSION(msg_line_length) :: buffer

      line = ""
      length = msg_line_length
      pk_success = -1_C_INT

      SELECT CASE (kind)
      CASE (msg_error)
         pk_success = prokyon_get_next_output_line_error(instance, length, buffer)
      CASE (msg_warning)
         pk_success = prokyon_get_next_output_line_warning(instance, length, buffer)
      CASE (msg_info)
         pk_success = prokyon_get_next_output_line_info(instance, length, buffer)
      CASE DEFAULT
         CPABORT("Unknown kind of Prokyon message")
      END SELECT

      ! An empty buffer also gives an error code
      found = (pk_success == 0_C_INT)
      IF (found) THEN
         nchars = strlcpy_c2f(line, buffer)
         line(nchars + 1:) = ""
      END IF

   END SUBROUTINE prokyon_next_line

! **************************************************************************************************
!> \brief Send the list of frozen atoms (FIXED_ATOMS) to Prokyon. Atoms that can still move, because
!>        they are only restrained or fixed in some directions, are left out.
!> \param pk_instance the Prokyon instance
!> \param subsys the Quickstep subsystem
!> \param natoms the number of atoms
! **************************************************************************************************
   SUBROUTINE prokyon_send_frozen_atoms(pk_instance, subsys, natoms)
      INTEGER, INTENT(IN)                                :: pk_instance
      TYPE(qs_subsys_type), POINTER                      :: subsys
      INTEGER, INTENT(IN)                                :: natoms

      INTEGER                                            :: i, ikind, n_frozen
      INTEGER(C_INT)                                     :: pk_success
      INTEGER(C_INT), ALLOCATABLE, DIMENSION(:)          :: frozen
      TYPE(fixd_constraint_type), DIMENSION(:), POINTER  :: fixd_list
      TYPE(molecule_kind_type), DIMENSION(:), POINTER    :: molecule_kind_set

      NULLIFY (molecule_kind_set)
      CALL qs_subsys_get(subsys, molecule_kind_set=molecule_kind_set)

      ALLOCATE (frozen(natoms))
      n_frozen = 0
      DO ikind = 1, SIZE(molecule_kind_set)
         NULLIFY (fixd_list)
         CALL get_molecule_kind(molecule_kind_set(ikind), fixd_list=fixd_list)
         IF (.NOT. ASSOCIATED(fixd_list)) CYCLE
         DO i = 1, SIZE(fixd_list)
            IF (fixd_list(i)%restraint%active .OR. fixd_list(i)%itype /= use_perd_xyz) CYCLE
            n_frozen = n_frozen + 1
            frozen(n_frozen) = fixd_list(i)%fixd - 1 ! Prokyon counts from 0
         END DO
      END DO

      pk_success = prokyon_set_frozen_atoms(pk_instance, n_frozen, frozen)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to send the frozen atoms to Prokyon.", pk_instance)

   END SUBROUTINE prokyon_send_frozen_atoms

! **************************************************************************************************
!> \brief Send the energies of the isolated atoms to Prokyon, one per atom
!> \param pk_instance the Prokyon instance
!> \param particles the atoms, in the same order as the labels
!> \param atomic_energies the energies [Ha], indexed by kind
! **************************************************************************************************
   SUBROUTINE prokyon_send_isolated_atom_energies(pk_instance, particles, atomic_energies)
      INTEGER, INTENT(IN)                                :: pk_instance
      TYPE(particle_list_type), POINTER                  :: particles
      REAL(KIND=dp), DIMENSION(:), INTENT(IN)            :: atomic_energies

      INTEGER                                            :: iatom, ikind
      INTEGER(C_INT)                                     :: pk_success
      REAL(C_DOUBLE), ALLOCATABLE, DIMENSION(:)          :: energies

      ALLOCATE (energies(particles%n_els))
      DO iatom = 1, particles%n_els
         CALL get_atomic_kind(particles%els(iatom)%atomic_kind, kind_number=ikind)
         energies(iatom) = cp_unit_from_cp2k(atomic_energies(ikind), "kjmol")
      END DO

      pk_success = prokyon_set_isolated_atom_energies(pk_instance, particles%n_els, energies)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to send the energies of the isolated atoms to Prokyon.", pk_instance)

   END SUBROUTINE prokyon_send_isolated_atom_energies

! **************************************************************************************************
!> \brief Get the number and the labels of the species from Prokyon. Called once, on the source rank,
!>        after the model has been initialized.
!> \param prokyon_env the Prokyon environment
! **************************************************************************************************
   SUBROUTINE prokyon_query_species(prokyon_env)
      TYPE(prokyon_env_type), POINTER                    :: prokyon_env

      INTEGER(C_INT), PARAMETER                          :: buffer_length = 100_C_INT

      CHARACTER(KIND=C_CHAR), ALLOCATABLE, &
         DIMENSION(:, :), TARGET                         :: label_storage
      INTEGER                                            :: i, j
      INTEGER(C_INT)                                     :: pk_success
      TYPE(C_PTR), ALLOCATABLE, DIMENSION(:)             :: label_ptrs

      pk_success = prokyon_model_querystatus_int(prokyon_env%pk_instance, &
                                                 C_CHAR_"Species_Count"//C_NULL_CHAR, &
                                                 1_C_INT, prokyon_env%n_species)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to query the species count from Prokyon.", prokyon_env%pk_instance)

      ALLOCATE (label_storage(buffer_length, prokyon_env%n_species))
      ALLOCATE (label_ptrs(prokyon_env%n_species))
      label_storage(:, :) = C_NULL_CHAR
      DO i = 1, prokyon_env%n_species
         label_ptrs(i) = C_LOC(label_storage(1, i))
      END DO

      pk_success = prokyon_model_querystatus_stringarray(prokyon_env%pk_instance, &
                                                         C_CHAR_"Species_Labels"//C_NULL_CHAR, &
                                                         1_C_INT, prokyon_env%n_species, &
                                                         [buffer_length], label_ptrs)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to query the species labels from Prokyon.", prokyon_env%pk_instance)

      ALLOCATE (prokyon_env%species_labels(prokyon_env%n_species))
      prokyon_env%species_labels(:) = ""
      DO i = 1, prokyon_env%n_species
         DO j = 1, LEN(prokyon_env%species_labels)
            IF (label_storage(j, i) == C_NULL_CHAR) EXIT
            prokyon_env%species_labels(i) (j:j) = label_storage(j, i)
         END DO
      END DO

   END SUBROUTINE prokyon_query_species

! **************************************************************************************************
!> \brief Print runtime stats from Prokyon
!> \param prokyon_env the Prokyon environment
!> \param train whether the last frame was used for training
!> \param can_predict whether Prokyon predicted the last frame, required if train is .FALSE.
!> \param ref_energy the reference energy [Ha] of the last frame, only used if train is .TRUE.
!> \author Hossam Elgabarty
! **************************************************************************************************
   SUBROUTINE prokyon_print_status(prokyon_env, train, can_predict, ref_energy)
      TYPE(prokyon_env_type), POINTER                    :: prokyon_env
      LOGICAL                                            :: train
      LOGICAL, OPTIONAL                                  :: can_predict
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: ref_energy

      CHARACTER(LEN=7)                                   :: mem_unit
      INTEGER                                            :: i, i_species, output_unit, pk_success
      INTEGER(C_INT), ALLOCATABLE, DIMENSION(:)          :: n_envs
      LOGICAL                                            :: has_energy_error
      REAL(C_DOUBLE)                                     :: energy
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(prokyon_kernel_status_type), TARGET           :: kernel_status

!   ------------------------------------------------------------------------

      IF (.NOT. prokyon_env%para_env%is_source()) RETURN

      NULLIFY (logger)

      ALLOCATE (n_envs(prokyon_env%n_species))

      pk_success = prokyon_model_querystatus_real(prokyon_env%pk_instance, &
                                                  C_CHAR_"t_load"//C_NULL_CHAR, 1, kernel_status%t_load)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to query current status data from Prokyon.", prokyon_env%pk_instance)

      IF (train) THEN
         pk_success = prokyon_model_querystatus_real(prokyon_env%pk_instance, &
                                                     C_CHAR_"t_train"//C_NULL_CHAR, 1, kernel_status%t_train)
      ELSE
         pk_success = prokyon_model_querystatus_real(prokyon_env%pk_instance, &
                                                     C_CHAR_"t_predict"//C_NULL_CHAR, 1, kernel_status%t_predict)
      END IF
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to query current status data from Prokyon.", prokyon_env%pk_instance)

      pk_success = prokyon_model_querystatus_real(prokyon_env%pk_instance, &
                                                  C_CHAR_"memory_max"//C_NULL_CHAR, 1, kernel_status%memory)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to query current status data from Prokyon.", prokyon_env%pk_instance)

      pk_success = prokyon_model_querystatus_real(prokyon_env%pk_instance, &
                                                  C_CHAR_"unc_maxloc"//C_NULL_CHAR, 1, kernel_status%maxloc)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to query current status data from Prokyon.", prokyon_env%pk_instance)

      pk_success = prokyon_model_querystatus_real(prokyon_env%pk_instance, &
                                                  C_CHAR_"err_mae"//C_NULL_CHAR, 1, kernel_status%mae)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to query current status data from Prokyon.", prokyon_env%pk_instance)

      pk_success = prokyon_model_querystatus_real(prokyon_env%pk_instance, &
                                                  C_CHAR_"err_rmse"//C_NULL_CHAR, 1, kernel_status%rmse)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to query current status data from Prokyon.", prokyon_env%pk_instance)

      pk_success = prokyon_model_querystatus_real(prokyon_env%pk_instance, &
                                                  C_CHAR_"err_max"//C_NULL_CHAR, 1, kernel_status%maxe)
      CALL prokyon_check(pk_success, __LOCATION__, &
                         "Failed to query current status data from Prokyon.", prokyon_env%pk_instance)

      ! Prokyon predicts a structure before it is trained on it, except for the first one
      has_energy_error = (train .AND. prokyon_env%do_energy .AND. PRESENT(ref_energy) .AND. &
                          kernel_status%rmse >= 0.0_dp)
      IF (has_energy_error) THEN
         pk_success = prokyon_receive_predicted_energy(prokyon_env%pk_instance, energy)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to receive predicted energy from Prokyon.", prokyon_env%pk_instance)
      END IF

      IF (train .AND. prokyon_env%do_stress) THEN
         pk_success = prokyon_model_querystatus_real(prokyon_env%pk_instance, &
                                                     C_CHAR_"err_rmse_s"//C_NULL_CHAR, 1, kernel_status%rmse_s)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to query the stress error from Prokyon.", prokyon_env%pk_instance)
         pk_success = prokyon_model_querystatus_real(prokyon_env%pk_instance, &
                                                     C_CHAR_"err_delta_p"//C_NULL_CHAR, 1, kernel_status%delta_p)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to query the stress error from Prokyon.", prokyon_env%pk_instance)
      END IF

      IF (kernel_status%memory > 1024.0*1024.0*1024.0*2.0) THEN
         mem_unit = "[GiB]"
         kernel_status%memory = kernel_status%memory/1024.0/1024.0/1024.0
      ELSE IF (kernel_status%memory > 1024.0*1024.0*2.0) THEN
         mem_unit = "[MiB]"
         kernel_status%memory = kernel_status%memory/1024.0/1024.0
      ELSE IF (kernel_status%memory > 1024.0*2.0) THEN
         mem_unit = "[KiB]"
         kernel_status%memory = kernel_status%memory/1024.0
      ELSE
         mem_unit = "[Bytes]"
      END IF

      logger => cp_get_default_logger()
      output_unit = cp_logger_get_default_io_unit(logger)

      IF (output_unit > 0) THEN

         WRITE (output_unit, '(/,T2,A)') &
            'PROKYON| ----------------------------------------------------------------------'

         WRITE (output_unit, '(T2,A,T71,A10)') &
            'PROKYON| Step type', TRIM(MERGE("TRAIN  ", "PREDICT", train))

         ! The step number is only known in MD
         IF (cp_get_iter_level_by_name(logger%iter_info, "MD") > 0) THEN
            WRITE (output_unit, '(T2,A,T71,I10)') &
               'PROKYON| Step number', prokyon_env%md_step
         END IF

         WRITE (output_unit, '(T2,A,T71,F10.3)') &
            'PROKYON| Loading time [s]', kernel_status%t_load

         IF (train) THEN
            WRITE (output_unit, '(T2,A,T71,F10.3)') &
               'PROKYON| Training time [s]', kernel_status%t_train
         ELSE
            WRITE (output_unit, '(T2,A,T71,F10.3)') &
               'PROKYON| Prediction time [s]', kernel_status%t_predict
         END IF

         WRITE (output_unit, '(T2,A,A,T71,F10.2)') &
            'PROKYON| Total memory ', TRIM(mem_unit), kernel_status%memory

         IF (train) THEN
            DO i = 1, prokyon_env%n_kernels

               pk_success = prokyon_model_querystatus_intarray(prokyon_env%pk_instance, &
                                                               C_CHAR_"Env_Count"//C_NULL_CHAR, i - 1, prokyon_env%n_species, &
                                                               n_envs)
               CALL prokyon_check(pk_success, __LOCATION__, &
                                  "Failed to query current status data from Prokyon.", prokyon_env%pk_instance)

               WRITE (output_unit, '(T2,A,T17,I3,A)') 'PROKYON| Kernel', i, ":"

               WRITE (output_unit, '(T2,A)') &
                  'PROKYON|   - Number of reference atom environments per species:'

               WRITE (output_unit, '(T2,A)', ADVANCE="NO") &
                  'PROKYON|       '

               DO i_species = 1, prokyon_env%n_species

                  WRITE (output_unit, '(A,I0)', ADVANCE="NO") &
                     TRIM(prokyon_env%species_labels(i_species))//": ", &
                     n_envs(i_species)

                  IF (i_species < prokyon_env%n_species) THEN
                     WRITE (output_unit, '(A)', ADVANCE="NO") ", "
                  ELSE
                     WRITE (output_unit, '(A)') ""
                  END IF

               END DO

            END DO

            IF (has_energy_error) THEN
               WRITE (output_unit, '(T2,A,T61,E20.12)') &
                  'PROKYON| Energy error [kJ/mol/atom]', & ! predicted - reference
                  (energy - cp_unit_from_cp2k(ref_energy, "kjmol"))/prokyon_env%n_atoms
            END IF

            ! The errors are -1 if there are none, for example in the first reference step
            IF (kernel_status%rmse >= 0.0_dp) THEN
               WRITE (output_unit, '(T2,A)') &
                  'PROKYON| Force error [kJ/mol/angstrom]:'
               WRITE (output_unit, '(T2,A,T61,E20.12)') &
                  'PROKYON|   - MAE', kernel_status%mae
               WRITE (output_unit, '(T2,A,T61,E20.12)') &
                  'PROKYON|   - RMSE', kernel_status%rmse
               WRITE (output_unit, '(T2,A,T61,E20.12)') &
                  'PROKYON|   - MAX', kernel_status%maxe
            END IF

            IF (kernel_status%rmse_s >= 0.0_dp) THEN
               WRITE (output_unit, '(T2,A)') &
                  'PROKYON| Stress error [bar]:'
               WRITE (output_unit, '(T2,A,T61,E20.12)') &
                  'PROKYON|   - RMSE', &
                  cp_unit_from_cp2k(kernel_status%rmse_s/prokyon_env%sscale, "bar")
               WRITE (output_unit, '(T2,A,T61,E20.12)') &
                  'PROKYON|   - Pressure error', & ! predicted - reference
                  cp_unit_from_cp2k(kernel_status%delta_p/prokyon_env%sscale, "bar")
            END IF
         END IF

         IF (.NOT. train) THEN
            WRITE (output_unit, '(T2,A,T71,A10)') &
               'PROKYON| Can predict?', TRIM(MERGE("YES", "NO ", can_predict))
         END IF
         WRITE (output_unit, '(T2,A)') &
            'PROKYON| ----------------------------------------------------------------------'
      END IF

   END SUBROUTINE prokyon_print_status
#endif

! **************************************************************************************************
!> \brief Clean up and send exit signal to Prokyon
!> \param prokyon_env the Prokyon environment
!> \author Hossam Elgabarty
! **************************************************************************************************
   SUBROUTINE prokyon_env_release(prokyon_env)
      TYPE(prokyon_env_type), POINTER                    :: prokyon_env

#if defined(__PROKYON)
      INTEGER                                            :: pk_success

!   ------------------------------------------------------------------------

      IF (.NOT. ASSOCIATED(prokyon_env)) RETURN

      IF (prokyon_env%para_env%is_source()) THEN
         CALL prokyon_fetch_messages(prokyon_env%pk_instance)

         pk_success = prokyon_destroy_instance(prokyon_env%pk_instance)
         IF (pk_success /= 0_C_INT) THEN
            CALL cp_warn(__LOCATION__, 'Failed to destroy the Prokyon instance.'// &
                         ' Check the Prokyon log for more details.')
         END IF

         pk_success = prokyon_finalize()
         IF (pk_success /= 0_C_INT) THEN
            CALL cp_warn(__LOCATION__, &
                         'Failed to properly finalize the Prokyon instance.'// &
                         ' Check the Prokyon log for more details.')
         END IF
      END IF

      CALL mp_para_env_release(prokyon_env%para_env)

      IF (ASSOCIATED(prokyon_env)) THEN
         IF (ASSOCIATED(prokyon_env%coords)) THEN
            DEALLOCATE (prokyon_env%coords)
         END IF
         IF (ASSOCIATED(prokyon_env%forces)) THEN
            DEALLOCATE (prokyon_env%forces)
         END IF
         IF (ASSOCIATED(prokyon_env%uncertainty)) THEN
            DEALLOCATE (prokyon_env%uncertainty)
         END IF
         IF (ALLOCATED(prokyon_env%species_labels)) DEALLOCATE (prokyon_env%species_labels)
      END IF
#else
      CPABORT("CP2K was compiled without the Prokyon library.")
      MARK_USED(prokyon_env)
#endif

   END SUBROUTINE prokyon_env_release

#if defined(__PROKYON)
! **************************************************************************************************
!> \brief Get force from a force_type variable.
!> \param force Input force, dimension (3,natom)
!> \param qs_force The force type variable to be used
!> \param atomic_kind_set ...
! **************************************************************************************************
   SUBROUTINE qs_force_to_array(force, qs_force, atomic_kind_set)

      REAL(KIND=dp), DIMENSION(:, :), INTENT(INOUT)      :: force
      TYPE(qs_force_type), DIMENSION(:), POINTER         :: qs_force
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set

      INTEGER                                            :: ia, iatom, ikind, natom_kind
      TYPE(atomic_kind_type), POINTER                    :: atomic_kind

!   ------------------------------------------------------------------------

      DO ikind = 1, SIZE(atomic_kind_set, 1)
         atomic_kind => atomic_kind_set(ikind)
         CALL get_atomic_kind(atomic_kind=atomic_kind, natom=natom_kind)
         DO ia = 1, natom_kind
            iatom = atomic_kind%atom_list(ia)
            force(:, iatom) = qs_force(ikind)%total(:, ia)
         END DO
      END DO

   END SUBROUTINE qs_force_to_array

! **************************************************************************************************
!> \brief Print the Prokyon banner. At high print levels, it is part of Prokyon's messages, see
!>        prokyon_fetch_messages.
!> \author Hossam Elgabarty
! **************************************************************************************************
   SUBROUTINE prokyon_print_banner()
      CHARACTER(KIND=C_CHAR), DIMENSION(msg_line_length) :: buffer
      CHARACTER(LEN=msg_line_length)                     :: line
      INTEGER                                            :: i, nchars, output_unit
      INTEGER(C_INT)                                     :: length
      TYPE(cp_logger_type), POINTER                      :: logger

      logger => cp_get_default_logger()
      output_unit = cp_logger_get_default_io_unit(logger)

      IF (output_unit > 0 .AND. logger%iter_info%print_level < high_print_level) THEN
         WRITE (output_unit, '(//)')
         DO i = 0, prokyon_get_banner_linecount() - 1
            length = msg_line_length
            IF (prokyon_get_banner_line(i, length, buffer) /= 0_C_INT) EXIT
            nchars = strlcpy_c2f(line, buffer)
            WRITE (output_unit, '(T2,A)') line(1:nchars)
         END DO
         WRITE (output_unit, '(A)') ""
      END IF

   END SUBROUTINE prokyon_print_banner

! **************************************************************************************************
!> \brief Calculate isolated, spherically averaged atomic reference
!>        energies for all Quickstep atomic kinds.
!>
!> \param qs_env          Quickstep environment
!> \param atomic_energies Atomic reference energies [Ha], indexed by kind
!> \param e_offset        Optional sum of atomic reference energies [Ha]
!> \param iunit           Optional output unit
!> \param converged       Whether the energies of all kinds are available: the atom code supports
!>                        them and their atomic SCF converged
! **************************************************************************************************
   SUBROUTINE compute_element_atomic_energies(qs_env, atomic_energies, e_offset, iunit, converged)

      TYPE(qs_environment_type), INTENT(IN)              :: qs_env
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:), &
         INTENT(OUT)                                     :: atomic_energies
      REAL(KIND=dp), INTENT(OUT), OPTIONAL               :: e_offset
      INTEGER, INTENT(IN), OPTIONAL                      :: iunit
      LOGICAL, INTENT(OUT)                               :: converged

      CHARACTER(LEN=19), DIMENSION(4), PARAMETER :: unsupported_subsec = [CHARACTER(LEN=19) :: &
         'ADIABATIC_RESCALING', 'VDW_POTENTIAL', 'XC_POTENTIAL', 'WF_CORRELATION']

      INTEGER                                            :: hf_potential, i, ikind, iw, natom_kind, &
                                                            nkind, vdw_type
      LOGICAL                                            :: do_hf, unsup_explicit
      LOGICAL, DIMENSION(4)                              :: neglected
      REAL(KIND=dp)                                      :: e_sum
      TYPE(atomic_kind_type), DIMENSION(:), POINTER      :: atomic_kind_set
      TYPE(qs_kind_type), DIMENSION(:), POINTER          :: qs_kind_set
      TYPE(rel_control_type), POINTER                    :: rel_control
      TYPE(section_vals_type), POINTER                   :: hf_section, input, unsup_section, &
                                                            xc_section, xc_section_atom

!   ------------------------------------------------------------------------

      NULLIFY (atomic_kind_set, qs_kind_set, input, xc_section, &
               xc_section_atom, hf_section, unsup_section, rel_control)

      iw = -1
      IF (PRESENT(iunit)) iw = iunit

      e_sum = 0.0_dp
      converged = .FALSE.

      IF (PRESENT(e_offset)) e_offset = 0.0_dp

      CALL get_qs_env(qs_env=qs_env, &
                      atomic_kind_set=atomic_kind_set, &
                      qs_kind_set=qs_kind_set, &
                      rel_control=rel_control, &
                      input=input)

      CPASSERT(ASSOCIATED(atomic_kind_set))
      CPASSERT(ASSOCIATED(qs_kind_set))
      CPASSERT(ASSOCIATED(rel_control))
      CPASSERT(ASSOCIATED(input))

      nkind = SIZE(atomic_kind_set)

      CPASSERT(SIZE(qs_kind_set) == nkind)

      ALLOCATE (atomic_energies(nkind))

      atomic_energies(:) = 0.0_dp

      DO ikind = 1, nkind
         IF (.NOT. has_atomic_energy(qs_kind_set(ikind), rel_control)) THEN
            CALL cp_warn(__LOCATION__, "The energy of the isolated atom "// &
                         TRIM(qs_kind_set(ikind)%name)//" cannot be calculated for this method or"// &
                         " potential. The energies of the isolated atoms are not sent to Prokyon.")
            RETURN
         END IF
      END DO

      xc_section => section_vals_get_subs_vals(input, "DFT%XC")

      IF (.NOT. ASSOCIATED(xc_section)) THEN
         CALL cp_abort(__LOCATION__, &
                       "Unable to determine XC section for atomic reference energies.")
      END IF

      ! The atom code would replace these potentials by the Coulomb potential
      hf_section => section_vals_get_subs_vals(xc_section, "HF")
      CALL section_vals_get(hf_section, explicit=do_hf)
      IF (do_hf) THEN
         CALL section_vals_val_get(hf_section, "INTERACTION_POTENTIAL%POTENTIAL_TYPE", &
                                   i_val=hf_potential)
         SELECT CASE (hf_potential)
         CASE (do_potential_gaussian, do_potential_id, do_potential_mix_lg)
            CALL cp_warn(__LOCATION__, "The energies of the isolated atoms cannot be calculated for"// &
                         " this INTERACTION_POTENTIAL of the Hartree-Fock exchange. They are not sent"// &
                         " to Prokyon.")
            RETURN
         END SELECT
      END IF

      IF (iw > 0) THEN

         WRITE (iw, '(/,T2,A)') &
            "PROKYON| Energies of the isolated atoms"

         WRITE (iw, '(T2,A)') &
            "PROKYON| ----------------------------------------------------------------------"

         WRITE (iw, '(T2,A,T11,A,T23,A,T35,A12,A34)') &
            "PROKYON|", "Kind", "Element", "Count", "Energy [hartree]"

      END IF

      ! The atom code stops if one of these sections is present
      neglected(:) = .FALSE.
      CALL section_vals_duplicate(xc_section, xc_section_atom)
      DO i = 1, SIZE(unsupported_subsec)
         unsup_section => section_vals_get_subs_vals(xc_section_atom, &
                                                     TRIM(unsupported_subsec(i)))
         unsup_explicit = .FALSE.
         IF (ASSOCIATED(unsup_section)) THEN
            CALL section_vals_get(unsup_section, explicit=unsup_explicit)
            IF (unsup_explicit) THEN
               neglected(i) = .TRUE.
               IF (unsupported_subsec(i) == 'VDW_POTENTIAL') THEN
                  ! The pair potentials are zero for a single atom, nothing is missing
                  CALL section_vals_val_get(unsup_section, "POTENTIAL_TYPE", i_val=vdw_type)
                  neglected(i) = (vdw_type == xc_vdw_fun_nonloc)
               END IF
               CALL section_vals_remove_values(unsup_section)
            END IF
         END IF
      END DO

      DO ikind = 1, nkind

         natom_kind = qs_kind_set(ikind)%natom

         CPASSERT(natom_kind >= 0)

         CALL calculate_atomic_energy( &
            atomic_kind=atomic_kind_set(ikind), &
            qs_kind=qs_kind_set(ikind), &
            etot=atomic_energies(ikind), &
            iunit=-1, &
            xc_section=xc_section_atom, &
            rel_control=rel_control, &
            converged=converged)

         IF (converged) THEN
            e_sum = e_sum + REAL(natom_kind, dp)*atomic_energies(ikind)
         ELSE
            e_sum = 0.0_dp
            IF (PRESENT(e_offset)) e_offset = e_sum
            IF (iw > 0) THEN
               WRITE (iw, '(T2,A)') &
                  "PROKYON| ----------------------------------------------------------------------"
            END IF
            CALL cp_warn(__LOCATION__, "The energy of the isolated atom "// &
                         TRIM(qs_kind_set(ikind)%name)//" did not converge. The energies of the"// &
                         " isolated atoms are not sent to Prokyon.")
            CALL section_vals_release(xc_section_atom)
            RETURN
         END IF

         IF (iw > 0) THEN

            WRITE (iw, '(T2,A,T11,A,T23,A,T35,I12,F34.12)') &
               "PROKYON|", &
               qs_kind_set(ikind)%name(1:11), &
               qs_kind_set(ikind)%element_symbol, &
               natom_kind, &
               atomic_energies(ikind)

         END IF

      END DO

      CALL section_vals_release(xc_section_atom)

      IF (PRESENT(e_offset)) e_offset = e_sum

      IF (iw > 0) THEN

         WRITE (iw, '(T2,A)') &
            "PROKYON| ----------------------------------------------------------------------"

         WRITE (iw, '(T2,A,T47,F34.12)') &
            "PROKYON| Total atomic energy [hartree]", e_sum

         DO i = 1, SIZE(unsupported_subsec)
            IF (neglected(i)) WRITE (iw, '(T2,A)') &
               "PROKYON| Not included in the atomic energies: "//TRIM(unsupported_subsec(i))
         END DO

      END IF

   END SUBROUTINE compute_element_atomic_energies

! **************************************************************************************************
!> \brief Whether the atom code can calculate the energy of an atomic kind consistently with QS
!> \param qs_kind     Quickstep kind
!> \param rel_control Relativistic method of the run
!> \return Whether the energy can be calculated
! **************************************************************************************************
   FUNCTION has_atomic_energy(qs_kind, rel_control) RESULT(supported)

      USE basis_set_types, ONLY: gto_basis_set_type
      TYPE(qs_kind_type), INTENT(IN)                     :: qs_kind
      TYPE(rel_control_type), INTENT(IN)                 :: rel_control
      LOGICAL                                            :: supported

      LOGICAL                                            :: has_pp
      TYPE(gto_basis_set_type), POINTER                  :: orb_basis_set

      NULLIFY (orb_basis_set)
      CALL get_qs_kind(qs_kind, basis_set=orb_basis_set)

      has_pp = ASSOCIATED(qs_kind%gth_potential) .OR. ASSOCIATED(qs_kind%sgp_potential)

      supported = ASSOCIATED(orb_basis_set) .AND. &
                  (has_pp .OR. ASSOCIATED(qs_kind%all_potential))

      ! Semi-empirical and tight-binding methods, quantum nuclei, potentials that only SIRIUS uses
      IF (ASSOCIATED(qs_kind%se_parameter) .OR. &
          ASSOCIATED(qs_kind%dftb_parameter) .OR. &
          ASSOCIATED(qs_kind%xtb_parameter) .OR. &
          ASSOCIATED(qs_kind%cneo_potential) .OR. &
          ASSOCIATED(qs_kind%upf_potential)) supported = .FALSE.

      ! The atom code has no X2C. Its scaled ZORA differs by several Ha for heavy all-electron atoms.
      IF (rel_control%rel_method == rel_x2c .AND. .NOT. has_pp) supported = .FALSE.

   END FUNCTION has_atomic_energy

! **************************************************************************************************
!> \brief Calculate the isolated, spin-restricted, spherically averaged
!>        atomic total energy for a given Quickstep atomic kind.
!>
!>        Uses the orbital basis set and pseudopotential of the QS kind.
!>        Artificial atomic confinement is disabled.
!>        Only for kinds supported by the atom code, see has_atomic_energy.
!>
!> \param atomic_kind Atomic kind
!> \param qs_kind     Corresponding Quickstep kind
!> \param etot        Atomic reference energy [Ha]
!> \param iunit       Optional output unit for atomic SCF information
!> \param xc_section  Exchange-correlation input section
!> \param rel_control Relativistic method of the run, only used for all-electron atoms
!> \param converged   Whether the atomic SCF converged
! **************************************************************************************************
   SUBROUTINE calculate_atomic_energy(atomic_kind, qs_kind, etot, iunit, xc_section, rel_control, &
                                      converged)

      USE atom_kind_orbitals, ONLY: calculate_atomic_orbitals
      TYPE(atomic_kind_type), INTENT(IN)                 :: atomic_kind
      TYPE(qs_kind_type), INTENT(IN)                     :: qs_kind
      REAL(KIND=dp), INTENT(OUT)                         :: etot
      INTEGER, INTENT(IN), OPTIONAL                      :: iunit
      TYPE(section_vals_type), POINTER                   :: xc_section
      TYPE(rel_control_type), POINTER                    :: rel_control
      LOGICAL, INTENT(OUT)                               :: converged

      INTEGER                                            :: iw
      LOGICAL                                            :: floating, ghost

!   ------------------------------------------------------------------------

      etot = 0.0_dp

      iw = -1
      IF (PRESENT(iunit)) iw = iunit

      CALL get_qs_kind(qs_kind, ghost=ghost, floating=floating)

      ! Ghost and floating atoms have no atomic energy
      IF (ghost .OR. floating) THEN
         converged = .TRUE.
         RETURN
      END IF

      IF (.NOT. ASSOCIATED(xc_section)) THEN
         CALL cp_abort(__LOCATION__, &
                       "Atomic reference calculation requires an XC section.")
      END IF

      CALL calculate_atomic_orbitals( &
         atomic_kind=atomic_kind, &
         qs_kind=qs_kind, &
         iunit=iw, &
         confine=.FALSE., &
         xc_section=xc_section, &
         rel_control=rel_control, &
         force_rks=.TRUE., &
         etot=etot, &
         converged=converged)

      IF (.NOT. ieee_is_finite(etot)) converged = .FALSE.

   END SUBROUTINE calculate_atomic_energy

! **************************************************************************************************
!> \brief Pass an integer parameter to Prokyon, if it is set in the input
!> \param pk_instance the Prokyon instance
!> \param mlff_section the input section that contains the keyword
!> \param name name of the keyword and of the Prokyon parameter
!> \param i_rep_section optional, which repetition of the section to use
!> \param pk_name optional, name of the Prokyon parameter if it differs from the keyword
!> \author Hossam Elgabarty
! **************************************************************************************************
   SUBROUTINE prokyon_set_param_int(pk_instance, mlff_section, name, i_rep_section, pk_name)
      INTEGER, INTENT(IN)                                :: pk_instance
      TYPE(section_vals_type), INTENT(IN), POINTER       :: mlff_section
      CHARACTER(LEN=*), INTENT(IN)                       :: name
      INTEGER, INTENT(IN), OPTIONAL                      :: i_rep_section
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: pk_name

      CHARACTER(LEN=default_string_length)               :: my_pk_name
      INTEGER(C_INT)                                     :: pk_success, value
      LOGICAL                                            :: explicit

!   ------------------------------------------------------------------------

      value = 0_int_4
      my_pk_name = name
      IF (PRESENT(pk_name)) my_pk_name = pk_name

      CALL section_vals_val_get(mlff_section, TRIM(name), i_rep_section=i_rep_section, explicit=explicit)

      IF (explicit) THEN

         CALL section_vals_val_get(mlff_section, TRIM(name), i_rep_section=i_rep_section, i_val=value)

         pk_success = prokyon_model_setparameter_int(pk_instance, TRIM(my_pk_name)//C_NULL_CHAR, value)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to set parameter "//TRIM(name)//".", pk_instance)

      END IF

   END SUBROUTINE prokyon_set_param_int

! **************************************************************************************************
!> \brief Pass a list of integers to Prokyon, if it is set in the input
!> \param pk_instance the Prokyon instance
!> \param mlff_section the input section that contains the keyword
!> \param name name of the keyword and of the Prokyon parameter
! **************************************************************************************************
   SUBROUTINE prokyon_set_param_intarray(pk_instance, mlff_section, name)
      INTEGER, INTENT(IN)                                :: pk_instance
      TYPE(section_vals_type), INTENT(IN), POINTER       :: mlff_section
      CHARACTER(LEN=*), INTENT(IN)                       :: name

      INTEGER(C_INT)                                     :: pk_success
      INTEGER, DIMENSION(:), POINTER                     :: values
      LOGICAL                                            :: explicit

      CALL section_vals_val_get(mlff_section, TRIM(name), explicit=explicit)

      IF (explicit) THEN
         CALL section_vals_val_get(mlff_section, TRIM(name), i_vals=values)
         pk_success = prokyon_model_setparameter_intarray(pk_instance, TRIM(name)//C_NULL_CHAR, &
                                                          SIZE(values), values)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to set parameter "//TRIM(name)//".", pk_instance)
      END IF

   END SUBROUTINE prokyon_set_param_intarray

! **************************************************************************************************
!> \brief Pass a logical parameter to Prokyon, if it is set in the input
!> \param pk_instance the Prokyon instance
!> \param mlff_section the input section OTF_MLFF
!> \param name name of the keyword and of the Prokyon parameter
!> \author Hossam Elgabarty
! **************************************************************************************************
   SUBROUTINE prokyon_set_param_bool(pk_instance, mlff_section, name)
      INTEGER, INTENT(IN)                                :: pk_instance
      TYPE(section_vals_type), INTENT(IN), POINTER       :: mlff_section
      CHARACTER(LEN=*), INTENT(IN)                       :: name

      INTEGER(C_INT)                                     :: pk_success, value_c
      LOGICAL                                            :: explicit, value

!   ------------------------------------------------------------------------

      value = .FALSE.
      value_c = 0_C_INT

      CALL section_vals_val_get(mlff_section, TRIM(name), explicit=explicit)

      IF (explicit) THEN

         CALL section_vals_val_get(mlff_section, TRIM(name), l_val=value)

         IF (value) value_c = 1_C_INT

         pk_success = prokyon_model_setparameter_bool(pk_instance, TRIM(name)//C_NULL_CHAR, value_c)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to set parameter "//TRIM(name)//".", pk_instance)

      END IF

   END SUBROUTINE prokyon_set_param_bool

! **************************************************************************************************
!> \brief Pass a floating point parameter to Prokyon, if it is set in the input
!> \param pk_instance the Prokyon instance
!> \param mlff_section the input section that contains the keyword
!> \param name name of the keyword and of the Prokyon parameter
!> \param scale optional, factor to convert the value from CP2K units to the units of Prokyon
!> \param i_rep_section optional, which repetition of the section to use
!> \param pk_name optional, name of the Prokyon parameter if it differs from the keyword
!> \author Hossam Elgabarty
! **************************************************************************************************
   SUBROUTINE prokyon_set_param_real(pk_instance, mlff_section, name, scale, i_rep_section, pk_name)
      INTEGER, INTENT(IN)                                :: pk_instance
      TYPE(section_vals_type), INTENT(IN), POINTER       :: mlff_section
      CHARACTER(LEN=*), INTENT(IN)                       :: name
      REAL(KIND=DP), OPTIONAL                            :: scale
      INTEGER, INTENT(IN), OPTIONAL                      :: i_rep_section
      CHARACTER(LEN=*), INTENT(IN), OPTIONAL             :: pk_name

      CHARACTER(LEN=default_string_length)               :: my_pk_name
      INTEGER(C_INT)                                     :: pk_success
      LOGICAL                                            :: explicit
      REAL(C_DOUBLE)                                     :: value_c
      REAL(KIND=DP)                                      :: value

!   ------------------------------------------------------------------------

      value = 0.0_dp
      value_c = 0.0_C_DOUBLE
      my_pk_name = name
      IF (PRESENT(pk_name)) my_pk_name = pk_name

      CALL section_vals_val_get(mlff_section, TRIM(name), i_rep_section=i_rep_section, explicit=explicit)

      IF (explicit) THEN

         CALL section_vals_val_get(mlff_section, TRIM(name), i_rep_section=i_rep_section, r_val=value)

         value_c = REAL(value, C_DOUBLE)
         IF (PRESENT(scale)) value_c = value_c*scale

         pk_success = prokyon_model_setparameter_real(pk_instance, TRIM(my_pk_name)//C_NULL_CHAR, value_c)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to set parameter "//TRIM(name)//".", pk_instance)

      END IF

   END SUBROUTINE prokyon_set_param_real

! **************************************************************************************************
!> \brief Pass a list of floating point numbers to Prokyon, if it is set in the input
!> \param pk_instance the Prokyon instance
!> \param mlff_section the input section that contains the keyword
!> \param name name of the keyword and of the Prokyon parameter
!> \param scale factor to convert the values from CP2K units to the units of Prokyon
! **************************************************************************************************
   SUBROUTINE prokyon_set_param_realarray(pk_instance, mlff_section, name, scale)
      INTEGER, INTENT(IN)                                :: pk_instance
      TYPE(section_vals_type), INTENT(IN), POINTER       :: mlff_section
      CHARACTER(LEN=*), INTENT(IN)                       :: name
      REAL(KIND=dp), INTENT(IN)                          :: scale

      INTEGER(C_INT)                                     :: pk_success
      LOGICAL                                            :: explicit
      REAL(KIND=dp), DIMENSION(:), POINTER               :: values

      CALL section_vals_val_get(mlff_section, TRIM(name), explicit=explicit)

      IF (explicit) THEN
         CALL section_vals_val_get(mlff_section, TRIM(name), r_vals=values)
         pk_success = prokyon_model_setparameter_realarray(pk_instance, TRIM(name)//C_NULL_CHAR, &
                                                           SIZE(values), REAL(values*scale, C_DOUBLE))
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to set parameter "//TRIM(name)//".", pk_instance)
      END IF

   END SUBROUTINE prokyon_set_param_realarray

! **************************************************************************************************
!> \brief Pass a flag, which is one of several names, to Prokyon, if it is set in the input
!> \param pk_instance the Prokyon instance
!> \param mlff_section the input section that contains the keyword
!> \param name name of the keyword and of the Prokyon parameter
! **************************************************************************************************
   SUBROUTINE prokyon_set_param_flag(pk_instance, mlff_section, name)
      INTEGER, INTENT(IN)                                :: pk_instance
      TYPE(section_vals_type), INTENT(IN), POINTER       :: mlff_section
      CHARACTER(LEN=*), INTENT(IN)                       :: name

      CHARACTER(LEN=default_string_length)               :: value
      INTEGER(C_INT)                                     :: pk_success
      LOGICAL                                            :: explicit

      CALL section_vals_val_get(mlff_section, TRIM(name), explicit=explicit)

      IF (explicit) THEN
         CALL section_vals_val_get(mlff_section, TRIM(name), c_val=value)
         pk_success = prokyon_model_setparameter_flag(pk_instance, TRIM(name)//C_NULL_CHAR, &
                                                      TRIM(value)//C_NULL_CHAR)
         CALL prokyon_check(pk_success, __LOCATION__, &
                            "Failed to set parameter "//TRIM(name)//".", pk_instance)
      END IF

   END SUBROUTINE prokyon_set_param_flag

! **************************************************************************************************
!> \brief Send the kernels and their descriptors to Prokyon, if they are set in the input
!> \param pk_instance the Prokyon instance
!> \param mlff_section the input section OTF_MLFF
! **************************************************************************************************
   SUBROUTINE prokyon_send_kernels(pk_instance, mlff_section)
      INTEGER, INTENT(IN)                                :: pk_instance
      TYPE(section_vals_type), INTENT(IN), POINTER       :: mlff_section

      CHARACTER(LEN=default_string_length)               :: descriptor_type
      INTEGER                                            :: ikernel, n_kernels
      INTEGER(C_INT)                                     :: pk_success
      LOGICAL                                            :: explicit
      TYPE(section_vals_type), POINTER                   :: descriptor_section, kernel_section

      kernel_section => section_vals_get_subs_vals(mlff_section, "KERNEL")
      CALL section_vals_get(kernel_section, explicit=explicit, n_repetition=n_kernels)
      IF (.NOT. explicit) RETURN

      DO ikernel = 1, n_kernels

         ! Prokyon assigns all parameters to the last kernel, so the kernel and the descriptor come first
         pk_success = prokyon_model_setparameter_flag(pk_instance, C_CHAR_"Kernel"//C_NULL_CHAR, &
                                                      C_CHAR_"NDP"//C_NULL_CHAR)
         CALL prokyon_check(pk_success, __LOCATION__, "Failed to add a kernel in Prokyon.", pk_instance)

         descriptor_section => section_vals_get_subs_vals(kernel_section, "DESCRIPTOR", i_rep_section=ikernel)
         CALL section_vals_get(descriptor_section, explicit=explicit)
         IF (explicit) THEN
            CALL section_vals_val_get(descriptor_section, "TYPE", c_val=descriptor_type)
            pk_success = prokyon_model_setparameter_flag(pk_instance, C_CHAR_"Descriptor"//C_NULL_CHAR, &
                                                         TRIM(descriptor_type)//C_NULL_CHAR)
            CALL prokyon_check(pk_success, __LOCATION__, &
                               "Failed to add a descriptor in Prokyon.", pk_instance)

            CALL prokyon_set_param_int(pk_instance, descriptor_section, "LMAX")
            CALL prokyon_set_param_flag(pk_instance, descriptor_section, "CUTOFF_MODE")
            CALL prokyon_set_param_realarray(pk_instance, descriptor_section, "CUTOFF", &
                                             cp_unit_from_cp2k(1.0_dp, "angstrom"))
            CALL prokyon_set_param_flag(pk_instance, descriptor_section, "NBAS_RAD_MODE")
            CALL prokyon_set_param_intarray(pk_instance, descriptor_section, "NBAS_RAD")
         END IF

         CALL prokyon_set_param_int(pk_instance, kernel_section, "POWER", &
                                    i_rep_section=ikernel, pk_name="kernel_pow")
         CALL prokyon_set_param_real(pk_instance, kernel_section, "SIGMA", &
                                     scale=cp_unit_from_cp2k(1.0_dp, "kjmol"), &
                                     i_rep_section=ikernel, pk_name="kernel_sigma")
         CALL prokyon_set_param_real(pk_instance, kernel_section, "ENV_THRESH", &
                                     scale=cp_unit_from_cp2k(1.0_dp, "kjmol*angstrom^-1"), &
                                     i_rep_section=ikernel)
         CALL prokyon_set_param_int(pk_instance, kernel_section, "ENV_BUFFER", i_rep_section=ikernel)
         CALL prokyon_set_param_int(pk_instance, kernel_section, "NENVS_AVG", i_rep_section=ikernel)
         CALL prokyon_set_param_int(pk_instance, kernel_section, "NENVS_MIN", i_rep_section=ikernel)

      END DO

   END SUBROUTINE prokyon_send_kernels
#endif

END MODULE prokyon_control_methods
