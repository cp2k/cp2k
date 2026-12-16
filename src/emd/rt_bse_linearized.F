!--------------------------------------------------------------------------------------------------!
!   CP2K: A general program to perform molecular dynamics simulations                              !
!   Copyright 2000-2026 CP2K developers group <https://cp2k.org>                                   !
!                                                                                                  !
!   SPDX-License-Identifier: GPL-2.0-or-later                                                      !
!--------------------------------------------------------------------------------------------------!

! **************************************************************************************************
!> \brief Routines for the propagation of the linearized RT-BSE equations of motion.
!>        Propagates the first-order density matrix response Δρ within the active MO window,
!>        in the Tamm-Dancoff approximation or with the full (A, B) coupling, instead of the
!>        lesser Green's function propagated by rt_bse. Also provides the Liouvillian eigenvalue
!>        diagnostic, which assembles the ABBA-matrix blocks by probing the propagator's Liouvillian
!>        and diagonalizes A (TDA) or reduces A+B and A-B (ABBA).
!> \note  The control is handed directly from cp2k_runs
!>        The initialization and delta-kick routines are adapted from the full RT-BSE
!>        propagator in rt_bse.F.
!> \author Maximilian Graml (03.26)
!> \author Stepan Marek (09.24) - original RT-BSE routines adapted here
! **************************************************************************************************

MODULE rt_bse_linearized
   USE bibliography,                    ONLY: Graml2026b,&
                                              Marek2025,&
                                              cite_reference
   USE cp_cfm_basic_linalg,             ONLY: cp_cfm_gemm,&
                                              cp_cfm_get_diag,&
                                              cp_cfm_norm,&
                                              cp_cfm_scale,&
                                              cp_cfm_scale_and_add,&
                                              cp_cfm_transpose,&
                                              cp_cfm_triangular_multiply
   USE cp_cfm_cholesky,                 ONLY: cp_cfm_cholesky_decompose
   USE cp_cfm_diag,                     ONLY: cp_cfm_heevd
   USE cp_cfm_types,                    ONLY: &
        cp_cfm_create, cp_cfm_get_info, cp_cfm_get_submatrix, cp_cfm_release, cp_cfm_set_all, &
        cp_cfm_set_element, cp_cfm_set_submatrix, cp_cfm_to_cfm, cp_cfm_to_fm, cp_cfm_type, &
        cp_fm_to_cfm
   USE cp_control_types,                ONLY: efield_type
   USE cp_dbcsr_api,                    ONLY: dbcsr_add,&
                                              dbcsr_copy,&
                                              dbcsr_get_info,&
                                              dbcsr_p_type,&
                                              dbcsr_release,&
                                              dbcsr_set
   USE cp_dbcsr_operations,             ONLY: copy_dbcsr_to_fm,&
                                              copy_fm_to_dbcsr
   USE cp_external_control,             ONLY: external_control
   USE cp_fm_basic_linalg,              ONLY: cp_fm_scale_and_add,&
                                              cp_fm_transpose
   USE cp_fm_types,                     ONLY: cp_fm_create,&
                                              cp_fm_get_diag,&
                                              cp_fm_get_info,&
                                              cp_fm_release,&
                                              cp_fm_set_all,&
                                              cp_fm_to_fm_submat_general,&
                                              cp_fm_type
   USE cp_log_handling,                 ONLY: cp_get_default_logger,&
                                              cp_logger_type,&
                                              cp_to_string
   USE cp_output_handling,              ONLY: cp_add_iter_level,&
                                              cp_iterate,&
                                              cp_print_key_finished_output,&
                                              cp_print_key_unit_nr,&
                                              cp_rm_iter_level
   USE dbt_api,                         ONLY: dbt_copy_matrix_to_tensor
   USE efield_utils,                    ONLY: make_field
   USE force_env_methods,               ONLY: force_env_calc_energy_force
   USE force_env_types,                 ONLY: force_env_get,&
                                              force_env_type
   USE global_types,                    ONLY: global_environment_type
   USE input_constants,                 ONLY: &
        custom_env, do_potential_truncated, evGW0, gaussian_env, rtp_bse_ham_gw, &
        rtp_bse_header_bse, rtp_bse_header_ipa, rtp_bse_header_rpa, rtp_bse_header_tdhf, &
        rtp_bse_screening_alpha, rtp_bse_screening_bare, rtp_bse_screening_none, &
        rtp_bse_screening_screened, use_rt_restart
   USE input_cp2k_check,                ONLY: rtbse_kernel_defaults
   USE kinds,                           ONLY: default_string_length,&
                                              dp
   USE machine,                         ONLY: m_walltime
   USE mathconstants,                   ONLY: gaussi,&
                                              twopi,&
                                              z_mone,&
                                              z_one,&
                                              z_zero
   USE moments_utils,                   ONLY: get_reference_point
   USE parallel_gemm_api,               ONLY: parallel_gemm
   USE physcon,                         ONLY: angstrom,&
                                              c_light_au,&
                                              evolt,&
                                              seconds
   USE qs_environment_types,            ONLY: get_qs_env
   USE qs_moments,                      ONLY: build_local_moment_matrix
   USE rt_bse,                          ONLY: get_hartree,&
                                              get_sigma,&
                                              init_hartree,&
                                              rho_metric
   USE rt_bse_io,                       ONLY: &
        check_restart_eps_consistency, check_restart_files_before_scf, &
        initialize_restart_moments_shift, output_field, output_moments, output_mos_contravariant, &
        output_restart_linearized, print_rk4_timestep_info, read_restart_C, read_restart_density, &
        read_restart_info, read_restart_trace, restart_step_count, trim_restart_marker
   USE rt_bse_ri_rs,                    ONLY: compute_hartree_ri_rs,&
                                              compute_hartree_ri_rs_complex,&
                                              compute_hartree_ri_rs_from_diag_complex,&
                                              rt_bse_ri_rs_ensure_V_aux,&
                                              rt_bse_ri_rs_ensure_W0_grid
   USE rt_bse_types,                    ONLY: create_rtbse_env,&
                                              get_ov_layout,&
                                              reference_eigenvalues,&
                                              release_rtbse_env,&
                                              rtbse_env_type
   USE rt_propagation_output,           ONLY: print_ft

!$ USE OMP_LIB, ONLY: omp_get_max_threads

#include "../base/base_uses.f90"

   IMPLICIT NONE

   PRIVATE

   CHARACTER(LEN=*), PARAMETER, PRIVATE :: moduleN = 'rt_bse_linearized'

   ! AUTO_TIMESTEP's steps n_p per period of the fastest EFIELD frequency: the dipole's RK4 error on
   ! the carrier then falls to about that of the GAUSSIAN SIGMA cap
   REAL(KIND=dp), PARAMETER, PRIVATE :: steps_per_period = 10.0_dp

   PUBLIC :: run_propagation_linearized_bse

CONTAINS

! **************************************************************************************************
!> \brief Runs the electron-only real time propagation of the linearized BSE
!> \param force_env Force environment data, entry point of the calculation
! **************************************************************************************************
   SUBROUTINE run_propagation_linearized_bse(force_env)
      TYPE(force_env_type), POINTER                      :: force_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'run_propagation_linearized_bse'

      INTEGER                                            :: handle, i, n_records, restart_set
      LOGICAL                                            :: restart_found, should_stop
      REAL(KIND=dp)                                      :: longest_iteration, run_start, &
                                                            timestep_walltime, &
                                                            timestep_walltime_start
      TYPE(cp_logger_type), POINTER                      :: logger
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s
      TYPE(global_environment_type), POINTER             :: globenv
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Check the restart files, run the SCF and create rtbse_env
      !   2. Fix the frequency window, the time step and the traces, and print the header
      !   3. Set up C_active, the moments, the overlap and ρ^0, and load a restart density and its dipole shift
      !   4. Set up the single-particle Hamiltonian, check it against a restart, set up the kernels
      !   5. Run the Liouvillian eigenvalue diagnostic, if requested
      !   6. Write the t = 0 field and moments, and apply the delta kick of a kick run
      !   7. Propagate: an RK4 step, then the output and restart files of that step, until STEPS or a stop
      !   8. Fourier transform the traces, or after a stop hint at the continuation, and release rtbse_env

      ! 1. Check the restart files, run the SCF and create rtbse_env
      ! the start of this run's setup time in the restart sets' history
      run_start = m_walltime()
      CALL cite_reference(Marek2025)
      CALL cite_reference(Graml2026b)

      ! the restart files are checked against the input before the SCF and GW
      CALL check_restart_files_before_scf(force_env, restart_found, restart_set, n_records)

      CALL cp_warn(__LOCATION__, &
                   "Linearized RT-BSE is under active development. Make sure you understand "// &
                   "the method and validate results before using it for production calculations.")

      logger => cp_get_default_logger()

      ! Run the initial SCF calculation / read SCF restart information
      CALL force_env_calc_energy_force(force_env, calc_force=.FALSE., consistent_energies=.FALSE.)

      ! Allocate all persistant storage and read input that does not need further processing
      CALL create_rtbse_env(rtbse_env, force_env, linearized=.TRUE.)
      ! the set the readers open, chosen before the SCF
      rtbse_env%restart_set = restart_set

      ! 2. Fix the frequency window, the time step and the traces, and print the header
      ! Restart phase 1a: read sim_start + the original run's dt (from the trace header) BEFORE
      ! AUTO_TIMESTEP, so the continuation inherits that dt instead of a window-dependent one.
      IF (restart_found) THEN
         CALL read_restart_info(rtbse_env, n_records)
         ! after a fallback, the marker drops the newer sets that failed the size test before this run writes
         CALL trim_restart_marker(rtbse_env)
      END IF

      CALL initialize_frequency_window(rtbse_env)
      CALL initialize_timestep(rtbse_env)

      ! the FT traces hold one entry per step, so they wait until AUTO_TIMESTEP has fixed STEPS
      ALLOCATE (rtbse_env%moments_trace(rtbse_env%n_spin, 3, rtbse_env%sim_nsteps + 1), &
                source=CMPLX(0.0_dp, 0.0_dp, KIND=dp))
      ALLOCATE (rtbse_env%field_trace(3, rtbse_env%sim_nsteps + 1), source=CMPLX(0.0_dp, 0.0_dp, KIND=dp))
      ALLOCATE (rtbse_env%time_trace(rtbse_env%sim_nsteps + 1), source=0.0_dp)

      ! Restart phase 1b: load the trace prefix now that AUTO_TIMESTEP has sized the trace arrays.
      IF (restart_found) THEN
         CALL read_restart_trace(rtbse_env)
      END IF

      CALL print_linrtbse_header_info(rtbse_env)

      ! 3. Set up C_active, the moments, the overlap and ρ^0, and load a restart density and its dipole shift
      ! Build the truncated MO coefficient slabs C_active(:, first_active_mo..last_active_mo)
      ! used by all AO<->MO transforms in the linearized path.
      CALL populate_C_active(rtbse_env)

      ! Initiate iteration level "MD" in order to copy the structure of other RTP codes
      CALL cp_add_iter_level(logger, "MD")
      ! Initialize non-trivial values
      !  - calculates the moment operators
      CALL initialize_moments(rtbse_env)
      !  - the AO overlap, the one overlap matrix the linearized path reads
      CALL get_qs_env(rtbse_env%qs_env, matrix_s=matrix_s)
      CALL copy_dbcsr_to_fm(matrix_s(1)%matrix, rtbse_env%S_fm)

      !  - populates the fresh SCF density matrix ρ^0
      CALL initialize_density_matrix(rtbse_env)

      ! Restart phase 2: the restart density and its dipole shift, in this run's MO gauge and rotating frame
      IF (restart_found) THEN
         CALL initialize_restart_density(rtbse_env)
      END IF
      ! 4. Set up the single-particle Hamiltonian, check it against a restart, set up the kernels
      !  - calculates/populates the G0W0/KS Hamiltonian, respectively
      CALL initialize_singleparticle_hamiltonian(rtbse_env)
      ! Restart Hamiltonian-consistency heads-up: the stored active eigenvalues against this run's
      CALL check_restart_eps_consistency(rtbse_env)
      !  - sets up the Hartree kernel
      CALL initialize_hartree_potential(rtbse_env)
      !  - sets up the screened-exchange kernel
      CALL initialize_sex_selfenergy(rtbse_env)

      ! 5. Run the Liouvillian eigenvalue diagnostic, if requested
      ! Liouvillian eigenvalue diagnostic (one-shot at init, TDA or ABBA).
      ! Detached from the propagator; safe to call once the kernels are set up.
      IF (rtbse_env%diagnose_liouvillian_eig) THEN
         CALL diagnose_liouvillian_eigenvalues(rtbse_env)
      END IF

      ! 6. Write the t = 0 field and moments, and apply the delta kick of a kick run
      ! Setup the time based on the starting step
      ! dt equals the continued run's: enforced before the SCF, or inherited under AUTO_TIMESTEP
      rtbse_env%sim_time = REAL(rtbse_env%sim_start, dp)*rtbse_env%sim_dt
      ! Output 0 time moments and field
      IF (.NOT. rtbse_env%restart_extracted) THEN
         CALL output_initial_state(rtbse_env)
      END IF

      ! Do not apply the delta kick if we are doing a restart calculation
      IF (rtbse_env%dft_control%rtp_control%apply_delta_pulse .AND. (.NOT. rtbse_env%restart_extracted)) THEN
         CALL apply_delta_pulse_mo(rtbse_env)
      END IF

      ! 7. Propagate: an RK4 step, then the output and restart files of that step, until STEPS or a stop
      CALL record_restart_run(rtbse_env, run_start)
      CALL force_env_get(force_env, globenv=globenv)
      longest_iteration = 0.0_dp
      should_stop = .FALSE.
      ! ********************** Start the time loop **********************
      ! NOTE : Time-loop starts at index sim_start = 0, unless restarted or configured otherwise
      DO i = rtbse_env%sim_start, rtbse_env%sim_nsteps - 1
         timestep_walltime_start = m_walltime()
         CALL propagate_timestep(rtbse_env, i, timestep_walltime_start, timestep_walltime)
         ! the longest iteration so far, which the stop decision weighs; the first knows only its RK4 time
         longest_iteration = MAX(longest_iteration, timestep_walltime)
         CALL decide_stop(rtbse_env, globenv, i, longest_iteration, should_stop)
         ! last=.TRUE. lets the restart key's ADD_LAST write a set of that step
         CALL cp_iterate(logger%iter_info, iter_nr=i, last=(i == rtbse_env%sim_nsteps - 1 .OR. should_stop))
         CALL accept_timestep(rtbse_env, i)
         longest_iteration = MAX(longest_iteration, m_walltime() - timestep_walltime_start)
         IF (should_stop) EXIT
      END DO
      ! ********************** End the time loop **********************

      CALL cp_rm_iter_level(logger, "MD")

      ! 8. Fourier transform the traces, or after a stop hint at the continuation, and release rtbse_env
      CALL finish_propagation(rtbse_env, should_stop)

      ! Deallocate everything
      CALL release_rtbse_env(rtbse_env)

      CALL timestop(handle)
   END SUBROUTINE run_propagation_linearized_bse

! **************************************************************************************************
!> \brief Restart phase 2: sets the dipole shift from this run's ρ^0, overwrites rho from the lab-frame
!>        restart files, bridges it into this run's MO gauge and enters this run's rotating frame.
!> \param rtbse_env RT-BSE environment
!> \author Maximilian Graml (12.26)
! **************************************************************************************************
   SUBROUTINE initialize_restart_density(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_restart_density'

      INTEGER                                            :: handle, i
      REAL(KIND=dp)                                      :: t_start

      CALL timeset(routineN, handle)

      ! rho is still this run's ρ^0, whose dipole the shift compares with the trace's t = 0 record
      CALL initialize_restart_moments_shift(rtbse_env)
      CALL read_restart_density(rtbse_env)
      CALL apply_restart_basis_bridge(rtbse_env)
      ! enter the rotating frame: ρ_OV *= e^{-iΩ_0 t_start}, ρ_VO *= e^{+iΩ_0 t_start}; a no-op when omega_shift=0
      t_start = REAL(rtbse_env%sim_start, dp)*rtbse_env%sim_dt
      DO i = 1, rtbse_env%n_spin
         CALL rotate_rho_phase(rtbse_env, rtbse_env%rho(i), i, -rtbse_env%omega_shift*t_start)
      END DO

      CALL timestop(handle)
   END SUBROUTINE initialize_restart_density

! **************************************************************************************************
!> \brief Writes the field and the moments at t = 0, before any kick, of a run that is not a continuation.
!> \param rtbse_env RT-BSE environment
!> \author Maximilian Graml (12.26)
! **************************************************************************************************
   SUBROUTINE output_initial_state(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'output_initial_state'

      INTEGER                                            :: handle
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: rho_phase_restored

      CALL timeset(routineN, handle)

      NULLIFY (rho_phase_restored)
      CALL update_output_field(rtbse_env)
      ! E_x, E_y, E_z at t = 0, the field before the first step
      IF (rtbse_env%dft_control%apply_efield_field .AND. rtbse_env%unit_nr > 0) THEN
         WRITE (rtbse_env%unit_nr, '(A,T33,3ES16.8)') &
            " RTBSE| Field at t = 0 [a.u.]", rtbse_env%field(1:3)
      END IF
      CALL output_field(rtbse_env, append_opt=.FALSE.)
      CALL build_rho_phase_restored(rtbse_env, rtbse_env%rho, rtbse_env%sim_time, rho_phase_restored)
      CALL output_moments(rtbse_env, rho_phase_restored)

      CALL timestop(handle)
   END SUBROUTINE output_initial_state

! **************************************************************************************************
!> \brief Starts this run's row in the history of each restart set it writes: first step, ranks, threads,
!>        the setup time since run_start and the loop start, from which output_restart_linearized measures
!>        the propagation time.
!> \param rtbse_env RT-BSE environment
!> \param run_start Wall time at the start of the run
!> \author Maximilian Graml (12.26)
! **************************************************************************************************
   SUBROUTINE record_restart_run(rtbse_env, run_start)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      REAL(KIND=dp), INTENT(IN)                          :: run_start

      TYPE(cp_logger_type), POINTER                      :: logger

      logger => cp_get_default_logger()
      rtbse_env%restart_loop_start = m_walltime()
      rtbse_env%restart_run%first_step = rtbse_env%sim_start
      rtbse_env%restart_run%n_ranks = logger%para_env%num_pe
      rtbse_env%restart_run%n_threads = 1
!$    rtbse_env%restart_run%n_threads = omp_get_max_threads()
      rtbse_env%restart_run%setup_time = rtbse_env%restart_loop_start - run_start
   END SUBROUTINE record_restart_run

! **************************************************************************************************
!> \brief Propagates rho by one RK4 step into rho_new and prints the step's electron numbers and wall time.
!> \param rtbse_env RT-BSE environment
!> \param step Index of the step, sim_start to sim_nsteps - 1
!> \param timestep_walltime_start Wall time at the start of the iteration
!> \param timestep_walltime Wall time of the RK4 step and its electron count
!> \author Maximilian Graml (12.26)
! **************************************************************************************************
   SUBROUTINE propagate_timestep(rtbse_env, step, timestep_walltime_start, timestep_walltime)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      INTEGER, INTENT(IN)                                :: step
      REAL(KIND=dp), INTENT(IN)                          :: timestep_walltime_start
      REAL(KIND=dp), INTENT(OUT)                         :: timestep_walltime

      CHARACTER(LEN=*), PARAMETER :: routineN = 'propagate_timestep'

      INTEGER                                            :: handle
      REAL(KIND=dp), DIMENSION(2)                        :: enum_re

      CALL timeset(routineN, handle)

      ! Update the simulation time
      rtbse_env%sim_time = REAL(step, dp)*rtbse_env%sim_dt
      rtbse_env%sim_step = step

      CALL solve_rk4_timestep(rtbse_env, rtbse_env%rho, rtbse_env%rho_new)
      ! Per-spin (alpha/beta) electron numbers; only 1:n_spin entries are used.
      CALL get_electron_number_mo(rtbse_env, rtbse_env%rho_new, enum_re(1:rtbse_env%n_spin))
      timestep_walltime = m_walltime() - timestep_walltime_start
      ! against which output_restart_linearized weighs the time of its writes
      rtbse_env%restart_rk4_walltime = rtbse_env%restart_rk4_walltime + timestep_walltime
      CALL print_rk4_timestep_info(rtbse_env, step, enum_re(1:rtbse_env%n_spin), timestep_walltime)

      CALL timestop(handle)
   END SUBROUTINE propagate_timestep

! **************************************************************************************************
!> \brief Decides whether the run stops early after this step, on an EXIT file or near GLOBAL%WALLTIME; at
!>        the last step the answer is no, the run being complete.
!> \param rtbse_env RT-BSE environment
!> \param globenv Global environment, with the walltime target and the start time of the run
!> \param step Index of the step, sim_start to sim_nsteps - 1
!> \param longest_iteration Wall time of the longest iteration so far, in seconds; this step counts with its
!>        RK4 time only
!> \param should_stop On exit, whether the run stops after this step
!> \author Maximilian Graml (12.26)
! **************************************************************************************************
   SUBROUTINE decide_stop(rtbse_env, globenv, step, longest_iteration, should_stop)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(global_environment_type), POINTER             :: globenv
      INTEGER, INTENT(IN)                                :: step
      REAL(KIND=dp), INTENT(IN)                          :: longest_iteration
      LOGICAL, INTENT(OUT)                               :: should_stop

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'decide_stop'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: target_time

      CALL timeset(routineN, handle)

      ! GLOBAL%WALLTIME stays as given: the run stops once the time left no longer holds this step's restart write and
      ! one more iteration, each at most the longest so far; external_control skips a target that is not positive, which
      ! an empty WALLTIME gives (-1), so a run past its margin gets the smallest positive target instead
      IF (globenv%cp2k_target_time > 0.0_dp) THEN
         target_time = MAX(globenv%cp2k_target_time - 2.0_dp*longest_iteration, TINY(0.0_dp))
      ELSE
         target_time = globenv%cp2k_target_time
      END IF
      CALL external_control(should_stop, "MD", target_time=target_time, start_time=globenv%cp2k_start_time)
      ! at the last step the run is complete, so it still transforms its traces
      should_stop = should_stop .AND. step < rtbse_env%sim_nsteps - 1

      CALL timestop(handle)
   END SUBROUTINE decide_stop

! **************************************************************************************************
!> \brief Accepts one RK4 step: rho_new becomes rho, the field at (step+1)*dt is written, and from rho with
!>        its phase restored the MO density, the moments and the restart files.
!> \param rtbse_env RT-BSE environment
!> \param step Index of the step, sim_start to sim_nsteps - 1
!> \author Maximilian Graml (12.26)
! **************************************************************************************************
   SUBROUTINE accept_timestep(rtbse_env, step)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      INTEGER, INTENT(IN)                                :: step

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'accept_timestep'

      INTEGER                                            :: handle, j
      REAL(KIND=dp)                                      :: t_phys
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: rho_phase_restored

      CALL timeset(routineN, handle)

      NULLIFY (rho_phase_restored)
      ! Update rho
      DO j = 1, rtbse_env%n_spin
         CALL cp_cfm_to_cfm(rtbse_env%rho_new(j), rtbse_env%rho(j))
      END DO
      ! Print the field at the new time
      CALL update_output_field(rtbse_env)
      CALL output_field(rtbse_env)
      ! rho is the rotating-frame density at physical time t_phys = (step+1)*dt.
      ! Build its phase-restored copy once and feed it to all observable/restart sinks.
      t_phys = REAL(step + 1, dp)*rtbse_env%sim_dt
      CALL build_rho_phase_restored(rtbse_env, rtbse_env%rho, t_phys, rho_phase_restored)
      ! If needed, print out the density matrix in MO basis
      CALL output_mos_contravariant(rtbse_env, rho_phase_restored, rtbse_env%rho_section)
      ! Also handles outputting to memory
      CALL output_moments(rtbse_env, rho_phase_restored)
      ! Output restart files, so that a restart resumes at the newest complete set the marker <base>.info names
      CALL output_restart_linearized(rtbse_env, rho_phase_restored)

      CALL timestop(handle)
   END SUBROUTINE accept_timestep

! **************************************************************************************************
!> \brief Fourier transforms the traces of a run that reached MOTION%MD%STEPS, or hints at the
!>        continuation of a stopped one, whose traces end early.
!> \param rtbse_env RT-BSE environment
!> \param stopped_early Whether the run stopped before its last step
!> \author Maximilian Graml (12.26)
! **************************************************************************************************
   SUBROUTINE finish_propagation(rtbse_env, stopped_early)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      LOGICAL, INTENT(IN)                                :: stopped_early

      CHARACTER(LEN=*), PARAMETER :: routineN = 'finish_propagation'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! a stopped run's traces end early: the run that reaches MOTION%MD%STEPS transforms them
      IF (stopped_early) THEN
         CALL cp_hint(__LOCATION__, &
                      "Linearized RT-BSE stopped after step "//TRIM(ADJUSTL(cp_to_string(rtbse_env%sim_step)))// &
                      " of "//TRIM(ADJUSTL(cp_to_string(rtbse_env%sim_nsteps)))//" on an EXIT file or with "// &
                      "less than two iterations left before GLOBAL%WALLTIME, before "// &
                      "DFT%REAL_TIME_PROPAGATION%PRINT%MOMENTS_FT and POLARIZABILITY; with "// &
                      "DFT%REAL_TIME_PROPAGATION%PRINT%RESTART on and its ADD_LAST not NO, both the default, "// &
                      "it wrote a restart set there, which DFT%REAL_TIME_PROPAGATION%INITIAL_WFN RT_RESTART "// &
                      "continues")
      ELSE
         CALL print_ft(rtbse_env%rtp_section, &
                       rtbse_env%moments_trace, &
                       rtbse_env%time_trace, &
                       rtbse_env%field_trace, &
                       rtbse_env%dft_control%rtp_control, &
                       info_opt=rtbse_env%unit_nr)
      END IF

      CALL timestop(handle)
   END SUBROUTINE finish_propagation

! **************************************************************************************************
!> \brief Sets the frequency window the propagation must resolve: Ω_max = max_p ε_p - min_p ε_p over
!>        the active MOs of all spins, or, with TDA_SHIFT_TO_FIRST_PEAK, the rotating-frame shift
!>        Ω_0 = ε^ai_min = min_a ε_a - max_i ε_i and Ω_max = ε^ai_max - ε^ai_min over the active OV
!>        pairs, with the shift diagnostics on stdout. Without an active OV pair, with a lowest OV gap
!>        that is not positive, or with a spread of the active OV gaps of at most 1e-8 times the
!>        lowest, no shift is applied: the full window, with a warning.
!> \param rtbse_env Entry point - rtbse environment
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE initialize_frequency_window(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_frequency_window'

      INTEGER                                            :: handle, i_first, i_last, ispin
      REAL(KIND=dp) :: eps_max_ai, eps_min_ai, eps_occ_max, eps_occ_min, eps_virt_max, &
         eps_virt_min, eps_window_max, eps_window_min, omega_max
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eps_s

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Ω_max, the full width of the active window over all spins
      !   2. TDA first-peak shift: the occupied and virtual ranges of the active OV pairs
      !   3. No shift on an empty, inverted or roundoff-flat window; else Ω_0 = eps_min_ai, Ω_max = Δ

      ! 1. Ω_max, the full width of the active window over all spins
      i_first = rtbse_env%first_active_mo
      i_last = rtbse_env%last_active_mo

      ! the active window's full width over all spins
      eps_window_max = -HUGE(0.0_dp)
      eps_window_min = HUGE(0.0_dp)
      DO ispin = 1, rtbse_env%n_spin
         eps_s => reference_eigenvalues(rtbse_env%bs_env, rtbse_env%ham_reference_type, ispin)
         eps_window_max = MAX(eps_window_max, MAXVAL(eps_s(i_first:i_last)))
         eps_window_min = MIN(eps_window_min, MINVAL(eps_s(i_first:i_last)))
      END DO
      omega_max = eps_window_max - eps_window_min

      ! 2. TDA first-peak shift: the occupied and virtual ranges of the active OV pairs
      ! First-peak shift (TDA only): set Ω_0 = eps_min_ai so the lowest
      ! active OV mode oscillates at zero frequency in the rotating frame
      ! (RK4-exact for peak 1). omega_max is the full active OV width
      ! Delta = eps_max_ai - eps_min_ai, where eps_ai = eps_a - eps_i runs
      ! over the active OV pairs only (i in active occupied, a in active
      ! virtual).
      rtbse_env%omega_shift = 0.0_dp
      IF (rtbse_env%tda_shift_to_first_peak) THEN
         eps_occ_min = HUGE(0.0_dp)
         eps_occ_max = -HUGE(0.0_dp)
         eps_virt_min = HUGE(0.0_dp)
         eps_virt_max = -HUGE(0.0_dp)
         DO ispin = 1, rtbse_env%n_spin
            eps_s => reference_eigenvalues(rtbse_env%bs_env, rtbse_env%ham_reference_type, ispin)
            ! Active occupied window: first_active_mo .. n_occ(ispin)
            IF (rtbse_env%n_occ(ispin) >= i_first) THEN
               eps_occ_min = MIN(eps_occ_min, MINVAL(eps_s(i_first:rtbse_env%n_occ(ispin))))
               eps_occ_max = MAX(eps_occ_max, MAXVAL(eps_s(i_first:rtbse_env%n_occ(ispin))))
            END IF
            ! Active virtual window: n_occ(ispin)+1 .. last_active_mo
            IF (rtbse_env%n_occ(ispin) < i_last) THEN
               eps_virt_min = MIN(eps_virt_min, MINVAL(eps_s(rtbse_env%n_occ(ispin) + 1:i_last)))
               eps_virt_max = MAX(eps_virt_max, MAXVAL(eps_s(rtbse_env%n_occ(ispin) + 1:i_last)))
            END IF
         END DO

         ! 3. No shift on an empty, inverted or roundoff-flat window; else Ω_0 = eps_min_ai, Ω_max = Δ
         IF (eps_occ_max <= -HUGE(0.0_dp) .OR. eps_virt_min >= HUGE(0.0_dp)) THEN
            CALL cp_warn(__LOCATION__, &
                         "DFT%REAL_TIME_PROPAGATION%RTBSE%TDA_SHIFT_TO_FIRST_PEAK: the active MO window holds "// &
                         "no occupied-virtual pair, so no first-peak shift is applied")
         ELSE IF (eps_virt_min <= eps_occ_max) THEN
            ! a degenerate or inverted window has no positive Ω_0 to rotate by; it keeps the full window
            CALL cp_warn(__LOCATION__, &
                         "DFT%REAL_TIME_PROPAGATION%RTBSE%TDA_SHIFT_TO_FIRST_PEAK: the lowest occupied-virtual "// &
                         "gap of the active window is not positive, so no first-peak shift is applied")
         ELSE IF ((eps_virt_max - eps_occ_min) - (eps_virt_min - eps_occ_max) <= &
                  1.0E-8_dp*(eps_virt_min - eps_occ_max)) THEN
            ! a spread at roundoff (at most 1e-8 times the lowest gap) sets t* near infinity, AUTO_TIMESTEP one step
            CALL cp_warn(__LOCATION__, &
                         "DFT%REAL_TIME_PROPAGATION%RTBSE%TDA_SHIFT_TO_FIRST_PEAK: the occupied-virtual gaps of "// &
                         "the active window spread by at most 1e-8 times the lowest gap, so the shifted frame "// &
                         "leaves no width to bound the time step and no first-peak shift is applied")
         ELSE
            eps_min_ai = eps_virt_min - eps_occ_max
            eps_max_ai = eps_virt_max - eps_occ_min
            rtbse_env%omega_shift = eps_min_ai
            omega_max = eps_max_ai - eps_min_ai
            IF (rtbse_env%unit_nr > 0) THEN
               WRITE (rtbse_env%unit_nr, '(A)') &
                  " RTBSE| ---------- First-peak shift diagnostics (TDA, active OV pairs) ---------"
               WRITE (rtbse_env%unit_nr, '(A,F14.6,A,F14.6)') &
                  " RTBSE|   eps_occ  [eV] min / max =", eps_occ_min*evolt, &
                  " /", eps_occ_max*evolt
               WRITE (rtbse_env%unit_nr, '(A,F14.6,A,F14.6)') &
                  " RTBSE|   eps_virt [eV] min / max =", eps_virt_min*evolt, &
                  " /", eps_virt_max*evolt
               WRITE (rtbse_env%unit_nr, '(A,F14.6,A,F14.6)') &
                  " RTBSE|   eps_ai   [eV] min / max =", eps_min_ai*evolt, &
                  " /", eps_max_ai*evolt
               WRITE (rtbse_env%unit_nr, '(A,F14.6)') &
                  " RTBSE|   omega_shift [eV]        =", rtbse_env%omega_shift*evolt
               WRITE (rtbse_env%unit_nr, '(A,F14.6)') &
                  " RTBSE|   omega_max   [eV] (full) =", omega_max*evolt
               WRITE (rtbse_env%unit_nr, '(A)') &
                  " RTBSE| ------------------------------------------------------------------------"
            END IF
         END IF
      END IF

      rtbse_env%omega_max = omega_max

      CALL timestop(handle)
   END SUBROUTINE initialize_frequency_window

! **************************************************************************************************
!> \brief Sets the time step bound t* and, under AUTO_TIMESTEP, TIMESTEP and STEPS.
!>        t* = MIN(2√2 / Ω_max, 2π / (n_p Ω_src), σ_min): the RK4 stability bound of the window of
!>        initialize_frequency_window and, with an EFIELD, n_p = 10 steps per period of the fastest EFIELD
!>        frequency Ω_src = max_f (ω_L,f + Ω_0) and the smallest GAUSSIAN width σ_min (ω_L,f = 2π c/λ_f, zero
!>        without a carrier or for CUSTOM; Ω_0 the first-peak shift). The field terms bound accuracy, not
!>        stability, and a CUSTOM table's own frequencies are not seen. AUTO_TIMESTEP covers STEPS*TIMESTEP
!>        within t*/g (g = 1 for TDA, 4 without); a continuation inherits the stored dt and rescales STEPS.
!> \param rtbse_env Entry point - rtbse environment, with omega_max and omega_shift set
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE initialize_timestep(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_timestep'

      CHARACTER(LEN=24)                                  :: grace_clause
      CHARACTER(LEN=256)                                 :: hint_msg
      INTEGER                                            :: handle, i_field, n_steps_new
      LOGICAL                                            :: continuation, has_custom_field
      REAL(KIND=dp)                                      :: grace_factor, omega_carrier, omega_src, &
                                                            rk4_bound, sigma_min, sim_dt_as, &
                                                            total_time
      TYPE(efield_type), POINTER                         :: efield

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. The RK4 bound 2√2 / Ω_max; refuse a non-positive Ω_max or TIMESTEP
      !   2. t* from the RK4 bound and the EFIELD's frequency and widths; warn about a CUSTOM field under AUTO_TIMESTEP
      !   3. The grace factor g, 1 in TDA and 4 in ABBA, and whether this run continues one
      !   4. Continuation: inherit the stored dt and rescale STEPS to the propagation time
      !   5. Fresh run: the largest dt ≤ t*/g (to 1e-9) that tiles the propagation time
      !   6. Continuation: refuse a dt above this run's RK4 bound, warn above t*/g (to 1e-9)

      ! 1. The RK4 bound 2√2 / Ω_max; refuse a non-positive Ω_max or TIMESTEP
      IF (rtbse_env%omega_max > 0.0_dp) THEN
         ! 2√2 / Ω_max  (a.u.; imaginary-axis RK4 bound |R(iy)| ≤ 1 at y = 2√2)
         rk4_bound = 2.0_dp*SQRT(2.0_dp)/rtbse_env%omega_max
      ELSE
         CALL cp_abort(__LOCATION__, &
                       "Error in estimating maximum timestep: largest KS/GW gap is "// &
                       "non-positive. Check the active MO window (cutoffs) and the "// &
                       "eigenvalues.")
      END IF

      IF (rtbse_env%sim_dt <= 0.0_dp) THEN
         CALL cp_abort(__LOCATION__, &
                       "Linearized RT-BSE needs a positive MOTION%MD%TIMESTEP")
      END IF
      rtbse_env%sim_dt_input = rtbse_env%sim_dt

      ! 2. t* from the RK4 bound and the EFIELD's frequency and widths; warn about a CUSTOM field under AUTO_TIMESTEP
      rtbse_env%maximum_timestep = rk4_bound
      rtbse_env%maximum_timestep_set_by = "RK4 stability"
      IF (rtbse_env%dft_control%apply_efield_field) THEN
         omega_src = 0.0_dp
         sigma_min = HUGE(0.0_dp)
         has_custom_field = .FALSE.
         DO i_field = 1, SIZE(rtbse_env%dft_control%efield_fields)
            efield => rtbse_env%dft_control%efield_fields(i_field)%efield
            ! ω_L = 2π c/λ as make_field's carrier; none without a WAVELENGTH or for CUSTOM
            IF (efield%envelop_id /= custom_env .AND. efield%wavelength > EPSILON(0.0_dp)) THEN
               omega_carrier = twopi*c_light_au/efield%wavelength
            ELSE
               omega_carrier = 0.0_dp
            END IF
            ! in the first-peak frame the source's OV block oscillates at up to ω_L + Ω_0
            omega_src = MAX(omega_src, omega_carrier + rtbse_env%omega_shift)
            ! SIGMA, which the input check requires positive
            IF (efield%envelop_id == gaussian_env) sigma_min = MIN(sigma_min, efield%envelop_r_vars(2))
            IF (efield%envelop_id == custom_env) has_custom_field = .TRUE.
         END DO
         IF (omega_src > 0.0_dp) THEN
            IF (twopi/(steps_per_period*omega_src) < rtbse_env%maximum_timestep) THEN
               rtbse_env%maximum_timestep = twopi/(steps_per_period*omega_src)
               rtbse_env%maximum_timestep_set_by = "EFIELD frequency"
            END IF
         END IF
         IF (sigma_min < rtbse_env%maximum_timestep) THEN
            rtbse_env%maximum_timestep = sigma_min
            rtbse_env%maximum_timestep_set_by = "GAUSSIAN SIGMA"
         END IF
         rtbse_env%field_omega_src = omega_src
         IF (sigma_min < HUGE(0.0_dp)) rtbse_env%field_sigma_min = sigma_min
         ! a continuation can change neither the EFIELD nor the time step, so only a fresh run warns
         IF (has_custom_field .AND. rtbse_env%auto_timestep .AND. rtbse_env%sim_start == 0) THEN
            CALL cp_warn(__LOCATION__, &
                         "DFT%REAL_TIME_PROPAGATION%RTBSE%AUTO_TIMESTEP does not bound the time step by the "// &
                         "samples of a DFT%EFIELD with ENVELOP CUSTOM (CUSTOM_ENV%TIMESTEP); the run nevertheless "// &
                         "uses the t* of the run header. To resolve the samples, switch AUTO_TIMESTEP off and set "// &
                         "MOTION%MD%TIMESTEP and MOTION%MD%STEPS by hand.")
         END IF
      END IF

      ! 3. The grace factor g, 1 in TDA and 4 in ABBA, and whether this run continues one
      ! ABBA takes a quarter of t*, a margin chosen by hand; TDA takes t*
      IF (rtbse_env%tda_active) THEN
         grace_factor = 1.0_dp
      ELSE
         grace_factor = 4.0_dp
      END IF
      ! a continuation, whose trace header gave the dt of the run being continued
      continuation = rtbse_env%dft_control%rtp_control%initial_wfn == use_rt_restart .AND. &
                     rtbse_env%sim_dt_restart > 0.0_dp

      IF (rtbse_env%auto_timestep) THEN
         ! the propagation time STEPS*TIMESTEP as input, which AUTO_TIMESTEP keeps
         total_time = REAL(MAX(0, rtbse_env%sim_nsteps), dp)*rtbse_env%sim_dt
         IF (continuation) THEN
            ! 4. Continuation: inherit the stored dt and rescale STEPS to the propagation time
            ! the trace fixes dt; a dt recomputed from the longer run would leave its time grid
            n_steps_new = restart_step_count(rtbse_env%sim_nsteps, rtbse_env%sim_dt, &
                                             rtbse_env%sim_dt_restart)
            rtbse_env%sim_dt = rtbse_env%sim_dt_restart
            rtbse_env%sim_nsteps = n_steps_new
            sim_dt_as = rtbse_env%sim_dt*seconds*1e18_dp
            WRITE (hint_msg, '(A,F16.4,A,I0,A)') &
               'AUTO_TIMESTEP on restart: inheriting original TIMESTEP ', sim_dt_as, &
               ' as and setting STEPS to ', n_steps_new, '.'
            CALL cp_hint(__LOCATION__, TRIM(hint_msg))
         ELSE
            ! 5. Fresh run: the largest dt ≤ t*/g (to 1e-9) that tiles the propagation time
            ! SIGMA and the run time are input times, so their ratio can be a whole number that rounding
            ! lifts by a few ulp; 1e-9, far above that rounding, keeps it whole and lets dt exceed t*/g by at
            ! most 1e-9 relative
            n_steps_new = MAX(1, CEILING(total_time/(rtbse_env%maximum_timestep/grace_factor)*(1.0_dp - 1.0E-9_dp)))
            rtbse_env%sim_dt = total_time/REAL(n_steps_new, dp)
            rtbse_env%sim_nsteps = n_steps_new
            sim_dt_as = rtbse_env%sim_dt*seconds*1e18_dp
            WRITE (hint_msg, '(A,F16.4,A,I0,A)') &
               'AUTO_TIMESTEP enabled. Resetting TIMESTEP to ', sim_dt_as, &
               ' as and STEPS to ', n_steps_new, '.'
            CALL cp_hint(__LOCATION__, TRIM(hint_msg))
         END IF
      END IF

      ! 6. Continuation: refuse a dt above this run's RK4 bound, warn above t*/g (to 1e-9)
      ! the trace fixes dt and this run's eigenvalues set the bound: a changed TDA_SHIFT_TO_FIRST_PEAK or
      ! active window can lower the bound below that dt, and RK4 then diverges; the field's terms of t* bound
      ! accuracy only and g is a margin chosen by hand, so above t*/g the run warns; a shift switched on can lower t*
      IF (continuation) THEN
         IF (rtbse_env%sim_dt > rk4_bound) THEN
            CALL cp_abort(__LOCATION__, &
                          "RT_RESTART: the time step of the run being continued ("// &
                          TRIM(ADJUSTL(cp_to_string(rtbse_env%sim_dt*seconds*1e18_dp, '(F12.4)')))// &
                          " as) exceeds this run's RK4 stability limit ("// &
                          TRIM(ADJUSTL(cp_to_string(rk4_bound*seconds*1e18_dp, '(F12.4)')))// &
                          " as); set DFT%REAL_TIME_PROPAGATION%RTBSE%TDA_SHIFT_TO_FIRST_PEAK, ENERGY_CUTOFF_OCC "// &
                          "and ENERGY_CUTOFF_EMPTY as in that run, or start again with AUTO_TIMESTEP or a "// &
                          "MOTION%MD%TIMESTEP of at most "// &
                          TRIM(ADJUSTL(cp_to_string(rk4_bound*seconds*1e18_dp, '(F12.4)')))//" as")
         ELSE IF (rtbse_env%sim_dt > rtbse_env%maximum_timestep/grace_factor*(1.0_dp + 1.0E-9_dp)) THEN
            ! step 5's dt may exceed t*/g by 1e-9 relative, and its continuation must not warn
            IF (rtbse_env%tda_active) THEN
               grace_clause = ""
            ELSE
               grace_clause = "/4 without TDA"
            END IF
            CALL cp_warn(__LOCATION__, &
                         "RT_RESTART: the time step stored by the run being continued, "// &
                         TRIM(ADJUSTL(cp_to_string(rtbse_env%sim_dt*seconds*1e18_dp, '(F12.4)')))// &
                         " as, exceeds this run's t*"//TRIM(grace_clause)//" ("// &
                         TRIM(ADJUSTL(cp_to_string(rtbse_env%maximum_timestep/grace_factor*seconds*1e18_dp, &
                                                   '(F12.4)')))//" as, set by "// &
                         TRIM(rtbse_env%maximum_timestep_set_by)//"); the run nevertheless propagates at that "// &
                         "time step. Start again with AUTO_TIMESTEP to stay below it.")
         END IF
      END IF

      CALL timestop(handle)
   END SUBROUTINE initialize_timestep

! **************************************************************************************************
!> \brief Prints the linRTBSE run header to stdout: active-MO window (first/last/count), the
!>        occupied/virtual energy cutoffs, the kernel that runs, and the time step with the bound
!>        that sets t* and its sampling of the EFIELD.
!> \param rtbse_env Entry point - rtbse environment
! **************************************************************************************************
   SUBROUTINE print_linrtbse_header_info(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      INTEGER                                            :: ispin, n_steps
      REAL(KIND=dp)                                      :: e_first, e_last, fft_resolution, &
                                                            nyquist_frequency, total_time
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eps_s

      ! Steps:
      !   1. Propagation window, FFT resolution and Nyquist frequency
      !   2. Banner, the drive (delta pulse or EFIELD) and TDA settings
      !   3. Time step with the bound that sets t* and its sampling of the EFIELD, propagation time and frequency limits
      !   4. Single-particle eigenvalues the propagation uses
      !   5. Active MO window and its KS and QP edges
      !   6. The kernel that runs, with its warnings on every rank

      ! 1. Propagation window, FFT resolution and Nyquist frequency
      n_steps = MAX(0, rtbse_env%sim_nsteps)
      total_time = REAL(n_steps, dp)*rtbse_env%sim_dt
      fft_resolution = 0.0_dp
      nyquist_frequency = 0.0_dp
      IF (total_time > 0.0_dp) fft_resolution = twopi/total_time
      IF (rtbse_env%sim_dt > 0.0_dp) nyquist_frequency = twopi/(2.0_dp*rtbse_env%sim_dt)

      IF (rtbse_env%unit_nr > 0) THEN
         ! 2. Banner, the drive (delta pulse or EFIELD) and TDA settings
         WRITE (rtbse_env%unit_nr, *) ''
         WRITE (rtbse_env%unit_nr, '(A)') ' /-----------------------------------------------'// &
            '------------------------------\'
         WRITE (rtbse_env%unit_nr, '(A)') ' |                                               '// &
            '                              |'
         WRITE (rtbse_env%unit_nr, '(A)') ' |              Linearized Real Time Bethe-Salpeter Propagation'// &
            '                |'
         WRITE (rtbse_env%unit_nr, '(A)') ' |                                               '// &
            '                              |'
         WRITE (rtbse_env%unit_nr, '(A)') ' \-----------------------------------------------'// &
            '------------------------------/'
         WRITE (rtbse_env%unit_nr, *) ''

         WRITE (rtbse_env%unit_nr, '(A18,L62)') ' Apply delta pulse', &
            rtbse_env%dft_control%rtp_control%apply_delta_pulse
         WRITE (rtbse_env%unit_nr, '(A,T71,L10)') ' Apply DFT%EFIELD', &
            rtbse_env%dft_control%apply_efield_field
         WRITE (rtbse_env%unit_nr, '(A)') ''
         WRITE (rtbse_env%unit_nr, '(A,T71,L10)') ' Use Tamm-Dancoff approximation', &
            rtbse_env%tda_active
         IF (rtbse_env%tda_active) THEN
            WRITE (rtbse_env%unit_nr, '(A,T71,L10)') ' TDA first-peak shift active', &
               rtbse_env%omega_shift > 0.0_dp
            IF (rtbse_env%omega_shift > 0.0_dp) THEN
               WRITE (rtbse_env%unit_nr, '(A,T65,F16.6)') ' TDA first-peak shift Omega_0 [eV]:', &
                  rtbse_env%omega_shift*evolt
            END IF
         END IF

         WRITE (rtbse_env%unit_nr, '(A)') ''

         ! 3. Time step with the bound that sets t* and its sampling of the EFIELD, propagation time and frequency limits
         WRITE (rtbse_env%unit_nr, '(A,T65,F16.4)') ' Maximum timestep t* [as]:', &
            rtbse_env%maximum_timestep*seconds*1e18_dp
         WRITE (rtbse_env%unit_nr, '(A,T57,A24)') ' Bound that sets t*:', ADJUSTR(rtbse_env%maximum_timestep_set_by)
         IF (rtbse_env%auto_timestep) THEN
            WRITE (rtbse_env%unit_nr, '(A,T65,F16.4)') ' MOTION%MD%TIMESTEP as input [as]:', &
               rtbse_env%sim_dt_input*seconds*1e18_dp
         END IF
         WRITE (rtbse_env%unit_nr, '(A,T65,F16.4)') ' Applied timestep [as]:', &
            rtbse_env%sim_dt*seconds*1e18_dp
         ! how finely the applied timestep samples the drive: its GAUSSIAN width and its fastest EFIELD period
         IF (rtbse_env%field_sigma_min > 0.0_dp) THEN
            WRITE (rtbse_env%unit_nr, '(A,T65,F16.4)') ' Applied timestep over the smallest GAUSSIAN SIGMA:', &
               rtbse_env%sim_dt/rtbse_env%field_sigma_min
         END IF
         IF (rtbse_env%field_omega_src > 0.0_dp) THEN
            WRITE (rtbse_env%unit_nr, '(A,T65,F16.4)') ' Applied timesteps per period of the fastest EFIELD frequency:', &
               twopi/(rtbse_env%field_omega_src*rtbse_env%sim_dt)
         END IF
         WRITE (rtbse_env%unit_nr, '(A,T71,I10)') ' Number of propagation steps:', n_steps
         WRITE (rtbse_env%unit_nr, '(A,T65,F16.4)') ' Total propagation time [as]:', &
            total_time*seconds*1e18_dp
         WRITE (rtbse_env%unit_nr, '(A,T65,F16.6)') ' Estimated FFT frequency resolution without interpolation [eV]:', &
            fft_resolution*evolt
         WRITE (rtbse_env%unit_nr, '(A,T65,F16.6)') ' Nyquist frequency [eV]:', &
            nyquist_frequency*evolt
         WRITE (rtbse_env%unit_nr, '(A,T65,F16.6)') ' Estimated maximum oscillation frequency (gap-based) [eV]:', &
            rtbse_env%omega_max*evolt

         ! 4. Single-particle eigenvalues the propagation uses
         ! Which single-particle eigenvalues the propagation uses. bs_env%eigenval_GW carries the
         ! result of the highest GW flavour requested.
         IF (rtbse_env%ham_reference_type == rtp_bse_ham_gw) THEN
            IF (rtbse_env%bs_env%gw_flavour == evGW0) THEN
               WRITE (rtbse_env%unit_nr, '(A,T75,A6)') &
                  ' GW flavor for computing GW eigenvalues used in RT-BSE:', ' evGW0'
            ELSE
               WRITE (rtbse_env%unit_nr, '(A,T75,A6)') &
                  ' GW flavor for computing GW eigenvalues used in RT-BSE:', '  G0W0'
            END IF
         ELSE
            WRITE (rtbse_env%unit_nr, '(A,T75,A6)') &
               ' Single-particle eigenvalues used in RT-BSE:', '   SCF'
         END IF

         ! 5. Active MO window and its KS and QP edges
         ! Active MO window (energy-cutoff truncation) for linearized RT-BSE
         IF (rtbse_env%rtbse_energy_cutoff_occ > 0.0_dp) THEN
            WRITE (rtbse_env%unit_nr, '(A,T71,F10.3)') ' Active-window occupied energy cutoff [eV]:', &
               rtbse_env%rtbse_energy_cutoff_occ*evolt
         ELSE
            WRITE (rtbse_env%unit_nr, '(A,T71,A10)') ' Active-window occupied energy cutoff [eV]:', '  disabled'
         END IF
         IF (rtbse_env%rtbse_energy_cutoff_empty > 0.0_dp) THEN
            WRITE (rtbse_env%unit_nr, '(A,T71,F10.3)') ' Active-window virtual energy cutoff [eV]:', &
               rtbse_env%rtbse_energy_cutoff_empty*evolt
         ELSE
            WRITE (rtbse_env%unit_nr, '(A,T71,A10)') ' Active-window virtual energy cutoff [eV]:', '  disabled'
         END IF
         WRITE (rtbse_env%unit_nr, '(A,T71,I10)') ' First active occupied MO index:', rtbse_env%first_active_mo
         WRITE (rtbse_env%unit_nr, '(A,T71,I10)') ' Last active virtual MO index:', rtbse_env%last_active_mo
         WRITE (rtbse_env%unit_nr, '(A,T71,I10)') ' Number of active MOs:', rtbse_env%mo_active
         IF (rtbse_env%active_mo_truncation) THEN
            ! The window is cut on the DFT axis but propagated on the QP axis, so the QP edges may
            ! exceed the nominal cutoff. Print both so the window can be checked against the input.
            DO ispin = 1, rtbse_env%n_spin
               e_first = (rtbse_env%bs_env%eigenval_scf_Gamma(rtbse_env%first_active_mo, ispin) - &
                          rtbse_env%bs_env%eigenval_scf_Gamma(rtbse_env%n_occ(ispin), ispin))*evolt
               e_last = (rtbse_env%bs_env%eigenval_scf_Gamma(rtbse_env%last_active_mo, ispin) - &
                         rtbse_env%bs_env%eigenval_scf_Gamma(rtbse_env%n_occ(ispin) + 1, ispin))*evolt
               WRITE (rtbse_env%unit_nr, '(A,I1,A,T71,F10.3)') ' Spin ', ispin, &
                  ' first active MO, E - E_HOMO (KS) [eV]:', e_first
               WRITE (rtbse_env%unit_nr, '(A,I1,A,T71,F10.3)') ' Spin ', ispin, &
                  ' last active MO, E - E_LUMO (KS) [eV]:', e_last
               IF (rtbse_env%ham_reference_type == rtp_bse_ham_gw) THEN
                  eps_s => reference_eigenvalues(rtbse_env%bs_env, rtbse_env%ham_reference_type, ispin)
                  e_first = (eps_s(rtbse_env%first_active_mo) - eps_s(rtbse_env%n_occ(ispin)))*evolt
                  e_last = (eps_s(rtbse_env%last_active_mo) - eps_s(rtbse_env%n_occ(ispin) + 1))*evolt
                  WRITE (rtbse_env%unit_nr, '(A,I1,A,T71,F10.3)') ' Spin ', ispin, &
                     ' first active MO, E - E_HOMO (QP) [eV]:', e_first
                  WRITE (rtbse_env%unit_nr, '(A,I1,A,T71,F10.3)') ' Spin ', ispin, &
                     ' last active MO, E - E_LUMO (QP) [eV]:', e_last
               END IF
            END DO
         END IF
      END IF

      ! 6. The kernel that runs, with its warnings on every rank
      CALL print_kernel_choice(rtbse_env)

   END SUBROUTINE print_linrtbse_header_info

! **************************************************************************************************
!> \brief Prints the kernel the linearized RT-BSE runs, with a warning or hint where its input goes
!>        unused or unvalidated.
!> \param rtbse_env RT-BSE environment with its kernel switches, screening and RI choice set
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE print_kernel_choice(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=24)                                  :: exchange
      CHARACTER(LEN=8)                                   :: energies_name, header_name, &
                                                            screening_name
      CHARACTER(LEN=default_string_length)               :: departure_text, kernel_text, &
                                                            screening_source
      INTEGER                                            :: default_energies, default_screening, &
                                                            header
      LOGICAL                                            :: bare_v

      ! Steps:
      !   1. Names of the header, ENERGIES and SCREENING, and the header's defaults
      !   2. The KERNEL lines, ALPHA under SCREENING ALPHA, and DEBUG_DISABLE_HARTREE where set
      !   3. Where ENERGIES or SCREENING departs from the header's default: what runs
      !   4. The V the exchange kernel takes under SCREENING BARE or ALPHA
      !   5. Warnings and the hint, on every rank

      ! 1. Names of the header, ENERGIES and SCREENING, and the header's defaults
      header = rtbse_env%dft_control%rtp_control%rtbse_kernel_header
      CALL rtbse_kernel_defaults(header, default_energies, default_screening)
      bare_v = rtbse_env%screening == rtp_bse_screening_bare .OR. &
               rtbse_env%screening == rtp_bse_screening_alpha
      SELECT CASE (header)
      CASE (rtp_bse_header_bse)
         header_name = "BSE"
      CASE (rtp_bse_header_rpa)
         header_name = "RPA"
      CASE (rtp_bse_header_tdhf)
         header_name = "TDHF"
      CASE DEFAULT
         header_name = "IPA"
      END SELECT
      IF (rtbse_env%ham_reference_type == rtp_bse_ham_gw) THEN
         energies_name = "GW"
      ELSE
         energies_name = "SCF"
      END IF
      ! the SCREENING keyword value and the exchange kernel it runs, as step 3's departure line names them
      SELECT CASE (rtbse_env%screening)
      CASE (rtp_bse_screening_screened)
         screening_name = "SCREENED"
         exchange = "screened exchange"
      CASE (rtp_bse_screening_bare)
         screening_name = "BARE"
         exchange = "bare exchange"
      CASE (rtp_bse_screening_alpha)
         screening_name = "ALPHA"
         exchange = "alpha-scaled exchange"
      CASE DEFAULT
         screening_name = "NONE"
         exchange = "no exchange"
      END SELECT

      ! 2. The KERNEL lines, ALPHA under SCREENING ALPHA, and DEBUG_DISABLE_HARTREE where set
      IF (rtbse_env%unit_nr > 0) THEN
         WRITE (rtbse_env%unit_nr, '(A)') ''
         WRITE (rtbse_env%unit_nr, '(A,T71,A10)') ' RTBSE| KERNEL header', ADJUSTR(header_name)
         WRITE (rtbse_env%unit_nr, '(A,T71,A10)') ' RTBSE| KERNEL%ENERGIES', ADJUSTR(energies_name)
         WRITE (rtbse_env%unit_nr, '(A,T71,A10)') ' RTBSE| KERNEL%SCREENING', ADJUSTR(screening_name)
         IF (rtbse_env%screening == rtp_bse_screening_alpha) THEN
            WRITE (rtbse_env%unit_nr, '(A,T71,F10.4)') ' RTBSE| KERNEL%ALPHA', rtbse_env%alpha_screening
         END IF
         ! outside IPA only DEBUG_DISABLE_HARTREE turns the Hartree kernel off
         IF (.NOT. rtbse_env%kernel_hartree .AND. header /= rtp_bse_header_ipa) THEN
            WRITE (rtbse_env%unit_nr, '(A,T71,A10)') ' RTBSE| DEBUG_DISABLE_HARTREE', 'T'
         END IF
         ! 3. Where ENERGIES or SCREENING departs from the header's default: what runs
         IF (rtbse_env%ham_reference_type /= default_energies .OR. &
             rtbse_env%screening /= default_screening) THEN
            IF (rtbse_env%ham_reference_type /= default_energies) THEN
               departure_text = TRIM(energies_name)//" energies"
            ELSE
               departure_text = ""
            END IF
            IF (rtbse_env%screening /= default_screening) THEN
               IF (LEN_TRIM(departure_text) > 0) departure_text = TRIM(departure_text)//" and"
               departure_text = TRIM(departure_text)//" "//TRIM(exchange)
            END IF
            departure_text = TRIM(header_name)//" header with "//TRIM(ADJUSTL(departure_text))//":"
            IF (.NOT. rtbse_env%kernel_hartree .AND. .NOT. rtbse_env%kernel_exchange) THEN
               kernel_text = "no kernel"
            ELSE IF (.NOT. rtbse_env%kernel_exchange) THEN
               kernel_text = "Hartree only"
            ELSE IF (.NOT. rtbse_env%kernel_hartree) THEN
               kernel_text = TRIM(exchange)//" only"
            ELSE
               kernel_text = "Hartree and "//TRIM(exchange)
            END IF
            kernel_text = TRIM(kernel_text)//" on "//TRIM(energies_name)//" energies"
            ! one line where it fits 80 columns, else the departure and what runs on two
            IF (LEN(' RTBSE| ') + LEN_TRIM(departure_text) + 1 + LEN_TRIM(kernel_text) <= 80) THEN
               WRITE (rtbse_env%unit_nr, '(A)') ' RTBSE| '//TRIM(departure_text)//' '//TRIM(kernel_text)
            ELSE
               WRITE (rtbse_env%unit_nr, '(A)') ' RTBSE| '//TRIM(departure_text)
               WRITE (rtbse_env%unit_nr, '(A)') ' RTBSE|   '//TRIM(kernel_text)
            END IF
         END IF
         ! 4. The V the exchange kernel takes under SCREENING BARE or ALPHA
         ! scaled by ALPHA under SCREENING ALPHA
         IF (bare_v) THEN
            IF (.NOT. rtbse_env%rirs_kernel) THEN
               WRITE (rtbse_env%unit_nr, '(A)') &
                  ' RTBSE| Exchange V, KERNEL_RI AO: untruncated Coulomb, [M^-1 V M^-1]_PQ'
            ELSE IF (rtbse_env%bs_env%trunc_coulomb%potential_type == do_potential_truncated) THEN
               WRITE (rtbse_env%unit_nr, '(A,T71,F10.3)') &
                  ' RTBSE| Exchange V, KERNEL_RI RS: truncated Coulomb, radius [angstrom]', &
                  rtbse_env%bs_env%trunc_coulomb%cutoff_radius*angstrom
            ELSE
               WRITE (rtbse_env%unit_nr, '(A)') &
                  ' RTBSE| Exchange V, KERNEL_RI RS: untruncated Coulomb, [M^-1 V M^-1]_PQ'
            END IF
         END IF
         WRITE (rtbse_env%unit_nr, '(A)') ''
      END IF

      ! 5. Warnings and the hint, on every rank
      IF (bare_v .AND. rtbse_env%rirs_kernel .AND. rtbse_env%cutoff_radius_w0 > 0.0_dp) THEN
         CALL cp_warn(__LOCATION__, &
                      "DFT%REAL_TIME_PROPAGATION%RTBSE%CUTOFF_RADIUS_W0 cuts the unscreened V of "// &
                      "DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL%SCREENING "//TRIM(screening_name)// &
                      " on the RI-RS grid, while the cut is validated on the screened W only: compare with a "// &
                      "run without CUTOFF_RADIUS_W0")
      END IF
      IF (rtbse_env%cutoff_radius_w0 > 0.0_dp .AND. &
          (rtbse_env%screening == rtp_bse_screening_none .OR. header == rtp_bse_header_ipa)) THEN
         CALL cp_warn(__LOCATION__, &
                      "DFT%REAL_TIME_PROPAGATION%RTBSE%CUTOFF_RADIUS_W0 has no effect under "// &
                      "DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL%SCREENING NONE or the KERNEL header IPA, "// &
                      "which run no exchange kernel: remove CUTOFF_RADIUS_W0")
      ELSE IF (rtbse_env%cutoff_radius_w0 > 0.0_dp .AND. .NOT. rtbse_env%rirs_kernel) THEN
         CALL cp_warn(__LOCATION__, &
                      "DFT%REAL_TIME_PROPAGATION%RTBSE%CUTOFF_RADIUS_W0 has no effect with the atomic-orbital "// &
                      "RI kernel (DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL_RI AO, or DEFAULT without "// &
                      "PROPERTIES%BANDSTRUCTURE%GW%RI_RS), since the cut acts on the RI-RS grid only: set "// &
                      "KERNEL_RI RS, or remove CUTOFF_RADIUS_W0")
      END IF
      IF (rtbse_env%screening /= rtp_bse_screening_screened) THEN
         ! IPA sets SCREENING NONE itself and refuses an explicit one, so the hint names the header there
         IF (header == rtp_bse_header_ipa) THEN
            screening_source = "the DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL header IPA"
         ELSE
            screening_source = "DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL%SCREENING "//TRIM(screening_name)
         END IF
         CALL cp_hint(__LOCATION__, &
                      "PROPERTIES%BANDSTRUCTURE%GW computes the correlation W^c of W = V + W^c, which "// &
                      TRIM(screening_source)//" leaves unused")
      END IF

   END SUBROUTINE print_kernel_choice

! **************************************************************************************************
!> \brief Populates rtbse_env%C_active(ispin) (n_ao x mo_active) by extracting columns
!>        first_active_mo..last_active_mo from bs_env%fm_mo_coeff_Gamma(ispin).
!> \param rtbse_env RT-BSE environment
!> \author Maximilian Graml (05.26)
! **************************************************************************************************
   SUBROUTINE populate_C_active(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'populate_C_active'

      INTEGER                                            :: handle, i

      CALL timeset(routineN, handle)

      DO i = 1, rtbse_env%n_spin
         CALL cp_fm_set_all(rtbse_env%C_active(i), 0.0_dp)
         CALL cp_fm_to_fm_submat_general( &
            rtbse_env%bs_env%fm_mo_coeff_Gamma(i), rtbse_env%C_active(i), &
            rtbse_env%n_ao, rtbse_env%mo_active, &
            1, rtbse_env%first_active_mo, &
            1, 1, &
            rtbse_env%bs_env%fm_mo_coeff_Gamma(i)%matrix_struct%context)
      END DO

      CALL timestop(handle)
   END SUBROUTINE populate_C_active

! **************************************************************************************************
!> \brief Builds the dipole matrices of spin σ in the active-MO basis, d^k_mn = sum_µν C_µm M^k_µν C_νn,
!>        M^k_µν = ∫ φ_µ (r - R)_k φ_ν dr about the reference point R of PRINT%MOMENTS%REFERENCE, into
!>        moments(k,σ); they drive the kick and the field and give the moments trace.
!> \param rtbse_env RT-BSE environment
!> \author Stepan Marek (09.24)
!> \author Maximilian Graml (03.26) - refactor in prep. of linearized propagation
! **************************************************************************************************
   SUBROUTINE initialize_moments(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_moments'

      INTEGER                                            :: handle, ispin, k
      REAL(KIND=dp), DIMENSION(3)                        :: rpoint
      TYPE(cp_fm_type)                                   :: tmp_ao
      TYPE(dbcsr_p_type), DIMENSION(:), POINTER          :: matrix_s, moments_dbcsr_p

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. AO scratch and three moment matrices on the overlap's sparsity
      !   2. d^k_mn about R, into moments
      !   3. Release the AO moment matrices

      ! 1. AO scratch and three moment matrices on the overlap's sparsity
      ! Get pointers to parameters from qs_env
      CALL get_qs_env(rtbse_env%qs_env, matrix_s=matrix_s)

      ! AO-sized scratch buffer for moment matrices before transform to MO basis
      CALL cp_fm_create(tmp_ao, rtbse_env%bs_env%fm_s_Gamma%matrix_struct)

      ! ****** START MOMENTS OPERATOR CALCULATION
      ! Construct moments from dbcsr
      NULLIFY (moments_dbcsr_p)
      ALLOCATE (moments_dbcsr_p(3))
      DO k = 1, 3
         ! Make sure the pointer is empty
         NULLIFY (moments_dbcsr_p(k)%matrix)
         ! Allocate a new matrix that the pointer points to
         ALLOCATE (moments_dbcsr_p(k)%matrix)
         ! Create the matrix storage - matrix copies the structure of overlap matrix
         CALL dbcsr_copy(moments_dbcsr_p(k)%matrix, matrix_s(1)%matrix)
      END DO
      ! 2. d^k_mn about R, into moments
      rpoint(:) = 0.0_dp
      CALL get_reference_point(rpoint, qs_env=rtbse_env%qs_env, &
                               reference=rtbse_env%moment_ref_type, ref_point=rtbse_env%user_moment_ref_point)
      CALL build_local_moment_matrix(rtbse_env%qs_env, moments_dbcsr_p, 1, rpoint)
      ! Copy to AO scratch then transform to MO-active
      DO k = 1, 3
         CALL copy_dbcsr_to_fm(moments_dbcsr_p(k)%matrix, tmp_ao)
         DO ispin = 1, rtbse_env%n_spin
            CALL transform_ao_to_mo_covariant_fm(rtbse_env, tmp_ao, rtbse_env%moments(k, ispin), ispin)
         END DO
      END DO
      ! 3. Release the AO moment matrices
      DO k = 1, 3
         CALL dbcsr_release(moments_dbcsr_p(k)%matrix)
         DEALLOCATE (moments_dbcsr_p(k)%matrix)
      END DO
      DEALLOCATE (moments_dbcsr_p)
      CALL cp_fm_release(tmp_ao)
      ! ****** END MOMENTS OPERATOR CALCULATION

      CALL timestop(handle)
   END SUBROUTINE initialize_moments

! **************************************************************************************************
!> \brief Initial MO density ρ^0_mn = f_m δ_mn (f_m = 1 on active occupied, 0 on virtual) into rho.
!>        Imaginary part zero.
!> \param rtbse_env RT-BSE environment
!> \author Stepan Marek (09.24)
!> \author Maximilian Graml (03.26) - adapted to the linearized active-MO path
! **************************************************************************************************
   SUBROUTINE initialize_density_matrix(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_density_matrix'

      INTEGER                                            :: handle, i, i_row_global, ii, &
                                                            j_col_global, jj, ncol_local, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices

      CALL timeset(routineN, handle)

      ! Get distribution of MO-active workspace
      CALL cp_fm_get_info(rtbse_env%real_workspace_mo(1), &
                          nrow_local=nrow_local, ncol_local=ncol_local, &
                          row_indices=row_indices, col_indices=col_indices)

      ! Iterate over both spins
      DO i = 1, rtbse_env%n_spin
         !Ensure that workspace is set to 0
         CALL cp_fm_set_all(rtbse_env%real_workspace_mo(1), 0.0_dp)
         DO ii = 1, nrow_local
            i_row_global = row_indices(ii)
            DO jj = 1, ncol_local
               j_col_global = col_indices(jj)
               IF (i_row_global == j_col_global .AND. &
                   (i_row_global + rtbse_env%first_active_mo - 1) <= rtbse_env%n_occ(i)) THEN
                  rtbse_env%real_workspace_mo(1)%local_data(ii, jj) = 1.0_dp
               END IF
            END DO
         END DO
         ! Sets imaginary part to zero
         CALL cp_fm_to_cfm(msourcer=rtbse_env%real_workspace_mo(1), mtarget=rtbse_env%rho(i))
      END DO
      ! a restart overwrites rho later in the driver (read_restart_density, apply_restart_basis_bridge)

      CALL timestop(handle)
   END SUBROUTINE initialize_density_matrix

! **************************************************************************************************
!> \brief Single-particle reference Hamiltonian in the active-MO basis: H^0_mn = ε^GW_m δ_mn (or KS
!>        ε^scf), diagonal. TDA first-peak adds +Ω_0/2 on occupied, -Ω_0/2 on virtual diagonals.
!>        Its diagonal is kept, replicated on every rank, in eps_active, which the propagator reads.
!> \param rtbse_env RT-BSE environment
!> \author Stepan Marek (09.24)
!> \author Maximilian Graml (03.26) - refactor in prep. of linearized propagation
! **************************************************************************************************
   SUBROUTINE initialize_singleparticle_hamiltonian(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_singleparticle_hamiltonian'

      INTEGER                                            :: handle, i, n_occ_active
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eps_s

      CALL timeset(routineN, handle)

      ! ****** START SINGLE PARTICLE HAMILTONIAN CALCULATION
      DO i = 1, rtbse_env%n_spin
         eps_s => reference_eigenvalues(rtbse_env%bs_env, rtbse_env%ham_reference_type, i)
         rtbse_env%eps_active(:, i) = eps_s(rtbse_env%first_active_mo:rtbse_env%last_active_mo)
         ! First-peak shift (TDA only): rotate the single-particle Hamiltonian
         ! into a frame where the lowest active OV mode oscillates at zero, with
         ! Ω_0 = eps_min_ai. Adds +Ω_0/2 on active occupied diagonals and
         ! -Ω_0/2 on active virtual diagonals so that [h', rho]_OV picks up an
         ! overall (- eps_ai + Ω_0) and OO/VV blocks remain commutator-free.
         IF (rtbse_env%omega_shift > 0.0_dp) THEN
            n_occ_active = MIN(MAX(rtbse_env%n_occ(i) - rtbse_env%first_active_mo + 1, 0), &
                               rtbse_env%mo_active)
            rtbse_env%eps_active(1:n_occ_active, i) = &
               rtbse_env%eps_active(1:n_occ_active, i) + 0.5_dp*rtbse_env%omega_shift
            rtbse_env%eps_active(n_occ_active + 1:, i) = &
               rtbse_env%eps_active(n_occ_active + 1:, i) - 0.5_dp*rtbse_env%omega_shift
         END IF
      END DO
      ! ****** END SINGLE PARTICLE HAMILTONIAN CALCULATION

      CALL timestop(handle)
   END SUBROUTINE initialize_singleparticle_hamiltonian

! **************************************************************************************************
!> \brief Sets up the Hartree kernel the propagation and the diagnostic apply: on RI-RS the V^aux
!>        kernel and the grid-density harvest arrays, on AO-RI the bare RI Coulomb v_dbcsr, which the
!>        AO-RI screened exchange also reads (W = V + W^c under SCREENED).
!> \param rtbse_env RT-BSE environment
!> \author Stepan Marek (09.24)
!> \author Maximilian Graml (03.26)
! **************************************************************************************************
   SUBROUTINE initialize_hartree_potential(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_hartree_potential'

      INTEGER                                            :: handle, n_grid

      CALL timeset(routineN, handle)

      ! Make sure the RI-RS V^aux kernel is available if we need it for Hartree.
      IF (rtbse_env%rirs_kernel) CALL rt_bse_ri_rs_ensure_V_aux(rtbse_env, rtbse_env%qs_env)

      ! the grid density diag(φρφ^T) of the exchange kernel, which the RI-RS Hartree reuses: allocated only
      ! where both run on RI-RS; elsewhere get_sigma receives the unallocated arrays as absent optionals and
      ! harvests nothing. mat_phi_mu_l is grid x AO, so its row count is n_grid
      IF (rtbse_env%rirs_kernel .AND. rtbse_env%kernel_hartree .AND. rtbse_env%kernel_exchange) THEN
         CALL dbcsr_get_info(rtbse_env%bs_env%ri_rs%mat_phi_mu_l, nfullrows_total=n_grid)
         ALLOCATE (rtbse_env%hartree_diag_re(n_grid))
         ! only non-Hermitian input, a TDA stage or a TDA diagnostic probe, has an imaginary grid density
         IF (rtbse_env%tda_active) THEN
            ALLOCATE (rtbse_env%hartree_diag_im(n_grid))
         END IF
      END IF

      ! without the exchange kernel no grid density is built to reuse, so compute_hartree_ri_rs builds
      ! φρφ^T for its diagonal at every RK4 stage; warn once
      IF (rtbse_env%rirs_kernel .AND. rtbse_env%kernel_hartree .AND. .NOT. rtbse_env%kernel_exchange) THEN
         CALL cp_warn(__LOCATION__, &
                      "DFT%REAL_TIME_PROPAGATION%RTBSE runs the Hartree kernel on the RI-RS grid without an "// &
                      "exchange kernel (KERNEL%SCREENING NONE, the default of the header RPA): every RK4 stage "// &
                      "then builds the full grid density for its diagonal alone, which an exchange kernel would "// &
                      "provide from its own build. This costs run time, not accuracy, and EPS_FILTER_RHO has no "// &
                      "effect. Without PROPERTIES%BANDSTRUCTURE%GW%RI_RS%AUTO_RI, KERNEL_RI AO avoids the grid")
      END IF

      ! v_dbcsr serves the AO-RI Hartree and the AO-RI SEX (the W of KERNEL%SCREENING)
      IF (.NOT. rtbse_env%rirs_kernel) THEN
         CALL init_hartree(rtbse_env, rtbse_env%v_dbcsr)
      END IF

      CALL timestop(handle)
   END SUBROUTINE initialize_hartree_potential

! **************************************************************************************************
!> \brief Sets up the screened-exchange kernel the propagation and the diagnostic apply: on RI-RS
!>        the W^0 grid kernel when the SEX kernel runs, on AO-RI the W of KERNEL%SCREENING in
!>        w_dbcsr and its copy screened_dbt, W = V + W^c(ω=0) under SCREENED, V under BARE, αV
!>        under ALPHA.
!> \param rtbse_env RT-BSE environment
!> \author Stepan Marek (09.24)
!> \author Maximilian Graml (03.26)
! **************************************************************************************************
   SUBROUTINE initialize_sex_selfenergy(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'initialize_sex_selfenergy'

      INTEGER                                            :: handle
      REAL(KIND=dp)                                      :: v_scale

      CALL timeset(routineN, handle)

      ! W(ω=0) feeds the SEX kernel under SCREENED on both backends; only some GW variants keep
      ! it, and the static COHSEX, which does not, is refused before SCF
      IF (rtbse_env%kernel_exchange .AND. rtbse_env%screening == rtp_bse_screening_screened) THEN
         IF (.NOT. ASSOCIATED(rtbse_env%bs_env%fm_W_MIC_freq_zero%matrix_struct)) THEN
            CALL cp_abort(__LOCATION__, &
                          "Linearized RT-BSE needs, for its screened-exchange kernel, the screened "// &
                          "interaction W(omega=0), which the GW variant selected in "// &
                          "PROPERTIES%BANDSTRUCTURE%GW did not build: run a GW that keeps it, or set "// &
                          "DFT%REAL_TIME_PROPAGATION%RTBSE%KERNEL%SCREENING to BARE, ALPHA or NONE")
         END IF
      END IF

      ! the RI-RS W0 grid serves the SEX kernel only, so KERNEL RPA and SCREENING NONE skip its build
      IF (rtbse_env%rirs_kernel .AND. rtbse_env%kernel_exchange) CALL rt_bse_ri_rs_ensure_W0_grid(rtbse_env, rtbse_env%qs_env)

      ! w_dbcsr and screened_dbt are needed for get_sigma routines (AO-RI path only).
      ! For RI-RS the W kernel of KERNEL%SCREENING is on the real-space grid in rtbse_env%mat_W0_grid.
      IF (.NOT. rtbse_env%rirs_kernel) THEN
         ! the correlation W^c(ω=0) only under SCREENED; every other SCREENING keeps none
         IF (rtbse_env%screening == rtp_bse_screening_screened) THEN
            CALL copy_fm_to_dbcsr(rtbse_env%bs_env%fm_W_MIC_freq_zero, rtbse_env%w_dbcsr)
         ELSE
            CALL dbcsr_set(rtbse_env%w_dbcsr, 0.0_dp)
         END IF
         IF (rtbse_env%screening == rtp_bse_screening_alpha) THEN
            v_scale = rtbse_env%alpha_screening
         ELSE
            v_scale = 1.0_dp
         END IF
         ! W_PQ = W^c_PQ(ω=0) + s V_PQ, W^c only under SCREENED, s = α under ALPHA, else 1;
         ! v_dbcsr stays the Hartree's unscaled V
         CALL dbcsr_add(rtbse_env%w_dbcsr, rtbse_env%v_dbcsr, 1.0_dp, v_scale)
         CALL dbt_copy_matrix_to_tensor(rtbse_env%w_dbcsr, rtbse_env%screened_dbt)
      END IF

      CALL timestop(handle)
   END SUBROUTINE initialize_sex_selfenergy

! **************************************************************************************************
!> \brief Propagates the density one timestep by RK4 for
!>        ∂_t ρ = f(t,ρ) = -i (L(ρ) + s(t)),
!>        L(ρ)_mn = (ε_m - ε_n) ρ_mn + (f_n - f_m) K_mn[ρ], K = Σ^SEX + g V^H,
!>        s(t)_mn = (f_n - f_m) sum_j E_j(t) D^j_mn the source of an EFIELD (zero without one), D^j the
!>        symmetrized dipole matrix, s rotated with ρ into the TDA first-peak frame, at the stage times
!>        t, t + dt/2, t + dt/2, t + dt; see body for the 4-stage scheme.
!>        Spin loop is inner to each stage (cross-spin Hartree coupling).
!> \param rtbse_env Entry point - rtbse environment
!> \param rho_start Initial density matrix
!> \param rho_end Final density matrix
! **************************************************************************************************
   SUBROUTINE solve_rk4_timestep(rtbse_env, rho_start, rho_end)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: rho_start, rho_end

      CHARACTER(LEN=*), PARAMETER :: routineN = 'solve_rk4_timestep'

      INTEGER                                            :: handle, i

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Start the result at ρ_end = ρ_start
      !   2. Stages k_1 to k_4, each accumulated into ρ_end
      !   3. Advance the step and the time

      ! RK4 follows the typical scheme
      ! d/dt ρ = f(t, ρ)
      ! f(t,ρ) = -i (L(ρ) + s(t)), L(ρ)_mn = (ε_m - ε_n) ρ_mn + (f_n - f_m) K_mn[ρ],
      ! s(t)_mn = (f_n - f_m) sum_j E_j(t) D^j_mn, j = x, y, z
      ! i.e. RK4 reads
      ! k_1 = f(t, ρ_start)
      ! k_2 = f(t + dt/2, ρ_start + dt/2 * k_1)
      ! k_3 = f(t + dt/2, ρ_start + dt/2 * k_2)
      ! k_4 = f(t + dt, ρ_start + dt * k_3)
      ! ρ_end = ρ_start + dt/6 * (k_1 + 2*k_2 + 2*k_3 + k_4)
      ! The kernels K depend on the stage density, so each evaluation of f rebuilds them.

      ! 1. Start the result at ρ_end = ρ_start
      ! Spin loop is INNER to each RK4 stage (inside do_rk4_stage): cross-spin-coupled kernels (Hartree in
      ! open shell) need every spin's stage density before any spin advances. rk4_coefficients(i) holds
      ! spin i's CURRENT-stage k (indexed by spin, not stage - see its allocation in create_mo_workspaces),
      ! reused across stages; rho_workspace(i) holds spin i's stage density.
      DO i = 1, rtbse_env%n_spin
         CALL cp_cfm_to_cfm(rho_start(i), rho_end(i))
      END DO
      ! 2. Stages k_1 to k_4, each accumulated into ρ_end
      ! Each stage: do_rk4_stage evaluates k = f(stage density) for all spins, accumulates
      ! rho_end += result_weight*dt*k (Butcher b = 1/6, 1/3, 1/3, 1/6) and forms the next stage density
      ! rho_workspace = rho_start + advance_weight*dt*k (node c = 1/2, 1/2, 1; omitted on k_4, which only
      ! accumulates). The dt factor is applied inside do_rk4_stage, so the calls show the bare weights.
      ! The stage time t_stage = t + c*dt, c = 0, 1/2, 1/2, 1, is where the source s is evaluated.
      ! k_1 = f(t, rho_start)
      CALL do_rk4_stage(rtbse_env, rho_start, rho_start, rho_end, rtbse_env%sim_time, &
                        result_weight=1.0_dp/6.0_dp, advance_weight=0.5_dp)
      ! k_2 = f(t + dt/2, rho_start + dt/2 * k_1)
      CALL do_rk4_stage(rtbse_env, rtbse_env%rho_workspace, rho_start, rho_end, &
                        rtbse_env%sim_time + 0.5_dp*rtbse_env%sim_dt, &
                        result_weight=1.0_dp/3.0_dp, advance_weight=0.5_dp)
      ! k_3 = f(t + dt/2, rho_start + dt/2 * k_2)
      CALL do_rk4_stage(rtbse_env, rtbse_env%rho_workspace, rho_start, rho_end, &
                        rtbse_env%sim_time + 0.5_dp*rtbse_env%sim_dt, &
                        result_weight=1.0_dp/3.0_dp, advance_weight=1.0_dp)
      ! k_4 = f(t + dt, rho_start + dt * k_3)
      CALL do_rk4_stage(rtbse_env, rtbse_env%rho_workspace, rho_start, rho_end, &
                        rtbse_env%sim_time + rtbse_env%sim_dt, result_weight=1.0_dp/6.0_dp)

      ! 3. Advance the step and the time
      ! Update bookkeeping to the next timestep similar to logic of etrs_scf_loop
      rtbse_env%sim_step = rtbse_env%sim_step + 1
      rtbse_env%sim_time = rtbse_env%sim_time + rtbse_env%sim_dt

      CALL timestop(handle)
   END SUBROUTINE solve_rk4_timestep

! **************************************************************************************************
!> \brief Takes one RK4 stage. Evaluates k = f(t_stage, rho_eval) for every spin into
!>        rtbse_env%rk4_coefficients, accumulates it into the running result (rho_end += result_weight*dt*k)
!>        and - unless this is the last stage - forms the next stage density
!>        (rho_workspace = rho_base + advance_weight*dt*k). The slope is
!>        k_mn = -i (L(rho_eval)_mn + (f_n - f_m) sum_j E_j(t_stage) D^j_mn), j = x, y, z, with L from
!>        apply_liouvillian on the rotating-frame energies eps_active in the run's mode (TDA or ABBA),
!>        E the EFIELD at t_stage (zero without one) and D^j the symmetrized dipole matrix,
!>        the source rotated like the density into the TDA first-peak frame (OV by e^(-iΩ_0 t_stage),
!>        VO by e^(+iΩ_0 t_stage)), kept on the OV and VO blocks.
!>        No timeset/timestop: the callees are individually timed and this runs 4x per RK4 timestep.
!> \param rtbse_env RT-BSE environment
!> \param rho_eval Per-spin MO density f is evaluated at (rho_start for k_1, rho_workspace otherwise)
!> \param rho_base Per-spin MO density the next stage advances from (the step's rho_start)
!> \param rho_end Per-spin RK4 result accumulator (= rho_start + dt/6*(k1+2k2+2k3+k4) after all 4 stages)
!> \param t_stage the stage time t + c*dt [a.u.], c = 0, 1/2, 1/2, 1, at which the field is evaluated
!> \param result_weight RK4 Butcher weight b (dt factor applied inside) for accumulating k into rho_end
!> \param advance_weight RK4 node c (dt factor applied inside) for the next stage density; ABSENT on the last stage
!> \author Maximilian Graml (06.26)
! **************************************************************************************************
   SUBROUTINE do_rk4_stage(rtbse_env, rho_eval, rho_base, rho_end, t_stage, result_weight, &
                           advance_weight)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: rho_eval, rho_base, rho_end
      REAL(KIND=dp), INTENT(IN)                          :: t_stage, result_weight
      REAL(KIND=dp), INTENT(IN), OPTIONAL                :: advance_weight

      INTEGER                                            :: i
      REAL(KIND=dp), DIMENSION(3)                        :: field_stage

      ! L(rho_eval); TDA's readout completes the OV kernel with its conjugate transpose on VO
      CALL apply_liouvillian(rtbse_env, rho_eval, rtbse_env%eps_active, rtbse_env%rk4_coefficients)
      ! E_j(t_stage), once per stage for every spin; the GAUSSIAN and CUSTOM envelopes the input check admits
      ! read the time, not the step
      IF (rtbse_env%dft_control%apply_efield_field) THEN
         CALL make_field(rtbse_env%dft_control, field_stage, rtbse_env%sim_step, t_stage)
      END IF
      DO i = 1, rtbse_env%n_spin
         IF (rtbse_env%dft_control%apply_efield_field) THEN
            ! s_mn = (f_n - f_m) sum_j E_j(t_stage) D^j_mn
            CALL build_dipole_source(rtbse_env, field_stage, rtbse_env%field_source, i)
            ! into the density's first-peak frame, s_OV *= e^(-iΩ_0 t_stage); a no-op without the shift
            CALL rotate_rho_phase(rtbse_env, rtbse_env%field_source, i, -rtbse_env%omega_shift*t_stage)
            ! L_mn + s_mn
            CALL cp_cfm_scale_and_add(CMPLX(1.0_dp, 0.0_dp, KIND=dp), rtbse_env%rk4_coefficients(i), &
                                      CMPLX(1.0_dp, 0.0_dp, KIND=dp), rtbse_env%field_source)
         END IF
         ! k = -i (L(rho_eval) + s)
         CALL cp_cfm_scale(CMPLX(0.0_dp, -1.0_dp, KIND=dp), rtbse_env%rk4_coefficients(i))
         ! keep the OV/VO response only, so OO/VV orbital-energy spreads stay out of the RK4 bound
         CALL mask_mo_block_ovvo(rtbse_env, rtbse_env%rk4_coefficients(i), i)
      END DO
      ! Fold each spin's k into the RK4 result and (unless last stage) form the next stage density.
      ! The dt factor lives here so the call sites carry the bare RK4 weights.
      DO i = 1, rtbse_env%n_spin
         CALL cp_cfm_scale_and_add(CMPLX(1.0_dp, 0.0_dp, KIND=dp), rho_end(i), &
                                   CMPLX(result_weight*rtbse_env%sim_dt, 0.0_dp, KIND=dp), rtbse_env%rk4_coefficients(i))
         IF (PRESENT(advance_weight)) THEN
            CALL cp_cfm_to_cfm(rho_base(i), rtbse_env%rho_workspace(i))
            CALL cp_cfm_scale_and_add(CMPLX(1.0_dp, 0.0_dp, KIND=dp), rtbse_env%rho_workspace(i), &
                                      CMPLX(advance_weight*rtbse_env%sim_dt, 0.0_dp, KIND=dp), rtbse_env%rk4_coefficients(i))
         END IF
      END DO
   END SUBROUTINE do_rk4_stage

! **************************************************************************************************
!> \brief Sets rtbse_env%field to the applied field E(t) at the output time rtbse_env%sim_time,
!>        zero without an EFIELD, so the FIELD trace holds the field of each output time.
!> \param rtbse_env RT-BSE environment
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE update_output_field(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      IF (rtbse_env%dft_control%apply_efield_field) THEN
         CALL make_field(rtbse_env%dft_control, rtbse_env%field, rtbse_env%sim_step, rtbse_env%sim_time)
      ELSE
         rtbse_env%field(:) = 0.0_dp
      END IF
   END SUBROUTINE update_output_field

! **************************************************************************************************
!> \brief Builds each spin's screened exchange of its input density (an RK4 stage or a diagnostic
!>        probe) into sigma_SEX_ao(ispin), with ρ the AO image of rho_stage(ispin) masked to the OV
!>        block in TDA and to OV+VO in ABBA, staged in rho_ao_scratch(ispin).
!>        AO-RI: Σ^SEX_λσ = -sum_νQ [sum_µ (λµ|Q) ρ_µν][sum_P (νσ|P) W_PQ].
!>        RI-RS: Σ^SEX_λσ = -sum_ll' φ_λ(r_l) [ρ^grid ∘ W^0]_ll' φ_σ(r_l'),
!>        ρ^grid_ll' = sum_µν φ_µ(r_l) ρ_µν φ_ν(r_l'), ρ taken after EPS_FILTER_RHO's block filter.
!>        On RI-RS with SEX and Hartree on, it sums the grid density n_l = ρ^grid_ll over spins for
!>        build_shared_hartree: Re(n_l) into hartree_diag_re and, in TDA, whose OV-only input is
!>        non-Hermitian, Im(n_l) into hartree_diag_im. With SEX off (KERNEL%SCREENING NONE, the
!>        default of the headers RPA and IPA) only the staging runs.
!> \param rtbse_env RT-BSE environment; tda_active selects the mask, and hartree_diag_im, allocated
!>        in TDA only, the Im harvest
!> \param rho_stage Per-spin MO density: the RK4 stage density or the diagnostic's probe
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE build_shared_sex(rtbse_env, rho_stage)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: rho_stage

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'build_shared_sex'

      INTEGER                                            :: handle, ispin
      LOGICAL                                            :: use_hartree, use_sex

      CALL timeset(routineN, handle)
      use_hartree = rtbse_env%kernel_hartree
      use_sex = rtbse_env%kernel_exchange

      ! Pre-zero the RI-RS spin-summed grid-diagonal accumulators (the SEX harvest target);
      ! the imaginary one exists only for TDA's non-Hermitian input.
      IF (rtbse_env%rirs_kernel .AND. use_sex .AND. use_hartree) THEN
         rtbse_env%hartree_diag_re(:) = 0.0_dp
         IF (ALLOCATED(rtbse_env%hartree_diag_im)) rtbse_env%hartree_diag_im(:) = 0.0_dp
      END IF
      ! Per spin: stage ρ into AO (masked to OV in TDA, OV+VO in ABBA); SEX (stash sigma_SEX_ao(σ));
      ! RI-RS harvests the diagonal.
      DO ispin = 1, rtbse_env%n_spin
         CALL cp_cfm_to_cfm(rho_stage(ispin), rtbse_env%rho_delta_mo)
         IF (rtbse_env%tda_active) THEN
            CALL mask_mo_block_ov(rtbse_env, rtbse_env%rho_delta_mo, ispin)
         ELSE
            CALL mask_mo_block_ovvo(rtbse_env, rtbse_env%rho_delta_mo, ispin)
         END IF
         CALL transform_mo_to_ao_contravariant_cfm(rtbse_env, rtbse_env%rho_delta_mo, &
                                                   rtbse_env%rho_ao_scratch(ispin), ispin)
         IF (use_sex) THEN
            ! AO-RI: Σ^SEX_λσ = -sum_νQ [sum_µ (λµ|Q) ρ_µν][sum_P (νσ|P) W_PQ]
            ! RI-RS: Σ^SEX_λσ = -sum_ll' φ_λ(r_l) [ρ^grid ∘ W^0]_ll' φ_σ(r_l'), harvesting n_l = ρ^grid_ll
            CALL get_sigma(rtbse_env, rtbse_env%sigma_SEX_ao(ispin), -1.0_dp, rtbse_env%rho_ao_scratch(ispin), &
                           grid_diag_re_accum=rtbse_env%hartree_diag_re, &
                           grid_diag_im_accum=rtbse_env%hartree_diag_im)
         END IF
      END DO
      CALL timestop(handle)
   END SUBROUTINE build_shared_sex

! **************************************************************************************************
!> \brief Builds the bare cross-spin Hartree potential, for an RK4 stage or a diagnostic probe:
!>        hartree_total_ao = V^H[ρ^total], ρ^total_µν = sum_isp ρ_µν without spin_degeneracy (the
!>        consumer applies it), ρ the per-spin AO density build_shared_sex staged, so it is called
!>        after build_shared_sex.
!>        AO-RI: V^H_λσ = sum_PQ (λσ|P) V_PQ [sum_µν (µν|Q) ρ^total_µν] from rho_ao_scratch.
!>        RI-RS: V^H_λσ = sum_l φ_λ(r_l) v_l φ_σ(r_l), v_l = sum_l' V_ll' n_l', with n_l the grid
!>        density build_shared_sex harvested when SEX is on, else rebuilt from rho_ao_scratch; the
!>        harvest sees ρ after EPS_FILTER_RHO's block filter, the rebuild the unfiltered ρ.
!>        The imaginary channel runs only in TDA, whose OV-only input is non-Hermitian; on RI-RS
!>        with SEX on it reads the hartree_diag_im build_shared_sex harvested. For ABBA's Hermitian
!>        input Im(ρ) is antisymmetric and the Coulomb factors are symmetric, so V^H[Im(ρ)] = 0.
!>        With Hartree off (KERNEL IPA, or DEBUG_DISABLE_HARTREE) it writes nothing.
!> \param rtbse_env RT-BSE environment; tda_active selects the imaginary channel, on the RI-RS
!>        harvest arm through hartree_diag_im, allocated in TDA only
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE build_shared_hartree(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_shared_hartree'

      INTEGER                                            :: handle, ispin
      LOGICAL                                            :: use_hartree, use_sex

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. RI-RS with SEX on: V^H from the grid density SEX harvested
      !   2. Otherwise: ρ^total_µν = sum_σ ρ_σ,µν
      !   3. V^H[ρ^total] on RI-RS or AO-RI, complex in TDA, real in ABBA

      use_hartree = rtbse_env%kernel_hartree
      use_sex = rtbse_env%kernel_exchange
      ! Shared cross-spin Hartree, emitted BARE (no spin_degeneracy — consumer scales g on output).
      ! RI-RS reuses the spin-summed grid diagonal; AO-RI contracts rho_total = sum_σ ρ_σ.
      ! ABBA's Hermitian input: real Hartree path (Im ≡ 0); TDA's non-Hermitian input: complex.
      IF (use_hartree) THEN
         ! 1. RI-RS with SEX on: V^H from the grid density SEX harvested
         IF (rtbse_env%rirs_kernel .AND. use_sex) THEN
            ! V^H_λσ = sum_l φ_λ(r_l) v_l φ_σ(r_l), v_l = sum_l' V_ll' (n^re_l' + i n^im_l');
            ! hartree_diag_im (n^im) is allocated for TDA only, so ABBA passes an absent n_im
            CALL compute_hartree_ri_rs_from_diag_complex(rtbse_env, rtbse_env%hartree_diag_re, &
                                                         rtbse_env%hartree_total_ao, n_im=rtbse_env%hartree_diag_im)
         ELSE
            ! 2. Otherwise: ρ^total_µν = sum_σ ρ_σ,µν
            CALL cp_cfm_set_all(rtbse_env%rho_total_ao_scratch, CMPLX(0.0_dp, 0.0_dp, KIND=dp))
            DO ispin = 1, rtbse_env%n_spin
               CALL cp_cfm_scale_and_add(CMPLX(1.0_dp, 0.0_dp, KIND=dp), rtbse_env%rho_total_ao_scratch, &
                                         CMPLX(1.0_dp, 0.0_dp, KIND=dp), rtbse_env%rho_ao_scratch(ispin))
            END DO
            ! 3. V^H[ρ^total] on RI-RS or AO-RI, complex in TDA, real in ABBA
            IF (rtbse_env%rirs_kernel) THEN
               IF (rtbse_env%tda_active) THEN
                  CALL compute_hartree_ri_rs_complex(rtbse_env, rtbse_env%rho_total_ao_scratch, &
                                                     rtbse_env%hartree_total_ao)
               ELSE
                  ! Hermitian input: real RI-RS on Re(ρ_total) -> cfm with Im ≡ 0.
                  CALL cp_cfm_to_fm(msource=rtbse_env%rho_total_ao_scratch, &
                                    mtargetr=rtbse_env%real_workspace(1))
                  CALL compute_hartree_ri_rs(rtbse_env, rtbse_env%real_workspace(1), &
                                             rtbse_env%hartree_curr_ao)
                  CALL cp_fm_to_cfm(msourcer=rtbse_env%hartree_curr_ao, &
                                    mtarget=rtbse_env%hartree_total_ao)
               END IF
            ELSE
               IF (rtbse_env%tda_active) THEN
                  CALL get_hartree_complex(rtbse_env, rtbse_env%rho_total_ao_scratch, &
                                           rtbse_env%hartree_total_ao)
               ELSE
                  ! Hermitian input: real AO-RI on Re(ρ_total) -> cfm with Im ≡ 0.
                  CALL get_hartree(rtbse_env, rtbse_env%rho_total_ao_scratch, &
                                   rtbse_env%hartree_curr_ao)
                  CALL cp_fm_to_cfm(msourcer=rtbse_env%hartree_curr_ao, &
                                    mtarget=rtbse_env%hartree_total_ao)
               END IF
            END IF
         END IF
      END IF
      CALL timestop(handle)
   END SUBROUTINE build_shared_hartree

! **************************************************************************************************
!> \brief Applies the linearized RT-BSE Liouvillian to a per-spin MO density, without the -i:
!>        l_drho_mn = (ε_m - ε_n) drho_mn + (f_n - f_m) K_mn, f in {0, 1},
!>        K_mn = sum_µν C_µm (Σ^SEX[drho]_µν + g V^H[drho]_µν) C_νn, g = spin_degeneracy,
!>        Σ^SEX per spin and V^H the cross-spin Hartree of the spin sum, both on the masked input.
!>        rtbse_env%tda_active sets the mode: TDA masks the input to OV, takes it as non-Hermitian
!>        and completes the readout on VO; ABBA masks it to OV+VO, Hermitian, without completion.
!>        The ε term acts on the whole input; the kernel term is zero on OO and VV.
!>        Besides the scratch named at l_drho it overwrites the AO staging (rho_ao_scratch,
!>        rho_total_ao_scratch), the RI-RS grid accumulators (hartree_diag_re/_im) and the AO/MO
!>        transform workspaces (real_workspace, real_workspace_mo, ao_mo_workspace, hartree_curr_ao).
!>        It applies the kernels initialize_hartree_potential and initialize_sex_selfenergy set up.
!> \param rtbse_env RT-BSE environment
!> \param drho Per-spin MO density (mo_active x mo_active each) the Liouvillian acts on
!> \param eps Active-MO energies ε_m per spin, shape (mo_active, n_spin)
!> \param l_drho Per-spin result (mo_active x mo_active each); aliases neither drho nor the
!>        scratch the action owns (rho_delta_mo, sigma_SEX_ao, hartree_total_ao, kernel_ao,
!>        ham_workspace)
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE apply_liouvillian(rtbse_env, drho, eps, l_drho)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: drho
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: eps
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: l_drho

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'apply_liouvillian'

      INTEGER                                            :: col_global, handle, i_local, ispin, &
                                                            j_local, ncol_local, nrow_local, &
                                                            row_global
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: use_hartree, use_sex

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Per-spin SEX and the shared cross-spin bare Hartree of the masked input
      !   2. Per spin: l_drho_mn = (ε_m - ε_n) drho_mn
      !   3. Per spin: the AO kernel K_µν = Σ^SEX_µν + g V^H_µν
      !   4. Per spin: K in the MO basis, read out with (f_n - f_m), added to l_drho

      use_hartree = rtbse_env%kernel_hartree
      use_sex = rtbse_env%kernel_exchange

      ! 1. Per-spin SEX and the shared cross-spin bare Hartree of the masked input
      CALL build_shared_sex(rtbse_env, drho)
      CALL build_shared_hartree(rtbse_env)
      DO ispin = 1, rtbse_env%n_spin
         ! 2. Per spin: l_drho_mn = (ε_m - ε_n) drho_mn
         ! (ε_m - ε_n) drho_mn element-wise: H^0 is diagonal, l_drho and drho share one layout
         CALL cp_cfm_get_info(matrix=l_drho(ispin), nrow_local=nrow_local, ncol_local=ncol_local, &
                              row_indices=row_indices, col_indices=col_indices)
         DO j_local = 1, ncol_local
            col_global = col_indices(j_local)
            DO i_local = 1, nrow_local
               row_global = row_indices(i_local)
               l_drho(ispin)%local_data(i_local, j_local) = &
                  CMPLX(eps(row_global, ispin) - eps(col_global, ispin), 0.0_dp, KIND=dp)* &
                  drho(ispin)%local_data(i_local, j_local)
            END DO
         END DO
         ! 3. Per spin: the AO kernel K_µν = Σ^SEX_µν + g V^H_µν
         ! K_µν = Σ^SEX_µν + g V^H_µν, summed in AO before one transform; g applied here only
         IF (use_sex) THEN
            CALL cp_cfm_to_cfm(rtbse_env%sigma_SEX_ao(ispin), rtbse_env%kernel_ao)
         ELSE
            CALL cp_cfm_set_all(rtbse_env%kernel_ao, CMPLX(0.0_dp, 0.0_dp, KIND=dp))
         END IF
         IF (use_hartree) THEN
            CALL cp_cfm_scale_and_add(CMPLX(1.0_dp, 0.0_dp, KIND=dp), rtbse_env%kernel_ao, &
                                      CMPLX(rtbse_env%spin_degeneracy, 0.0_dp, KIND=dp), &
                                      rtbse_env%hartree_total_ao)
         END IF
         ! 4. Per spin: K in the MO basis, read out with (f_n - f_m), added to l_drho
         ! K_mn = sum_µν C_µm K_µν C_νn, then (f_n - f_m) K_mn, which zeros OO/VV
         CALL transform_ao_to_mo_covariant_cfm(rtbse_env, rtbse_env%kernel_ao, &
                                               rtbse_env%ham_workspace(1), ispin)
         CALL apply_kernel_readout(rtbse_env, rtbse_env%ham_workspace(1), ispin)
         CALL cp_cfm_scale_and_add(CMPLX(1.0_dp, 0.0_dp, KIND=dp), l_drho(ispin), &
                                   CMPLX(1.0_dp, 0.0_dp, KIND=dp), rtbse_env%ham_workspace(1))
      END DO
      CALL timestop(handle)
   END SUBROUTINE apply_liouvillian

! **************************************************************************************************
!> \brief Reads the MO kernel K = Σ^SEX[Δρ] + g V^H[Δρ] out in place:
!>        k_mo_mn <- (f_n - f_m) K_mn, f in {0, 1}, so OV gets -1, VO +1 and OO/VV 0.
!>        In TDA, K is first replaced by K_ov + K_ov^† (OV block plus its conjugate
!>        transpose on VO), giving -K_ov + K_ov^†: the TDA takes K[Δρ_VO] = (K[Δρ_OV])^†, which
!>        holds for real C and AO-pair-symmetric kernels.
!> \param rtbse_env RT-BSE environment; tda_active selects the completion
!> \param k_mo Kernel in the MO basis (mo_active x mo_active), overwritten by its readout
!> \param ispin Spin channel; n_occ(ispin) sets the OV/VO boundary
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE apply_kernel_readout(rtbse_env, k_mo, ispin)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: k_mo
      INTEGER, INTENT(IN)                                :: ispin

      CHARACTER(LEN=*), PARAMETER :: routineN = 'apply_kernel_readout'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)
      IF (rtbse_env%tda_active) THEN
         ! K <- K_ov + K_ov^†, the VO block from the conjugate transpose (scratch rho_delta_mo)
         CALL mask_mo_block_ov(rtbse_env, k_mo, ispin)
         CALL cp_cfm_transpose(k_mo, 'C', rtbse_env%rho_delta_mo)
         CALL cp_cfm_scale_and_add(CMPLX(1.0_dp, 0.0_dp, KIND=dp), k_mo, &
                                   CMPLX(1.0_dp, 0.0_dp, KIND=dp), rtbse_env%rho_delta_mo)
      END IF
      ! k_mo_mn <- (f_n - f_m) K_mn
      CALL transform_mo_occupation_factor_diff_cfm(rtbse_env, k_mo, ispin)
      CALL timestop(handle)
   END SUBROUTINE apply_kernel_readout

! **************************************************************************************************
!> \brief Assembles the ABBA-matrix blocks of the linearized RT-BSE Liouvillian by probing it once or
!>        twice per OV pair (i,a) of every spin, with M(x) = -L(x) from apply_liouvillian in the
!>        propagator's own mode and e_ia the unit matrix with a one at (i,a):
!>        TDA,  probe e_ia:                A_(jb),(ia)     = M_jb[e_ia]       into rtbse_env%L_pairs;
!>        ABBA, probe P = e_ia + e_ai:     (A+B)_(jb),(ia) = M_jb[P]          into rtbse_env%ApB_scratch,
!>        ABBA, probe Q = i(e_ia - e_ai):  (A-B)_(jb),(ia) = -i M_jb[Q]       into rtbse_env%AmB_scratch.
!>        P and Q are Hermitian, the input the ABBA propagation sees. Their OV readouts are A+B and
!>        i(A-B) since L(x^†) = -L(x)^†, with B_(jb),(ia) = -conj(M_bj[e_ia]), LR-BSE's sign.
!>        The spin blocks are stacked, a probe on one spin filling its column and every spin's
!>        response its row block, and the OV index of a pair (j,b) is column-major,
!>        k = (b_local - 1)*n_act_occ + j_local. Probe and response are rtbse_env%drho_probe and
!>        rtbse_env%L_drho; the scratch apply_liouvillian owns is not read here.
!>        Real orbitals and AO-pair-symmetric kernels make every assembled matrix Hermitian, and in
!>        ABBA A+B and A-B real, which the Cholesky reduction of diagonalize_abba assumes; both are
!>        checked by check_abba_matrix.
!> \param rtbse_env RT-BSE environment; tda_active selects the probes and the targets
!> \param eps Active-MO energies ε_m per spin, shape (mo_active, n_spin)
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE assemble_abba_blocks(rtbse_env, eps)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      REAL(KIND=dp), DIMENSION(:, :), INTENT(IN)         :: eps

      CHARACTER(LEN=*), PARAMETER :: routineN = 'assemble_abba_blocks'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:, :)     :: ov_block
      COMPLEX(KIND=dp), DIMENSION(2)                     :: probe_ov
      INTEGER                                            :: b, handle, i_probe, j, k_col, k_local, &
                                                            n_ov_joint, n_probes, sigma_out, &
                                                            sigma_probe
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_act_occ, n_act_virt, n_ov, off

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Probe values: e_ia in TDA, P and Q in ABBA
      !   2. Loop over the OV pairs (j, b) of each spin and over the probes
      !   3. Set the probe density, Hermitian in ABBA
      !   4. Apply the Liouvillian to the probe
      !   5. Scatter M = -L into column k_col of A, A+B or A-B
      !   6. Release the layout and check the assembled blocks

      ! 1. Probe values: e_ia in TDA, P and Q in ABBA
      ! OV element of each probe; the VO element of an ABBA probe is its conjugate, so P and Q are Hermitian
      probe_ov = [CMPLX(1.0_dp, 0.0_dp, KIND=dp), CMPLX(0.0_dp, 1.0_dp, KIND=dp)]
      IF (rtbse_env%tda_active) THEN
         n_probes = 1
      ELSE
         n_probes = 2
      END IF

      ! 2. Loop over the OV pairs (j, b) of each spin and over the probes
      CALL get_ov_layout(rtbse_env, n_act_occ, n_act_virt, n_ov, off, n_ov_joint)
      DO sigma_probe = 1, rtbse_env%n_spin
         DO b = rtbse_env%n_occ(sigma_probe) + 1, rtbse_env%last_active_mo
            DO j = rtbse_env%first_active_mo, rtbse_env%n_occ(sigma_probe)
               k_local = (b - rtbse_env%n_occ(sigma_probe) - 1)*n_act_occ(sigma_probe) + &
                         (j - rtbse_env%first_active_mo + 1)
               k_col = off(sigma_probe) + k_local

               DO i_probe = 1, n_probes
                  ! 3. Set the probe density, Hermitian in ABBA
                  DO sigma_out = 1, rtbse_env%n_spin
                     CALL cp_cfm_set_all(rtbse_env%drho_probe(sigma_out), CMPLX(0.0_dp, 0.0_dp, KIND=dp))
                  END DO
                  CALL cp_cfm_set_element(rtbse_env%drho_probe(sigma_probe), &
                                          j - rtbse_env%first_active_mo + 1, &
                                          b - rtbse_env%first_active_mo + 1, probe_ov(i_probe))
                  IF (.NOT. rtbse_env%tda_active) THEN
                     CALL cp_cfm_set_element(rtbse_env%drho_probe(sigma_probe), &
                                             b - rtbse_env%first_active_mo + 1, &
                                             j - rtbse_env%first_active_mo + 1, CONJG(probe_ov(i_probe)))
                  END IF

                  ! 4. Apply the Liouvillian to the probe
                  ! TDA: pure OV probe, non-Hermitian, readout completes VO; ABBA: Hermitian OV+VO probe
                  CALL apply_liouvillian(rtbse_env, rtbse_env%drho_probe, eps, rtbse_env%L_drho)

                  ! 5. Scatter M = -L into column k_col of A, A+B or A-B
                  DO sigma_out = 1, rtbse_env%n_spin
                     ! M = -L, and -i M for Q, whose readout is i(A-B): together -conj(probe_ov) L
                     CALL cp_cfm_scale(-CONJG(probe_ov(i_probe)), rtbse_env%L_drho(sigma_out))
                     ALLOCATE (ov_block(n_act_occ(sigma_out), n_act_virt(sigma_out)))
                     CALL cp_cfm_get_submatrix(rtbse_env%L_drho(sigma_out), ov_block, &
                                               start_row=1, start_col=n_act_occ(sigma_out) + 1, &
                                               n_rows=n_act_occ(sigma_out), n_cols=n_act_virt(sigma_out))
                     IF (rtbse_env%tda_active) THEN
                        CALL cp_cfm_set_submatrix(rtbse_env%L_pairs, RESHAPE(ov_block, [n_ov(sigma_out), 1]), &
                                                  start_row=off(sigma_out) + 1, start_col=k_col, &
                                                  n_rows=n_ov(sigma_out), n_cols=1)
                     ELSE IF (i_probe == 1) THEN
                        CALL cp_cfm_set_submatrix(rtbse_env%ApB_scratch, RESHAPE(ov_block, [n_ov(sigma_out), 1]), &
                                                  start_row=off(sigma_out) + 1, start_col=k_col, &
                                                  n_rows=n_ov(sigma_out), n_cols=1)
                     ELSE
                        CALL cp_cfm_set_submatrix(rtbse_env%AmB_scratch, RESHAPE(ov_block, [n_ov(sigma_out), 1]), &
                                                  start_row=off(sigma_out) + 1, start_col=k_col, &
                                                  n_rows=n_ov(sigma_out), n_cols=1)
                     END IF
                     DEALLOCATE (ov_block)
                  END DO
               END DO
            END DO
         END DO
      END DO
      ! 6. Release the layout and check the assembled blocks
      DEALLOCATE (n_act_occ, n_act_virt, n_ov, off)

      IF (rtbse_env%tda_active) THEN
         CALL check_abba_matrix(rtbse_env, rtbse_env%L_pairs, 'A', check_real=.FALSE.)
      ELSE
         CALL check_abba_matrix(rtbse_env, rtbse_env%ApB_scratch, '(A+B)', check_real=.TRUE.)
         CALL check_abba_matrix(rtbse_env, rtbse_env%AmB_scratch, '(A-B)', check_real=.TRUE.)
      END IF

      CALL timestop(handle)
   END SUBROUTINE assemble_abba_blocks

! **************************************************************************************************
!> \brief Checks a matrix X the Liouvillian diagnostic assembled and prints the residuals:
!>        ||X - X^H||_max, and with check_real ||X - X^T||_max, which is 2 max_IJ |Im X_IJ| for a
!>        Hermitian X. Rounding keeps both far below 1e-6 a.u.; above it, the run aborts.
!> \param rtbse_env RT-BSE environment; eigvecs_pairs is overwritten as scratch
!> \param abba_matrix Joint N_OV x N_OV matrix X, unchanged
!> \param label Name of X in the printed lines and the abort texts: A, (A+B) or (A-B)
!> \param check_real Whether X must also be real, as the ABBA reduction of diagonalize_abba assumes
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE check_abba_matrix(rtbse_env, abba_matrix, label, check_real)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), INTENT(IN)                      :: abba_matrix
      CHARACTER(LEN=*), INTENT(IN)                       :: label
      LOGICAL, INTENT(IN)                                :: check_real

      LOGICAL                                            :: rho_filtered
      REAL(KIND=dp)                                      :: residual_hermitian, residual_real

      ! EPS_FILTER_RHO filters the RI-RS probe density, inside the SEX kernel, which breaks the symmetries first
      rho_filtered = rtbse_env%rirs_kernel .AND. rtbse_env%kernel_exchange .AND. rtbse_env%eps_filter_rho >= 0.0_dp

      ! X^H - X
      CALL cp_cfm_transpose(abba_matrix, 'C', rtbse_env%eigvecs_pairs)
      CALL cp_cfm_scale_and_add(CMPLX(1.0_dp, 0.0_dp, KIND=dp), rtbse_env%eigvecs_pairs, &
                                CMPLX(-1.0_dp, 0.0_dp, KIND=dp), abba_matrix)
      residual_hermitian = cp_cfm_norm(rtbse_env%eigvecs_pairs, 'M')
      IF (rtbse_env%unit_nr > 0) THEN
         WRITE (rtbse_env%unit_nr, '(A,T65,ES16.6)') &
            ' RTBSE| Hermitian residual ||'//label//' - '//label//'^H||_max', residual_hermitian
      END IF
      IF (residual_hermitian > 1.0E-6_dp .AND. rho_filtered) THEN
         CALL cp_abort(__LOCATION__, &
                       "The linearized RT-BSE diagnostic found "//label//" not Hermitian (||"//label// &
                       " - "//label//"^H||_max = "// &
                       TRIM(ADJUSTL(cp_to_string(residual_hermitian, '(ES10.3)')))//"): lower or remove "// &
                       "DFT%REAL_TIME_PROPAGATION%RTBSE%EPS_FILTER_RHO, which filters the probe density")
      END IF
      ! unfiltered, the kernels are Hermitian and a residual above rounding is a defect
      CPASSERT(residual_hermitian <= 1.0E-6_dp)
      IF (check_real) THEN
         ! X^T - X
         CALL cp_cfm_transpose(abba_matrix, 'T', rtbse_env%eigvecs_pairs)
         CALL cp_cfm_scale_and_add(CMPLX(1.0_dp, 0.0_dp, KIND=dp), rtbse_env%eigvecs_pairs, &
                                   CMPLX(-1.0_dp, 0.0_dp, KIND=dp), abba_matrix)
         residual_real = cp_cfm_norm(rtbse_env%eigvecs_pairs, 'M')
         IF (rtbse_env%unit_nr > 0) THEN
            WRITE (rtbse_env%unit_nr, '(A,T65,ES16.6)') &
               ' RTBSE| Reality residual   ||'//label//' - '//label//'^T||_max', residual_real
         END IF
         IF (residual_real > 1.0E-6_dp .AND. rho_filtered) THEN
            CALL cp_abort(__LOCATION__, &
                          "The linearized RT-BSE diagnostic found "//label//" not real, which its ABBA "// &
                          "reduction needs: lower or remove DFT%REAL_TIME_PROPAGATION%RTBSE%EPS_FILTER_RHO, "// &
                          "which filters the probe density")
         END IF
         ! unfiltered, A+B and A-B are real for real orbitals and a residual above rounding is a defect
         CPASSERT(residual_real <= 1.0E-6_dp)
      END IF
   END SUBROUTINE check_abba_matrix

! **************************************************************************************************
!> \brief Prints the Liouvillian diagnostic's excitation energies, rtbse_env%eigenvalues_liouvillian:
!>        a stdout table in eV and, where eig_unit is open, the LIOUVILLIAN_EIG .dat rows in a.u.
!>        and eV.
!> \param rtbse_env RT-BSE environment
!> \param eig_unit Unit of the LIOUVILLIAN_EIG .dat file, positive on the rank that writes it
!> \param n_ov_joint Number of excitation energies, the size of the joint OV space
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE print_liouvillian_spectrum(rtbse_env, eig_unit, n_ov_joint)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      INTEGER, INTENT(IN)                                :: eig_unit, n_ov_joint

      CHARACTER(LEN=*), PARAMETER :: routineN = 'print_liouvillian_spectrum'

      INTEGER                                            :: handle, n

      CALL timeset(routineN, handle)
      ! Stdout table (eV, F12.4 right-aligned to col 80) + .dat (a.u. + eV).
      IF (rtbse_env%unit_nr > 0) THEN
         WRITE (rtbse_env%unit_nr, '(A)') ' RTBSE|'
         WRITE (rtbse_env%unit_nr, '(A,T26,A,T59,A)') &
            ' RTBSE|', "Excitation index n", "Excitation energy (eV)"
         DO n = 1, n_ov_joint
            WRITE (rtbse_env%unit_nr, '(A,T40,I4,T69,F12.4)') &
               ' RTBSE|', n, rtbse_env%eigenvalues_liouvillian(n)*evolt
         END DO
         WRITE (rtbse_env%unit_nr, '(A)') ' RTBSE|'
      END IF
      IF (eig_unit > 0) THEN
         WRITE (eig_unit, '(A)') '#   n          Omega [a.u.]               Omega [eV]'
         DO n = 1, n_ov_joint
            WRITE (eig_unit, '(I5,4X,ES24.14E3,4X,ES24.14E3)') n, &
               rtbse_env%eigenvalues_liouvillian(n), &
               rtbse_env%eigenvalues_liouvillian(n)*evolt
         END DO
      END IF
      CALL timestop(handle)
   END SUBROUTINE print_liouvillian_spectrum

! **************************************************************************************************
!> \brief Liouvillian eigenvalue diagnostic, for any n_spin and either mode. assemble_abba_blocks
!>        probes the propagator's Liouvillian, once per OV pair in TDA and twice in ABBA, and packs
!>        the joint spin-block ABBA-matrix blocks (N_OV_joint x N_OV_joint, the spin blocks stacked: a
!>        probe on spin σ fills its column block, the response on every spin its row block, and the
!>        off-diagonal blocks carry the cross-spin Coulomb that splits singlet and triplet).
!>        TDA: A z_n = Ω_n z_n by cp_cfm_heevd. ABBA: diagonalize_abba reduces A+B and A-B by a
!>        Cholesky factor of A-B, as LR-BSE does, to the Ω_n.
!>        Every Ω_n, optically dark triplet modes included (the kernel-correctness gate), goes to
!>        stdout (RTBSE|) and to the LIOUVILLIAN_EIG .dat file. Called once at job init from
!>        run_propagation_linearized_bse, gated on rtbse_env%diagnose_liouvillian_eig, detached from
!>        the RK4 state. Creates the joint matrices of its mode and releases them on return.
!> \param rtbse_env RT-BSE environment with the diagnostic's probe scratch already allocated.
!> \author Maximilian Graml (05.26)
! **************************************************************************************************
   SUBROUTINE diagnose_liouvillian_eigenvalues(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'diagnose_liouvillian_eigenvalues'

      CHARACTER(LEN=4)                                   :: mode_label
      INTEGER                                            :: eig_unit, handle, ispin, n_ov_joint
      INTEGER, ALLOCATABLE, DIMENSION(:)                 :: n_act_occ, n_act_virt, n_ov, off
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:, :)        :: eps_reference
      REAL(KIND=dp), DIMENSION(:), POINTER               :: eps_s
      TYPE(cp_logger_type), POINTER                      :: logger

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Unshifted reference energies and the joint OV layout
      !   2. Print the diagnostic header and open the .dat file
      !   3. Create the target blocks
      !   4. Assemble A (TDA) or A+B and A-B (ABBA)
      !   5. Diagonalize A directly, or the ABBA problem by its Cholesky reduction
      !   6. Print the spectrum and release the blocks

      logger => cp_get_default_logger()

      ! 1. Unshifted reference energies and the joint OV layout
      ! Unshifted reference eigenvalues, never the rotating-frame eps_active: 1:1 to bse_full_diag.F
      ALLOCATE (eps_reference(rtbse_env%mo_active, rtbse_env%n_spin))
      DO ispin = 1, rtbse_env%n_spin
         eps_s => reference_eigenvalues(rtbse_env%bs_env, rtbse_env%ham_reference_type, ispin)
         eps_reference(:, ispin) = eps_s(rtbse_env%first_active_mo:rtbse_env%last_active_mo)
      END DO
      ! Spin blocks stacked in the joint OV space; n_spin=1 is one block
      CALL get_ov_layout(rtbse_env, n_act_occ, n_act_virt, n_ov, off, n_ov_joint)
      IF (rtbse_env%tda_active) THEN
         mode_label = 'TDA'
      ELSE
         mode_label = 'ABBA'
      END IF

      ! 2. Print the diagnostic header and open the .dat file
      IF (rtbse_env%unit_nr > 0) THEN
         WRITE (rtbse_env%unit_nr, '(A)') ' RTBSE| ----- '//TRIM(mode_label)//' Liouvillian diagnostic -----'
         WRITE (rtbse_env%unit_nr, '(A,I0,A,I0)') &
            ' RTBSE| n_spin = ', rtbse_env%n_spin, ', joint N_OV = ', n_ov_joint
         WRITE (rtbse_env%unit_nr, '(A)') ' RTBSE|'
      END IF

      ! Single joint block to the .dat file (REWIND). ignore_should_output=.TRUE. so this fires
      ! at init regardless of MD-iteration cadence.
      eig_unit = cp_print_key_unit_nr(logger, rtbse_env%eig_section, &
                                      extension=".dat", &
                                      file_form="FORMATTED", &
                                      file_position="REWIND", &
                                      ignore_should_output=.TRUE.)
      IF (eig_unit > 0) THEN
         WRITE (eig_unit, '(A)') '# Joint spin-block '//TRIM(mode_label)//' Liouvillian eigenvalues'
         IF (rtbse_env%n_spin == 1) THEN
            WRITE (eig_unit, '(A,I0,A,I0)') '# n_spin = ', rtbse_env%n_spin, ', N_OV = ', n_ov(1)
         ELSE
            WRITE (eig_unit, '(A,I0,A,I0,A,I0)') '# n_spin = ', rtbse_env%n_spin, &
               ', N_OV(1) = ', n_ov(1), ', N_OV(2) = ', n_ov(2)
         END IF
      END IF

      ! 3. Create the target blocks
      ! eigvecs_pairs receives the eigenvectors and the symmetry residuals of both modes
      CALL cp_cfm_create(rtbse_env%eigvecs_pairs, rtbse_env%fm_struct_ov_pairs)
      CALL cp_cfm_set_all(rtbse_env%eigvecs_pairs, CMPLX(0.0_dp, 0.0_dp, KIND=dp))
      IF (rtbse_env%tda_active) THEN
         CALL cp_cfm_create(rtbse_env%L_pairs, rtbse_env%fm_struct_ov_pairs)
         CALL cp_cfm_set_all(rtbse_env%L_pairs, CMPLX(0.0_dp, 0.0_dp, KIND=dp))
      ELSE
         CALL cp_cfm_create(rtbse_env%AmB_scratch, rtbse_env%fm_struct_ov_pairs)
         CALL cp_cfm_create(rtbse_env%ApB_scratch, rtbse_env%fm_struct_ov_pairs)
         CALL cp_cfm_set_all(rtbse_env%AmB_scratch, CMPLX(0.0_dp, 0.0_dp, KIND=dp))
         CALL cp_cfm_set_all(rtbse_env%ApB_scratch, CMPLX(0.0_dp, 0.0_dp, KIND=dp))
      END IF

      ! 4. Assemble A (TDA) or A+B and A-B (ABBA)
      ! Block-level transfers keep the assembly at O(N_OV_joint) collective operations
      CALL assemble_abba_blocks(rtbse_env, eps_reference)

      ! 5. Diagonalize A directly, or the ABBA problem by its Cholesky reduction
      IF (rtbse_env%tda_active) THEN
         ! A z_n = Ω_n z_n; cp_cfm_heevd returns ascending real eigenvalues
         CALL cp_cfm_heevd(rtbse_env%L_pairs, rtbse_env%eigvecs_pairs, &
                           rtbse_env%eigenvalues_liouvillian)
         CALL cp_cfm_release(rtbse_env%L_pairs)
      ELSE
         CALL diagonalize_abba(rtbse_env, n_ov_joint)
         CALL cp_cfm_release(rtbse_env%AmB_scratch)
         CALL cp_cfm_release(rtbse_env%ApB_scratch)
      END IF
      ! 6. Print the spectrum and release the blocks
      CALL print_liouvillian_spectrum(rtbse_env, eig_unit, n_ov_joint)

      CALL cp_print_key_finished_output(eig_unit, logger, rtbse_env%eig_section)
      CALL cp_cfm_release(rtbse_env%eigvecs_pairs)
      DEALLOCATE (eps_reference, n_act_occ, n_act_virt, n_ov, off)

      CALL timestop(handle)
   END SUBROUTINE diagnose_liouvillian_eigenvalues

! **************************************************************************************************
!> \brief Reduces the diagnostic's ABBA problem by a Cholesky factor of A-B to a Hermitian one
!>        (Eq. (10) of P. Jørgensen and J. Linderberg, Int. J. Quantum Chem. 4, 587 (1970), there with the
!>        eigenvectors of A+B) and returns the energies Ω_n:
!>        (A-B)_IJ = sum_K conj(U_KI) U_KJ with U upper triangular (cp_cfm_cholesky_decompose),
!>        C_IJ = sum_KL U_IK (A+B)_KL conj(U_JL) (two cp_cfm_triangular_multiply), C z_n = Ω_n^2 z_n
!>        (cp_cfm_heevd), and Ω_n = sqrt(Ω_n^2) into rtbse_env%eigenvalues_liouvillian; C is similar
!>        to (A-B)(A+B). Mirrors create_hermitian_form_of_ABBA of bse_full_diag.F, which takes A
!>        and B as cp_fm matrices and bse_env and returns U and A+B for its eigenvectors; here the
!>        probes produce A+B and A-B in cp_cfm, real valued as checked, only the energies are
!>        needed, and the factor multiplies in place, reading only its upper triangle, where that
!>        routine copies U's triangle out to multiply it by gemm. It prints LR-BSE's upper
!>        bound min_I |U_II|^2 to the smallest eigenvalue of A-B, and aborts on every rank when A-B
!>        or A+B is not positive definite. The reduction holds for real A+B and A-B, which
!>        assemble_abba_blocks checks.
!> \param rtbse_env RT-BSE environment holding A+B in ApB_scratch and A-B in AmB_scratch, both
!>        overwritten, as is eigvecs_pairs
!> \param n_ov_joint Size of the joint OV space
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE diagonalize_abba(rtbse_env, n_ov_joint)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      INTEGER, INTENT(IN)                                :: n_ov_joint

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'diagonalize_abba'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: chol_pivot
      INTEGER                                            :: chol_info, handle

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Cholesky factor U of A-B; refuse an A-B that is not positive definite
      !   2. Print the upper bound min_I |U_II|^2
      !   3. Reduce A+B with U, in place
      !   4. Diagonalize C; refuse a negative Ω_n^2; Ω_n = sqrt(Ω_n^2)

      ! 1. Cholesky factor U of A-B; refuse an A-B that is not positive definite
      ! A-B = U^H U; the factorization fails when A-B is not positive definite
      CALL cp_cfm_cholesky_decompose(rtbse_env%AmB_scratch, info_out=chol_info)
      IF (chol_info /= 0) THEN
         CALL cp_abort(__LOCATION__, &
                       "Matrix (A-B) of the linearized RT-BSE Liouvillian is not "// &
                       "positive definite, which may hint at a triplet or charge-transfer "// &
                       "instability of the ground state; the ABBA propagation can then grow "// &
                       "without bound, also with DFT%REAL_TIME_PROPAGATION%RTBSE%DIAGNOSE_LIOUVILLIAN_EIG, "// &
                       "which found it, switched off: use DFT%REAL_TIME_PROPAGATION%RTBSE%TDA, "// &
                       "which does not use B")
      END IF

      ! 2. Print the upper bound min_I |U_II|^2
      ! Each |U_II|^2 is a Schur complement of A-B, so min_I |U_II|^2 >= smallest eigenvalue of A-B
      ALLOCATE (chol_pivot(n_ov_joint))
      CALL cp_cfm_get_diag(rtbse_env%AmB_scratch, chol_pivot)
      IF (rtbse_env%unit_nr > 0) THEN
         WRITE (rtbse_env%unit_nr, '(A,T65,F16.6)') &
            ' RTBSE| Upper bound to smallest eigenvalue of A-B (eV)', &
            MINVAL(ABS(chol_pivot)**2)*evolt
      END IF
      DEALLOCATE (chol_pivot)

      ! 3. Reduce A+B with U, in place
      ! In place on ApB_scratch: T_IL = sum_K U_IK (A+B)_KL, then C_IJ = sum_L T_IL conj(U_JL)
      ! uplo 'U': the multiplies read only U, not the A-B left in the strict lower part
      CALL cp_cfm_triangular_multiply(rtbse_env%AmB_scratch, rtbse_env%ApB_scratch, side='L', &
                                      transa_tr='N', uplo_tr='U')
      CALL cp_cfm_triangular_multiply(rtbse_env%AmB_scratch, rtbse_env%ApB_scratch, side='R', &
                                      transa_tr='C', uplo_tr='U')

      ! 4. Diagonalize C; refuse a negative Ω_n^2; Ω_n = sqrt(Ω_n^2)
      ! C z_n = Ω_n^2 z_n, ascending; a negative Ω_n^2 means A+B is not positive definite
      CALL cp_cfm_heevd(rtbse_env%ApB_scratch, rtbse_env%eigvecs_pairs, &
                        rtbse_env%eigenvalues_liouvillian)
      IF (rtbse_env%eigenvalues_liouvillian(1) < 0.0_dp) THEN
         CALL cp_abort(__LOCATION__, &
                       "Matrix (A+B) of the linearized RT-BSE Liouvillian is not "// &
                       "positive definite (the reduced ABBA eigenvalue problem of "// &
                       "DFT%REAL_TIME_PROPAGATION%RTBSE%DIAGNOSE_LIOUVILLIAN_EIG has a "// &
                       "negative eigenvalue); the ABBA propagation can then grow without bound, "// &
                       "also with the diagnostic switched off: use "// &
                       "DFT%REAL_TIME_PROPAGATION%RTBSE%TDA or check the ground state")
      END IF
      rtbse_env%eigenvalues_liouvillian(:) = SQRT(rtbse_env%eigenvalues_liouvillian(:))

      CALL timestop(handle)
   END SUBROUTINE diagonalize_abba

! **************************************************************************************************
!> \brief Covariant AO->MO transform of an operator (real): M^MO_mn = sum_µν C_µm M^AO_µν C_νn.
!>        For operator-like kernels (Σ^SEX, V^H); the density uses the contravariant routine.
!> \param rtbse_env Entry point of the calculation - contains current state of variables
!> \param fm_ao operator in the AO basis (n_ao x n_ao), input
!> \param fm_mo operator in the active-MO basis (mo_active x mo_active), output
!> \param ispin spin channel σ; selects C_active(σ)
! **************************************************************************************************
   SUBROUTINE transform_ao_to_mo_covariant_fm(rtbse_env, fm_ao, fm_mo, ispin)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_fm_type)                                   :: fm_ao, fm_mo
      INTEGER, INTENT(IN)                                :: ispin

      CHARACTER(LEN=*), PARAMETER :: routineN = 'transform_ao_to_mo_covariant_fm'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! step 1: T_µn = sum_ν M^AO_µν C_νn  (n_ao x mo_active)
      CALL parallel_gemm("N", "N", rtbse_env%n_ao, rtbse_env%mo_active, rtbse_env%n_ao, &
                         1.0_dp, fm_ao, rtbse_env%C_active(ispin), &
                         0.0_dp, rtbse_env%ao_mo_workspace(1))
      ! step 2: M^MO_mn = sum_µ C_µm T_µn  (mo_active x mo_active)
      CALL parallel_gemm("T", "N", rtbse_env%mo_active, rtbse_env%mo_active, rtbse_env%n_ao, &
                         1.0_dp, rtbse_env%C_active(ispin), rtbse_env%ao_mo_workspace(1), &
                         0.0_dp, fm_mo)

      CALL timestop(handle)
   END SUBROUTINE transform_ao_to_mo_covariant_fm

! **************************************************************************************************
!> \brief Covariant AO->MO transform (complex): M^MO_mn = sum_µν C_µm M^AO_µν C_νn, applied to the
!>        real and imaginary AO parts separately (2x the real cost).
!> \param rtbse_env Entry point of the calculation - contains current state of variables
!> \param cfm_ao operator in the AO basis (n_ao x n_ao) cfm, input
!> \param cfm_mo operator in the active-MO basis (mo_active x mo_active) cfm, output
!> \param ispin spin channel σ; selects C_active(σ)
! **************************************************************************************************
   SUBROUTINE transform_ao_to_mo_covariant_cfm(rtbse_env, cfm_ao, cfm_mo, ispin)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type)                                  :: cfm_ao, cfm_mo
      INTEGER, INTENT(IN)                                :: ispin

      CHARACTER(LEN=*), PARAMETER :: routineN = 'transform_ao_to_mo_covariant_cfm'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! Decompose into real/imag AO-sized parts
      CALL cp_cfm_to_fm(msource=cfm_ao, mtargetr=rtbse_env%real_workspace(1), &
                        mtargeti=rtbse_env%real_workspace(2))
      ! Re(M^MO)_mn = sum_µν C_µm Re(M^AO)_µν C_νn
      CALL transform_ao_to_mo_covariant_fm(rtbse_env, rtbse_env%real_workspace(1), &
                                           rtbse_env%real_workspace_mo(1), ispin)
      ! Im(M^MO)_mn = sum_µν C_µm Im(M^AO)_µν C_νn
      CALL transform_ao_to_mo_covariant_fm(rtbse_env, rtbse_env%real_workspace(2), &
                                           rtbse_env%real_workspace_mo(2), ispin)
      ! Reassemble into MO-sized cfm
      CALL cp_fm_to_cfm(msourcer=rtbse_env%real_workspace_mo(1), &
                        msourcei=rtbse_env%real_workspace_mo(2), &
                        mtarget=cfm_mo)

      CALL timestop(handle)
   END SUBROUTINE transform_ao_to_mo_covariant_cfm

! **************************************************************************************************
!> \brief Contravariant MO->AO transform of the density (complex): Δρ^AO_µν = sum_mn C_µm Δρ^MO_mn C_νn.
!>        Density-like (expands MO indices), unlike the covariant operator transform.
!> \param rtbse_env Entry point of the calculation - contains current state of variables
!> \param cfm_mo density in the active-MO basis (mo_active x mo_active) cfm, input
!> \param cfm_ao density in the AO basis (n_ao x n_ao) cfm, output
!> \param ispin spin channel σ; selects C_active(σ)
! **************************************************************************************************
   SUBROUTINE transform_mo_to_ao_contravariant_cfm(rtbse_env, cfm_mo, cfm_ao, ispin)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type)                                  :: cfm_mo, cfm_ao
      INTEGER, INTENT(IN)                                :: ispin

      CHARACTER(LEN=*), PARAMETER :: routineN = 'transform_mo_to_ao_contravariant_cfm'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! Re/Im split of Δρ^MO (mo_active x mo_active) into persistent MO-sized scratch
      CALL cp_cfm_to_fm(msource=cfm_mo, mtargetr=rtbse_env%real_workspace_mo(1), &
                        mtargeti=rtbse_env%real_workspace_mo(2))
      ! Re(Δρ^AO)_µν = sum_mn C_µm Re(Δρ^MO)_mn C_νn  (C·ρ via ao_mo_workspace, then ·C^T)
      CALL parallel_gemm("N", "N", rtbse_env%n_ao, rtbse_env%mo_active, rtbse_env%mo_active, &
                         1.0_dp, rtbse_env%C_active(ispin), rtbse_env%real_workspace_mo(1), &
                         0.0_dp, rtbse_env%ao_mo_workspace(1))
      CALL parallel_gemm("N", "T", rtbse_env%n_ao, rtbse_env%n_ao, rtbse_env%mo_active, &
                         1.0_dp, rtbse_env%ao_mo_workspace(1), rtbse_env%C_active(ispin), &
                         0.0_dp, rtbse_env%real_workspace(1))
      ! Im(Δρ^AO)_µν = sum_mn C_µm Im(Δρ^MO)_mn C_νn
      CALL parallel_gemm("N", "N", rtbse_env%n_ao, rtbse_env%mo_active, rtbse_env%mo_active, &
                         1.0_dp, rtbse_env%C_active(ispin), rtbse_env%real_workspace_mo(2), &
                         0.0_dp, rtbse_env%ao_mo_workspace(1))
      CALL parallel_gemm("N", "T", rtbse_env%n_ao, rtbse_env%n_ao, rtbse_env%mo_active, &
                         1.0_dp, rtbse_env%ao_mo_workspace(1), rtbse_env%C_active(ispin), &
                         0.0_dp, rtbse_env%real_workspace(2))
      ! Reassemble into AO-sized cfm
      CALL cp_fm_to_cfm(msourcer=rtbse_env%real_workspace(1), &
                        msourcei=rtbse_env%real_workspace(2), mtarget=cfm_ao)

      CALL timestop(handle)
   END SUBROUTINE transform_mo_to_ao_contravariant_cfm

! **************************************************************************************************
!> \brief Scales each block of an MO-active matrix by its own factor, ρ_mn <- f_b(m,n) ρ_mn, where
!>        b(m,n) in {OO, OV, VO, VV} and m is occupied iff its MO index first_active_mo - 1 + m
!>        is at most n_occ(σ)
!> \param rtbse_env Entry point of the calculation - contains current state of variables
!> \param mo_matrix MO-active matrix (mo_active x mo_active), scaled in place
!> \param ispin spin channel σ, whose n_occ(σ) separates occupied from virtual MOs
!> \param f_oo factor of the block with occupied row and occupied column
!> \param f_ov factor of the block with occupied row and virtual column
!> \param f_vo factor of the block with virtual row and occupied column
!> \param f_vv factor of the block with virtual row and virtual column
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE scale_mo_blocks(rtbse_env, mo_matrix, ispin, f_oo, f_ov, f_vo, f_vv)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), INTENT(IN)                      :: mo_matrix
      INTEGER, INTENT(IN)                                :: ispin
      COMPLEX(KIND=dp), INTENT(IN)                       :: f_oo, f_ov, f_vo, f_vv

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'scale_mo_blocks'

      COMPLEX(KIND=dp)                                   :: factor
      INTEGER                                            :: handle, i_local, j_local, n_act_occ, &
                                                            ncol_local, nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      LOGICAL                                            :: col_occupied, row_occupied

      CALL timeset(routineN, handle)

      ! the first n_act_occ active MOs are occupied
      n_act_occ = rtbse_env%n_occ(ispin) - rtbse_env%first_active_mo + 1
      CALL cp_cfm_get_info(matrix=mo_matrix, nrow_local=nrow_local, ncol_local=ncol_local, &
                           row_indices=row_indices, col_indices=col_indices)
      DO j_local = 1, ncol_local
         col_occupied = col_indices(j_local) <= n_act_occ
         DO i_local = 1, nrow_local
            row_occupied = row_indices(i_local) <= n_act_occ
            IF (row_occupied .AND. col_occupied) THEN
               factor = f_oo
            ELSE IF (row_occupied) THEN
               factor = f_ov
            ELSE IF (col_occupied) THEN
               factor = f_vo
            ELSE
               factor = f_vv
            END IF
            mo_matrix%local_data(i_local, j_local) = factor*mo_matrix%local_data(i_local, j_local)
         END DO
      END DO

      CALL timestop(handle)
   END SUBROUTINE scale_mo_blocks

! **************************************************************************************************
!> \brief Scales each MO-active element by its occupation prefactor, cfm_mn <- (f_n - f_m) cfm_mn,
!>        f_m in {0,1} the occupation of MO m in spin σ (complex): OV -> -1, VO -> +1,
!>        OO/VV -> 0. The only trace of "ρ^0 diagonal in MO".
!>        Applied to an MO-active matrix: a kernel or the dipole source.
!> \param rtbse_env Entry point of the calculation - contains current state of variables
!> \param cfm MO-active matrix (mo_active x mo_active), a kernel or the dipole source, scaled in place
!> \param ispin spin channel σ; OV/VO boundary set by n_occ(σ)
! **************************************************************************************************
   SUBROUTINE transform_mo_occupation_factor_diff_cfm(rtbse_env, cfm, ispin)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type)                                  :: cfm
      INTEGER                                            :: ispin

      CHARACTER(LEN=*), PARAMETER :: routineN = 'transform_mo_occupation_factor_diff_cfm'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)
      CALL scale_mo_blocks(rtbse_env, cfm, ispin, f_oo=z_zero, f_ov=z_mone, f_vo=z_one, f_vv=z_zero)
      CALL timestop(handle)
   END SUBROUTINE transform_mo_occupation_factor_diff_cfm

! **************************************************************************************************
!> \brief Keeps the OV block of an MO-active matrix and zeroes OO, VO and VV:
!>        ρ_mn <- f_b(m,n) ρ_mn with (f_OO, f_OV, f_VO, f_VV) = (0, 1, 0, 0)
!> \param rtbse_env Entry point of the calculation - contains current state of variables
!> \param cfm MO-active matrix (mo_active x mo_active), masked in place
!> \param ispin spin channel σ, whose n_occ(σ) separates occupied from virtual MOs
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE mask_mo_block_ov(rtbse_env, cfm, ispin)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), INTENT(IN)                      :: cfm
      INTEGER, INTENT(IN)                                :: ispin

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'mask_mo_block_ov'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)
      CALL scale_mo_blocks(rtbse_env, cfm, ispin, f_oo=z_zero, f_ov=z_one, f_vo=z_zero, f_vv=z_zero)
      CALL timestop(handle)
   END SUBROUTINE mask_mo_block_ov

! **************************************************************************************************
!> \brief Keeps the OV and VO blocks of an MO-active matrix and zeroes OO and VV:
!>        ρ_mn <- f_b(m,n) ρ_mn with (f_OO, f_OV, f_VO, f_VV) = (0, 1, 1, 0)
!> \param rtbse_env Entry point of the calculation - contains current state of variables
!> \param cfm MO-active matrix (mo_active x mo_active), masked in place
!> \param ispin spin channel σ, whose n_occ(σ) separates occupied from virtual MOs
!> \author Maximilian Graml (11.26)
! **************************************************************************************************
   SUBROUTINE mask_mo_block_ovvo(rtbse_env, cfm, ispin)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), INTENT(IN)                      :: cfm
      INTEGER, INTENT(IN)                                :: ispin

      CHARACTER(LEN=*), PARAMETER :: routineN = 'mask_mo_block_ovvo'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)
      CALL scale_mo_blocks(rtbse_env, cfm, ispin, f_oo=z_zero, f_ov=z_one, f_vo=z_one, f_vv=z_zero)
      CALL timestop(handle)
   END SUBROUTINE mask_mo_block_ovvo

! **************************************************************************************************
!> \brief Multiply a MO-active cfm rho by the TDA symmetric-shift rotation:
!>        rho_OV *= exp(i * phase),  rho_VO *= exp(-i * phase).
!>        OO/VV blocks are left untouched. To the lab frame pass phase = +Ω_0*t, to the
!>        rotating frame phase = -Ω_0*t. No-op when omega_shift = 0.
!>        Preserves Hermiticity since the two phases are complex conjugates of each other.
!> \param rtbse_env RT-BSE environment
!> \param rho MO-active cfm rotated in place
!> \param ispin Spin index
!> \param phase Real phase argument (radians); typically +/- Ω_0 * t
! **************************************************************************************************
   SUBROUTINE rotate_rho_phase(rtbse_env, rho, ispin, phase)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type)                                  :: rho
      INTEGER, INTENT(IN)                                :: ispin
      REAL(KIND=dp), INTENT(IN)                          :: phase

      CHARACTER(LEN=*), PARAMETER                        :: routineN = 'rotate_rho_phase'

      COMPLEX(KIND=dp)                                   :: phase_ov
      INTEGER                                            :: handle

      IF (rtbse_env%omega_shift <= 0.0_dp) RETURN

      CALL timeset(routineN, handle)
      phase_ov = CMPLX(COS(phase), SIN(phase), KIND=dp)
      ! ρ_OV *= e^{+iφ}, ρ_VO *= e^{-iφ}
      CALL scale_mo_blocks(rtbse_env, rho, ispin, f_oo=z_one, f_ov=phase_ov, f_vo=CONJG(phase_ov), &
                           f_vv=z_one)
      CALL timestop(handle)
   END SUBROUTINE rotate_rho_phase

! **************************************************************************************************
!> \brief Builds, for I/O, rho_in with the phase of the rotating frame restored: with the first-peak shift
!>        Ω_0 = omega_shift > 0 it copies rho_in into rho_new_last, multiplies OV by exp(+i Ω_0 t_phys) and
!>        VO by exp(-i Ω_0 t_phys) and points rho_phase_restored at it; otherwise rho_phase_restored points
!>        at rho_in.
!> \param rtbse_env RT-BSE environment
!> \param rho_in Rotating-frame density (per spin)
!> \param t_phys Physical time associated with rho_in
!> \param rho_phase_restored On exit, points to a per-spin cfm array holding rho_in with its phase restored
!> \author Maximilian Graml (07.26)
! **************************************************************************************************
   SUBROUTINE build_rho_phase_restored(rtbse_env, rho_in, t_phys, rho_phase_restored)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: rho_in
      REAL(KIND=dp), INTENT(IN)                          :: t_phys
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: rho_phase_restored

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_rho_phase_restored'

      INTEGER                                            :: handle, i

      IF (rtbse_env%omega_shift <= 0.0_dp) THEN
         rho_phase_restored => rho_in
         RETURN
      END IF

      CALL timeset(routineN, handle)

      DO i = 1, rtbse_env%n_spin
         CALL cp_cfm_to_cfm(rho_in(i), rtbse_env%rho_new_last(i))
         ! Lab-frame rho_OV(t) = exp(+i*Ω_0*t) * rho_tilde_OV(t)
         ! (sign derived from [h_shifted, rho_tilde]_OV = (-eps_ai + Ω_0) rho_tilde_OV).
         CALL rotate_rho_phase(rtbse_env, rtbse_env%rho_new_last(i), i, rtbse_env%omega_shift*t_phys)
      END DO
      rho_phase_restored => rtbse_env%rho_new_last

      CALL timestop(handle)
   END SUBROUTINE build_rho_phase_restored

! **************************************************************************************************
!> \brief Bridges the restart density from the active-MO basis of the run that wrote it into this
!>        run's: U_mn = sum_µν C2_µm S_µν C1_νn, then the response only,
!>        ρ_mn ← ρ^0_mn + sum_pq U_mp (ρ - ρ^0)_pq U_nq, since ρ^0_mn = f_m δ_mn is the ground state
!>        of either run in its own basis; C1, C2 the active MOs of the writing run and of this one,
!>        S the AO overlap, f_m 1 on occupied and 0 on virtual MOs. Exact under sign flips and
!>        rotations of degenerate MOs; prints max|U - 1| and max|U^T U - 1|.
!> \param rtbse_env RT-BSE environment
! **************************************************************************************************
   SUBROUTINE apply_restart_basis_bridge(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'apply_restart_basis_bridge'
      COMPLEX(KIND=dp), PARAMETER :: c_one = CMPLX(1.0_dp, 0.0_dp, KIND=dp), &
         c_zero = CMPLX(0.0_dp, 0.0_dp, KIND=dp)

      INTEGER                                            :: handle, i, i_glob, i_mo, ii, j_glob, &
                                                            j_mo, jj, n_flip, ncol_local, &
                                                            nrow_local
      INTEGER, DIMENSION(:), POINTER                     :: col_indices, row_indices
      REAL(KIND=dp)                                      :: dev_ident, dev_offdiag, dev_ov, &
                                                            dev_unitary
      REAL(KIND=dp), ALLOCATABLE, DIMENSION(:)           :: u_diag
      REAL(KIND=dp), CONTIGUOUS, DIMENSION(:, :), &
         POINTER                                         :: u_data
      TYPE(cp_fm_type)                                   :: SC_old
      TYPE(cp_fm_type), DIMENSION(:), POINTER            :: C_old

      CALL timeset(routineN, handle)

      ! Steps:
      !   1. Read the previous run's active MOs C1
      !   2. Form the basis change U = C2^T S C1 per spin
      !   3. Diagnose U: print its deviations, warn or abort
      !   4. Bridge only the response ρ - ρ^0 into this run's gauge

      ! 1. Read the previous run's active MOs C1
      NULLIFY (C_old)
      ALLOCATE (C_old(rtbse_env%n_spin))
      DO i = 1, rtbse_env%n_spin
         CALL cp_fm_create(C_old(i), rtbse_env%fm_struct_ao_mo_active)
      END DO
      CALL read_restart_C(rtbse_env, C_old)

      CALL cp_fm_create(SC_old, rtbse_env%fm_struct_ao_mo_active)
      ALLOCATE (u_diag(rtbse_env%mo_active))

      DO i = 1, rtbse_env%n_spin
         ! 2. Form the basis change U = C2^T S C1 per spin
         ! S C1 : [S C1]_µn = sum_ν S_µν C1_νn
         CALL parallel_gemm("N", "N", rtbse_env%n_ao, rtbse_env%mo_active, rtbse_env%n_ao, &
                            1.0_dp, rtbse_env%S_fm, C_old(i), 0.0_dp, SC_old)
         ! U = C2^T (S C1) : U_mn = sum_µ C2_µm [S C1]_µn   -> real_workspace_mo(1)
         CALL parallel_gemm("T", "N", rtbse_env%mo_active, rtbse_env%mo_active, rtbse_env%n_ao, &
                            1.0_dp, rtbse_env%C_active(i), SC_old, 0.0_dp, rtbse_env%real_workspace_mo(1))

         ! 3. Diagnose U: print its deviations, warn or abort
         ! local blocks + global MAX reduction; the diagonal is gathered globally
         CALL cp_fm_get_diag(rtbse_env%real_workspace_mo(1), u_diag)
         n_flip = COUNT(u_diag < 0.0_dp)
         CALL cp_fm_get_info(rtbse_env%real_workspace_mo(1), nrow_local=nrow_local, ncol_local=ncol_local, &
                             row_indices=row_indices, col_indices=col_indices, local_data=u_data)
         dev_ident = 0.0_dp; dev_offdiag = 0.0_dp; dev_ov = 0.0_dp
         DO ii = 1, nrow_local
            i_glob = row_indices(ii)
            i_mo = i_glob + rtbse_env%first_active_mo - 1
            DO jj = 1, ncol_local
               j_glob = col_indices(jj)
               j_mo = j_glob + rtbse_env%first_active_mo - 1
               IF (i_glob == j_glob) THEN
                  dev_ident = MAX(dev_ident, ABS(u_data(ii, jj) - 1.0_dp))
               ELSE
                  dev_ident = MAX(dev_ident, ABS(u_data(ii, jj)))
                  dev_offdiag = MAX(dev_offdiag, ABS(u_data(ii, jj)))
               END IF
               IF ((i_mo <= rtbse_env%n_occ(i)) .NEQV. (j_mo <= rtbse_env%n_occ(i))) THEN
                  dev_ov = MAX(dev_ov, ABS(u_data(ii, jj)))
               END IF
            END DO
         END DO
         ! U^T U − 1 : [U^T U]_mn = sum_p U_pm U_pn   -> real_workspace_mo(2)
         CALL parallel_gemm("T", "N", rtbse_env%mo_active, rtbse_env%mo_active, rtbse_env%mo_active, &
                            1.0_dp, rtbse_env%real_workspace_mo(1), rtbse_env%real_workspace_mo(1), &
                            0.0_dp, rtbse_env%real_workspace_mo(2))
         CALL cp_fm_get_info(rtbse_env%real_workspace_mo(2), nrow_local=nrow_local, ncol_local=ncol_local, &
                             row_indices=row_indices, col_indices=col_indices, local_data=u_data)
         dev_unitary = 0.0_dp
         DO ii = 1, nrow_local
            i_glob = row_indices(ii)
            DO jj = 1, ncol_local
               j_glob = col_indices(jj)
               dev_unitary = MAX(dev_unitary, ABS(u_data(ii, jj) - MERGE(1.0_dp, 0.0_dp, i_glob == j_glob)))
            END DO
         END DO
         CALL rtbse_env%real_workspace_mo(1)%matrix_struct%para_env%max(dev_ident)
         CALL rtbse_env%real_workspace_mo(1)%matrix_struct%para_env%max(dev_offdiag)
         CALL rtbse_env%real_workspace_mo(1)%matrix_struct%para_env%max(dev_ov)
         CALL rtbse_env%real_workspace_mo(1)%matrix_struct%para_env%max(dev_unitary)

         IF (rtbse_env%unit_nr > 0) THEN
            WRITE (rtbse_env%unit_nr, '(A,I3,A)') " RTBSE| Restart basis bridge U = C2^T S C1 (spin ", i, "):"
            WRITE (rtbse_env%unit_nr, '(A,ES12.3,A)') " RTBSE|   max |U - 1|         ", dev_ident, &
               "  (total gauge correction)"
            WRITE (rtbse_env%unit_nr, '(A,I12)') " RTBSE|   sign flips (U_ii<0)", n_flip
            WRITE (rtbse_env%unit_nr, '(A,ES12.3,A)') " RTBSE|   max offdiag |U_ij| ", dev_offdiag, &
               "  (degenerate-subspace rotation)"
            WRITE (rtbse_env%unit_nr, '(A,ES12.3,A)') " RTBSE|   max |U^T U - 1|    ", dev_unitary, &
               "  (representability loss)"
            WRITE (rtbse_env%unit_nr, '(A,ES12.3,A)') " RTBSE|   max |U_OV|         ", dev_ov, &
               "  (occ/virt structure change)"
         END IF
         IF (dev_unitary >= 1.0e-3_dp) THEN
            CALL cp_abort(__LOCATION__, &
                          "Restart basis bridge: active spaces of the two runs differ severely (|U^T U - 1| >= 1e-3)")
         END IF
         IF (dev_unitary >= 1.0e-10_dp .AND. dev_unitary < 1.0e-3_dp) THEN
            CALL cp_warn(__LOCATION__, &
                         "Restart basis bridge: representability loss above 1e-10 - active windows differ slightly.")
         END IF
         ! 1e-6 floor: benign SCF reconvergence gives 1e-8 to 2e-7 occ/virt gauge noise (the bridge maps it
         ! correctly either way); only a genuine occupation-structure change reaches this threshold.
         IF (dev_ov >= 1.0e-6_dp) THEN
            CALL cp_warn(__LOCATION__, &
                         "Restart basis bridge: occupied/virtual mixing above 1e-6 - occupation structure changed.")
         END IF

         ! 4. Bridge only the response ρ - ρ^0 into this run's gauge
         ! ρ^0_mn = f_m δ_mn into the scratch rho_workspace(3); U ρ^0 U^T - ρ^0 would propagate as a coherence
         CALL cp_cfm_set_all(rtbse_env%rho_workspace(3), c_zero, c_one)
         CALL scale_mo_blocks(rtbse_env, rtbse_env%rho_workspace(3), i, &
                              f_oo=c_one, f_ov=c_zero, f_vo=c_zero, f_vv=c_zero)
         CALL cp_cfm_scale_and_add(c_one, rtbse_env%rho(i), -c_one, rtbse_env%rho_workspace(3))
         ! ρ - ρ^0 ← U (ρ - ρ^0) U^T : lift U to complex, [U(ρ-ρ^0)]_mn = sum_p U_mp (ρ-ρ^0)_pn, then
         ! (ρ-ρ^0)_mn = sum_q [U(ρ-ρ^0)]_mq U_nq
         CALL cp_fm_to_cfm(msourcer=rtbse_env%real_workspace_mo(1), mtarget=rtbse_env%rho_workspace(1))
         CALL cp_cfm_gemm('N', 'N', rtbse_env%mo_active, rtbse_env%mo_active, rtbse_env%mo_active, &
                          c_one, rtbse_env%rho_workspace(1), rtbse_env%rho(i), c_zero, rtbse_env%rho_workspace(2))
         CALL cp_cfm_gemm('N', 'C', rtbse_env%mo_active, rtbse_env%mo_active, rtbse_env%mo_active, &
                          c_one, rtbse_env%rho_workspace(2), rtbse_env%rho_workspace(1), c_zero, rtbse_env%rho(i))
         ! ρ_mn ← ρ^0_mn + [U (ρ - ρ^0) U^T]_mn
         CALL cp_cfm_scale_and_add(c_one, rtbse_env%rho(i), c_one, rtbse_env%rho_workspace(3))
      END DO

      DEALLOCATE (u_diag)
      CALL cp_fm_release(SC_old)
      DO i = 1, rtbse_env%n_spin
         CALL cp_fm_release(C_old(i))
      END DO
      DEALLOCATE (C_old)
      CALL timestop(handle)
   END SUBROUTINE apply_restart_basis_bridge

! **************************************************************************************************
!> \brief Complex-linear Hartree contraction. Calls the real-input get_hartree on
!>        Re(rho_AO) and on Im(rho_AO) separately and assembles
!>           v_AO = V_H[Re(rho_AO)] + i * V_H[Im(rho_AO)] .
!>        Required for non-Hermitian input, which carries an imaginary part: the OV-only density of
!>        a TDA stage, whose VO kernel is the conjugate transpose of the OV one, and the TDA
!>        diagnostic's OV probes.
!>        The real kernel get_hartree realises V^H_λσ = sum_PQ (λσ|P) V_PQ [sum_µν (µν|Q) Δρ_µν].
!> \param rtbse_env RT-BSE environment
!> \param rho_cfm AO complex input density
!> \param v_cfm AO complex Hartree output (overwritten)
! **************************************************************************************************
   SUBROUTINE get_hartree_complex(rtbse_env, rho_cfm, v_cfm)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), INTENT(IN)                      :: rho_cfm
      TYPE(cp_cfm_type)                                  :: v_cfm

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_hartree_complex'

      INTEGER                                            :: handle

      CALL timeset(routineN, handle)

      ! Mirrors get_sigma_complex: split rho_cfm into real and imaginary fm parts,
      ! call the real-input Hartree contraction on each, then assemble
      ! v_cfm = V_H[Re(rho_cfm)] + i*V_H[Im(rho_cfm)].
      ! Scratch usage:
      !   real_workspace(1) - holds Re(rho) then V_H[Re]
      !   real_workspace(2) - holds Im(rho) then V_H[Im]
      !   sigma_complex_workspace(1) - cfm wrapper feeding the real-input slot of get_hartree

      ! V^H[Re(Δρ^AO)] -> real_workspace(1)
      CALL cp_cfm_to_fm(msource=rho_cfm, mtargetr=rtbse_env%real_workspace(1))
      CALL cp_fm_to_cfm(msourcer=rtbse_env%real_workspace(1), &
                        mtarget=rtbse_env%sigma_complex_workspace(1))
      CALL get_hartree(rtbse_env, rtbse_env%sigma_complex_workspace(1), &
                       rtbse_env%real_workspace(1))

      ! Imaginary part: extract Im(rho_cfm) into real_workspace(2)
      CALL cp_cfm_to_fm(msource=rho_cfm, mtargeti=rtbse_env%real_workspace(2))
      CALL cp_fm_to_cfm(msourcer=rtbse_env%real_workspace(2), &
                        mtarget=rtbse_env%sigma_complex_workspace(1))
      CALL get_hartree(rtbse_env, rtbse_env%sigma_complex_workspace(1), &
                       rtbse_env%real_workspace(2))

      ! Assemble v_cfm = real_workspace(1) + i * real_workspace(2)
      CALL cp_fm_to_cfm(msourcer=rtbse_env%real_workspace(1), &
                        msourcei=rtbse_env%real_workspace(2), &
                        mtarget=v_cfm)

      CALL timestop(handle)
   END SUBROUTINE get_hartree_complex

! **************************************************************************************************
!> \brief Builds the dipole source of the linearized EOM on the MO-active block of spin σ,
!>        source_mn = (f_n - f_m) sum_k e_k D^k_mn, D^k_mn = (d^k_mn + d^k_nm)/2,
!>        with d^k_mn = moments(k, σ), the dipole matrix along k about the reference point R of
!>        initialize_moments, and f_m in {0,1} the occupation.
!>        It overwrites real_workspace_mo(1:2) as scratch.
!> \param rtbse_env RT-BSE environment
!> \param field_vec field vector e_k along the three Cartesian directions (a.u.)
!> \param source MO-active (mo_active x mo_active) matrix, overwritten with source_mn
!> \param ispin spin channel σ, whose dipole matrices and occupations enter
!> \author Maximilian Graml
! **************************************************************************************************
   SUBROUTINE build_dipole_source(rtbse_env, field_vec, source, ispin)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      REAL(KIND=dp), DIMENSION(3), INTENT(IN)            :: field_vec
      TYPE(cp_cfm_type), INTENT(INOUT)                   :: source
      INTEGER, INTENT(IN)                                :: ispin

      CHARACTER(LEN=*), PARAMETER :: routineN = 'build_dipole_source'

      INTEGER                                            :: handle, k

      CALL timeset(routineN, handle)

      ! sum_k e_k d^k_mn; on the non-periodic cell the input check requires, R shifts d^k_mn by
      ! -R_k δ_mn, which f_n - f_m removes
      CALL cp_fm_set_all(rtbse_env%real_workspace_mo(1), 0.0_dp)
      DO k = 1, 3
         CALL cp_fm_scale_and_add(1.0_dp, rtbse_env%real_workspace_mo(1), &
                                  field_vec(k), rtbse_env%moments(k, ispin))
      END DO
      ! sum_k e_k D^k_mn: the MO transform keeps d^k symmetric only to rounding
      CALL cp_fm_transpose(rtbse_env%real_workspace_mo(1), rtbse_env%real_workspace_mo(2))
      CALL cp_fm_scale_and_add(0.5_dp, rtbse_env%real_workspace_mo(1), &
                               0.5_dp, rtbse_env%real_workspace_mo(2))
      CALL cp_fm_to_cfm(msourcer=rtbse_env%real_workspace_mo(1), mtarget=source)
      ! source_mn = (f_n - f_m) sum_k e_k D^k_mn
      CALL transform_mo_occupation_factor_diff_cfm(rtbse_env, source, ispin)

      CALL timestop(handle)
   END SUBROUTINE build_dipole_source

! **************************************************************************************************
!> \brief δ-kick seeding the linearized EOM at first order in the kick strength κ,
!>        Δρ_mn(0+) = i (f_n - f_m) A_mn, A_mn = -κ sum_k n_k D^k_mn, with n the kick direction and
!>        D^k the symmetrized dipole matrix of build_dipole_source; only the OV and VO blocks move.
!>        Adapted from apply_delta_pulse of rt_bse.F (Marek2025), which kicks the AO density to all
!>        orders in κ. The first order is the linearized length-gauge kick of Mattiat2022 (eq. 51),
!>        which RT-TDDFT applies to the MO coefficients (LEN_REP, rt_delta_pulse.F). The physics is
!>        shared, the code is not: linRTBSE propagates the MO-active density matrix, which neither
!>        of those routines holds.
!> \param rtbse_env RT-BSE environment
!> \author Maximilian Graml (03.26)
! **************************************************************************************************
   SUBROUTINE apply_delta_pulse_mo(rtbse_env)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env

      CHARACTER(LEN=*), PARAMETER :: routineN = 'apply_delta_pulse_mo'

      INTEGER                                            :: handle, i
      REAL(KIND=dp)                                      :: metric
      REAL(KIND=dp), DIMENSION(3)                        :: field_vec

      CALL timeset(routineN, handle)

      ! Report application
      IF (rtbse_env%unit_nr > 0) WRITE (rtbse_env%unit_nr, '(A28)') ' RTBSE| Applying delta pulse'
      ! e = -κ n, so that the dipole source is (f_n - f_m) A_mn
      field_vec(:) = -rtbse_env%dft_control%rtp_control%delta_pulse_scale* &
                     REAL(rtbse_env%dft_control%rtp_control%delta_pulse_direction(:), dp)
      IF (rtbse_env%unit_nr > 0) WRITE (rtbse_env%unit_nr, '(A38,E14.4E3,E14.4E3,E14.4E3)') &
         " RTBSE| Delta pulse elements (a.u.) : ", field_vec(:)
      DO i = 1, rtbse_env%n_spin
         ! ρ_mn(0+) = ρ_mn + i (f_n - f_m) A_mn, the first order of e^{iA} ρ e^{-iA} for ρ_mn = f_m δ_mn
         CALL build_dipole_source(rtbse_env, field_vec, rtbse_env%ham_workspace(i), i)
         CALL cp_cfm_to_cfm(rtbse_env%rho(i), rtbse_env%rho_new(i))
         CALL cp_cfm_scale_and_add(z_one, rtbse_env%rho_new(i), gaussi, rtbse_env%ham_workspace(i))
      END DO
      metric = rho_metric(rtbse_env%rho_new, rtbse_env%rho, rtbse_env%n_spin)
      IF (rtbse_env%unit_nr > 0) WRITE (rtbse_env%unit_nr, ('(A42,E38.8E3)')) " RTBSE| Metric difference after delta kick", metric
      ! Copy the new density to the old density
      DO i = 1, rtbse_env%n_spin
         CALL cp_cfm_to_cfm(rtbse_env%rho_new(i), rtbse_env%rho(i))
      END DO

      CALL timestop(handle)
   END SUBROUTINE apply_delta_pulse_mo

! **************************************************************************************************
!> \brief Per-spin electron numbers from the MO density: N_e^σ = spin_degeneracy * Re Tr[ρ^σ],
!>        returned as one entry per spin channel (alpha/beta). cp_cfm_get_diag collects the
!>        diagonal on every rank before the sum.
!> \param rtbse_env Entry point - rtbse environment
!> \param rho Density matrix in MO basis (per spin)
!> \param electron_n_re Real electron number per spin channel (size n_spin)
! **************************************************************************************************
   SUBROUTINE get_electron_number_mo(rtbse_env, rho, electron_n_re)
      TYPE(rtbse_env_type), POINTER                      :: rtbse_env
      TYPE(cp_cfm_type), DIMENSION(:), POINTER           :: rho
      REAL(KIND=dp), DIMENSION(:), INTENT(OUT)           :: electron_n_re

      CHARACTER(LEN=*), PARAMETER :: routineN = 'get_electron_number_mo'

      COMPLEX(KIND=dp), ALLOCATABLE, DIMENSION(:)        :: rho_diag
      INTEGER                                            :: handle, j

      CALL timeset(routineN, handle)
      ALLOCATE (rho_diag(rtbse_env%mo_active))
      DO j = 1, rtbse_env%n_spin
         CALL cp_cfm_get_diag(rho(j), rho_diag)
         ! N_e^σ = spin_degeneracy * Tr[ρ^σ] (g=2 closed shell; 1 per channel open shell)
         electron_n_re(j) = SUM(REAL(rho_diag, KIND=dp))*rtbse_env%spin_degeneracy
      END DO
      DEALLOCATE (rho_diag)

      CALL timestop(handle)
   END SUBROUTINE get_electron_number_mo

END MODULE rt_bse_linearized
